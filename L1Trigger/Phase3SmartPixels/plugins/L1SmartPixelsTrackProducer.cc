// -*- C++ -*-
// Builds SmartPixels L1 tracks from outer-tracker TTTracks, one output track per input track: passthrough,
// truth or correctionlib parametrization, or a Kalman refit with inner-tracker SmartPixels rec hits (seedlessRefit).
// Outputs: the tracks, a Ref to each input track and, in seedlessRefit, the SmartPixelsRefitSidecar.

#include "FWCore/Framework/interface/stream/EDProducer.h"
#include "FWCore/Framework/interface/Run.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/ESHandle.h"
#include "FWCore/Framework/interface/EventSetup.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "FWCore/ParameterSet/interface/FileInPath.h"
#include "FWCore/Utilities/interface/InputTag.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ServiceRegistry/interface/Service.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsHelixProjector.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsOutputEmulator.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsOTClusterTruth.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsParentMap.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsRefitSidecar.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsRefitV3.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsSurface.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsTransmittedSubset.h"
#include "DataFormats/Common/interface/DetSetVector.h"
#include "DataFormats/SiPixelDigi/interface/PixelDigi.h"
#include "DataFormats/SiPixelCluster/interface/SiPixelCluster.h"
#include "DataFormats/TrackerRecHit2D/interface/SiPixelRecHitCollection.h"
#include "DataFormats/DetId/interface/DetId.h"
#include "Geometry/CommonTopologies/interface/PixelGeomDetUnit.h"
#include "Geometry/CommonTopologies/interface/PixelTopology.h"
#include "DataFormats/GeometryCommonDetAlgo/interface/MeasurementPoint.h"
#include "DataFormats/Phase3SmartPixels/interface/SmartPixelsRecHit.h"
#include "DataFormats/Phase3SmartPixels/interface/SmartPixelsRecHitTruth.h"
#include "SimDataFormats/Track/interface/SimTrackContainer.h"

#include "DataFormats/Common/interface/Handle.h"
#include "DataFormats/Common/interface/Ref.h"

#include "DataFormats/L1TrackTrigger/interface/TTTypes.h"
#include "DataFormats/L1TrackTrigger/interface/TTCluster.h"
#include "DataFormats/L1TrackTrigger/interface/TTStub.h"
#include "DataFormats/L1TrackTrigger/interface/TTTrack.h"
#include "SimDataFormats/TrackingAnalysis/interface/TrackingParticle.h"
#include "SimDataFormats/TrackingAnalysis/interface/TrackingVertex.h"
#include "SimDataFormats/TrackingHit/interface/PSimHitContainer.h"
#include "SimDataFormats/TrackingHit/interface/PSimHit.h"
#include "SimDataFormats/Associations/interface/TTClusterAssociationMap.h"
#include "SimDataFormats/Associations/interface/TTStubAssociationMap.h"
#include "SimDataFormats/Associations/interface/TTTrackAssociationMap.h"
#include "Geometry/Records/interface/StackedTrackerGeometryRecord.h"

#include "MagneticField/Engine/interface/MagneticField.h"
#include "MagneticField/Records/interface/IdealMagneticFieldRecord.h"

#include "L1Trigger/TrackFindingTracklet/interface/HitPatternHelper.h"
#include "L1Trigger/TrackerDTC/interface/SetupRcd.h"
#include "CLHEP/Units/PhysicalConstants.h"
#include "L1Trigger/TrackTrigger/interface/StubPtConsistency.h"

#include <ap_fixed.h>
#include <ap_int.h>

#include "correction.h"

#include <algorithm>
#include <map>
#include <unordered_map>
#include <set>
#include <memory>
#include <string>
#include <iostream>
#include <cstdint>
#include <cmath>
#include <fstream>
#include <limits>
#include <iomanip>
#include <optional>
#include <sstream>

#include "ap_fixed.h"
#include "conifer.h"
#include "nlohmann/json.hpp"

using namespace std;
using namespace edm;

namespace {
  // A surface counts as traversed when the OT helix meets it within its module extent widened by this margin [cm].
  constexpr double kTraversedMargin = 1.0;

  // Two's-complement decode of a track-word field, and the number of missing layers between the first and last hit
  // of the hit pattern (track-quality BDT inputs).
  inline double twosComplement(unsigned int bits, int width) {
    const long v = static_cast<long>(bits);
    const long half = (1L << (width - 1));
    return static_cast<double>(v >= half ? v - (1L << width) : v);
  }
  inline double nlaymissInterior(unsigned int hitpattern, int width = 7) {
    if (hitpattern == 0u)
      return 0.0;
    int first = -1, last = -1;
    for (int b = 0; b < width; ++b)
      if ((hitpattern >> b) & 1u) {
        if (first < 0)
          first = b;
        last = b;
      }
    int miss = 0;
    for (int b = first; b <= last; ++b)
      if (!((hitpattern >> b) & 1u))
        ++miss;
    return static_cast<double>(miss);
  }

}  // namespace

class L1SmartPixelsTrackProducer : public edm::stream::EDProducer<edm::RunSummaryCache< std::map< std::string, std::map< int, double > > > > {
public:
  explicit L1SmartPixelsTrackProducer(const edm::ParameterSet& iConfig);
  ~L1SmartPixelsTrackProducer() override;

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions);

  void beginStream(edm::StreamID) override;
  void endStream() override;
  void configureV3(const edm::ParameterSet& iConfig);
  static void writeV3Dump(std::ostream& out, const edm::Event& iEvent, int track, const smartpixels::v3::Vec5& aOT,
                          const smartpixels::v3::TrackResult& res);
  void produce(edm::Event&, const edm::EventSetup&) override;

  static std::unique_ptr< std::map< std::string, std::map< int, double > > > initializeGlobalCache(edm::ParameterSet const& iPSet) {
    return std::unique_ptr< std::map< std::string, std::map< int, double > > >( new std::map< std::string, std::map< int, double > >);
  }

  static std::shared_ptr< std::map< std::string, std::map< int, double > > > globalBeginRunSummary(edm::Run const&,
												   edm::EventSetup const&,
												   RunContext const*) {
    return std::make_unique< std::map< std::string, std::map< int, double > > >(
      std::map<std::string, std::map<int, double>>{
	{"npars_4_entries", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"npars_5_entries", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"resolution_entries", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"float_pt_diff_sum_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"float_pt_diff_sum2_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"float_pt_diff_sum_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"float_pt_diff_sum2_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"float_eta_diff_sum_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"float_eta_diff_sum2_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"float_eta_diff_sum_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"float_eta_diff_sum2_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"float_phi_diff_sum_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"float_phi_diff_sum2_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"float_phi_diff_sum_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"float_phi_diff_sum2_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"float_z0_diff_sum_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"float_z0_diff_sum2_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"float_z0_diff_sum_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"float_z0_diff_sum2_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"float_d0_diff_sum_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"float_d0_diff_sum2_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"float_d0_diff_sum_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"float_d0_diff_sum2_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"hw_pt_diff_sum_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"hw_pt_diff_sum2_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"hw_pt_diff_sum_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"hw_pt_diff_sum2_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"hw_eta_diff_sum_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"hw_eta_diff_sum2_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"hw_eta_diff_sum_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"hw_eta_diff_sum2_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"hw_phi_diff_sum_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"hw_phi_diff_sum2_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"hw_phi_diff_sum_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"hw_phi_diff_sum2_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"hw_z0_diff_sum_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"hw_z0_diff_sum2_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"hw_z0_diff_sum_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"hw_z0_diff_sum2_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"hw_d0_diff_sum_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"hw_d0_diff_sum2_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"hw_d0_diff_sum_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
	{"hw_d0_diff_sum2_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
      });
  }

  void endRunSummary(edm::Run const&,
		     edm::EventSetup const&,
		     std::map< std::string, std::map < int, double > >* iSummary) const override {
    for (const auto& outer_map : track_summary_) {
      for (const auto& inner_map : outer_map.second) {
	iSummary->at(outer_map.first).at(inner_map.first) += inner_map.second;
	track_summary_[outer_map.first][inner_map.first] = 0;
      }
    }
    std::cout << std::endl;
  }
  static void globalEndRunSummary(edm::Run const&,
				  edm::EventSetup const&,
				  RunContext const* iContext,
				  std::map< std::string, std::map < int, double > >* iSummary) {
    std::cout << "===L1SmartPixelsTrackProducer Track Resolution Global Summary Start===" << std::endl;
    unsigned int skip_counter = 0;
    unsigned int print_counter = 0;
    std::string std_tag = "sum2";
    std::map<int, std::string> match_class_to_name = {
      {0, "//UNKNOWN[0]"},
      {1, "//UNKNOWN[1]"},
      {2, "//UNKNOWN[2]"},
      {4, "isLooselyGenuine"},
      {8, "isGenuine"},
      {12, "isGenuine"},
      {16, "//UNKNOWN[16]"}
    };
    for (const auto& outer_map : *iSummary) {
      bool do_std = (outer_map.first.find(std_tag) != std::string::npos);
      for (const auto& inner_map : outer_map.second) {
	if (iSummary->at("resolution_entries").at(inner_map.first) < 0.1){
	  skip_counter++;
	  continue;
	}
	print_counter++;
	double output = 0;
	if( do_std )
	  output = std::sqrt(iSummary->at(outer_map.first).at(inner_map.first) / iSummary->at("resolution_entries").at(inner_map.first));
	else
	  output = iSummary->at(outer_map.first).at(inner_map.first) / iSummary->at("resolution_entries").at(inner_map.first);    
	std::cout << "\ttrack_summary[" << outer_map.first << "][" << match_class_to_name[inner_map.first] << "] = ";
	if( do_std )
	  std::cout << "std(";
	else
	  std::cout << "mean(";	
	std::cout << inner_map.second << ", nsamples = " << iSummary->at("resolution_entries").at(inner_map.first) << ") = " << output << std::endl;
      }
    }
    if (print_counter == 0)
      std::cout << "Skipped " << skip_counter << " resolution summary statistics because their corresponding resolution_entries were less than 1" << std::endl;
    std::cout << "===L1SmartPixelsTrackProducer Track Resolution Global Summary End===" << std::endl;
  }

protected:
private:
  static constexpr float MagConstant =
      CLHEP::c_light / 1.0E3;  // 0.299792458: CLHEP::c_light is in mm/ns

  typedef TTTrack<Ref_Phase2TrackerDigi_> L1Track;
  typedef std::vector<L1Track> TTTrackCollection;
  
  edm::ParameterSet config;

  int MyProcess;
  bool DebugMode;
  bool DebugModeDetailed;
  int L1Tk_minNStub;
  std::string outputCollectionName_;
  std::string smartPixelsEmulatorMode_;
  std::string smartPixelsActiveLayers_;
  std::string smartPixelsCorrectionSet_;

  // Search half-widths [cm] in module-local x and y, indexed by layer - 1 or disc - 1.
  std::vector<double> seedlessRefitWindowRPhi_;
  std::vector<double> seedlessRefitWindowZ_;
  std::vector<double> seedlessRefitWindowDiscRPhi_;
  std::vector<double> seedlessRefitWindowDiscR_;
  int seedlessRefitNDiscs_ = 4;
  int seedlessRefitMinHits_ = 1;
  std::string seedlessRefitUseAngles_ = "alphaBeta";
  int seedlessRefitMaxHitsPerWindow_ = 8;
  double seedlessRefitClusterMergeFrac_ = 0.1;
  int seedlessRefitMaxKFUpdates_ = 8;
  std::string seedlessRefitGainMode_ = "full";
  double seedlessRefitJacobianMaxAbs_ = 1.0e4;
  double seedlessRefitChi2UpdateGate_ = 2.0e6;
  double seedlessRefitMeasAngleMaxAbs_ = 12.0;
  double seedlessRefitPredAngleMaxAbs_ = 12.0;
  bool seedlessRefitApplyProcessNoise_ = true;
  double seedlessRefitMultScattTerm_ = 0.00075;
  bool seedlessRefitStoreOTProjection_ = true;
  std::string seedlessRefitLayerOrder_ = "outsideIn";
  int seedlessRefitOTNPar_ = 5;
  std::string seedlessRefitPixelavAngleSet_ = "";
  std::string seedlessRefitSmarthitTrueSet_ = "";
  std::string seedlessRefitSmarthitFakeSet_ = "";
  std::string seedlessRefitBdtModel_ = "";

  static constexpr unsigned kRefitBdtNFeaturesV0 = 17;
  static constexpr unsigned kRefitBdtNFeaturesV1 = 24;
  unsigned seedlessRefitBdtNFeatures_ = 0;
  std::unique_ptr<conifer::BDT<float, float>> seedlessRefitBdt_;

  mutable smartpixels::HelixProjector projector_;

  edm::EDGetTokenT<SmartPixelsRecHitCollection> smartPixelsRecHitToken_;
  edm::EDGetTokenT<SmartPixelsRecHitTruthCollection> smartPixelsRecHitTruthToken_;

  mutable unsigned long long seedlessRefitTracksSeen_ = 0;
  mutable unsigned long long seedlessRefitTruthMatches_ = 0;
  mutable unsigned long long seedlessRefitZeroCovTracks_ = 0;
  mutable unsigned long long seedlessRefitGatedJacCols_ = 0;
  mutable unsigned long long seedlessRefitGatedUpdates_ = 0;
  mutable unsigned long long seedlessRefitProcessNoiseApplied_ = 0;
  mutable unsigned long long seedlessRefitClampedMeasAngles_ = 0;
  mutable unsigned long long seedlessRefitClampedPredCross_ = 0;

  bool v3_ = false;
  smartpixels::v3::Config v3Config_;
  std::unique_ptr<smartpixels::v3::Payloads> v3Payloads_;
  std::unique_ptr<smartpixels::outputs::Payload> v3QuantPayload_;
  edm::EDGetTokenT<std::vector<uint16_t>> rangeGroupToken_;
  smartpixels::v3::Geometry v3Geo_;
  const TrackerGeometry* v3GeoTag_ = nullptr;
  std::string v3DumpPath_;
  std::unique_ptr<std::ofstream> v3Dump_;
  edm::EDGetTokenT<std::vector<double>> angleKnobToken_;

  edm::InputTag L1TrackInputTag;
  edm::InputTag MCTruthTrackInputTag;
  edm::InputTag MCTruthClusterInputTag;
  edm::InputTag L1StubInputTag;
  edm::InputTag MCTruthStubInputTag;
  edm::InputTag TrackingParticleInputTag;

  edm::EDGetTokenT<edmNew::DetSetVector<TTCluster<Ref_Phase2TrackerDigi_> > > ttClusterToken_;
  edm::EDGetTokenT<edmNew::DetSetVector<TTStub<Ref_Phase2TrackerDigi_> > > ttStubToken_;
  edm::EDGetTokenT<TTClusterAssociationMap<Ref_Phase2TrackerDigi_> > ttClusterMCTruthToken_;
  edm::EDGetTokenT<TTStubAssociationMap<Ref_Phase2TrackerDigi_> > ttStubMCTruthToken_;

  edm::EDGetTokenT<TTTrackCollection> ttTrackToken_;
  edm::EDGetTokenT<TTTrackAssociationMap<Ref_Phase2TrackerDigi_> > ttTrackMCTruthToken_;

  edm::EDGetTokenT<std::vector<TrackingParticle> > TrackingParticleToken_;
  edm::EDGetTokenT<std::vector<TrackingVertex> > TrackingVertexToken_;

  edm::ESGetToken<TrackerGeometry, TrackerDigiGeometryRecord> getTokenTrackerGeom_;
  edm::ESGetToken<TrackerTopology, TrackerTopologyRcd> getTokenTrackerTopo_;
  edm::ESGetToken<MagneticField, IdealMagneticFieldRecord> getTokenBField_;
  edm::ESGetToken<hph::Setup, trackerDTC::SetupRcd> getTokenHPHSetup_;

  correction::CompoundCorrection::Ref cMap_pt, cMap_eta, cMap_phi, cMap_z0, cMap_d0;

  mutable std::set<int> tp_track_match_set_ = {};
  mutable std::map< std::string, std::map< int, double > > track_summary_ = {
    {"npars_4_entries", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"npars_5_entries", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"resolution_entries", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"float_pt_diff_sum_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"float_pt_diff_sum2_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"float_pt_diff_sum_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"float_pt_diff_sum2_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"float_eta_diff_sum_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"float_eta_diff_sum2_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"float_eta_diff_sum_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"float_eta_diff_sum2_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"float_phi_diff_sum_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"float_phi_diff_sum2_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"float_phi_diff_sum_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"float_phi_diff_sum2_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"float_z0_diff_sum_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"float_z0_diff_sum2_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"float_z0_diff_sum_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"float_z0_diff_sum2_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"float_d0_diff_sum_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"float_d0_diff_sum2_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"float_d0_diff_sum_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"float_d0_diff_sum2_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"hw_pt_diff_sum_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"hw_pt_diff_sum2_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"hw_pt_diff_sum_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"hw_pt_diff_sum2_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"hw_z0_diff_sum_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"hw_z0_diff_sum2_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"hw_z0_diff_sum_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"hw_z0_diff_sum2_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"hw_d0_diff_sum_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"hw_d0_diff_sum2_orig", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"hw_d0_diff_sum_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
    {"hw_d0_diff_sum2_new", {{0, 0}, {1, 0}, {2, 0}, {4, 0}, {8, 0}, {12, 0}, {16, 0}}},
  };
  
};

L1SmartPixelsTrackProducer::L1SmartPixelsTrackProducer(edm::ParameterSet const& iConfig) : config(iConfig) {
  MyProcess = iConfig.getParameter<int>("MyProcess");
  DebugMode = iConfig.getParameter<bool>("DebugMode");
  DebugModeDetailed = iConfig.getParameter<bool>("DebugModeDetailed");
  L1TrackInputTag = iConfig.getParameter<edm::InputTag>("L1TrackInputTag");
  MCTruthTrackInputTag = iConfig.getParameter<edm::InputTag>("MCTruthTrackInputTag");
  L1Tk_minNStub = iConfig.getParameter<int>("L1Tk_minNStub");
  outputCollectionName_ = iConfig.getParameter<std::string>("outputCollectionName");
  smartPixelsEmulatorMode_ = iConfig.getParameter<std::string>("smartPixelsEmulatorMode");
  smartPixelsActiveLayers_ = iConfig.getParameter<std::string>("smartPixelsActiveLayers");
  smartPixelsCorrectionSet_ = iConfig.getParameter<edm::FileInPath>("smartPixelsCorrectionSet").fullPath();

  L1StubInputTag = iConfig.getParameter<edm::InputTag>("L1StubInputTag");
  MCTruthClusterInputTag = iConfig.getParameter<edm::InputTag>("MCTruthClusterInputTag");
  MCTruthStubInputTag = iConfig.getParameter<edm::InputTag>("MCTruthStubInputTag");
  TrackingParticleInputTag = iConfig.getParameter<edm::InputTag>("TrackingParticleInputTag");

  ttTrackToken_ = consumes<TTTrackCollection>(L1TrackInputTag);
  ttTrackMCTruthToken_ = consumes<TTTrackAssociationMap<Ref_Phase2TrackerDigi_> >(MCTruthTrackInputTag);
  ttStubToken_ = consumes<edmNew::DetSetVector<TTStub<Ref_Phase2TrackerDigi_> > >(L1StubInputTag);
  ttClusterMCTruthToken_ = consumes<TTClusterAssociationMap<Ref_Phase2TrackerDigi_> >(MCTruthClusterInputTag);
  ttStubMCTruthToken_ = consumes<TTStubAssociationMap<Ref_Phase2TrackerDigi_> >(MCTruthStubInputTag);

  TrackingParticleToken_ = consumes<std::vector<TrackingParticle> >(TrackingParticleInputTag);

  getTokenTrackerGeom_ = esConsumes<TrackerGeometry, TrackerDigiGeometryRecord>();
  getTokenTrackerTopo_ = esConsumes<TrackerTopology, TrackerTopologyRcd>();
  getTokenBField_ = esConsumes<MagneticField, IdealMagneticFieldRecord>();
  getTokenHPHSetup_ = esConsumes<hph::Setup, trackerDTC::SetupRcd>();

  if (smartPixelsEmulatorMode_ == "seedlessRefit") {
    seedlessRefitWindowRPhi_ = iConfig.getParameter<std::vector<double>>("seedlessRefitWindowRPhi");
    seedlessRefitWindowZ_ = iConfig.getParameter<std::vector<double>>("seedlessRefitWindowZ");
    if (seedlessRefitWindowRPhi_.size() != 4 || seedlessRefitWindowZ_.size() != 4)
      throw cms::Exception("Configuration")
          << "seedlessRefitWindowRPhi/seedlessRefitWindowZ must each have exactly 4 per-layer entries, got "
          << seedlessRefitWindowRPhi_.size() << "/" << seedlessRefitWindowZ_.size() << ".";
    seedlessRefitWindowDiscRPhi_ = iConfig.getParameter<std::vector<double>>("seedlessRefitWindowDiscRPhi");
    seedlessRefitWindowDiscR_ = iConfig.getParameter<std::vector<double>>("seedlessRefitWindowDiscR");
    if (seedlessRefitWindowDiscRPhi_.size() != 4 || seedlessRefitWindowDiscR_.size() != 4)
      throw cms::Exception("Configuration")
          << "seedlessRefitWindowDiscRPhi/seedlessRefitWindowDiscR must each have exactly 4 per-disc entries, got "
          << seedlessRefitWindowDiscRPhi_.size() << "/" << seedlessRefitWindowDiscR_.size() << ".";
    seedlessRefitNDiscs_ = std::min<unsigned>(
        4, smartpixels::discScopeMaxDisk(iConfig.getParameter<std::string>("seedlessRefitDiscScope")));
    seedlessRefitMinHits_ = iConfig.getParameter<int>("seedlessRefitMinHits");
    seedlessRefitUseAngles_ = iConfig.getParameter<std::string>("seedlessRefitUseAngles");
    seedlessRefitMaxHitsPerWindow_ = iConfig.getParameter<int>("seedlessRefitMaxHitsPerWindow");
    seedlessRefitClusterMergeFrac_ = iConfig.getParameter<double>("seedlessRefitClusterMergeFrac");
    seedlessRefitMaxKFUpdates_ = iConfig.getParameter<int>("seedlessRefitMaxKFUpdates");
    seedlessRefitGainMode_ = iConfig.getParameter<std::string>("seedlessRefitGainMode");
    seedlessRefitJacobianMaxAbs_ = iConfig.getParameter<double>("seedlessRefitJacobianMaxAbs");
    seedlessRefitChi2UpdateGate_ = iConfig.getParameter<double>("seedlessRefitChi2UpdateGate");
    seedlessRefitMeasAngleMaxAbs_ = iConfig.getParameter<double>("seedlessRefitMeasAngleMaxAbs");
    seedlessRefitPredAngleMaxAbs_ = iConfig.getParameter<double>("seedlessRefitPredAngleMaxAbs");
    seedlessRefitApplyProcessNoise_ = iConfig.getParameter<bool>("seedlessRefitApplyProcessNoise");
    seedlessRefitMultScattTerm_ = iConfig.getParameter<double>("seedlessRefitMultScattTerm");
    seedlessRefitStoreOTProjection_ = iConfig.getParameter<bool>("seedlessRefitStoreOTProjection");
    seedlessRefitLayerOrder_ = iConfig.getParameter<std::string>("seedlessRefitLayerOrder");
    seedlessRefitOTNPar_ = iConfig.getParameter<int>("seedlessRefitOTNPar");
    const std::string preset = iConfig.getParameter<std::string>("seedlessRefitPreset");
    if (preset != "v2" && preset != "v3")
      throw cms::Exception("Configuration") << "seedlessRefitPreset must be v2 or v3, got '" << preset << "'.";
    v3_ = preset == "v3";
    if (v3_)
      configureV3(iConfig);
    {
      const std::string av = iConfig.getParameter<std::string>("seedlessRefitPixelavAngleSet");
      seedlessRefitPixelavAngleSet_ = av.empty() ? std::string() : edm::FileInPath(av).fullPath();
    }
    {
      const std::string fk = iConfig.getParameter<std::string>("seedlessRefitSmarthitFakeSet");
      seedlessRefitSmarthitFakeSet_ = fk.empty() ? std::string() : edm::FileInPath(fk).fullPath();
    }
    {
      const std::string st = iConfig.getParameter<std::string>("seedlessRefitSmarthitTrueSet");
      seedlessRefitSmarthitTrueSet_ = st.empty() ? std::string() : edm::FileInPath(st).fullPath();
      if (!seedlessRefitSmarthitTrueSet_.empty())
        edm::LogWarning("SmartPixelsStackAUnused")
            << "seedlessRefit: smarthitTrueSet was provided (" << seedlessRefitSmarthitTrueSet_
            << ") but is NOT consumed by Tier-2 and is being IGNORED. Tier-2 takes hit position "
               "from the real pixel digis and hit angle from the PixelAV angle-response payload; "
               "the smarthit_true payload only characterizes true hits. This config key is RESERVED "
               "for a future SmartPixels ASIC on-chip readout-inefficiency model (smarthit_true_eff), "
               "which is not yet wired. No smarthit_true payload will be loaded.";
    }
    {
      const std::string bm = iConfig.getParameter<std::string>("seedlessRefitBdtModel");
      seedlessRefitBdtModel_ = bm.empty() ? std::string() : edm::FileInPath(bm).fullPath();
    }

    if (seedlessRefitGainMode_ == "lut")
      throw cms::Exception("NotImplemented")
          << "seedlessRefit gainMode='lut' (table-driven Kalman gains) is a reserved placeholder; "
             "use gainMode='full'.";
    if (seedlessRefitLayerOrder_ != "outsideIn" && seedlessRefitLayerOrder_ != "insideOut")
      throw cms::Exception("Configuration")
          << "seedlessRefit layerOrder='" << seedlessRefitLayerOrder_
          << "' is not recognized; use 'outsideIn' (L4->L1) or 'insideOut' (L1->L4).";
    if (seedlessRefitOTNPar_ != 4 && seedlessRefitOTNPar_ != 5)
      throw cms::Exception("Configuration") << "seedlessRefit otNPar must be 4 or 5.";
    if (seedlessRefitUseAngles_ != "none" && seedlessRefitUseAngles_ != "alpha" && seedlessRefitUseAngles_ != "alphaBeta")
      throw cms::Exception("Configuration") << "seedlessRefit useAngles='" << seedlessRefitUseAngles_ << "' invalid.";
    if (!(seedlessRefitJacobianMaxAbs_ > 0.))
      throw cms::Exception("Configuration")
          << "seedlessRefitJacobianMaxAbs must be a positive double, got " << seedlessRefitJacobianMaxAbs_ << ".";
    if (!(seedlessRefitChi2UpdateGate_ > 0.))
      throw cms::Exception("Configuration")
          << "seedlessRefitChi2UpdateGate must be a positive double, got " << seedlessRefitChi2UpdateGate_ << ".";
    if (!(seedlessRefitMeasAngleMaxAbs_ > 0.))
      throw cms::Exception("Configuration")
          << "seedlessRefitMeasAngleMaxAbs must be a positive double, got " << seedlessRefitMeasAngleMaxAbs_ << ".";
    if (!(seedlessRefitPredAngleMaxAbs_ > 0.))
      throw cms::Exception("Configuration")
          << "seedlessRefitPredAngleMaxAbs must be a positive double, got " << seedlessRefitPredAngleMaxAbs_ << ".";

    // conifer only asserts the feature count, so it is checked here.
    if (!seedlessRefitBdtModel_.empty()) {
      std::ifstream ifs(seedlessRefitBdtModel_);
      if (!ifs.good())
        throw cms::Exception("Configuration")
            << "seedlessRefitBdtModel could not be opened: " << seedlessRefitBdtModel_;
      unsigned nFeat = 0;
      try {
        const nlohmann::json j = nlohmann::json::parse(ifs);
        nFeat = j.at("n_features").get<unsigned>();
      } catch (const std::exception& e) {
        throw cms::Exception("Configuration")
            << "seedlessRefitBdtModel " << seedlessRefitBdtModel_
            << " is not a valid conifer JSON (n_features unreadable): " << e.what();
      }
      if (nFeat != kRefitBdtNFeaturesV0 && nFeat != kRefitBdtNFeaturesV1)
        throw cms::Exception("Configuration")
            << "seedlessRefitBdtModel " << seedlessRefitBdtModel_ << " has n_features=" << nFeat
            << " but REFIT_BDT_FEATURES requires exactly " << kRefitBdtNFeaturesV0 << " (v0) or "
            << kRefitBdtNFeaturesV1 << " (v1).";
      seedlessRefitBdtNFeatures_ = nFeat;
      seedlessRefitBdt_ = std::make_unique<conifer::BDT<float, float>>(seedlessRefitBdtModel_);
    }

    smartPixelsRecHitToken_ = consumes<SmartPixelsRecHitCollection>(
        iConfig.getParameter<edm::InputTag>("smartPixelsRecHitInputTag"));
    smartPixelsRecHitTruthToken_ = consumes<SmartPixelsRecHitTruthCollection>(
        iConfig.getParameter<edm::InputTag>("smartPixelsRecHitTruthInputTag"));
    if (v3_)
      angleKnobToken_ = consumes<std::vector<double>>(
          edm::InputTag(iConfig.getParameter<edm::InputTag>("smartPixelsRecHitTruthInputTag").label(), "angleKnob"));
    if (v3QuantPayload_)
      rangeGroupToken_ = consumes<std::vector<uint16_t>>(
          iConfig.getParameter<edm::ParameterSet>("seedlessRefitV3").getParameter<edm::InputTag>("rangeGroupInputTag"));
  }

  produces<TTTrackCollection>(outputCollectionName_);
  produces<std::vector<TTTrackRef>>(outputCollectionName_);

  if (smartPixelsEmulatorMode_ == "seedlessRefit")
    produces<smartpixels::SmartPixelsRefitSidecar>(outputCollectionName_);

  if( smartPixelsEmulatorMode_ == "correctionlibRegression") {
    auto cSet = correction::CorrectionSet::from_file(smartPixelsCorrectionSet_);
    std::string cmap_pt_name = "pt_relative_smear_compound_" + smartPixelsActiveLayers_;
    std::string cmap_eta_name = "eta_relative_smear_compound_" + smartPixelsActiveLayers_;
    std::string cmap_phi_name = "phi_relative_smear_compound_" + smartPixelsActiveLayers_;
    std::string cmap_z0_name = "z0_relative_smear_compound_" + smartPixelsActiveLayers_;
    std::string cmap_d0_name = "d0_relative_smear_compound_" + smartPixelsActiveLayers_;
    cMap_pt = cSet->compound().at(cmap_pt_name);
    cMap_eta = cSet->compound().at(cmap_eta_name);
    cMap_phi = cSet->compound().at(cmap_phi_name);
    cMap_z0 = cSet->compound().at(cmap_z0_name);
    cMap_d0 = cSet->compound().at(cmap_d0_name);
  }
  else if( smartPixelsEmulatorMode_ == "correctionlibTPToySmear") {
    auto cSet = correction::CorrectionSet::from_file(smartPixelsCorrectionSet_);
    std::string cmap_pt_name = "pt_smear_compound_" + smartPixelsActiveLayers_;
    std::string cmap_eta_name = "eta_smear_compound_" + smartPixelsActiveLayers_;
    std::string cmap_phi_name = "phi_smear_compound_" + smartPixelsActiveLayers_;
    std::string cmap_z0_name = "z0_smear_compound_" + smartPixelsActiveLayers_;
    std::string cmap_d0_name = "d0_smear_compound_" + smartPixelsActiveLayers_;
    cMap_pt = cSet->compound().at(cmap_pt_name);
    cMap_eta = cSet->compound().at(cmap_eta_name);
    cMap_phi = cSet->compound().at(cmap_phi_name);
    cMap_z0 = cSet->compound().at(cmap_z0_name);
    cMap_d0 = cSet->compound().at(cmap_d0_name);
  }
}

L1SmartPixelsTrackProducer::~L1SmartPixelsTrackProducer() {
}
void L1SmartPixelsTrackProducer::beginStream(edm::StreamID) {
}
void L1SmartPixelsTrackProducer::configureV3(const edm::ParameterSet& iConfig) {
  if (!iConfig.getParameter<std::string>("seedlessRefitBdtModel").empty())
    throw cms::Exception("Configuration") << "seedlessRefitBdtModel is trained on v2's features; v3 takes none.";
  const auto& p = iConfig.getParameter<edm::ParameterSet>("seedlessRefitV3");
  auto choose = [&p](const char* key, std::initializer_list<const char*> allowed) {
    const std::string v = p.getParameter<std::string>(key);
    for (const char* a : allowed)
      if (v == a)
        return v;
    throw cms::Exception("Configuration") << "seedlessRefitV3." << key << " = '" << v << "' is not implemented.";
  };
  auto& c = v3Config_;
  c.nsig = p.getParameter<double>("nsig");
  c.tree2 = choose("hitChoice", {"tree2", "best"}) == "tree2";
  c.seedSmooth = choose("seedCov", {"smooth", "reported"}) == "smooth";
  c.highland = choose("scattering", {"highland"}) == "highland";
  c.innerMaterial = p.getParameter<bool>("innerMaterial");
  c.rtables = choose("posErr", {"rtables", "published"}) == "rtables";
  c.angleTable = choose("angErr", {"table", "published"}) == "table";
  c.innovationMetric = choose("metric", {"innovation", "producer"}) == "innovation";
  const std::string steps = choose("angleSteps", {"all", "first", "later"});
  c.angleSteps = steps == "all" ? 0 : (steps == "first" ? 1 : 2);
  for (auto& cons : c.use)
    for (auto& ang : cons)
      ang = {{false, false}};
  for (const auto& u : p.getParameter<std::vector<std::string>>("angleUse")) {
    // consumer:angle:region
    const auto c1 = u.find(':'), c2 = u.rfind(':');
    const std::string cons = u.substr(0, c1), ang = u.substr(c1 + 1, c2 - c1 - 1), reg = u.substr(c2 + 1);
    const int ic = cons == "rank" ? 0 : (cons == "update" ? 1 : -1);
    const int ia = ang == "alpha" ? 0 : (ang == "beta" ? 1 : -1);
    const int ir = reg == "barrel" ? 0 : (reg == "disc" ? 1 : -1);
    if (c1 == std::string::npos || c1 == c2 || ic < 0 || ia < 0 || ir < 0)
      throw cms::Exception("Configuration") << "seedlessRefitV3.angleUse entry '" << u
                                            << "' is not consumer:angle:region with consumer rank|update, angle "
                                               "alpha|beta, region barrel|disc.";
    c.use[ic][ia][ir] = true;
  }
  c.maxKFUpdates = seedlessRefitMaxKFUpdates_;
  c.minHits = seedlessRefitMinHits_;
  c.otNPar = seedlessRefitOTNPar_;
  c.chi2UpdateGate = seedlessRefitChi2UpdateGate_;
  c.jacobianMaxAbs = seedlessRefitJacobianMaxAbs_;
  c.predAngleMaxAbs = seedlessRefitPredAngleMaxAbs_;
  c.outsideIn = seedlessRefitLayerOrder_ == "outsideIn";
  c.knownBad = p.getParameter<std::string>("knownBad");
  v3DumpPath_ = p.getParameter<std::string>("closureDumpFile");
  v3Payloads_ = std::make_unique<smartpixels::v3::Payloads>();
  v3Payloads_->load(edm::FileInPath(p.getParameter<std::string>("payloadManifest")).fullPath());
  const std::string quant = p.getParameter<std::string>("quantScenario");
  if (!quant.empty()) {
    if (p.getParameter<std::string>("quantPayloadManifest").empty() ||
        p.getParameter<edm::InputTag>("rangeGroupInputTag").label().empty())
      throw cms::Exception("Configuration") << "seedlessRefitV3.quantScenario '" << quant
                                            << "' needs quantPayloadManifest and rangeGroupInputTag";
    v3QuantPayload_ = std::make_unique<smartpixels::outputs::Payload>();
    v3QuantPayload_->load(edm::FileInPath(p.getParameter<std::string>("quantPayloadManifest")).fullPath());
    const auto it = v3QuantPayload_->scenarios.find(quant);
    if (it == v3QuantPayload_->scenarios.end())
      throw cms::Exception("Configuration") << "seedlessRefitV3.quantScenario '" << quant
                                            << "' is not a scenario of the output payload";
    const auto& sc = it->second;
    if (c.posErrSizeBlind || !c.rtables || !c.angleTable)
      throw cms::Exception("Configuration") << "seedlessRefitV3.quantScenario needs posErr rtables and angErr table "
                                               "(the scenario replaces both)";
    c.posErrSizeBlind = true;
    c.angErrLinkTable = true;
    c.qbitsSPAlpha = sc.bitsA;
    c.qbitsSPBeta = sc.bitsB;
    auto var = [](double stepUm) { return stepUm > 0. ? (stepUm * 1e-4) * (stepUm * 1e-4) / 12 : 0.; };
    c.posVarAdd = {{var(sc.stepYum), var(sc.stepXum)}};  // CMS local x carries SmartPixels y
    c.windowVarAdd = sc.windowAdd;
    c.flagOneSided = sc.quantized() && sc.flagOneSided;
  } else if (!p.getParameter<edm::InputTag>("rangeGroupInputTag").label().empty()) {
    throw cms::Exception("Configuration") << "seedlessRefitV3.rangeGroupInputTag without a quantScenario";
  }
}

void L1SmartPixelsTrackProducer::writeV3Dump(std::ostream& out, const edm::Event& iEvent, int track,
                                              const smartpixels::v3::Vec5& aOT,
                                              const smartpixels::v3::TrackResult& res) {
  auto num = [](double x) {
    std::ostringstream o;
    if (std::isfinite(x))
      o << std::setprecision(17) << x;
    else
      o << "null";
    return o.str();
  };
  auto vec = [&num](const auto& v) {
    std::string s = "[";
    for (size_t i = 0; i < v.size(); ++i)
      s += (i ? ", " : "") + num(v[i]);
    return s + "]";
  };
  // second-lowest minus lowest finite score; infinity with fewer than two
  auto scoreMargin = [](const std::array<double, 3>& sc) {
    std::array<double, 3> v = sc;
    std::sort(v.begin(), v.end(), [](double x, double y) { return (std::isfinite(x) ? x : 1e308) < (std::isfinite(y) ? y : 1e308); });
    return std::isfinite(v[0]) && std::isfinite(v[1]) ? v[1] - v[0] : std::numeric_limits<double>::infinity();
  };
  auto mat = [&vec](const smartpixels::v3::Mat5& m) {
    std::string s = "[";
    for (size_t i = 0; i < 5; ++i)
      s += (i ? ", " : "") + vec(m[i]);
    return s + "]";
  };
  const char* names[5] = {"rInv", "phi0", "tanL", "z0", "d0"};
  auto helix = [&](const smartpixels::v3::Vec5& a) {
    std::string s = "{";
    for (int i = 0; i < 5; ++i)
      s += std::string(i ? ", " : "") + "\"" + names[i] + "\": " + num(a[i]);
    return s + "}";
  };
  out << "{\"run\": " << iEvent.id().run() << ", \"lumi\": " << iEvent.id().luminosityBlock()
      << ", \"event\": " << iEvent.id().event() << ", \"track\": " << track << ", \"refit\": "
      << (res.refit ? "true" : "false") << ", \"nacc\": " << res.nacc << ", \"disc_going\": "
      << (res.discGoing ? "true" : "false") << ", \"seedClipped\": " << (res.seedClipped ? "true" : "false")
      << ", \"endCommit\": " << (res.endCommit ? "true" : "false") << ", \"ot\": " << helix(aOT)
      << ", \"seed_C\": " << mat(res.seedC)
      << ", \"steps\": [";
  for (size_t j = 0; j < res.steps.size(); ++j) {
    const auto& st = res.steps[j];
    out << (j ? ", " : "") << "{\"step\": " << j << ", \"surface\": " << st.surface << ", \"visited\": "
        << (st.visited ? "true" : "false") << ", \"accepted\": " << (st.accepted ? "true" : "false")
        << ", \"detId\": " << st.detId << ", \"cluster\": " << st.cluster << ", \"ncand\": " << st.ncand
        << ", \"chi2\": " << vec(st.chi2) << ", \"kchoice\": " << st.kchoice << ", \"scores\": " << vec(st.scores)
        << ", \"skipPrice\": " << num(st.skipPrice) << ", \"rankChi2\": " << num(st.rankChi2)
        << ", \"rankMargin\": " << num(st.selMargin) << ", \"selMargin\": " << num(scoreMargin(st.scores))
        << ", \"fallback\": " << (st.fallback ? "true" : "false") << ", \"predGuard\": " << (st.predGuard ? "true" : "false")
        << ", \"jacZeroed\": " << st.jacZeroed << ", \"angleMode\": [" << st.angleMode[0] << ", " << st.angleMode[1]
        << "], \"skipLevel\": " << st.skipLevel
        << ", \"h0\": " << vec(st.h0) << ", \"meas\": " << vec(st.meas) << ", \"sig\": " << vec(st.sig);
    if (st.accepted)
      out << ", \"aPre\": " << vec(st.aPre) << ", \"CPred\": " << mat(st.CPred) << ", \"aPost\": " << vec(st.aPost)
          << ", \"CPost\": " << mat(st.CPost);
    out << "}";
  }
  out << "], \"final\": " << helix(res.a) << ", \"final_C\": " << mat(res.C) << "}\n";
}

void L1SmartPixelsTrackProducer::endStream() {
  if (smartPixelsEmulatorMode_ == "seedlessRefit" && seedlessRefitTracksSeen_ > 0) {
    edm::LogVerbatim("SmartPixelsTrackProducer")
        << "seedlessRefit KF guards: jacobianMaxAbs zeroed " << seedlessRefitGatedJacCols_
        << " Jacobian column(s); chi2UpdateGate skipped " << seedlessRefitGatedUpdates_
        << " scalar update(s); measAngleMaxAbs dropped " << seedlessRefitClampedMeasAngles_
        << " candidate angle(s); predAngleMaxAbs rejected " << seedlessRefitClampedPredCross_
        << " predicted crossing(s) over " << seedlessRefitTracksSeen_ << " tracks.";
    if (seedlessRefitTruthMatches_ == 0)
      throw cms::Exception("SmartPixelsTruthMissing")
          << "seedlessRefit processed " << seedlessRefitTracksSeen_
          << " tracks with ZERO truth (TP) matches. The TTTrackAssociationMap almost certainly "
             "does not correspond to the input track collection (stale map + remade tracks, or "
             "wrong trackInputMode). Run reemulateL1TrackFinding (L1TrackTrigger re-run on the input digis) so tracks, "
             "digis, simlinks and maps are self-consistent.";
    if (seedlessRefitZeroCovTracks_ == seedlessRefitTracksSeen_)
      throw cms::Exception("SmartPixelsOTCovMissing")
          << "ALL " << seedlessRefitTracksSeen_
          << " OT tracks carried an all-zero helixCovMat, so the refit has no OT track uncertainty "
             "to start from. These look like schema-evolved old-layout file tracks. Run "
             "trackInputMode=reemulateL1TrackFinding (or rebuildTracksFromStubs) so the in-job fit "
             "fills the covariance -- and note the mode must rebuild EVERY collection you refit: "
             "with extendedTracks=False the Extended producer still reads old-layout stored tracks.";
  }
}

void L1SmartPixelsTrackProducer::produce(edm::Event& iEvent, const edm::EventSetup& iSetup) {

  if (!(MyProcess == 13 || MyProcess == 11 || MyProcess == 211 || MyProcess == 6 || MyProcess == 15 ||
        MyProcess == 1)) {
    edm::LogVerbatim("SmartPixelsTrackProducer") << "The specified MyProcess is invalid! Exiting...";
    return;
  }

  edm::Handle<TTTrackCollection> TTTrackHandle;
  iEvent.getByToken(ttTrackToken_, TTTrackHandle);

  edm::Handle<edmNew::DetSetVector<TTStub<Ref_Phase2TrackerDigi_> > > TTStubHandle;
  iEvent.getByToken(ttStubToken_, TTStubHandle);

  edm::Handle<TTClusterAssociationMap<Ref_Phase2TrackerDigi_> > MCTruthTTClusterHandle;
  iEvent.getByToken(ttClusterMCTruthToken_, MCTruthTTClusterHandle);
  edm::Handle<TTStubAssociationMap<Ref_Phase2TrackerDigi_> > MCTruthTTStubHandle;
  iEvent.getByToken(ttStubMCTruthToken_, MCTruthTTStubHandle);
  edm::Handle<TTTrackAssociationMap<Ref_Phase2TrackerDigi_> > MCTruthTTTrackHandle;
  iEvent.getByToken(ttTrackMCTruthToken_, MCTruthTTTrackHandle);

  edm::ESHandle<TrackerGeometry> tGeomHandle = iSetup.getHandle(getTokenTrackerGeom_);

  edm::ESHandle<TrackerTopology> tTopoHandle = iSetup.getHandle(getTokenTrackerTopo_);

  edm::ESHandle<MagneticField> bFieldHandle = iSetup.getHandle(getTokenBField_);
  float b_field = bFieldHandle.product()->inTesla(GlobalPoint(0, 0, 0)).z();

  edm::ESHandle<hph::Setup> hphHandle = iSetup.getHandle(getTokenHPHSetup_);

  const TrackerTopology* const tTopo = tTopoHandle.product();
  const TrackerGeometry* const theTrackerGeom = tGeomHandle.product();
  const hph::Setup* hphSetup = hphHandle.product();

  edm::Handle<SmartPixelsRecHitCollection> drRecHits;
  edm::Handle<SmartPixelsRecHitTruthCollection> drRecHitTruth;
  smartpixels::ParentTpIndexMap drParentTpIdx;
  std::unordered_map<uint32_t, unsigned> drClusterBaseIdx;
  std::array<bool, smartpixels::kMaxSurfaceCode + 1> drActiveSurface{};
  auto sidecar = std::make_unique<smartpixels::SmartPixelsRefitSidecar>();
  smartpixels::v3::EventClusters v3Clusters;
  std::optional<smartpixels::v3::Engine> v3Engine;
  const double v3Kpt = static_cast<double>(MagConstant * b_field) / 100.0;  // pT = kpt / |rInv|
  if (smartPixelsEmulatorMode_ == "seedlessRefit") {
    iEvent.getByToken(smartPixelsRecHitToken_, drRecHits);
    iEvent.getByToken(smartPixelsRecHitTruthToken_, drRecHitTruth);
    edm::Handle<std::vector<TrackingParticle>> drTPs;
    iEvent.getByToken(TrackingParticleToken_, drTPs);
    drParentTpIdx = smartpixels::buildParentTpIndexMap(*drTPs);
    // No scope cut: the cluster table holds every rec hit, and selClusterIdx points into it.
    drClusterBaseIdx = smartpixels::clusterRowBase(*drRecHits, *tTopo, 4, smartpixels::discScopeMaxDisk("all"));
    drActiveSurface = smartpixels::activeSurfaces(smartPixelsActiveLayers_);
    if (std::none_of(drActiveSurface.begin(), drActiveSurface.end(), [](bool b) { return b; }))
      throw cms::Exception("Configuration")
          << "seedlessRefit requires at least one active layer (smartPixelsActiveLayers='"
          << smartPixelsActiveLayers_ << "').";
    projector_.build(*theTrackerGeom, *tTopo, 4, seedlessRefitNDiscs_);
    if (v3_ && v3GeoTag_ != theTrackerGeom) {
      smartpixels::v3::buildGeometry(v3Geo_, *theTrackerGeom, *tTopo);
      v3GeoTag_ = theTrackerGeom;
    }
    if (v3_) {
      // Clusters per module in cluster-table order; clusters the sensor does not send are left out
      // but keep their index.
      const std::vector<uint16_t>* rangeGroup = nullptr;
      if (v3QuantPayload_) {
        rangeGroup = &iEvent.get(rangeGroupToken_);
        if (rangeGroup->size() != drRecHits->dataSize())
          throw cms::Exception("SmartPixelsRecHitTruthMisaligned")
              << "range groups: " << rangeGroup->size() << " for " << drRecHits->dataSize() << " rec hits";
        for (const auto& ds : *drRecHits) {
          const auto ts = drRecHitTruth->find(ds.detId());
          if (ts == drRecHitTruth->end() || ts->size() != ds.size())
            throw cms::Exception("SmartPixelsRecHitTruthMisaligned")
                << "rec hits and truth disagree on det " << ds.detId();
        }
      }
      v3Clusters.assign(v3Geo_.modules().size(), {});
      size_t globalIdx = 0;
      for (const auto& ds : *drRecHits) {
        const size_t first = globalIdx;
        globalIdx += ds.size();
        const int mi = v3Geo_.index(ds.detId());
        const auto bit = drClusterBaseIdx.find(ds.detId());
        if (mi < 0 || bit == drClusterBaseIdx.end())
          continue;
        int pos = 0;
        size_t k = first;
        for (const auto& rh : ds) {
          const size_t gk = k++;
          if (rh.notSent()) {
            ++pos;
            continue;
          }
          smartpixels::v3::Cluster c;
          c.x = rh.localPosition().x();
          c.y = rh.localPosition().y();
          c.sigX = std::sqrt(std::max(0.f, static_cast<float>(rh.localPositionError().xx())));
          c.sigY = std::sqrt(std::max(0.f, static_cast<float>(rh.localPositionError().yy())));
          c.cotA = rh.cotAlpha();
          c.cotB = rh.cotBeta();
          c.sigA = rh.sigAlpha();
          c.sigB = rh.sigBeta();
          c.hasA = rh.hasAlpha() && std::abs(c.cotA) <= seedlessRefitMeasAngleMaxAbs_;
          c.hasB = rh.hasBeta() && std::abs(c.cotB) <= seedlessRefitMeasAngleMaxAbs_;
          c.sizeX = static_cast<int>(std::min<unsigned>(rh.sizeX(), 255));
          c.sizeY = static_cast<int>(std::min<unsigned>(rh.sizeY(), 255));
          c.index = static_cast<int>(bit->second) + pos++;
          c.flagA = rh.rangeFlagAlpha();
          c.flagB = rh.rangeFlagBeta();
          if (rangeGroup)
            smartpixels::outputs::Emulator::unpackRangeGroup((*rangeGroup)[gk], c.pool, c.signSPAlpha, c.signSPBeta);
          v3Clusters[mi].push_back(c);
        }
      }
      const auto& knob = iEvent.get(angleKnobToken_);
      if (knob.size() != 3 || knob[0] != 1. || knob[1] != 1.)
        throw cms::Exception("SmartPixelsRefitV3") << "the angle knob k != 1 is not ported to the refit's sigma scaling";
      v3Engine.emplace(v3Config_, *v3Payloads_, v3Geo_, v3QuantPayload_.get());
      if (!v3DumpPath_.empty() && !v3Dump_) {
        const auto sid = iEvent.streamID().value();
        v3Dump_ = std::make_unique<std::ofstream>(sid ? v3DumpPath_ + "." + std::to_string(sid) : v3DumpPath_);
      }
    }
  }

  for (auto gd = theTrackerGeom->dets().begin(); gd != theTrackerGeom->dets().end(); gd++) {
    DetId detid = (*gd)->geographicalId();
    if (detid.subdetId() != StripSubdetector::TOB && detid.subdetId() != StripSubdetector::TID)
      continue;
    if (!tTopo->isLower(detid))
      continue;
    DetId stackDetid = tTopo->stack(detid);

    if (TTStubHandle->find(stackDetid) == TTStubHandle->end())
      continue;

    edmNew::DetSet<TTStub<Ref_Phase2TrackerDigi_> > stubs = (*TTStubHandle)[stackDetid];
    const GeomDetUnit* det0 = theTrackerGeom->idToDetUnit(detid);
    const auto* theGeomDet = dynamic_cast<const PixelGeomDetUnit*>(det0);
    const PixelTopology* topol = dynamic_cast<const PixelTopology*>(&(theGeomDet->specificTopology()));

    for (auto stubIter = stubs.begin(); stubIter != stubs.end(); ++stubIter) {
      edm::Ref<edmNew::DetSetVector<TTStub<Ref_Phase2TrackerDigi_> >, TTStub<Ref_Phase2TrackerDigi_> > tempStubPtr =
          edmNew::makeRefTo(TTStubHandle, stubIter);

      int isBarrel = 0;
      int layer = -999999;
      if (detid.subdetId() == StripSubdetector::TOB) {
        isBarrel = 1;
        layer = static_cast<int>(tTopo->layer(detid));
      } else if (detid.subdetId() == StripSubdetector::TID) {
        isBarrel = 0;
        layer = static_cast<int>(tTopo->layer(detid));
      } else {
        edm::LogVerbatim("SmartPixelsTrackProducer") << "WARNING -- neither TOB or TID stub, shouldn't happen...";
        layer = -1;
      }

      if (DebugMode) {
        edm::LogVerbatim("SmartPixelsTrackProducer") << "\n Stubs: layer = " << layer << "\n";
      }

      int isPSmodule = 0;
      if (topol->nrows() == 960)
        isPSmodule = 1;

      const unsigned int tobSide = tTopo->tobSide(detid);  // nonBarrel = 0, tiltedMinus = 1, tiltedPlus = 2, flat = 3
      int isTiltedBarrel = 0;
      if (isBarrel == 1 && (tobSide == 1 || tobSide == 2))
        isTiltedBarrel = 1;

      if (DebugMode) {
        edm::LogVerbatim("SmartPixelsTrackProducer") << "\n Stubs: isPSmodule = " << isPSmodule
                                      << " isTiltedBarrel = " << isTiltedBarrel << "\n";
      }

      MeasurementPoint coords = tempStubPtr->clusterRef(0)->findAverageLocalCoordinatesCentered();
      LocalPoint clustlp = topol->localPosition(coords);
      GlobalPoint posStub = theGeomDet->surface().toGlobal(clustlp);

      double tmp_stub_x = posStub.x();
      double tmp_stub_y = posStub.y();
      double tmp_stub_z = posStub.z();

      float trigDisplace = tempStubPtr->rawBend();
      float trigOffset = tempStubPtr->bendOffset();
      float trigPos = tempStubPtr->innerClusterPosition();
      float trigBend = tempStubPtr->bendFE();

      if (DebugModeDetailed)
	edm::LogVerbatim("SmartPixelsTrackProducer")
	  << "stub info " << stubIter << " tmp_stub (x,y,z) = (" << tmp_stub_x << ", " << tmp_stub_y << ", " << tmp_stub_z << ")\t"
	  << "trigDisplace= " << trigDisplace << " trigOffset= " << trigOffset  << " trigPos= " << trigPos << " trigBend= " << trigBend << std::endl;
      

      edm::Ptr<TrackingParticle> my_tp = MCTruthTTStubHandle->findTrackingParticlePtr(tempStubPtr);

      int myTP_pdgid = -999;
      float myTP_pt = -999;
      float myTP_eta = -999;
      float myTP_phi = -999;

      if (my_tp.isNull() == false) {
        int tmp_eventid = my_tp->eventId().event();

        if (tmp_eventid > 0)
          continue;  // this means stub from pileup track

        myTP_pdgid = my_tp->pdgId();
        myTP_pt = my_tp->p4().pt();
        myTP_eta = my_tp->p4().eta();
        myTP_phi = my_tp->p4().phi();
      }

      int tmp_stub_genuine = 0;
      if (MCTruthTTStubHandle->isGenuine(tempStubPtr))
        tmp_stub_genuine = 1;

      if (DebugMode)
      edm::LogVerbatim("SmartPixelsTrackProducer")
        << "myTP (pdgId, pt, eta, phi): " << myTP_pdgid << " " << myTP_pt << " " << myTP_eta << " " << myTP_phi
        << " isGenuine: " << tmp_stub_genuine;
    }
  }

  
  if (DebugMode) {
    edm::LogVerbatim("SmartPixelsTrackProducer") << "\n Loop over L1 tracks!";
  }
  unsigned int matched_tracks = 0;
  unsigned int unmatched_tracks = 0;
  auto outputTracks = std::make_unique<TTTrackCollection>();
  int this_l1track = 0;
  TTTrackCollection::const_iterator iterL1Track;
  for (iterL1Track = TTTrackHandle->begin(); iterL1Track != TTTrackHandle->end(); iterL1Track++) {
    edm::Ptr<L1Track > l1track_ptr(TTTrackHandle, this_l1track);
    this_l1track++;

    float tmp_trk_pt = iterL1Track->momentum().perp();
    float tmp_trk_eta = iterL1Track->momentum().eta();
    float tmp_trk_phi = iterL1Track->momentum().phi();
    float tmp_trk_z0 = iterL1Track->z0();
    float tmp_trk_tanL = iterL1Track->tanL();
    bool usingNewKF = hphSetup->useNewKF();
    if (usingNewKF) {
      // The new KF applies no cuts: skip tracks with |z0| above this to avoid a crash.
      constexpr float crazy_z0_cut = 30.;
      if (fabs(tmp_trk_z0) > crazy_z0_cut)
        continue;
    }

    int tmp_trk_hitpattern = 0;
    tmp_trk_hitpattern = (int)iterL1Track->hitPattern();
    hph::HitPatternHelper hph(hphSetup, tmp_trk_hitpattern, tmp_trk_tanL, tmp_trk_z0);
    std::vector<int> hitpattern_expanded_binary = hph.binary();
    int tmp_trk_lhits_hitpattern = 0;
    int tmp_trk_dhits_hitpattern = 0;
    for (int i = 0; i < (int)hitpattern_expanded_binary.size(); i++) {
      if (hitpattern_expanded_binary[i]) {
        if (i < 6) {
          tmp_trk_lhits_hitpattern += pow(10, i);
        } else {
          tmp_trk_dhits_hitpattern += pow(10, i - 6);
        }
      }
    }
    int tmp_trk_nPSstub_hitpattern = hph.numPS();
    int tmp_trk_n2Sstub_hitpattern = hph.num2S();
    int tmp_trk_nLostPSstub_hitpattern = hph.numMissingPS();
    int tmp_trk_nLost2Sstub_hitpattern = hph.numMissing2S();
    int tmp_trk_nLoststub_V1_hitpattern = hph.numMissingInterior1();
    int tmp_trk_nLoststub_V2_hitpattern = hph.numMissingInterior2();

    float tmp_trk_d0 = -999;
    if (iterL1Track->nFitPars() == 5) {
      float tmp_trk_x0 = iterL1Track->POCA().x();
      float tmp_trk_y0 = iterL1Track->POCA().y();
      tmp_trk_d0 = tmp_trk_x0 * sin(tmp_trk_phi) - tmp_trk_y0 * cos(tmp_trk_phi);
    }

    float tmp_trk_chi2 = iterL1Track->chi2();
    float tmp_trk_chi2rphi = iterL1Track->chi2XY();
    float tmp_trk_chi2rz = iterL1Track->chi2Z();
    float tmp_trk_bendchi2 = iterL1Track->chi2BendRed();
    float tmp_trk_MVA1 = iterL1Track->trkMVA1();

    std::vector<edm::Ref<edmNew::DetSetVector<TTStub<Ref_Phase2TrackerDigi_> >, TTStub<Ref_Phase2TrackerDigi_> > >
        stubRefs = iterL1Track->getStubRefs();
    int tmp_trk_nstub = (int)stubRefs.size();
    int ndof = 2 * tmp_trk_nstub - iterL1Track->nFitPars();
    int ndofrphi = tmp_trk_nstub - iterL1Track->nFitPars() + 2;
    int ndofrz = tmp_trk_nstub - 2;
    float tmp_trk_chi2_dof = (float)tmp_trk_chi2 / ndof;
    float tmp_trk_chi2rphi_dof = (float)tmp_trk_chi2rphi / ndofrphi;
    float tmp_trk_chi2rz_dof = (float)tmp_trk_chi2rz / ndofrz;

    int tmp_trk_seed = (int)iterL1Track->trackSeedType();

    unsigned int tmp_trk_phiSector = iterL1Track->phiSector();
    int tmp_trk_etaSector = hph.etaSector();

    if (DebugModeDetailed)
	edm::LogVerbatim("SmartPixelsTrackProducer")
	  << "tmp_trk_nPSstub_hitpattern\ttmp_trk_n2Sstub_hitpattern\ttmp_trk_nLostPSstub_hitpattern\ttmp_trk_nLost2Sstub_hitpattern"
	  << tmp_trk_nPSstub_hitpattern << "\t" << tmp_trk_n2Sstub_hitpattern << "\t" << tmp_trk_nLostPSstub_hitpattern << "\t" << tmp_trk_nLost2Sstub_hitpattern << "\t"
	  << std::endl
	  << "\ttmp_trk_nLoststub_V1_hitpattern\ttmp_trk_nLoststub_V2_hitpattern\ttmp_trk_bendchi2\ttmp_trk_MVA1"
	  << "\t" << tmp_trk_nLoststub_V1_hitpattern << "\t" << tmp_trk_nLoststub_V2_hitpattern << "\t" << tmp_trk_bendchi2 << "\t" << tmp_trk_MVA1
	  << std::endl
	  << "\ttmp_trk_chi2_dof\ttmp_trk_chi2rphi_dof\ttmp_trk_chi2rz_dof\ttmp_trk_seed\ttmp_trk_phiSector\ttmp_trk_etaSector"
	  << "\t" << tmp_trk_chi2_dof << "\t" << tmp_trk_chi2rphi_dof << "\t" << tmp_trk_chi2rz_dof << "\t" << tmp_trk_seed
	  << "\t" << tmp_trk_phiSector << "\t" << tmp_trk_etaSector
	  << std::endl;

    int tmp_trk_dhits = 0;
    int tmp_trk_lhits = 0;

    if (true) {
      for (int is = 0; is < tmp_trk_nstub; is++) {
        DetId detIdStub = theTrackerGeom->idToDet((stubRefs.at(is)->clusterRef(0))->getDetId())->geographicalId();

        MeasurementPoint coords = stubRefs.at(is)->clusterRef(0)->findAverageLocalCoordinatesCentered();
        const GeomDet* theGeomDet = theTrackerGeom->idToDet(detIdStub);
        Global3DPoint posStub = theGeomDet->surface().toGlobal(theGeomDet->topology().localPosition(coords));

        double x = posStub.x();
        double y = posStub.y();
        double z = posStub.z();

        int layer = -999999;
        if (detIdStub.subdetId() == StripSubdetector::TOB) {
          layer = static_cast<int>(tTopo->layer(detIdStub));
          if (DebugMode)
            edm::LogVerbatim("SmartPixelsTrackProducer")
                << "   stub in layer " << layer << " at position x y z = " << x << " " << y << " " << z;
          tmp_trk_lhits += pow(10, layer - 1);
        } else if (detIdStub.subdetId() == StripSubdetector::TID) {
          layer = static_cast<int>(tTopo->layer(detIdStub));
          if (DebugMode)
            edm::LogVerbatim("SmartPixelsTrackProducer")
                << "   stub in disk " << layer << " at position x y z = " << x << " " << y << " " << z;
          tmp_trk_dhits += pow(10, layer - 1);
        }

      }
    }

    int tmp_trk_genuine = 0;
    int tmp_trk_loose = 0;
    int tmp_trk_unknown = 0;
    int tmp_trk_combinatoric = 0;
    int tp_track_match = 0;
    if (MCTruthTTTrackHandle->isUnknown(l1track_ptr)) {
      tmp_trk_unknown = 1;
      tp_track_match += (1 << 0);
    }
    if (MCTruthTTTrackHandle->isLooselyGenuine(l1track_ptr)) {
      tmp_trk_loose = 1;
      tp_track_match += (1 << 2);
    }
    if (MCTruthTTTrackHandle->isGenuine(l1track_ptr)) {
      tmp_trk_genuine = 1;
      tp_track_match += (1 << 3);
    }
    if (MCTruthTTTrackHandle->isCombinatoric(l1track_ptr)) {
      tmp_trk_combinatoric = 1;
      tp_track_match += (1 << 4);
    }
    tp_track_match_set_.insert(tp_track_match);

    if (DebugMode) {
      edm::LogVerbatim("SmartPixelsTrackProducer") << "L1 track,"
                                    << " pt: " << tmp_trk_pt << " eta: " << tmp_trk_eta << " phi: " << tmp_trk_phi
                                    << " z0: " << tmp_trk_z0 << " d0: " << tmp_trk_d0 << " chi2: " << tmp_trk_chi2
                                    << " chi2rphi: " << tmp_trk_chi2rphi << " chi2rz: " << tmp_trk_chi2rz
                                    << " nstub: " << tmp_trk_nstub;
      if (tmp_trk_genuine)
        edm::LogVerbatim("SmartPixelsTrackProducer") << "    (is genuine)";
      if (tmp_trk_loose)
        edm::LogVerbatim("SmartPixelsTrackProducer") << "    (is loose)";
      if (tmp_trk_unknown)
        edm::LogVerbatim("SmartPixelsTrackProducer") << "    (is unknown)";
      if (tmp_trk_combinatoric)
        edm::LogVerbatim("SmartPixelsTrackProducer") << "    (is combinatoric)";
    }

    edm::Ptr<TrackingParticle> my_tp = MCTruthTTTrackHandle->findTrackingParticlePtr(l1track_ptr);

    int myFake = 0;

    int tmp_matchtp_pdgid = -999;
    float tmp_matchtp_pt = -999;
    float tmp_matchtp_eta = -999;
    float tmp_matchtp_phi = -999;
    float tmp_matchtp_z0 = -999;
    float tmp_matchtp_dxy = -999;
    float tmp_matchtp_d0 = -999;

    if (my_tp.isNull()) {
      unmatched_tracks++;
      myFake = 0;
      if (DebugMode) {
        edm::LogVerbatim("SmartPixelsTrackProducer") << "TP not matched to track: myFake = " << myFake << " pdgId = " << tmp_matchtp_pdgid;
      }
    }
    else {
      matched_tracks++;
      int tmp_eventid = my_tp->eventId().event();

      if (tmp_eventid > 0)
        myFake = 2;
      else
        myFake = 1;

      tmp_matchtp_pdgid = my_tp->pdgId();
      tmp_matchtp_pt = my_tp->pt();
      tmp_matchtp_eta = my_tp->eta();
      tmp_matchtp_phi = my_tp->phi();

      float tmp_matchtp_vz = my_tp->vz();
      float tmp_matchtp_vx = my_tp->vx();
      float tmp_matchtp_vy = my_tp->vy();
      tmp_matchtp_dxy = sqrt(tmp_matchtp_vx * tmp_matchtp_vx + tmp_matchtp_vy * tmp_matchtp_vy);

      // d0 and z0 propagated back to the beam line

      float tmp_matchtp_t = 1.0 / tan(2.0 * atan(exp(-tmp_matchtp_eta)));

      float delx = -tmp_matchtp_vx;
      float dely = -tmp_matchtp_vy;

      float c_converted = CLHEP::c_light / 1.0E5;
      float r2_inv = my_tp->charge() * c_converted * b_field / tmp_matchtp_pt / 2.0;

      float tmp_matchtp_x0p = delx - (1. / (2. * r2_inv) * sin(tmp_matchtp_phi));
      float tmp_matchtp_y0p = dely + (1. / (2. * r2_inv) * cos(tmp_matchtp_phi));
      float tmp_matchtp_rp = sqrt(tmp_matchtp_x0p * tmp_matchtp_x0p + tmp_matchtp_y0p * tmp_matchtp_y0p);
      tmp_matchtp_d0 = my_tp->charge() * tmp_matchtp_rp - (1. / (2. * r2_inv));

      static double pi = M_PI;
      float delphi = tmp_matchtp_phi - atan2(-r2_inv * tmp_matchtp_x0p, r2_inv * tmp_matchtp_y0p);
      if (delphi < -pi)
        delphi += 2.0 * pi;
      if (delphi > pi)
        delphi -= 2.0 * pi;
      tmp_matchtp_z0 = tmp_matchtp_vz + tmp_matchtp_t * delphi / (2.0 * r2_inv);

      if (DebugMode) {
        edm::LogVerbatim("SmartPixelsTrackProducer") << "TP matched to track has pt = " << my_tp->p4().pt()
                                      << " eta = " << my_tp->momentum().eta() << " phi = " << my_tp->momentum().phi()
                                      << " z0 = " << my_tp->vertex().z() << " pdgid = " << my_tp->pdgId()
                                      << " dxy = " << tmp_matchtp_dxy;
      }
    }


    if(smartPixelsEmulatorMode_ == "passthrough") {
      outputTracks->push_back(*iterL1Track);
    }
    else if(smartPixelsEmulatorMode_ == "passthroughFloat") {
      L1Track track = L1Track(iterL1Track->rInv(),
                              iterL1Track->phi(),
                              iterL1Track->tanL(),
                              iterL1Track->z0(),
                              iterL1Track->d0(),
                              iterL1Track->chi2XY(),
                              iterL1Track->chi2Z(),
                              iterL1Track->trkMVA1(),
                              iterL1Track->trkMVA2(),
                              iterL1Track->trkMVA3(),
                              iterL1Track->hitPattern(),
                              iterL1Track->nFitPars(),
                              b_field
      );
      track.setPhiSector(iterL1Track->phiSector());
      track.setTrackSeedType(iterL1Track->trackSeedType());
      track.setStubRefs(iterL1Track->getStubRefs());

      track.setTrackWordBits();

      outputTracks->push_back(track);
    }
    else if(smartPixelsEmulatorMode_ == "passthroughHW") {
      // The track word is copied from the input, so setTrackWordBits() must not be called on this track downstream
      // (e.g. L1GTTInputProducer with setTrackWordBits = false).
      L1Track track = L1Track(iterL1Track->rInv(),
                              iterL1Track->phi(),
                              iterL1Track->tanL(),
                              iterL1Track->z0(),
                              iterL1Track->d0(),
                              iterL1Track->chi2XY(),
                              iterL1Track->chi2Z(),
                              iterL1Track->trkMVA1(),
                              iterL1Track->trkMVA2(),
                              iterL1Track->trkMVA3(),
                              iterL1Track->hitPattern(),
                              iterL1Track->nFitPars(),
                              b_field
      );
      track.setPhiSector(iterL1Track->phiSector());
      track.setTrackSeedType(iterL1Track->trackSeedType());
      track.setStubRefs(iterL1Track->getStubRefs());

      track.setTrackWordBits();

      // different from passthroughFloat we directly reset the trackWord_ member variable
      track.trackWord_ = static_cast<TTTrack_TrackWord::tkword_bs_t>(iterL1Track->getTrackWord());

      outputTracks->push_back(track);
    }
    else if(smartPixelsEmulatorMode_ == "trackingParticleTruth") {
      // Tracks without a matched TP or with TP pT <= 1.95 GeV are left unchanged: just below 2 GeV the track-word
      // conversion fails downstream.
      if (my_tp.isNull() || (!my_tp.isNull() && my_tp->pt() <= 1.95)) {
        L1Track track = L1Track(iterL1Track->rInv(),
                                iterL1Track->phi(),
                                iterL1Track->tanL(),
                                iterL1Track->z0(),
                                iterL1Track->d0(),
                                iterL1Track->chi2XY(),
                                iterL1Track->chi2Z(),
                                iterL1Track->trkMVA1(),
                                iterL1Track->trkMVA2(),
                                iterL1Track->trkMVA3(),
                                iterL1Track->hitPattern(),
                                iterL1Track->nFitPars(),
                                b_field
        );
        track.setPhiSector(iterL1Track->phiSector());
        track.setTrackSeedType(iterL1Track->trackSeedType());
        track.setStubRefs(iterL1Track->getStubRefs());

        track.setTrackWordBits();
        outputTracks->push_back(track);
      }
      else {
        auto tmp_matchtp_rInv = my_tp->charge() * MagConstant * b_field / (tmp_matchtp_pt * 100.0);
        auto tmp_matchtp_tanL = my_tp->p4().pz() / tmp_matchtp_pt;
        L1Track track = L1Track(tmp_matchtp_rInv,
                                tmp_matchtp_phi,
                                tmp_matchtp_tanL,
                                tmp_matchtp_z0,
                                tmp_matchtp_d0,
                                iterL1Track->chi2XY(),
                                iterL1Track->chi2Z(),
                                iterL1Track->trkMVA1(),
                                iterL1Track->trkMVA2(),
                                iterL1Track->trkMVA3(),
                                iterL1Track->hitPattern(),
                                iterL1Track->nFitPars(),
                                b_field
        );
        track.setPhiSector(iterL1Track->phiSector());
        track.setEtaSector(iterL1Track->etaSector());
        track.setTrackSeedType(iterL1Track->trackSeedType());
        track.setStubRefs(iterL1Track->getStubRefs());
        track.setChi2BendRed(
          StubPtConsistency::getConsistency(track, theTrackerGeom, tTopo, b_field, iterL1Track->nFitPars()));
        track.setTrackWordBits();
        outputTracks->push_back(track);
      }
    }
    else if(smartPixelsEmulatorMode_ == "correctionlibRegression") {
      if (my_tp.isNull() || (!my_tp.isNull() && my_tp->pt() <= 1.95)) {
        L1Track track = L1Track(iterL1Track->rInv(),
                                iterL1Track->phi(),
                                iterL1Track->tanL(),
                                iterL1Track->z0(),
                                iterL1Track->d0(),
                                iterL1Track->chi2XY(),
                                iterL1Track->chi2Z(),
                                iterL1Track->trkMVA1(),
                                iterL1Track->trkMVA2(),
                                iterL1Track->trkMVA3(),
                                iterL1Track->hitPattern(),
                                iterL1Track->nFitPars(),
                                b_field
        );
        track.setPhiSector(iterL1Track->phiSector());
        track.setTrackSeedType(iterL1Track->trackSeedType());
        track.setStubRefs(iterL1Track->getStubRefs());

        track.setTrackWordBits();
        outputTracks->push_back(track);
      }
      else {
        double iterL1Track_pt = my_tp->charge() * MagConstant * b_field / (iterL1Track->rInv() * 100.0);
        double iterL1Track_eta = std::asinh(iterL1Track->tanL());;

	std::vector<std::variant<int,double,std::string>> inputs = {};
	inputs.emplace_back(tmp_matchtp_pt);
	inputs.emplace_back(tmp_matchtp_eta);
	inputs.emplace_back(tmp_matchtp_phi);
	inputs.emplace_back(tmp_matchtp_z0);
	inputs.emplace_back(tmp_matchtp_d0);
	inputs.emplace_back(tp_track_match);
	inputs.emplace_back(iterL1Track_pt);
	inputs.emplace_back(iterL1Track_eta);
	inputs.emplace_back(iterL1Track->phi());
	inputs.emplace_back(iterL1Track->z0());
	inputs.emplace_back(iterL1Track->d0());


	auto clib_phi = tmp_matchtp_phi + cMap_phi->evaluate(inputs);

	auto clib_eta = my_tp->p4().eta() + cMap_eta->evaluate(inputs);
	auto clib_tanL = std::sinh(clib_eta);

	auto clib_pt = tmp_matchtp_pt + cMap_pt->evaluate(inputs);
	auto clib_rInv = my_tp->charge() * MagConstant * b_field / (clib_pt * 100.0);

	//FIXME: update to dedicated z0 estimate when not using swizzled d0_smear * z0_track_tp_difference
	auto clib_z0 = tmp_matchtp_z0 + cMap_z0->evaluate(inputs);

	auto clib_d0 = tmp_matchtp_d0 + cMap_d0->evaluate(inputs);
	if (iterL1Track->nFitPars() == 4)
	  clib_d0 = 0;


        L1Track track = L1Track(clib_rInv,
                                clib_phi,
                                clib_tanL,
                                clib_z0,
                                clib_d0,
                                iterL1Track->chi2XY(),
                                iterL1Track->chi2Z(),
                                iterL1Track->trkMVA1(),
                                iterL1Track->trkMVA2(),
                                iterL1Track->trkMVA3(),
                                iterL1Track->hitPattern(),
                                iterL1Track->nFitPars(),
                                b_field
        );
        track.setPhiSector(iterL1Track->phiSector());
        track.setEtaSector(iterL1Track->etaSector());
        track.setTrackSeedType(iterL1Track->trackSeedType());
        track.setStubRefs(iterL1Track->getStubRefs());
        track.setChi2BendRed(
			     StubPtConsistency::getConsistency(track, theTrackerGeom, tTopo, b_field, iterL1Track->nFitPars()));
        track.setTrackWordBits();
        outputTracks->push_back(track);

	if( DebugMode && this_l1track < 5 ) {
	  edm::LogVerbatim("SmartPixelsTrackProducer") << "track " << this_l1track << " inputs:"
		    << "(pt_tp, eta_tp, phi_tp, z0_tp, d0_tp, tp_track_match, pt_track, eta_track, phi_track, z0_track, d0_track)";
	  unsigned int visit_counter = 0;
	  for (auto&& inp : inputs) {
	    if (visit_counter == 0 || visit_counter == 5 || visit_counter == 6)
	      edm::LogVerbatim("SmartPixelsTrackProducer") << std::endl;
	    std::visit([](auto&& arg){ edm::LogVerbatim("SmartPixelsTrackProducer") << " " << arg;}, inp);
	    visit_counter++;
	  }
	  edm::LogVerbatim("SmartPixelsTrackProducer") << std::endl;
	  edm::LogVerbatim("SmartPixelsTrackProducer") << "outputs:"
		    << " clib_pt= " << clib_pt << " clib_rInv= " <<  clib_rInv
		    << " clib_phi= " << clib_phi
		    << " clib_d0= " << clib_d0
		    << " clib_z0= " << clib_z0
		    << std::endl;
	  edm::LogVerbatim("SmartPixelsTrackProducer") << "input track " << this_l1track << " L1Track parameters:" << std::endl;
	  
	  edm::LogVerbatim("SmartPixelsTrackProducer") << "\trInv original :: new\t"
		    << (iterL1Track->rInv()) << "    -    "
		    << (track.rInv()) << std::endl;
	  edm::LogVerbatim("SmartPixelsTrackProducer") << "\tpt original :: new\t"
		    << (my_tp->charge() * MagConstant * b_field / (iterL1Track->rInv() * 100.0)) << "    -    "
		    << (my_tp->charge() * MagConstant * b_field / (track.rInv() * 100.0)) << std::endl;
	  edm::LogVerbatim("SmartPixelsTrackProducer") << "\ttanL original :: new\t"
		    << (iterL1Track->tanL()) << "    -    "
		    << (track.tanL()) << std::endl;
	  edm::LogVerbatim("SmartPixelsTrackProducer") << "\teta original :: new\t"
		    << (std::asinh(iterL1Track->tanL())) << "    -    "
		    << (std::asinh(track.tanL())) << std::endl;
	  edm::LogVerbatim("SmartPixelsTrackProducer") << "\tphi original :: new\t"
		    << (iterL1Track->phi()) << "    -    "
		    << (track.phi()) << std::endl;
	  edm::LogVerbatim("SmartPixelsTrackProducer") << "\tz0 original :: new\t"
		    << (iterL1Track->z0()) << "    -    "
		    << (track.z0()) << std::endl;
	  edm::LogVerbatim("SmartPixelsTrackProducer") << "\td0 original :: new\t"
		    << (iterL1Track->d0()) << "    -    "
		    << (track.d0()) << std::endl;
	}
      }
    }
    else if(smartPixelsEmulatorMode_ == "seedlessRefit") {
      // Project the OT track onto the inner-tracker surfaces, pick the best in-window SmartPixels rec hit on each,
      // and Kalman-update the helix starting from the OT covariance. One output track per input track.
      ++seedlessRefitTracksSeen_;
      if (!my_tp.isNull())
        ++seedlessRefitTruthMatches_;

      const bool useAlpha = (seedlessRefitUseAngles_ != "none");
      const bool useBeta = (seedlessRefitUseAngles_ == "alphaBeta");

      // TrackingParticle collection key of a TP, through its g4Tracks (a TP owns several).
      const auto drTpKey = [&drParentTpIdx](const TrackingParticle& tp) {
        for (const auto& g4 : tp.g4Tracks()) {
          const auto it = drParentTpIdx.find({tp.eventId().rawId(), g4.trackId()});
          if (it != drParentTpIdx.end())
            return it->second;
        }
        return -1;
      };
      const int drOTTpKey = my_tp.isNull() ? -1 : drTpKey(*my_tp);
      std::vector<int> drAcceptedTpKeys;

      std::vector<smartpixels::SmartPixelsRefitHitInfo> drHitInfo;
      smartpixels::SmartPixelsRefitTrackInfo drTrackInfo;
      uint8_t drLayerHitMask = 0;
      unsigned drMaxWindowMult = 0;
      bool drAnyWindowTruncated = false;
      double drSumPullX2 = 0., drSumPullY2 = 0., drSumPullAlpha2 = 0., drSumPullBeta2 = 0.;

      // State (rInv, phi0, tanL, z0, d0)
      ROOT::Math::SVector<double, 5> a;
      a[0] = iterL1Track->rInv();
      a[1] = iterL1Track->momentum().phi();
      a[2] = iterL1Track->tanL();
      a[3] = iterL1Track->z0();
      a[4] = (seedlessRefitOTNPar_ == 5 && iterL1Track->nFitPars() == 5) ? tmp_trk_d0 : 0.0;
      const ROOT::Math::SVector<double, 5> aOT = a;

      ROOT::Math::SMatrix<double, 5, 5, ROOT::Math::MatRepSym<double, 5>> C;
      bool otCovOK = true;
      {
        const auto& tc = iterL1Track->helixCovMat();
        double diagSum = 0.;
        for (int i = 0; i < 5; ++i) {
          for (int j = 0; j <= i; ++j)
            C(i, j) = tc(i, j);
          diagSum += std::abs(tc(i, i));
        }
        if (!(diagSum > 0.)) {
          // Old-layout file tracks carry an all-zero covariance: pass the track through.
          otCovOK = false;
          ++seedlessRefitZeroCovTracks_;
        }
      }
      // 4-par OT tracks carry no d0 information: weak prior so the IT hits determine d0.
      if (seedlessRefitOTNPar_ == 4 || !(C(4, 4) > 0.))
        C(4, 4) = std::max(C(4, 4), 0.25);  // (0.5 cm)^2

      // The updates overwrite C, so keep the starting covariance.
      const ROOT::Math::SMatrix<double, 5, 5, ROOT::Math::MatRepSym<double, 5>> COT = C;

      const MagneticField& drField = *bFieldHandle.product();
      const auto makeHelix = [&](const ROOT::Math::SVector<double, 5>& s) {
        smartpixels::HelixParams hp;
        hp.rInv = s[0];
        hp.phi0 = s[1];
        hp.tanL = s[2];
        hp.z0 = s[3];
        // POCA position from (d0, phi0); satisfies d0 = x0*sin(phi0) - y0*cos(phi0).
        hp.x0 = s[4] * std::sin(s[1]);
        hp.y0 = -s[4] * std::cos(s[1]);
        hp.pt = std::abs(MagConstant * b_field / (s[0] * 100.0));
        return hp;
      };

      // Recomputed per crossing: the OT helix may cross a different module than the updated state.
      const auto fillOTProjection = [&](smartpixels::SmartPixelsRefitHitInfo& hi, unsigned surface, uint32_t detId) {
        if (!seedlessRefitStoreOTProjection_)
          return;
        const smartpixels::Crossing cs =
            projector_.crossSurface(makeHelix(aOT), surface, drField, seedlessRefitPredAngleMaxAbs_);
        if (!(cs.valid && cs.detId == detId))
          return;
        hi.projOTLocalX = static_cast<float>(cs.local.x());
        hi.projOTLocalY = static_cast<float>(cs.local.y());
        hi.projOTCotAlpha = static_cast<float>(cs.cotAlpha);
        hi.projOTCotBeta = static_cast<float>(cs.cotBeta);
        // sqrt(diag(H C_OT H^T)) with H the numerical Jacobian of (local x, local y); a perturbation that changes
        // module is retried on the other side.
        const double hs0[2] = {cs.local.x(), cs.local.y()};
        double Hs[2][5] = {{0.}};
        constexpr std::array<double, 5> kEpsS{{1e-6, 1e-5, 1e-5, 1e-3, 1e-3}};
        for (int j = 0; j < 5; ++j)
          for (const double sgn : {+1., -1.}) {
            ROOT::Math::SVector<double, 5> ap = aOT;
            ap[j] += sgn * kEpsS[j];
            const smartpixels::Crossing cp =
                projector_.crossSurface(makeHelix(ap), surface, drField, seedlessRefitPredAngleMaxAbs_);
            if (!cp.valid || cp.detId != cs.detId)
              continue;
            const double inv = 1.0 / (sgn * kEpsS[j]);
            Hs[0][j] = (cp.local.x() - hs0[0]) * inv;
            Hs[1][j] = (cp.local.y() - hs0[1]) * inv;
            break;
          }
        for (int k = 0; k < 2; ++k) {
          ROOT::Math::SVector<double, 5> Hrow;
          bool ok = true;
          for (int j = 0; j < 5; ++j) {
            Hrow[j] = Hs[k][j];
            if (!std::isfinite(Hs[k][j]) || std::abs(Hs[k][j]) > seedlessRefitJacobianMaxAbs_)
              ok = false;
          }
          if (!ok)
            continue;
          const double var = ROOT::Math::Dot(Hrow, COT * Hrow);
          if (var > 0.) {
            if (k == 0)
              hi.projOTSigX = static_cast<float>(std::sqrt(var));
            else
              hi.projOTSigY = static_cast<float>(std::sqrt(var));
          }
        }
      };

      int nAcceptedHits = 0;
      int nUpdates = 0;
      // Last surface that constrained the state: the process-noise lever arm is measured from there.
      int drPrevPath = -1;
      double drPrevLayerR = -1.;

      // Surfaces in path order along the OT helix. A layer the helix does not reach keeps its radial place
      // (inside |d0|: first; beyond the turning radius: last). nTraversed counts the surfaces charged with
      // scattering material.
      struct DrSurface {
        unsigned code;
        double s;
        int nTraversed;
      };
      std::vector<DrSurface> drPath;
      {
        const smartpixels::HelixParams hOT = makeHelix(a);
        std::vector<std::pair<DrSurface, bool>> surfaces;
        for (int layer = 1; layer <= projector_.nLayers(); ++layer) {
          bool traversed = false;
          const double s = projector_.pathToSurface(hOT, layer, kTraversedMargin, traversed);
          const double key =
              s >= 0. ? s : (projector_.layerRadius(layer) < std::abs(a[4]) ? -1e9 : 1e9) + layer;
          surfaces.push_back({{static_cast<unsigned>(layer), key, 0}, traversed});
        }
        for (int disk = 1; disk <= projector_.nDiscs(); ++disk) {
          const unsigned code = smartpixels::kDiscSurfaceOffset + disk;
          bool traversed = false;
          const double s = projector_.pathToSurface(hOT, code, kTraversedMargin, traversed);
          if (s >= 0. && traversed)
            surfaces.push_back({{code, s, 0}, true});
        }
        std::stable_sort(surfaces.begin(), surfaces.end(),
                         [](const auto& p, const auto& q) { return p.first.s < q.first.s; });
        int nTraversed = 0;
        for (auto& [surf, traversed] : surfaces) {
          nTraversed += traversed;
          surf.nTraversed = nTraversed;
          drPath.push_back(surf);
        }
      }

      if (v3_) {
        smartpixels::v3::Vec5 v3a{{iterL1Track->rInv(), iterL1Track->phi(), iterL1Track->tanL(), iterL1Track->z0(),
                                   iterL1Track->d0()}};
        smartpixels::v3::Mat5 v3C{};
        {
          const auto& tc = iterL1Track->helixCovMat();
          for (int i = 0; i < 5; ++i)
            for (int j = 0; j < 5; ++j)
              v3C[i][j] = tc(i, j);
        }
        const smartpixels::v3::TrackResult res = v3Engine->run(v3a, v3C, v3Kpt, drActiveSurface, v3Clusters);
        if (v3Dump_)
          writeV3Dump(*v3Dump_, iEvent, this_l1track - 1, v3a, res);
        for (const auto& st : res.steps) {
          if (!st.visited)
            continue;
          smartpixels::SmartPixelsRefitHitInfo hi;
          hi.layer = static_cast<uint8_t>(st.surface);
          hi.detId = st.detId;
          hi.windowMult = static_cast<uint16_t>(std::min(st.ncand, 65535));
          hi.kchoice = static_cast<int8_t>(st.kchoice);
          hi.rankChi2 = std::isfinite(st.rankChi2) ? static_cast<float>(st.rankChi2) : -999.f;
          hi.skipPrice = std::isfinite(st.skipPrice) ? static_cast<float>(st.skipPrice) : -999.f;
          ++drTrackInfo.nCrossings;
          drMaxWindowMult = std::max<unsigned>(drMaxWindowMult, st.ncand);
          if (st.accepted) {
            const int mi = v3Geo_.index(st.detId);
            const auto& mcl = v3Clusters[mi];
            const auto cit = std::find_if(
                mcl.begin(), mcl.end(), [&st](const smartpixels::v3::Cluster& c) { return c.index == st.cluster; });
            hi.flags |= smartpixels::hitflag::kHitAccepted;
            hi.rangeFlags = smartpixels::rangeflag::pack(cit->flagA, cit->flagB);
            if (st.has[0])
              hi.flags |= smartpixels::hitflag::kHasAlpha;
            if (st.has[1])
              hi.flags |= smartpixels::hitflag::kHasBeta;
            hi.selClusterIdx = st.cluster;
            hi.recoLocalX = static_cast<float>(cit->x);
            hi.recoLocalY = static_cast<float>(cit->y);
            hi.sigX = static_cast<float>(st.sig[0]);
            hi.sigY = static_cast<float>(st.sig[1]);
            hi.recoSizeX = static_cast<uint8_t>(cit->sizeX);
            hi.recoSizeY = static_cast<uint8_t>(cit->sizeY);
            fillOTProjection(hi, st.surface, st.detId);
            hi.projLocalX = static_cast<float>(st.h0[0]);
            hi.projLocalY = static_cast<float>(st.h0[1]);
            hi.projCotAlpha = static_cast<float>(st.h0[2]);
            hi.projCotBeta = static_cast<float>(st.h0[3]);
            hi.projSigX = static_cast<float>(st.projSig[0]);
            hi.projSigY = static_cast<float>(st.projSig[1]);
            hi.projResX = static_cast<float>(cit->x - st.h0[0]);
            hi.projResY = static_cast<float>(cit->y - st.h0[1]);
            hi.recoCotAlpha = st.has[0] ? static_cast<float>(cit->cotA) : -999.f;
            hi.recoCotBeta = st.has[1] ? static_cast<float>(cit->cotB) : -999.f;
            hi.sigAlpha = st.has[0] ? static_cast<float>(st.sig[2]) : -999.f;
            hi.sigBeta = st.has[1] ? static_cast<float>(st.sig[3]) : -999.f;
            hi.pullX = st.applied[0] ? static_cast<float>(st.pull[0]) : -999.f;
            hi.pullY = st.applied[1] ? static_cast<float>(st.pull[1]) : -999.f;
            hi.pullAlpha = st.applied[2] ? static_cast<float>(st.pull[2]) : -999.f;
            hi.pullBeta = st.applied[3] ? static_cast<float>(st.pull[3]) : -999.f;
            hi.chi2IncX = static_cast<float>(st.applied[0] ? st.chi2[0] : 0.);
            hi.chi2IncY = static_cast<float>(st.applied[1] ? st.chi2[1] : 0.);
            hi.chi2IncAlpha = static_cast<float>(st.applied[2] ? st.chi2[2] : 0.);
            hi.chi2IncBeta = static_cast<float>(st.applied[3] ? st.chi2[3] : 0.);
            hi.selChi2Margin = std::isfinite(st.selMargin) ? static_cast<float>(st.selMargin) : -999.f;
            const auto bit = drClusterBaseIdx.find(st.detId);
            const auto rhSet = drRecHits->find(st.detId);
            if (rhSet != drRecHits->end() && bit != drClusterBaseIdx.end())
              hi.recoCharge = static_cast<float>((*rhSet)[st.cluster - static_cast<int>(bit->second)].charge());
            int tpKey = -1;
            const auto trSet = drRecHitTruth->find(st.detId);
            if (trSet != drRecHitTruth->end() && bit != drClusterBaseIdx.end()) {
              const auto& tr = (*trSet)[st.cluster - static_cast<int>(bit->second)];
              tpKey = tr.hasTp() ? static_cast<int>(tr.dominantTp().key()) : -1;
              hi.selHitClass = !tr.hasTp() ? int8_t(2) : (tpKey == drOTTpKey ? int8_t(0) : int8_t(1));
              hi.tpLocalCotAlpha = static_cast<float>(tr.trueCotAlpha());
              hi.tpLocalCotBeta = static_cast<float>(tr.trueCotBeta());
              hi.tpChargeFrac = static_cast<float>(tr.chargeFrac());
              if (tr.merged())
                hi.flags |= smartpixels::hitflag::kClusterMerged;
            }
            drLayerHitMask |= smartpixels::surfaceHitBit(st.surface);
            for (auto [tot, k] : {std::pair<float*, int>{&drTrackInfo.chi2IncXTot, 0},
                                  std::pair<float*, int>{&drTrackInfo.chi2IncYTot, 1},
                                  std::pair<float*, int>{&drTrackInfo.chi2IncAlphaTot, 2},
                                  std::pair<float*, int>{&drTrackInfo.chi2IncBetaTot, 3}})
              *tot = (*tot < -900.f ? 0.f : *tot) + static_cast<float>(st.applied[k] ? st.chi2[k] : 0.);
            drAcceptedTpKeys.push_back(tpKey);
            ++nAcceptedHits;
            ++nUpdates;
          }
          drHitInfo.push_back(hi);
        }
        drTrackInfo.refitVersion = 3;
        if (res.discGoing)
          drTrackInfo.status |= smartpixels::trackstatus::kDiscGoing;
        if (res.refit) {
          for (int i = 0; i < 5; ++i) {
            a[i] = res.a[i];
            for (int j = 0; j <= i; ++j)
              C(i, j) = res.C[i][j];
          }
        }
      } else {
        // hitInfo entries are pushed in visit order.
        const int drNPath = drPath.size();
        const bool drOutsideIn = (seedlessRefitLayerOrder_ == "outsideIn");
        for (int step = 0; step < drNPath; ++step) {
          const int ip = drOutsideIn ? (drNPath - 1 - step) : step;
          if (!otCovOK || nUpdates >= seedlessRefitMaxKFUpdates_)
            break;
          const unsigned surface = drPath[ip].code;
          if (!drActiveSurface[surface])
            continue;
          const bool isDisc = smartpixels::isDiscSurface(surface);
          const unsigned surfIdx = isDisc ? surface - smartpixels::kDiscSurfaceOffset - 1 : surface - 1;

          // Multiple-scattering process noise for the surfaces traversed since the last constraint, added before
          // projecting. A kink theta at radius r_s leaves rInv unchanged: d(phi0) = theta sec(lambda),
          // d(d0) = +r_s d(phi0), d(tanL) = theta sec^2(lambda), d(z0) = -r_s d(tanL),
          // with theta = multScattTerm / p per traversed surface.
          if (seedlessRefitApplyProcessNoise_ && nUpdates > 0 && drPrevLayerR > 0.) {
            const double ptNow = std::abs(MagConstant * b_field / (a[0] * 100.0));
            const int nCross = std::max(1, std::abs(drPath[ip].nTraversed - drPath[drPrevPath].nTraversed));
            if (ptNow > 1e-3) {
              const double sec2 = 1.0 + a[2] * a[2];
              const double sec = std::sqrt(sec2);
              const double pNow = ptNow * sec;
              const double theta0 = seedlessRefitMultScattTerm_ / pNow;  // projected space angle
              const double var = theta0 * theta0 * static_cast<double>(nCross);
              const double rs = drPrevLayerR;  // the kink sits at the last constraining surface
              ROOT::Math::SVector<double, 5> jT, jL;
              jT[0] = 0.; jT[1] = sec; jT[2] = 0.; jT[3] = 0.; jT[4] = +rs * sec;
              jL[0] = 0.; jL[1] = 0.; jL[2] = sec2; jL[3] = -rs * sec2; jL[4] = 0.;
              for (int i = 0; i < 5; ++i)
                for (int j = 0; j <= i; ++j)
                  C(i, j) += var * (jT[i] * jT[j] + jL[i] * jL[j]);
              ++seedlessRefitProcessNoiseApplied_;
            }
          }

          const smartpixels::Crossing cx =
              projector_.crossSurface(makeHelix(a), surface, drField, seedlessRefitPredAngleMaxAbs_);
          if (!cx.valid) {
            // Count the crossings rejected only by the predicted-angle bound.
            const smartpixels::Crossing cxUnclamped = projector_.crossSurface(makeHelix(a), surface, drField, 0.);
            if (cxUnclamped.valid &&
                (std::abs(cxUnclamped.cotAlpha) > seedlessRefitPredAngleMaxAbs_ ||
                 std::abs(cxUnclamped.cotBeta) > seedlessRefitPredAngleMaxAbs_))
              ++seedlessRefitClampedPredCross_;
            continue;
          }
          const PixelGeomDetUnit* pixDet = cx.det;
          const PixelTopology& pixTopo = pixDet->specificTopology();
          const std::pair<float, float> pitch = pixTopo.pitch();
          const double sigX = pitch.first / std::sqrt(12.0);
          const double sigY = pitch.second / std::sqrt(12.0);

          smartpixels::SmartPixelsRefitHitInfo hi;
          hi.layer = static_cast<uint8_t>(surface);
          hi.detId = cx.detId;
          hi.projLocalX = static_cast<float>(cx.local.x());
          hi.projLocalY = static_cast<float>(cx.local.y());
          hi.projCotAlpha = static_cast<float>(cx.cotAlpha);
          hi.projCotBeta = static_cast<float>(cx.cotBeta);
          fillOTProjection(hi, surface, cx.detId);

          // Numerical Jacobian of h(a) = (local x, local y, cotAlpha, cotBeta): one-sided differences; a perturbation
          // that leaves the module is retried on the other side, else the column stays zero.
          const double h0[4] = {cx.local.x(), cx.local.y(), cx.cotAlpha, cx.cotBeta};
          double H[4][5] = {{0.}};
          constexpr std::array<double, 5> kEps{{1e-6, 1e-5, 1e-5, 1e-3, 1e-3}};
          for (int j = 0; j < 5; ++j) {
            for (const double sgn : {+1., -1.}) {
              ROOT::Math::SVector<double, 5> ap = a;
              ap[j] += sgn * kEps[j];
              const smartpixels::Crossing cp =
                  projector_.crossSurface(makeHelix(ap), surface, drField, seedlessRefitPredAngleMaxAbs_);
              if (!cp.valid || cp.detId != cx.detId)
                continue;
              const double inv = 1.0 / (sgn * kEps[j]);
              H[0][j] = (cp.local.x() - h0[0]) * inv;
              H[1][j] = (cp.local.y() - h0[1]) * inv;
              H[2][j] = (cp.cotAlpha - h0[2]) * inv;
              H[3][j] = (cp.cotBeta - h0[3]) * inv;
              break;
            }
          }
          // A non-finite or too-large entry (near-grazing crossing) makes that parameter locally unobservable:
          // zero its column.
          for (int j = 0; j < 5; ++j) {
            bool bad = false;
            for (int k = 0; k < 4; ++k)
              if (!std::isfinite(H[k][j]) || std::abs(H[k][j]) > seedlessRefitJacobianMaxAbs_) {
                bad = true;
                break;
              }
            if (bad) {
              ++seedlessRefitGatedJacCols_;
              for (int k = 0; k < 4; ++k)
                H[k][j] = 0.;
            }
          }

          // sqrt(H C H^T) after the process noise and before this surface's update.
          for (int k = 0; k < 2; ++k) {
            ROOT::Math::SVector<double, 5> Hrow;
            for (int j = 0; j < 5; ++j)
              Hrow[j] = H[k][j];
            const double var = ROOT::Math::Dot(Hrow, C * Hrow);
            if (var > 0.) {
              if (k == 0)
                hi.projSigX = static_cast<float>(std::sqrt(var));
              else
                hi.projSigY = static_cast<float>(std::sqrt(var));
            }
          }

          struct HitCand {
            double x = 0., y = 0.;
            double ex = 0., ey = 0.;
            uint8_t sizeX = 0, sizeY = 0;
            double charge = 0.;
            double cotA = -999., cotB = -999.;
            double sigA = 0., sigB = 0.;
            bool hasA = false, hasB = false;
            double sel = 0.;
            int8_t cls = 2;                   // dominant-contributor class: 0 sameTP, 1 otherTP, 2 noise
            double chargeFrac = -999.;
            bool merged = false;
            double parCotA = -999., parCotB = -999.;
            int32_t clusterIdx = -1;
            int tpKey = -1;
          };
          std::vector<HitCand> cands;
          bool windowTruncated = false;
          const auto rhSet = drRecHits->find(cx.detId);
          if (rhSet != drRecHits->end()) {
            const auto trSet = drRecHitTruth->find(cx.detId);
            if (trSet == drRecHitTruth->end() || trSet->size() != rhSet->size())
              throw cms::Exception("SmartPixelsRecHitTruthMisaligned")
                  << "SmartPixelsRecHit/Truth disagree on det " << cx.detId
                  << ": the selHitClass label would describe a different cluster.";
            int rhPos = -1;
            for (const auto& rh : *rhSet) {
              ++rhPos;
              if (static_cast<int>(cands.size()) >= seedlessRefitMaxHitsPerWindow_) {
                windowTruncated = true;  // truncation in readout order
                break;
              }
              const LocalPoint dlp = rh.localPosition();
              // module-local windows: x = r-phi on both; y = z on a layer, radius on a disc
              if (std::abs(dlp.x() - cx.local.x()) >
                      (isDisc ? seedlessRefitWindowDiscRPhi_ : seedlessRefitWindowRPhi_)[surfIdx] ||
                  std::abs(dlp.y() - cx.local.y()) > (isDisc ? seedlessRefitWindowDiscR_ : seedlessRefitWindowZ_)[surfIdx])
                continue;

              const auto& tr = (*trSet)[rhPos];
              HitCand cand;
              {
                const auto bit = drClusterBaseIdx.find(cx.detId);
                if (bit != drClusterBaseIdx.end())
                  cand.clusterIdx = static_cast<int32_t>(bit->second + rhPos);
              }
              cand.x = dlp.x();
              cand.y = dlp.y();
              const LocalError le = rh.localPositionError();
              cand.ex = (le.xx() > 0.) ? std::sqrt(le.xx()) : sigX;
              cand.ey = (le.yy() > 0.) ? std::sqrt(le.yy()) : sigY;
              cand.sizeX = static_cast<uint8_t>(std::min<unsigned>(rh.sizeX(), 255));
              cand.sizeY = static_cast<uint8_t>(std::min<unsigned>(rh.sizeY(), 255));
              cand.charge = rh.charge();
              cand.chargeFrac = tr.chargeFrac();
              cand.merged = tr.merged();
              cand.parCotA = tr.trueCotAlpha();
              cand.parCotB = tr.trueCotBeta();

              cand.cotA = rh.cotAlpha();
              cand.cotB = rh.cotBeta();
              cand.sigA = rh.sigAlpha();
              cand.sigB = rh.sigBeta();
              cand.hasA = rh.hasAlpha() && std::abs(cand.cotA) <= seedlessRefitMeasAngleMaxAbs_;
              cand.hasB = rh.hasBeta() && std::abs(cand.cotB) <= seedlessRefitMeasAngleMaxAbs_;
              seedlessRefitClampedMeasAngles_ += (rh.hasAlpha() && !cand.hasA) + (rh.hasBeta() && !cand.hasB);

              cand.tpKey = tr.hasTp() ? static_cast<int>(tr.dominantTp().key()) : -1;
              cand.cls = !tr.hasTp() ? int8_t(2) : (cand.tpKey == drOTTpKey ? int8_t(0) : int8_t(1));

              double sel = std::pow((cand.x - cx.local.x()) / cand.ex, 2) +
                           std::pow((cand.y - cx.local.y()) / cand.ey, 2);
              if (useAlpha && cand.hasA)
                sel += std::pow((cand.cotA - cx.cotAlpha) / cand.sigA, 2);
              if (useBeta && cand.hasB)
                sel += std::pow((cand.cotB - cx.cotBeta) / cand.sigB, 2);
              cand.sel = sel;
              cands.push_back(cand);
            }
          }

          hi.windowMult = static_cast<uint16_t>(cands.size());
          if (windowTruncated) {
            hi.flags |= smartpixels::hitflag::kWindowTruncated;
            drAnyWindowTruncated = true;
          }
          drMaxWindowMult = std::max<unsigned>(drMaxWindowMult, cands.size());
          ++drTrackInfo.nCrossings;

          if (cands.empty()) {
            drHitInfo.push_back(hi);
            continue;
          }
          const auto bestIt = std::min_element(
              cands.begin(), cands.end(), [](const HitCand& p, const HitCand& q) { return p.sel < q.sel; });
          const HitCand& best = *bestIt;
          double drSelChi2Margin = -999.;
          if (cands.size() >= 2) {
            double runnerUp = std::numeric_limits<double>::infinity();
            for (auto it = cands.begin(); it != cands.end(); ++it)
              if (it != bestIt && it->sel < runnerUp)
                runnerUp = it->sel;
            drSelChi2Margin = runnerUp - best.sel;
          }

          // Sequential scalar Kalman updates with diagonal R; k: 0 = x, 1 = y, 2 = alpha, 3 = beta.
          const ROOT::Math::SVector<double, 5> aLin = a;
          std::array<double, 4> pull{{-999., -999., -999., -999.}};
          std::array<double, 4> chi2inc{{0., 0., 0., 0.}};
          std::array<bool, 4> applied{{false, false, false, false}};
          const auto scalarUpdate = [&](int k, double m, double sig) {
            ROOT::Math::SVector<double, 5> Hrow;
            for (int j = 0; j < 5; ++j)
              Hrow[j] = H[k][j];
            const ROOT::Math::SVector<double, 5> v = C * Hrow;
            const double S = ROOT::Math::Dot(Hrow, v) + sig * sig;
            if (!(S > 0.))
              return;
            const double r = m - h0[k] - ROOT::Math::Dot(Hrow, a - aLin);
            const double chi2candidate = r * r / S;
            // Above the gate the update is a numerical pathology (near-grazing crossing): skip it;
            // the hit still counts as accepted.
            if (chi2candidate > seedlessRefitChi2UpdateGate_) {
              ++seedlessRefitGatedUpdates_;
              return;
            }
            pull[k] = r / std::sqrt(S);
            chi2inc[k] = chi2candidate;
            applied[k] = true;
            const ROOT::Math::SVector<double, 5> K = v / S;
            a += K * r;
            for (int i = 0; i < 5; ++i)
              for (int j = 0; j <= i; ++j)
                C(i, j) -= K[i] * v[j];  // K = v/S -> K_i v_j symmetric
          };
          drPrevPath = ip;
          drPrevLayerR = std::hypot(cx.global.x(), cx.global.y());
          scalarUpdate(0, best.x, best.ex);
          scalarUpdate(1, best.y, best.ey);
          if (useAlpha && best.hasA)
            scalarUpdate(2, best.cotA, best.sigA);
          if (useBeta && best.hasB)
            scalarUpdate(3, best.cotB, best.sigB);

          hi.flags |= smartpixels::hitflag::kHitAccepted;
          if (best.hasA)
            hi.flags |= smartpixels::hitflag::kHasAlpha;
          if (best.hasB)
            hi.flags |= smartpixels::hitflag::kHasBeta;
          hi.selClusterIdx = best.clusterIdx;
          hi.recoLocalX = static_cast<float>(best.x);
          hi.recoLocalY = static_cast<float>(best.y);
          hi.sigX = static_cast<float>(best.ex);
          hi.sigY = static_cast<float>(best.ey);
          hi.recoSizeX = best.sizeX;
          hi.recoSizeY = best.sizeY;
          hi.recoCharge = static_cast<float>(best.charge);
          hi.projResX = static_cast<float>(best.x - cx.local.x());
          hi.projResY = static_cast<float>(best.y - cx.local.y());
          hi.recoCotAlpha = best.hasA ? static_cast<float>(best.cotA) : -999.f;
          hi.recoCotBeta = best.hasB ? static_cast<float>(best.cotB) : -999.f;
          hi.sigAlpha = best.hasA ? static_cast<float>(best.sigA) : -999.f;
          hi.sigBeta = best.hasB ? static_cast<float>(best.sigB) : -999.f;
          hi.pullX = applied[0] ? static_cast<float>(pull[0]) : -999.f;
          hi.pullY = applied[1] ? static_cast<float>(pull[1]) : -999.f;
          hi.pullAlpha = applied[2] ? static_cast<float>(pull[2]) : -999.f;
          hi.pullBeta = applied[3] ? static_cast<float>(pull[3]) : -999.f;
          if (applied[0]) drSumPullX2 += pull[0] * pull[0];
          if (applied[1]) drSumPullY2 += pull[1] * pull[1];
          if (applied[2]) drSumPullAlpha2 += pull[2] * pull[2];
          if (applied[3]) drSumPullBeta2 += pull[3] * pull[3];
          const double incX = applied[0] ? chi2inc[0] : 0.;
          const double incY = applied[1] ? chi2inc[1] : 0.;
          const double incAlpha = applied[2] ? chi2inc[2] : 0.;
          const double incBeta = applied[3] ? chi2inc[3] : 0.;
          hi.chi2IncX = static_cast<float>(incX);
          hi.chi2IncY = static_cast<float>(incY);
          hi.chi2IncAlpha = static_cast<float>(incAlpha);
          hi.chi2IncBeta = static_cast<float>(incBeta);
          hi.selChi2Margin = (drSelChi2Margin > -900.) ? static_cast<float>(drSelChi2Margin) : -999.f;
          hi.selHitClass = best.cls;
          hi.tpLocalCotAlpha = static_cast<float>(best.parCotA);
          hi.tpLocalCotBeta = static_cast<float>(best.parCotB);
          hi.tpChargeFrac = static_cast<float>(best.chargeFrac);
          if (best.merged)
            hi.flags |= smartpixels::hitflag::kClusterMerged;
          drHitInfo.push_back(hi);

          drLayerHitMask |= smartpixels::surfaceHitBit(surface);
          drTrackInfo.chi2IncXTot =
              (drTrackInfo.chi2IncXTot < -900.f ? 0.f : drTrackInfo.chi2IncXTot) + static_cast<float>(incX);
          drTrackInfo.chi2IncYTot =
              (drTrackInfo.chi2IncYTot < -900.f ? 0.f : drTrackInfo.chi2IncYTot) + static_cast<float>(incY);
          drTrackInfo.chi2IncAlphaTot =
              (drTrackInfo.chi2IncAlphaTot < -900.f ? 0.f : drTrackInfo.chi2IncAlphaTot) + static_cast<float>(incAlpha);
          drTrackInfo.chi2IncBetaTot =
              (drTrackInfo.chi2IncBetaTot < -900.f ? 0.f : drTrackInfo.chi2IncBetaTot) + static_cast<float>(incBeta);

          drAcceptedTpKeys.push_back(best.tpKey);
          ++nAcceptedHits;
          ++nUpdates;
        }
      }

      // Truth match: the TP owning more than half of the track's cluster weight; OT stub clusters count 1/2,
      // accepted IT clusters 1, ownerless clusters count in the denominator. Counted in half points to stay integral.
      const auto drSetMajorityMatch = [&](smartpixels::SmartPixelsRefitTrackInfo& info,
                                          const std::vector<int>& itOwners) {
        std::map<int, std::pair<unsigned, unsigned>> nOwned;  // key -> (OT clusters, IT clusters)
        unsigned totalHalfPoints = 2 * itOwners.size();
        for (const int k : itOwners)
          if (k >= 0)
            ++nOwned[k].second;
        for (const auto& stub : iterL1Track->getStubRefs())
          for (unsigned int member = 0; member < 2; ++member) {
            ++totalHalfPoints;
            const auto tp = smartpixels::dominantTrackingParticle(*MCTruthTTClusterHandle, stub->clusterRef(member));
            if (tp.isNonnull())
              ++nOwned[drTpKey(*tp)].first;
          }
        for (const auto& [key, n] : nOwned)
          if (2 * (n.first + 2 * n.second) > totalHalfPoints) {
            info.matchedTpIdx = key;
            info.nOTClustersOwnedByMatchedTp = static_cast<uint8_t>(n.first);
            info.nITClustersOwnedByMatchedTp = static_cast<uint8_t>(n.second);
          }
      };

      if (!otCovOK || nAcceptedHits < seedlessRefitMinHits_) {
        outputTracks->push_back(*iterL1Track);
        smartpixels::SmartPixelsRefitTrackInfo pt;
        if (otCovOK)
          pt.status |= smartpixels::trackstatus::kOTCovOK;
        pt.refitVersion = drTrackInfo.refitVersion;
        pt.status |= drTrackInfo.status & smartpixels::trackstatus::kDiscGoing;
        pt.chi2IncXTot = 0.f;
        pt.chi2IncYTot = 0.f;
        pt.chi2IncAlphaTot = 0.f;
        pt.chi2IncBetaTot = 0.f;
        drSetMajorityMatch(pt, {});
        sidecar->trackInfo.push_back(pt);
        sidecar->hitInfo.emplace_back();
      } else {
        L1Track::CovMat outCov;
        for (int i = 0; i < 5; ++i)
          for (int j = 0; j <= i; ++j)
            outCov(i, j) = static_cast<float>(C(i, j));

        double refitTrkMVA1 = iterL1Track->trkMVA1();
        if (seedlessRefitBdt_) {
          const auto posOr0 = [](float v) { return (v < -900.f) ? 0. : static_cast<double>(v); };
          const double chi2RPhiTot = posOr0(drTrackInfo.chi2IncXTot) + posOr0(drTrackInfo.chi2IncAlphaTot);
          const double chi2RZTot = posOr0(drTrackInfo.chi2IncYTot) + posOr0(drTrackInfo.chi2IncBetaTot);
          std::vector<float> feats = {
              static_cast<float>(drTrackInfo.nCrossings),
              static_cast<float>(nAcceptedHits),
              static_cast<float>(drLayerHitMask),
              static_cast<float>(drMaxWindowMult),
              static_cast<float>(drAnyWindowTruncated ? 1 : 0),
              static_cast<float>(drSumPullX2),
              static_cast<float>(drSumPullY2),
              static_cast<float>(drSumPullAlpha2),
              static_cast<float>(drSumPullBeta2),
              static_cast<float>(chi2RPhiTot),
              static_cast<float>(chi2RZTot),
              static_cast<float>(a[0] - aOT[0]),
              static_cast<float>(a[1] - aOT[1]),
              static_cast<float>(a[2] - aOT[2]),
              static_cast<float>(a[3] - aOT[3]),
              static_cast<float>(a[4] - aOT[4]),
              static_cast<float>(iterL1Track->trkMVA1())};
          if (seedlessRefitBdtNFeatures_ == kRefitBdtNFeaturesV1) {
            feats.push_back(static_cast<float>(twosComplement(iterL1Track->getTanlBits(), 16)));
            feats.push_back(static_cast<float>(twosComplement(iterL1Track->getZ0Bits(), 12)));
            feats.push_back(static_cast<float>(iterL1Track->getBendChi2Bits()));
            feats.push_back(static_cast<float>(iterL1Track->getStubRefs().size()));
            feats.push_back(static_cast<float>(nlaymissInterior(iterL1Track->hitPattern(), 7)));
            feats.push_back(static_cast<float>(iterL1Track->getChi2RPhiBits()));
            feats.push_back(static_cast<float>(iterL1Track->getChi2RZBits()));
          }
          refitTrkMVA1 = seedlessRefitBdt_->decision_function(feats).at(0);
        }

        // nFitPars is kept from the input; the track word packs d0 only for 5 parameters.
        L1Track track = L1Track(a[0],
                                a[1],
                                a[2],
                                a[3],
                                a[4],
                                iterL1Track->chi2XY(),
                                iterL1Track->chi2Z(),
                                refitTrkMVA1,
                                iterL1Track->trkMVA2(),
                                iterL1Track->trkMVA3(),
                                iterL1Track->hitPattern(),
                                iterL1Track->nFitPars(),
                                b_field,
                                iterL1Track->phiSector(),
                                iterL1Track->etaSector(),
                                iterL1Track->chi2BendRed(),
                                iterL1Track->trackSeedType(),
                                outCov);
        track.setStubRefs(iterL1Track->getStubRefs());
        track.setTrackWordBits();
        outputTracks->push_back(track);

        drTrackInfo.status |= smartpixels::trackstatus::kRefitPerformed;
        drTrackInfo.status |= smartpixels::trackstatus::kOTCovOK;
        if (drAnyWindowTruncated)
          drTrackInfo.status |= smartpixels::trackstatus::kAnyWindowTruncated;
        drTrackInfo.nAcceptedHits = static_cast<uint8_t>(nAcceptedHits);
        drTrackInfo.nKFUpdates = static_cast<uint8_t>(nUpdates);
        drTrackInfo.layerHitMask = drLayerHitMask;
        drTrackInfo.maxWindowMult = static_cast<uint16_t>(drMaxWindowMult);

        // A hit whose module differs under the refit helix is skipped rather than compared across frames.
        {
          double c2OT = 0., c2Refit = 0.;
          bool otOK = seedlessRefitStoreOTProjection_;
          for (const auto& hrec : drHitInfo) {
            if (!(hrec.flags & smartpixels::hitflag::kHitAccepted))
              continue;
            if (!(hrec.sigX > 0.) || !(hrec.sigY > 0.))
              continue;
            if (otOK && hrec.projOTLocalX > -900.f) {
              const double dx = hrec.recoLocalX - hrec.projOTLocalX;
              const double dy = hrec.recoLocalY - hrec.projOTLocalY;
              c2OT += dx * dx / (hrec.sigX * hrec.sigX) + dy * dy / (hrec.sigY * hrec.sigY);
            } else {
              otOK = false;
            }
            const smartpixels::Crossing cr =
                projector_.crossSurface(makeHelix(a), hrec.layer, drField, seedlessRefitPredAngleMaxAbs_);
            if (cr.valid && cr.detId == hrec.detId) {
              const double dx = hrec.recoLocalX - cr.local.x();
              const double dy = hrec.recoLocalY - cr.local.y();
              c2Refit += dx * dx / (hrec.sigX * hrec.sigX) + dy * dy / (hrec.sigY * hrec.sigY);
            }
          }
          if (otOK)
            drTrackInfo.chi2ITAtOT = static_cast<float>(c2OT);
          drTrackInfo.chi2ITAtRefit = static_cast<float>(c2Refit);
        }

        {
          ROOT::Math::SVector<double, 5> da;
          for (int i = 0; i < 5; ++i)
            da[i] = a[i] - aOT[i];
          // SMatrix arithmetic yields expression templates; materialize before
          // Inverse/Det2, both of which need a concrete (and for Det2, mutable) matrix.
          ROOT::Math::SMatrix<double, 5, 5, ROOT::Math::MatRepSym<double, 5>> dC = COT - C;
          int ifail = 0;
          const auto dCinv = dC.Inverse(ifail);
          if (ifail == 0) {
            const double q = ROOT::Math::Dot(da, dCinv * da);
            if (std::isfinite(q) && q >= 0.)
              drTrackInfo.shiftChi2 = static_cast<float>(q);
          }
          ROOT::Math::SMatrix<double, 5, 5, ROOT::Math::MatRepSym<double, 5>> Cs = COT, Cf = C;
          double dOT = 0., dRef = 0.;
          if (!Cs.Det2(dOT))
            dOT = -1.;
          if (!Cf.Det2(dRef))
            dRef = -1.;
          if (dOT > 0. && dRef > 0.) {
            const double lr = std::log(dOT) - std::log(dRef);
            if (std::isfinite(lr))
              drTrackInfo.logDetRatio = static_cast<float>(lr);
          }
        }
        for (float* tot : {&drTrackInfo.chi2IncXTot,
                           &drTrackInfo.chi2IncYTot,
                           &drTrackInfo.chi2IncAlphaTot,
                           &drTrackInfo.chi2IncBetaTot})
          if (*tot < -900.f)
            *tot = 0.f;
        drSetMajorityMatch(drTrackInfo, drAcceptedTpKeys);
        sidecar->trackInfo.push_back(drTrackInfo);
        sidecar->hitInfo.push_back(std::move(drHitInfo));
      }
    }

    if (my_tp.isNull() == false) {
      if (my_tp->pt() > 1.95) {
	auto o_trk = *iterL1Track;
	auto n_trk = outputTracks->back();
	if( o_trk.nFitPars() == 4 )
	  track_summary_["npars_4_entries"][tp_track_match]++;
	if( o_trk.nFitPars() == 5 )
	  track_summary_["npars_5_entries"][tp_track_match]++;
	track_summary_["resolution_entries"][tp_track_match]++;
	
	track_summary_["float_pt_diff_sum_orig"][tp_track_match] += (o_trk.momentum().perp() - my_tp->pt());
	track_summary_["float_pt_diff_sum2_orig"][tp_track_match] += std::pow((o_trk.momentum().perp() - my_tp->pt()), 2);
	track_summary_["float_pt_diff_sum_new"][tp_track_match] += (n_trk.momentum().perp() - my_tp->pt());
	track_summary_["float_pt_diff_sum2_new"][tp_track_match] += std::pow((n_trk.momentum().perp() - my_tp->pt()), 2);
	
	track_summary_["float_eta_diff_sum_orig"][tp_track_match] += (o_trk.eta() - my_tp->eta());
	track_summary_["float_eta_diff_sum2_orig"][tp_track_match] += std::pow((o_trk.eta() - my_tp->eta()), 2);
	track_summary_["float_eta_diff_sum_new"][tp_track_match] += (n_trk.eta() - my_tp->eta());
	track_summary_["float_eta_diff_sum2_new"][tp_track_match] += std::pow((n_trk.eta() - my_tp->eta()), 2);

	track_summary_["float_phi_diff_sum_orig"][tp_track_match] += (o_trk.phi() - my_tp->phi());
	track_summary_["float_phi_diff_sum2_orig"][tp_track_match] += std::pow((o_trk.phi() - my_tp->phi()), 2);
	track_summary_["float_phi_diff_sum_new"][tp_track_match] += (n_trk.phi() - my_tp->phi());
	track_summary_["float_phi_diff_sum2_new"][tp_track_match] += std::pow((n_trk.phi() - my_tp->phi()), 2);

	track_summary_["float_z0_diff_sum_orig"][tp_track_match] += (o_trk.z0() - my_tp->z0());
	track_summary_["float_z0_diff_sum2_orig"][tp_track_match] += std::pow((o_trk.z0() - my_tp->z0()), 2);
	track_summary_["float_z0_diff_sum_new"][tp_track_match] += (n_trk.z0() - my_tp->z0());
	track_summary_["float_z0_diff_sum2_new"][tp_track_match] += std::pow((n_trk.z0() - my_tp->z0()), 2);	
	
	track_summary_["float_d0_diff_sum_orig"][tp_track_match] += (o_trk.d0() - my_tp->d0());
	track_summary_["float_d0_diff_sum2_orig"][tp_track_match] += std::pow((o_trk.d0() - my_tp->d0()), 2);
	track_summary_["float_d0_diff_sum_new"][tp_track_match] += (n_trk.d0() - my_tp->d0());
	track_summary_["float_d0_diff_sum2_new"][tp_track_match] += std::pow((n_trk.d0() - my_tp->d0()), 2);

	auto o_trk_pt_diff = (my_tp->charge() * MagConstant * b_field / (o_trk.getRinv() * 100.0) - my_tp->pt());
	auto n_trk_pt_diff = (my_tp->charge() * MagConstant * b_field / (n_trk.getRinv() * 100.0) - my_tp->pt());
	track_summary_["hw_pt_diff_sum_orig"][tp_track_match] += o_trk_pt_diff;
	track_summary_["hw_pt_diff_sum2_orig"][tp_track_match] += std::pow(o_trk_pt_diff, 2);
	track_summary_["hw_pt_diff_sum_new"][tp_track_match] += n_trk_pt_diff;
	track_summary_["hw_pt_diff_sum2_new"][tp_track_match] += std::pow(n_trk_pt_diff, 2);

	auto o_trk_eta_diff = std::asinh(o_trk.getTanl()) - tmp_matchtp_eta;
	auto n_trk_eta_diff = std::asinh(n_trk.getTanl()) - tmp_matchtp_eta;
	track_summary_["hw_eta_diff_sum_orig"][tp_track_match] += o_trk_eta_diff;
	track_summary_["hw_eta_diff_sum2_orig"][tp_track_match] += std::pow(o_trk_eta_diff, 2);
	track_summary_["hw_eta_diff_sum_new"][tp_track_match] += n_trk_eta_diff;
	track_summary_["hw_eta_diff_sum2_new"][tp_track_match] += std::pow(n_trk_eta_diff, 2);

	auto o_trk_phi_diff = o_trk.getPhi() - tmp_matchtp_phi;
	auto n_trk_phi_diff = n_trk.getPhi() - tmp_matchtp_phi;
	track_summary_["hw_phi_diff_sum_orig"][tp_track_match] += o_trk_phi_diff;
	track_summary_["hw_phi_diff_sum2_orig"][tp_track_match] += std::pow(o_trk_phi_diff, 2);
	track_summary_["hw_phi_diff_sum_new"][tp_track_match] += n_trk_phi_diff;
	track_summary_["hw_phi_diff_sum2_new"][tp_track_match] += std::pow(n_trk_phi_diff, 2);

	auto o_trk_z0_diff = o_trk.getZ0() - tmp_matchtp_z0;
	auto n_trk_z0_diff = n_trk.getZ0() - tmp_matchtp_z0;
	track_summary_["hw_z0_diff_sum_orig"][tp_track_match] += o_trk_z0_diff;
	track_summary_["hw_z0_diff_sum2_orig"][tp_track_match] += std::pow(o_trk_z0_diff, 2);
	track_summary_["hw_z0_diff_sum_new"][tp_track_match] += n_trk_z0_diff;
	track_summary_["hw_z0_diff_sum2_new"][tp_track_match] += std::pow(n_trk_z0_diff, 2);	
	
	auto o_trk_d0_diff = o_trk.getD0() - tmp_matchtp_d0;
	auto n_trk_d0_diff = n_trk.getD0() - tmp_matchtp_d0;
	track_summary_["hw_d0_diff_sum_orig"][tp_track_match] += o_trk_d0_diff;
	track_summary_["hw_d0_diff_sum2_orig"][tp_track_match] += std::pow(o_trk_d0_diff, 2);
	track_summary_["hw_d0_diff_sum_new"][tp_track_match] += n_trk_d0_diff;
	track_summary_["hw_d0_diff_sum2_new"][tp_track_match] += std::pow(n_trk_d0_diff, 2);
      }
      else {
      }
    }
  }
  if (DebugMode && (long unsigned int)this_l1track != outputTracks->size()){
    edm::LogVerbatim("SmartPixelsTrackProducer") << "(L1SmartPixelsTrackProducer.cc) Mismatch!!\n\tthis_l1track counter = " << this_l1track << std::endl
						 << "\n\toutputTracks->size() = " << outputTracks->size() << std::endl;
  
    edm::LogVerbatim("SmartPixelsTrackProducer") << "(L1SmartPixelsTrackProducer.cc) Event unmatched_tracks: " << unmatched_tracks << " matched_tracks: " << matched_tracks << std::endl;
  }
  // Downstream collections reference tracks by index: exactly one output track per input track.
  const size_t nInput = TTTrackHandle->size();
  if (outputTracks->size() != nInput)
    throw cms::Exception("SmartPixelsSyncBroken")
        << "output track count " << outputTracks->size() << " != input track count " << nInput
        << " (1:1 output-sync invariant broken).";
  if (smartPixelsEmulatorMode_ == "seedlessRefit") {
    if (sidecar->trackInfo.size() != nInput || sidecar->hitInfo.size() != nInput)
      throw cms::Exception("SmartPixelsSyncBroken")
          << "seedlessRefit sidecar sizes (trackInfo=" << sidecar->trackInfo.size()
          << ", hitInfo=" << sidecar->hitInfo.size() << ") != input track count " << nInput
          << " (1:1 output-sync invariant broken).";
    iEvent.put(std::move(sidecar), outputCollectionName_);
  }

  auto otTrackLinks = std::make_unique<std::vector<TTTrackRef>>();
  otTrackLinks->reserve(nInput);
  for (size_t i = 0; i < nInput; ++i)
    otTrackLinks->emplace_back(TTTrackHandle, i);
  iEvent.put(std::move(otTrackLinks), outputCollectionName_);
  iEvent.put(std::move(outputTracks), outputCollectionName_);
}

void L1SmartPixelsTrackProducer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<int>("MyProcess", 1)->setComment("Process ID");
  desc.add<bool>("DebugMode", false)->setComment("Printout lots of debug statements");
  desc.add<bool>("DebugModeDetailed", false)->setComment("Printout extremely detailed information");
  desc.add<int>("L1Tk_minNStub", 4)->setComment("L1 tracks with >= 4 stubs");
  desc.add<edm::InputTag>("L1TrackInputTag", edm::InputTag("l1tTTTracksFromTrackletEmulation", "Level1TTTracks"))->setComment("TTTrack input");
  desc.add<edm::InputTag>("MCTruthTrackInputTag", edm::InputTag("TTTrackAssociatorFromPixelDigis",  "Level1TTTracks"))->setComment("MCTruth input");
  desc.add<edm::InputTag>("L1StubInputTag", edm::InputTag("TTStubsFromPhase2TrackerDigis", "StubAccepted"));
  desc.add<edm::InputTag>("MCTruthClusterInputTag", edm::InputTag("TTClusterAssociatorFromPixelDigis", "ClusterAccepted"));
  desc.add<edm::InputTag>("MCTruthStubInputTag", edm::InputTag("TTStubAssociatorFromPixelDigis", "StubAccepted"));
  desc.add<edm::InputTag>("TrackingParticleInputTag", edm::InputTag("mix", "MergedTrackTruth"));
  desc.add<std::string>("outputCollectionName", "Level1TTTracksEmulation");
  desc.add<std::string>("smartPixelsEmulatorMode", "passthrough")->setComment("passthrough, passthroughFloat, passthroughHW, trackingParticleTruth, correctionlibRegression, correctionlibTPToySmear");
  desc.add<std::string>("smartPixelsActiveLayers", "0000")->setComment("Active SmartPixels surfaces: character k switches barrel layer k and disc k, e.g. '0110' activates layers and discs 2 and 3");
  desc.add<edm::FileInPath>("smartPixelsCorrectionSet")->setComment("Name of json file containing the correctionlib set used for smartPixelsEmulatorMode (correctionlibRegression | correctionlibTPToySmear )");
  desc.add<std::vector<double>>("seedlessRefitWindowRPhi", std::vector<double>{0.05, 0.17, 0.5, 0.9})
      ->setComment("per-layer r-phi search-window half-widths [cm]");
  desc.add<std::vector<double>>("seedlessRefitWindowZ", std::vector<double>{0.45, 0.35, 0.25, 0.2})
      ->setComment("per-layer z search-window half-widths [cm] (TBPX L1-L4)");
  desc.add<std::vector<double>>("seedlessRefitWindowDiscRPhi", std::vector<double>{0.2, 0.2, 0.2, 0.2})
      ->setComment("per-disc r-phi (module-local x) search-window half-widths [cm] (ID1-ID4)");
  desc.add<std::vector<double>>("seedlessRefitWindowDiscR", std::vector<double>{0.3, 0.3, 0.3, 0.3})
      ->setComment("per-disc radial (module-local y) search-window half-widths [cm] (ID1-ID4)");
  desc.add<std::string>("seedlessRefitDiscScope", "sp")
      ->setComment("discs the refit visits: none (barrel only) | sp, tfpx, all (discs 1-4)");
  desc.add<int>("seedlessRefitMinHits", 1)->setComment("min attached IT hits to emit a refit track (else passthrough copy)");
  desc.add<std::string>("seedlessRefitUseAngles", "alphaBeta")
      ->setComment("which measured angles enter the refit: none | alpha | alphaBeta");
  desc.add<int>("seedlessRefitMaxHitsPerWindow", 8)
      ->setComment("max in-window clusters kept per surface, in readout order");
  desc.add<double>("seedlessRefitClusterMergeFrac", 0.1)
      ->setComment("truth only: runner-up charge share above which a cluster is flagged merged");
  desc.add<int>("seedlessRefitMaxKFUpdates", 8)->setComment("max Kalman surface updates applied (8 = every IT surface)");
  desc.add<std::string>("seedlessRefitGainMode", "full")->setComment("full (exact gains); lut is not implemented");
  desc.add<double>("seedlessRefitJacobianMaxAbs", 1.0e4)
      ->setComment("a Jacobian entry above this bound, or non-finite, zeroes that parameter's column");
  desc.add<double>("seedlessRefitChi2UpdateGate", 2.0e6)
      ->setComment("a scalar update with r^2/S above this gate is skipped; the hit still counts as accepted");
  desc.add<double>("seedlessRefitMeasAngleMaxAbs", 12.0)
      ->setComment("a measured |cotAlpha| or |cotBeta| above this bound is not used; the hit keeps its position");
  desc.add<double>("seedlessRefitPredAngleMaxAbs", 12.0)
      ->setComment("a predicted crossing with |cotAlpha| or |cotBeta| above this bound is invalid");
  desc.add<bool>("seedlessRefitApplyProcessNoise", true)
      ->setComment("inflate the state covariance for multiple scattering between constraint points");
  desc.add<double>("seedlessRefitMultScattTerm", 0.00075)
      ->setComment("multiple-scattering angle per traversed surface = term / p [rad*GeV]");
  desc.add<bool>("seedlessRefitStoreOTProjection", true)
      ->setComment("store the unmodified OT track projection and its uncertainty per crossing");
  desc.add<std::string>("seedlessRefitLayerOrder", "outsideIn")
      ->setComment("surface visit order of the Kalman loop: outsideIn | insideOut");
  desc.add<int>("seedlessRefitOTNPar", 5)->setComment("OT track parameters entering the KF: 4 | 5");
  desc.add<std::string>("seedlessRefitPixelavAngleSet", "")->setComment("PixelAV angle-response correctionlib payload path");
  desc.add<std::string>("seedlessRefitSmarthitFakeSet", "")->setComment("optional smarthit_fake payload (inclusive noise-angle model)");
  desc.add<std::string>("seedlessRefitSmarthitTrueSet", "")
      ->setComment("reserved: resolved but not used; a warning is logged if set");
  desc.add<std::string>("seedlessRefitBdtModel", "")
      ->setComment("optional refit-quality BDT (conifer JSON, 17 or 24 features); its score replaces trkMVA1");
  desc.add<std::string>("seedlessRefitPreset", "v2")
      ->setComment("v2 (single-hit Kalman refit) | v3 (SmartPixelsRefitV3, two-layer hit choice)");
  {
    edm::ParameterSetDescription v3;
    v3.add<std::string>("payloadManifest", "L1Trigger/Phase3SmartPixels/data/refit_v3/v1/manifest.json")
        ->setComment("the versioned payload set (FileInPath of its manifest; md5 checked at load)");
    v3.add<double>("nsig", 4.0)->setComment("the window: the n-sigma position ellipse of the prediction");
    v3.add<std::string>("hitChoice", "tree2")->setComment("tree2 (the two-layer choice) | best");
    v3.add<std::string>("seedCov", "smooth")->setComment("smooth (+ the seed model) | reported");
    v3.add<std::string>("scattering", "highland")->setComment("highland (the calibrated material planes)");
    v3.add<bool>("innerMaterial", true)->setComment("charge the material inside the innermost update to C");
    v3.add<std::string>("posErr", "rtables")->setComment("rtables | published");
    v3.add<std::string>("angErr", "table")->setComment("table | published");
    v3.add<std::string>("metric", "innovation")->setComment("ranking metric: innovation | producer");
    v3.add<std::vector<std::string>>(
          "angleUse",
          std::vector<std::string>{"rank:alpha:barrel", "rank:alpha:disc", "rank:beta:barrel", "rank:beta:disc",
                                   "update:alpha:barrel", "update:alpha:disc", "update:beta:barrel", "update:beta:disc"})
        ->setComment("consumer:angle:region entries that use the measured angle (consumers rank, update)");
    v3.add<std::string>("angleSteps", "all")->setComment("all | first | later: the visit steps whose consumers use angles");
    v3.add<std::string>("knownBad", "")->setComment("TEST ONLY: a planted defect for the closure's known-bads");
    v3.add<std::string>("closureDumpFile", "")->setComment("TEST ONLY: per-track JSON lines in double precision");
    v3.add<std::string>("quantScenario", "")
        ->setComment("name of a quantization scenario in the output payload; empty = none");
    v3.add<std::string>("quantPayloadManifest", "")
        ->setComment("FileInPath of the output payload (data/smartpixels_outputs/<set>/manifest.json)");
    v3.add<edm::InputTag>("rangeGroupInputTag", edm::InputTag(""))
        ->setComment("the emulator's per-cluster range groups (SmartPixelsOutputEmulator:rangeGroup)");
    desc.add<edm::ParameterSetDescription>("seedlessRefitV3", v3);
  }
  desc.add<edm::InputTag>("smartPixelsRecHitInputTag", edm::InputTag("spixSmartPixelsRecHits"))
      ->setComment("SmartPixels rec hits used as the refit hit candidates");
  desc.add<edm::InputTag>("smartPixelsRecHitTruthInputTag", edm::InputTag("spixSmartPixelsRecHits"))
      ->setComment("producer of the rec hits' truth and angle knob (SmartPixelsRecHitProducer)");
  descriptions.addWithDefaultLabel(desc);
}
DEFINE_FWK_MODULE(L1SmartPixelsTrackProducer);
