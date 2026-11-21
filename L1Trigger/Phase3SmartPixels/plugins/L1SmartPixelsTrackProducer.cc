// -*- C++ -*-
//
// Package:    L1Trigger/Phase3SmartPixels
// Class:      L1SmartPixelsTrackProducer
//
/**\class L1SmartPixelsTrackProducer L1SmartPixelsTrackProducer.cc L1Trigger/Phase3SmartPixels/plugins/L1SmartPixelsTrackProducer.cc

 Description: Produces a collection of TTTrackRefs (TTTrack_TrackWord info included) from OTTF L1tracks and SmartPixels parameterization/hits

 Implementation:
     Inputs:
         std::vector<TTTrack> - Each floating point TTTrack inside this collection inherits from
                                a bit-accurate TTTrack_TrackWord, used for emulation purposes.
          TODO: Add more inputs
     Outputs (all under the instance outputCollectionName):
         std::vector<TTTrack> - the SmartPixels tracks
         std::vector<TTTrackRef> - per output track, the input (OT) track it was built from (null if none)
         smartpixels::SmartPixelsRefitSidecar - seedlessRefit mode only
*/
//
// Original Author:  Nick Manganelli
//         Created:  Thu, 24 Feb 2025 12:01:32 GMT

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
// seedlessRefit: shared projector + pixel digi/simlink formats. The angle-synthesis
// throw is FACTORIZED OUT of compiled code into the payload (HashPRNG fused shift
// compounds, doc/PixelAVAngleResponseSpec.md §3): synthesized angles are pure
// correctionlib evaluates, deterministic per input tuple, no engine involved.
// A local CLHEP engine remains ONLY for the optional Stack-B noise-angle
// inverse-CDF draws (smarthitFakeSet quantile inputs) -- that payload's schema is
// out of scope here; the engine is seeded from hash(label,run,lumi,event) so it
// stays event-order-independent and split-job invariant, but its draw sequence is
// code-path-ordered (see doc/Phase2Acceptance.md §1, doc/RefitSidecarSpec.md).
// The RandomNumberGeneratorService stream engine is deliberately NOT used.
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

///////////////////////
// DATA FORMATS HEADERS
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

// #include "DataFormats/JetReco/interface/GenJetCollection.h"
// #include "DataFormats/JetReco/interface/GenJet.h"

////////////////////////////
// DETECTOR GEOMETRY HEADERS
#include "MagneticField/Engine/interface/MagneticField.h"
#include "MagneticField/Records/interface/IdealMagneticFieldRecord.h"
// #include "Geometry/TrackerGeometryBuilder/interface/TrackerGeometry.h"
// #include "Geometry/Records/interface/TrackerDigiGeometryRecord.h"
// #include "Geometry/TrackerGeometryBuilder/interface/RectangularPixelTopology.h"
// #include "Geometry/CommonDetUnit/interface/GeomDetType.h"
// #include "Geometry/CommonDetUnit/interface/GeomDet.h"

// #include "Geometry/CommonTopologies/interface/PixelGeomDetUnit.h"
// #include "Geometry/CommonTopologies/interface/PixelGeomDetType.h"
// #include "Geometry/TrackerGeometryBuilder/interface/PixelTopologyBuilder.h"
// #include "Geometry/Records/interface/StackedTrackerGeometryRecord.h"

////////////////
// PHYSICS TOOLS
#include "L1Trigger/TrackFindingTracklet/interface/HitPatternHelper.h"
#include "L1Trigger/TrackerDTC/interface/SetupRcd.h"
// #include "CommonTools/UtilAlgos/interface/TFileService.h"
#include "CLHEP/Units/PhysicalConstants.h"
#include "L1Trigger/TrackTrigger/interface/StubPtConsistency.h"

///////////////
// ROOT HEADERS
// #include <TROOT.h>
// #include <TCanvas.h>
// #include <TTree.h>
// #include <TFile.h>
// #include <TF1.h>
// #include <TH2F.h>
// #include <TH1F.h>

// Xilinx HLS includes
#include <ap_fixed.h>
#include <ap_int.h>

// Correctionlib headers
#include "correction.h"

//////////////
// STD HEADERS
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

// Refit-quality BDT (spec §6a): conifer GBDT evaluated in-flight on the
// REFIT_BDT_FEATURES v0 feature vector. ap_fixed.h pulls the HLS ap types that
// conifer.h references; we instantiate the float/float emulation backend.
#include "ap_fixed.h"
#include "conifer.h"
#include "nlohmann/json.hpp"

//////////////
// NAMESPACES
using namespace std;
using namespace edm;

namespace {
  // A surface counts as traversed (scattering material between two constraints) when the OT
  // helix meets it within its module extent widened by this margin [cm]: the updated state
  // may land on a module the OT helix just misses.
  constexpr double kTraversedMargin = 1.0;

  // Deterministic per-event seed for the seedlessRefit local RNG. FNV-1a 64-bit hash
  // over the module label chars, then run/lumi/event folded in the SAME 1a step
  // (xor-then-multiply) so the result depends on (label, run, lumi, event) only.
  // This makes the angle-synthesis draw sequence identical for a given physics
  // event regardless of file splitting, skipped events, or stream scheduling
  // (bitwise split-job reproducibility for training productions). Reduced to a

  // REFIT_BDT_FEATURES v1 (spec §6a v1): decode the INPUT track's classic-7
  // TrackQuality hw features EXACTLY as ngtagger-train/train/trkquality.py does
  // (so the producer's in-flight v1 vector is bit-identical to the training
  // vector). twos_complement mirrors trkquality.twos_complement; nlaymissInterior
  // mirrors trkquality.nlaymiss_interior (width 7).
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

//////////////////////////////
//                          //
//     CLASS DEFINITION     //
//                          //
//////////////////////////////

class L1SmartPixelsTrackProducer : public edm::stream::EDProducer<edm::RunSummaryCache< std::map< std::string, std::map< int, double > > > > {
public:
  // Constructor/destructor
  explicit L1SmartPixelsTrackProducer(const edm::ParameterSet& iConfig);
  ~L1SmartPixelsTrackProducer() override;

  // Mandatory methods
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

  // void endRunSummary(edm::Run const& iRun,
  void endRunSummary(edm::Run const&,
		     edm::EventSetup const&,
		     std::map< std::string, std::map < int, double > >* iSummary) const override {
    //add the Stream's partial information to the full information
    for (const auto& outer_map : track_summary_) {
      for (const auto& inner_map : outer_map.second) {
	iSummary->at(outer_map.first).at(inner_map.first) += inner_map.second; // add the resolution_map's summary statistic to the global summary map
	track_summary_[outer_map.first][inner_map.first] = 0; // reset the resolution_map at the end of the run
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
      {8, "isGenuine"}, // but is not isLooselyGenuine, may not occur due to tight/loose being inclusive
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

  // void analyze(const edm::Event& iEvent, const edm::EventSetup& iSetup) override;
  // void beginRun(const Run& iEvent, const EventSetup& iSetup) override {}
  // void endRun(const Run& iEvent, const EventSetup& iSetup) override {}

protected:
private:
  // // ----------constants, enums and typedefs ---------
  // // Relevant constants for the converted track word
  static constexpr float MagConstant =
      CLHEP::c_light / 1.0E3;  //constant is 0.299792458; who knew c_light was in mm/ns?

  typedef TTTrack<Ref_Phase2TrackerDigi_> L1Track;
  typedef std::vector<L1Track> TTTrackCollection;
  
  //-----------------------------------------------------------------------------------------------
  // Containers of parameters passed by python configuration file
  edm::ParameterSet config;

  int MyProcess;       // 11/13/211 for single electrons/muons/pions, 6/15 for pions from ttbar/taus, 1 for inclusive
  bool DebugMode;      // lots of debug printout statements
  bool DebugModeDetailed; // extremely detailed information printouts
  int L1Tk_minNStub;     // require L1 tracks to have >= minNStub (this is mostly for tracklet purposes)
  std::string outputCollectionName_; // name of the output collection
  std::string smartPixelsEmulatorMode_; // mode of the emulator, e.g. passthrough, passthroughFloat, passthroughHW, trackingParticleTruth, correctionlibRegression, correctionlibTPToySmear...
  std::string smartPixelsActiveLayers_;
  std::string smartPixelsCorrectionSet_;

  // -----------------------------------------------------------------------------------------------
  // seedlessRefit (Tier 2) configuration + machinery. Only used when
  // smartPixelsEmulatorMode_ == "seedlessRefit"
  // and doc/PixelAVAngleResponseSpec.md / doc/Phase2Acceptance.md.
  // Per-layer search half-widths [cm] ([layer-1], TBPX L1-L4). The rphi spread
  // of the beamline-constrained extrapolation GROWS outward (MS-compensation
  // bulge between origin anchor and OT stubs; PSimHit-verified), z shrinks.
  std::vector<double> seedlessRefitWindowRPhi_;  // module-local x
  std::vector<double> seedlessRefitWindowZ_;     // module-local y
  // Per-disc half-widths [cm] ([disk-1], ID1-ID4): module-local x (r-phi) and y (radius).
  std::vector<double> seedlessRefitWindowDiscRPhi_;
  std::vector<double> seedlessRefitWindowDiscR_;
  int seedlessRefitNDiscs_ = 4;             // discs visited: ID1..ID<n>, from seedlessRefitDiscScope
  int seedlessRefitMinHits_ = 1;            // min attached IT hits to emit a refit track
  std::string seedlessRefitUseAngles_ = "alphaBeta";  // "none" | "alpha" | "alphaBeta"
  int seedlessRefitMaxHitsPerWindow_ = 8;   // combinatorics truncation
  double seedlessRefitClusterMergeFrac_ = 0.1;  // runner-up charge share that flags a merged cluster
  int seedlessRefitMaxKFUpdates_ = 8;       // KF update / surface cap
  std::string seedlessRefitGainMode_ = "full";     // "full" | "lut" (RESERVED -> throws)
  // KF numerical guards (spec §6b, FPGA-fidelity handles). Defaults chosen from
  // the PU chi2-tail investigation: physical |H| tops out ~200 and the physical
  // (incl. wrong-hit) chi2-increment ceiling is ~1.9e6, so 1e4/2e6 remove only the
  // non-physical grazing-crossing tail and leave the physical bulk untouched.
  double seedlessRefitJacobianMaxAbs_ = 1.0e4;  // |H[k][j]| above this (or non-finite) zeroes the column
  double seedlessRefitChi2UpdateGate_ = 2.0e6;  // scalar update with r^2/S above this is skipped entirely
  // Grazing-angle clamps (spec §6b). measAngleMaxAbs is the LOAD-BEARING
  // clamp: a measured cotAlpha/cotBeta beyond it is not used by the refit (THAT
  // ANGLE only; the hit keeps its position). predAngleMaxAbs is secondary hygiene,
  // passed to the projector to reject non-physical predicted crossings.
  double seedlessRefitMeasAngleMaxAbs_ = 12.0;  // |measured cot| above this: the angle is not used
  double seedlessRefitPredAngleMaxAbs_ = 12.0;  // |predicted crossing cot| above this invalidates the crossing
  // Order in which IT layers are visited by the Kalman loop. The particle
  // traverses L1->L4 outward, but the OT track is an OT-only fit, so the state
  // enters from OUTSIDE: the projection to a layer carries the unmodelled
  // scattering accumulated between that layer and the innermost OT layer,
  // which grows inward. Visiting L4 first therefore commits the first (and
  // most influential, since it collapses C) update on the projection with the
  // least unmodelled scattering. Kept as a knob because the opposing argument
  // -- the r-phi window is tightest at L1, so L1 is the least ambiguous match
  // -- is also real, and the two have to be measured against each other.
  // Store the UNMODIFIED OT track projection (position, cone sigma, angles) for every
  // crossing. Costs one extra crossLayer plus a 5-point numerical Jacobian per
  // crossing, i.e. roughly doubles projector work. Default ON: v2.6 is a study
  // release, and a default-off knob that every study config must remember to set
  // is precisely the silent-misconfiguration failure mode this package keeps
  // hitting. Turn it off for timing runs.
  // Multiple-scattering process noise. TMTT's KalmanMultiScattTerm convention and
  // default: projected scattering angle = term / pT [rad] per traversed layer.
  bool seedlessRefitApplyProcessNoise_ = true;
  double seedlessRefitMultScattTerm_ = 0.00075;
  bool seedlessRefitStoreOTProjection_ = true;
  std::string seedlessRefitLayerOrder_ = "outsideIn";  // "outsideIn" (L4->L1, default) | "insideOut" (L1->L4)
  int seedlessRefitOTNPar_ = 5;             // OT track parameters entering the KF: 4 (prompt) | 5
  std::string seedlessRefitPixelavAngleSet_ = "";  // PixelAV angle sigma/bias/valid payload path
  std::string seedlessRefitSmarthitTrueSet_ = "";  // smarthit_true payload (RESERVED): NOT consumed by Tier-2; warns if set
  std::string seedlessRefitSmarthitFakeSet_ = "";  // inclusive noise-angle payload path
  std::string seedlessRefitBdtModel_ = "";  // refit-quality BDT (conifer JSON); empty = keep original trkMVA1

  // Refit-quality BDT (spec §6a). Loaded at construction iff seedlessRefitBdtModel_
  // is non-empty; evaluated per refit track. The assembly is selected by the
  // loaded model's n_features: 17 = REFIT_BDT_FEATURES v0; 24 = v1 (v0 + the
  // classic-7 TrackQuality hw features of the INPUT track, spec §6a v1); any
  // other count throws at construction.
  static constexpr unsigned kRefitBdtNFeaturesV0 = 17;
  static constexpr unsigned kRefitBdtNFeaturesV1 = 24;
  unsigned seedlessRefitBdtNFeatures_ = 0;  // set at load: 17 or 24
  std::unique_ptr<conifer::BDT<float, float>> seedlessRefitBdt_;

  // Correctionlib refs for the PixelAV angle response (loaded iff seedlessRefit).
  // The synthesis throw lives in the payload (spec §3 fused shift compounds):
  //   cotX_meas = cotX_true + spix_angle_X_shift(layer,cotA,cotB,bLocalY, 1.0)
  //   accept iff spix_angle_valid_flat(in) < spix_angle_valid_prob(in)
  // -> bias + sigma*N(0,1) via HashPRNG, deterministic per input tuple, NO RNG here.
  // Inclusive noise-angle distribution payload (used for no-link digis).

  // Shared helix propagation + TBPX module lookup (built lazily; one impl w/ analyzer).
  mutable smartpixels::HelixProjector projector_;

  // Extra tokens for seedlessRefit (pixel digis, simlinks, sim tracks).
  edm::EDGetTokenT<SmartPixelsRecHitCollection> smartPixelsRecHitToken_;
  edm::EDGetTokenT<SmartPixelsRecHitTruthCollection> smartPixelsRecHitTruthToken_;

  // Loud-failure guard: count TP-matched tracks across the stream; if a
  // truth-required mode sees zero over a reasonable window, throw (no silent
  // passthrough). Reset/accumulated per stream; checked in endStream().
  mutable unsigned long long seedlessRefitTracksSeen_ = 0;
  mutable unsigned long long seedlessRefitTruthMatches_ = 0;
  mutable unsigned long long seedlessRefitZeroCovTracks_ = 0;  // OT tracks with an all-zero helixCovMat
  // KF numerical-guard activation counters (spec §6b), reported at endStream.
  mutable unsigned long long seedlessRefitGatedJacCols_ = 0;   // Jacobian columns zeroed by jacobianMaxAbs
  mutable unsigned long long seedlessRefitGatedUpdates_ = 0;   // scalar updates skipped by chi2UpdateGate
  mutable unsigned long long seedlessRefitProcessNoiseApplied_ = 0;  // crossings that received MS process noise
  mutable unsigned long long seedlessRefitClampedMeasAngles_ = 0;  // candidate angles dropped by measAngleMaxAbs (spec §6b)
  mutable unsigned long long seedlessRefitClampedPredCross_ = 0;   // predicted crossings rejected by predAngleMaxAbs (spec §6b)

  // seedlessRefit preset "v3" (doc/RefitV3Design.md): the replay's calibrated arm, ported in
  // SmartPixelsRefitV3; v2 above stays bitwise unchanged.
  bool v3_ = false;
  smartpixels::v3::Config v3Config_;
  std::unique_ptr<smartpixels::v3::Payloads> v3Payloads_;
  // a quantization scenario (seedlessRefitV3.quantScenario): the output payload and the range-group product
  std::unique_ptr<smartpixels::outputs::Payload> v3QuantPayload_;
  edm::EDGetTokenT<std::vector<uint16_t>> rangeGroupToken_;
  smartpixels::v3::Geometry v3Geo_;
  const TrackerGeometry* v3GeoTag_ = nullptr;
  std::string v3DumpPath_;  // closure only: per-track JSON lines (v3cmssw/PLAN.md §1 item 16)
  std::unique_ptr<std::ofstream> v3Dump_;
  edm::EDGetTokenT<std::vector<double>> angleKnobToken_;

  edm::InputTag L1TrackInputTag;       // L1 track collection
  edm::InputTag MCTruthTrackInputTag;  // MC truth collection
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

  // correction::Correction::Ref cMap_pt, cMap_phi, cMap_d0;
  correction::CompoundCorrection::Ref cMap_pt, cMap_eta, cMap_phi, cMap_z0, cMap_d0;

  // diagnostics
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

//////////////////////////////////
//                              //
//     CLASS IMPLEMENTATION     //
//                              //
//////////////////////////////////

//////////////
// CONSTRUCTOR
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

  // -----------------------------------------------------------------------------------------------
  // seedlessRefit (Tier 2) configuration + payload loading. Kept entirely off the
  // other modes' code paths.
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
    // "smarthit_true" payload (RESERVED): validated but deliberately NOT consumed
    // by Tier-2. Tier-2 takes position from the real digis and angle from the
    // PixelAV response; smarthit_true only CHARACTERIZES true hits. The key is kept for
    // a future SmartPixels ASIC on-chip readout-inefficiency model (smarthit_true_eff),
    // which the digitizer cannot express. Resolve the path (so a bad path still fails
    // loudly), warn LOUDLY if set, and load nothing.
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

    // Refit-quality BDT (spec §6a): load the conifer model at construction and
    // validate its feature count against REFIT_BDT_FEATURES v0 (17). conifer's
    // own decision_function() only assert()s the count (compiled out in opt
    // builds), so we read n_features from the JSON and throw LOUDLY on mismatch.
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

    // Angle-synthesis randomness is PAYLOAD-SIDE (HashPRNG fused shift compounds,
    // spec §3): deterministic per input tuple, replay-identical, no engine. A local
    // engine (seeded per produce() from hash(module label, run, lumi, event), see
    // seedlessRefitSeed()) is created ONLY when the optional smarthitFakeSet noise-angle
    // model is configured -- its inverse-CDF quantile draws still need a uniform
    // stream. The RandomNumberGeneratorService is deliberately NOT used
    // (its per-stream engine makes outputs order-dependent).

    smartPixelsRecHitToken_ = consumes<SmartPixelsRecHitCollection>(
        iConfig.getParameter<edm::InputTag>("smartPixelsRecHitInputTag"));
    // the truth and the angle knob come from the rec-hit producer, which a quantization scenario's rec hits
    // (SmartPixelsOutputEmulator) are not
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
  // Per output track, the input (OT) track it was built from; a null Ref marks a
  // track not built from an OT track. Explicit even while the 1:1 contract makes it the identity.
  produces<std::vector<TTTrackRef>>(outputCollectionName_);

  // seedlessRefit sidecar: one product per refit track collection (spec §2), same
  // instance label as the tracks so downstream adapters resolve them together
  // and rely on the 1:1 row-sync invariant (spec §1).
  if (smartPixelsEmulatorMode_ == "seedlessRefit")
    produces<smartpixels::SmartPixelsRefitSidecar>(outputCollectionName_);

  // -----------------------------------------------------------------------------------------------
  // Correctionlib loading
  if( smartPixelsEmulatorMode_ == "correctionlibRegression") {
    auto cSet = correction::CorrectionSet::from_file(smartPixelsCorrectionSet_);
    // Barrel-era stacks: derived with mask character k = TBPX layer k only (no IDk).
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

// DESTRUCTOR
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
    // consumer:angle:region; the window and gate consumers are not implemented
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
  // a quantization scenario: the replay's arm switches of its registry entry (run_scan.build_arm), from the output
  // payload's copy of the registry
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
  // the spec's reference schema plus every update's state in double (v3cmssw/PLAN.md §1 item 16)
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
  // the second-lowest minus the lowest of a window's committing scores (inf with fewer than two)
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
  // Loud-failure guard: truth-required seedlessRefit must never silently degrade to
  // per-track passthrough (stale/mismatched maps or a wrong trackInputMode would
  // otherwise silently break every downstream study).
  if (smartPixelsEmulatorMode_ == "seedlessRefit" && seedlessRefitTracksSeen_ > 0) {
    // KF numerical-guard activation summary (spec §6b). These count the
    // non-physical grazing-crossing pathologies removed by the two guards.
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

// PRODUCE
// void L1SmartPixelsTrackProducer::produce(edm::StreamID, edm::Event& iEvent, const edm::EventSetup& iSetup) const {
void L1SmartPixelsTrackProducer::produce(edm::Event& iEvent, const edm::EventSetup& iSetup) {

  if (!(MyProcess == 13 || MyProcess == 11 || MyProcess == 211 || MyProcess == 6 || MyProcess == 15 ||
        MyProcess == 1)) {
    edm::LogVerbatim("SmartPixelsTrackProducer") << "The specified MyProcess is invalid! Exiting...";
    return;
  }

  // -----------------------------------------------------------------------------------------------
  // retrieve various containers
  // -----------------------------------------------------------------------------------------------

  // L1 tracks
  edm::Handle<TTTrackCollection> TTTrackHandle;
  iEvent.getByToken(ttTrackToken_, TTTrackHandle);

  // L1 stubs
  edm::Handle<edmNew::DetSetVector<TTStub<Ref_Phase2TrackerDigi_> > > TTStubHandle;
  iEvent.getByToken(ttStubToken_, TTStubHandle);

  // MC truth association maps
  edm::Handle<TTClusterAssociationMap<Ref_Phase2TrackerDigi_> > MCTruthTTClusterHandle;
  iEvent.getByToken(ttClusterMCTruthToken_, MCTruthTTClusterHandle);
  edm::Handle<TTStubAssociationMap<Ref_Phase2TrackerDigi_> > MCTruthTTStubHandle;
  iEvent.getByToken(ttStubMCTruthToken_, MCTruthTTStubHandle);
  edm::Handle<TTTrackAssociationMap<Ref_Phase2TrackerDigi_> > MCTruthTTTrackHandle;
  iEvent.getByToken(ttTrackMCTruthToken_, MCTruthTTTrackHandle);

  // tracking particles
  //edm::Handle<std::vector<TrackingParticle> > TrackingParticleHandle;
  //edm::Handle<std::vector<TrackingVertex> > TrackingVertexHandle;
  //iEvent.getByToken(TrackingParticleToken_, TrackingParticleHandle);
  //iEvent.getByToken(TrackingVertexToken_, TrackingVertexHandle);

  // -----------------------------------------------------------------------------------------------
  // more for TTStubs
  edm::ESHandle<TrackerGeometry> tGeomHandle = iSetup.getHandle(getTokenTrackerGeom_);

  edm::ESHandle<TrackerTopology> tTopoHandle = iSetup.getHandle(getTokenTrackerTopo_);

  edm::ESHandle<MagneticField> bFieldHandle = iSetup.getHandle(getTokenBField_);
  float b_field = bFieldHandle.product()->inTesla(GlobalPoint(0, 0, 0)).z();

  edm::ESHandle<hph::Setup> hphHandle = iSetup.getHandle(getTokenHPHSetup_);

  const TrackerTopology* const tTopo = tTopoHandle.product();
  const TrackerGeometry* const theTrackerGeom = tGeomHandle.product();
  const hph::Setup* hphSetup = hphHandle.product();

  // -----------------------------------------------------------------------------------------------
  // seedlessRefit (Tier 2) per-event inputs: real pixel digis + simlinks, SimTrack
  // origin momenta (parent-angle synthesis), shared projector, local RNG engine,
  // and the per-collection refit sidecar (spec §2).
  edm::Handle<SmartPixelsRecHitCollection> drRecHits;
  edm::Handle<SmartPixelsRecHitTruthCollection> drRecHitTruth;
  smartpixels::ParentTpIndexMap drParentTpIdx;
  std::unordered_map<uint32_t, unsigned> drClusterBaseIdx;
  std::array<bool, smartpixels::kMaxSurfaceCode + 1> drActiveSurface{};
  auto sidecar = std::make_unique<smartpixels::SmartPixelsRefitSidecar>();
  smartpixels::v3::EventClusters v3Clusters;
  std::optional<smartpixels::v3::Engine> v3Engine;
  const double v3Kpt = static_cast<double>(MagConstant * b_field) / 100.0;  // pT = kpt / |rInv|, as v2's ptNow
  if (smartPixelsEmulatorMode_ == "seedlessRefit") {
    iEvent.getByToken(smartPixelsRecHitToken_, drRecHits);
    iEvent.getByToken(smartPixelsRecHitTruthToken_, drRecHitTruth);
    edm::Handle<std::vector<TrackingParticle>> drTPs;
    iEvent.getByToken(TrackingParticleToken_, drTPs);
    // (eventId, trackId)-keyed parent momenta: TPs cover signal + pileup
    // parents; the signal-only SimTrack container backstops pruned TPs.
    drParentTpIdx = smartpixels::buildParentTpIndexMap(*drTPs);
    // Base row index of each module in the untruncated cluster nano table, from the
    // SAME helper the table uses. The table refuses to run unless it emits every rec
    // hit, so taking every rec-hit module here (no scope cut) gives its row order.
    drClusterBaseIdx = smartpixels::clusterRowBase(*drRecHits, *tTopo, 4, smartpixels::discScopeMaxDisk("all"));
    // Mask character k switches ILk AND IDk.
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
      // the clusters per geometry module, in cluster-table order, as the nano table writes them; in a
      // quantization scenario without the clusters the sensor does not send (their index is skipped, so the
      // indices still point into the cluster table), with the range flags and the range group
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
      // the angle knob's one source: the rec-hit producer that applied it
      const auto& knob = iEvent.get(angleKnobToken_);
      if (knob.size() != 3 || knob[0] != 1. || knob[1] != 1.)
        throw cms::Exception("SmartPixelsRefitV3") << "the angle knob k != 1 is not ported to the refit's sigma scaling";
      v3Engine.emplace(v3Config_, *v3Payloads_, v3Geo_, v3QuantPayload_.get());
      if (!v3DumpPath_.empty() && !v3Dump_) {
        const auto sid = iEvent.streamID().value();
        v3Dump_ = std::make_unique<std::ofstream>(sid ? v3DumpPath_ + "." + std::to_string(sid) : v3DumpPath_);
      }
    }
    // No RNG here any more. Angle synthesis moved to SmartPixelsRecHitProducer,
    // and its stochastic part is payload-side HashPRNG, deterministic in the
    // cluster inputs. The old local engine existed only for the noise-angle
    // inverse-CDF draw, which now lives (and will be re-derived) upstream.
  }

  // ----------------------------------------------------------------------------------------------
  // loop over L1 stubs
  // ----------------------------------------------------------------------------------------------

  for (auto gd = theTrackerGeom->dets().begin(); gd != theTrackerGeom->dets().end(); gd++) {
    DetId detid = (*gd)->geographicalId();
    if (detid.subdetId() != StripSubdetector::TOB && detid.subdetId() != StripSubdetector::TID)
      continue;
    if (!tTopo->isLower(detid))
      continue;                              // loop on the stacks: choose the lower arbitrarily
    DetId stackDetid = tTopo->stack(detid);  // Stub module detid

    if (TTStubHandle->find(stackDetid) == TTStubHandle->end())
      continue;

    // Get the DetSets of the Clusters
    edmNew::DetSet<TTStub<Ref_Phase2TrackerDigi_> > stubs = (*TTStubHandle)[stackDetid];
    const GeomDetUnit* det0 = theTrackerGeom->idToDetUnit(detid);
    const auto* theGeomDet = dynamic_cast<const PixelGeomDetUnit*>(det0);
    const PixelTopology* topol = dynamic_cast<const PixelTopology*>(&(theGeomDet->specificTopology()));

    // loop over stubs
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
      

      // matched to tracking particle?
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

  
  // ----------------------------------------------------------------------------------------------
  // loop over L1 tracks
  // ----------------------------------------------------------------------------------------------
  if (DebugMode) {
    edm::LogVerbatim("SmartPixelsTrackProducer") << "\n Loop over L1 tracks!";
  }
  unsigned int matched_tracks = 0;
  unsigned int unmatched_tracks = 0;
  //output collection
  auto outputTracks = std::make_unique<TTTrackCollection>();
  int this_l1track = 0;
  TTTrackCollection::const_iterator iterL1Track;
  for (iterL1Track = TTTrackHandle->begin(); iterL1Track != TTTrackHandle->end(); iterL1Track++) {
    edm::Ptr<L1Track > l1track_ptr(TTTrackHandle, this_l1track);
    this_l1track++;

    float tmp_trk_pt = iterL1Track->momentum().perp();
    float tmp_trk_eta = iterL1Track->momentum().eta();
    float tmp_trk_phi = iterL1Track->momentum().phi();
    float tmp_trk_z0 = iterL1Track->z0();  //cm
    float tmp_trk_tanL = iterL1Track->tanL();
    bool usingNewKF = hphSetup->useNewKF();
    if (usingNewKF) {
      // Skip crazy tracks to avoid crash (as NewKF applies no cuts to kill them).
      constexpr float crazy_z0_cut = 30.;  // Cut to kill any crazy tracks found by New KF (which applies no cuts)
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

    // ----------------------------------------------------------------------------------------------
    // loop over stubs on tracks

    //float tmp_trk_bend_chi2 = 0;
    int tmp_trk_dhits = 0;
    int tmp_trk_lhits = 0;

    if (true) {
      // loop over stubs
      for (int is = 0; is < tmp_trk_nstub; is++) {
        //detID of stub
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

      }  //end loop over stubs
    }
    // ----------------------------------------------------------------------------------------------

    int tmp_trk_genuine = 0;
    int tmp_trk_loose = 0;
    int tmp_trk_unknown = 0;
    int tmp_trk_combinatoric = 0;
    int tp_track_match = 0;
    if (MCTruthTTTrackHandle->isUnknown(l1track_ptr)) {
      // Appears that EVERY track is this class, no isLooselyGenuine or isGenuine or isCombinatoric yet seen in SmartPixelsTrackProducer. Is this a bug or the current state of this function everywhere?
      tmp_trk_unknown = 1;
      tp_track_match += (1 << 0);
    }
    // Reserve tp_track_match += (1 << 1) for isFake if this is distinguishable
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

    // ----------------------------------------------------------------------------------------------
    // for studying the fake rate
    // ----------------------------------------------------------------------------------------------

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

      // ----------------------------------------------------------------------------------------------
      // get d0/z0 propagated back to the IP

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
      // ----------------------------------------------------------------------------------------------

      if (DebugMode) {
        edm::LogVerbatim("SmartPixelsTrackProducer") << "TP matched to track has pt = " << my_tp->p4().pt()
                                      << " eta = " << my_tp->momentum().eta() << " phi = " << my_tp->momentum().phi()
                                      << " z0 = " << my_tp->vertex().z() << " pdgid = " << my_tp->pdgId()
                                      << " dxy = " << tmp_matchtp_dxy;
      }
    }


    // ----------------------------------------------------------------------------------------------
    // create new L1Tracks through one of the valid modes
    // ----------------------------------------------------------------------------------------------
    // Need all of https://github.com/cms-sw/cmssw/blob/b043e2f617238b96701cf4ffa10531133d1f3f7c/L1Trigger/TrackFindingTracklet/plugins/L1FPGATrackProducer.cc#L702-L764
    // to be able to create a new L1Track object from the TTTrack object in a completely functional way
    if(smartPixelsEmulatorMode_ == "passthrough") {
      //add the track to the output collection
      outputTracks->push_back(*iterL1Track);
    }
    else if(smartPixelsEmulatorMode_ == "passthroughFloat") {
      //emulate the track
      //create a L1Track object from the TTTrack by using the float value constructor of the L1Track class itself
      L1Track track = L1Track(iterL1Track->rInv(),
                              iterL1Track->phi(),
                              iterL1Track->tanL(),
                              iterL1Track->z0(),
                              iterL1Track->d0(),
                              iterL1Track->chi2XY(), //or chi2XYRed()
                              iterL1Track->chi2Z(), //or chi2ZRed()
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
      // pt consistency
      /*track.setStubPtConsistency(
        StubPtConsistency::getConsistency(track, theTrackerGeom, tTopo, settings_.bfield(), settings_.nHelixPar()));*/ //TOTEST w/ settings
      track.setTrackWordBits();

      // redo track quality?
      /*
      if (trackQuality_) {
        trackQualityModel_->setL1TrackQuality(aTrack);
      }
      // set track word again to set MVA variable from TTTrack into track word
      track.setTrackWordBits();
      */

      //add the track to the output collection
      outputTracks->push_back(track);
    }
    else if(smartPixelsEmulatorMode_ == "passthroughHW") {
      //emulate the track
      //create a L1Track object from the TTTrack by using the hw value constructor of the TrackWord parent class and copying the trackWord private member
      //this type of track might be vulnerable to having the method trackRef.setTrackWordBits() being called on it, which is 
      // supposed to set the trackword from float constructor values; this misses some important member variables though and 
      // will fail, so e.g. GTTInputProducer needs to have the flag "setTrackWordBits" set to false
      //From GTTFileReader.cc
      L1Track track = L1Track(iterL1Track->rInv(),
                              iterL1Track->phi(),
                              iterL1Track->tanL(),
                              iterL1Track->z0(),
                              iterL1Track->d0(),
                              iterL1Track->chi2XY(), //or chi2XYRed()
                              iterL1Track->chi2Z(), //or chi2ZRed()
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
      // pt consistency
      /*track.setStubPtConsistency(
        StubPtConsistency::getConsistency(track, theTrackerGeom, tTopo, settings_.bfield(), settings_.nHelixPar()));*/ //TOTEST w/ settings
      track.setTrackWordBits();

      // different from passthroughFloat we directly reset the trackWord_ member variable
      track.trackWord_ = static_cast<TTTrack_TrackWord::tkword_bs_t>(iterL1Track->getTrackWord());

      // redo track quality?
      /*
      if (trackQuality_) {
        trackQualityModel_->setL1TrackQuality(aTrack);
      }
      // set track word again to set MVA variable from TTTrack into track word
      // Instead of setTrackWordBits(), directly update the track word...
      */

      //add the track to the output collection
      outputTracks->push_back(track);
    }
    else if(smartPixelsEmulatorMode_ == "trackingParticleTruth") {
      // replace the relevant track parameters with the tracking particle truth
      // NOTE: L1 Tracks should be valid only above 2GeV; the spec permits forming tracks below this, but around 1.9GeV there's conversion failures picked up 
      // by GTTInputProducer, so we should avoid altering any such tracks and leave them as-is. Physics wise there should be no impact, only tracks above 2GeV should be used
      if (my_tp.isNull() || (!my_tp.isNull() && my_tp->pt() <= 1.95)) {
        //if no tracking particle is matched to the track, make no changes, i.e. passthroughFloat behavior
        L1Track track = L1Track(iterL1Track->rInv(),
                                iterL1Track->phi(),
                                iterL1Track->tanL(),
                                iterL1Track->z0(),
                                iterL1Track->d0(),
                                iterL1Track->chi2XY(), //or chi2XYRed()
                                iterL1Track->chi2Z(), //or chi2ZRed()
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
        // pt consistency
        /*track.setStubPtConsistency(
          StubPtConsistency::getConsistency(track, theTrackerGeom, tTopo, settings_.bfield(), settings_.nHelixPar()));*/ //TOTEST w/ settings
        track.setTrackWordBits();
        //add the track to the output collection
        outputTracks->push_back(track);
      }
      else {
        // double thePT = std::abs(MagConstant / theRInv_ * aBField / 100.0);  // Rinv is in cm-1
        auto tmp_matchtp_rInv = my_tp->charge() * MagConstant * b_field / (tmp_matchtp_pt * 100.0);
        auto tmp_matchtp_tanL = my_tp->p4().pz() / tmp_matchtp_pt;
        L1Track track = L1Track(tmp_matchtp_rInv,
                                tmp_matchtp_phi,
                                tmp_matchtp_tanL, //TODO: replace
                                tmp_matchtp_z0,
                                tmp_matchtp_d0,
                                iterL1Track->chi2XY(), // Keep from original track?
                                iterL1Track->chi2Z(), // Keep from original track?
                                iterL1Track->trkMVA1(), // Keep from original track?
                                iterL1Track->trkMVA2(), // Keep from original track?
                                iterL1Track->trkMVA3(), // Keep from original track?
                                iterL1Track->hitPattern(), // Keep from original track?
                                iterL1Track->nFitPars(), // Keep from original track?
                                b_field
        );
        track.setPhiSector(iterL1Track->phiSector());
        track.setEtaSector(iterL1Track->etaSector());
        track.setTrackSeedType(iterL1Track->trackSeedType());
        track.setStubRefs(iterL1Track->getStubRefs());
        // pt consistency
        track.setChi2BendRed(
          StubPtConsistency::getConsistency(track, theTrackerGeom, tTopo, b_field, iterL1Track->nFitPars()));
        track.setTrackWordBits();
        //auto oldChi2Bend = iterL1Track->stubPtConsistency();
        //auto newChi2Bend = track.stubPtConsistency();
        //std::cout << "change bendChi2 % " << ((newChi2Bend - oldChi2Bend) / oldChi2Bend) << std::endl;
        /* bchi2 = pd.read_csv("change_bendchi2.txt")
        bchi2 = bchi2.tp_bendch2_minus_oldchi2_dividedby_oldchi2
        np.min(bchi2), np.max(bchi2), np.mean(bchi2), np.std(bchi2)
        (np.float64(-0.945288), np.float64(7.85453), np.float64(0.01088359448426543), np.float64(0.2033839357486676)) */
        //add the track to the output collection
        outputTracks->push_back(track);
        /*
        if (tmp_matchtp_pt > 1.95 && abs(iterL1Track->momentum().perp() - tmp_matchtp_pt)/tmp_matchtp_pt > 0.5)
          std::cout << "track input pt: " << iterL1Track->momentum().perp() << " rInv: " << iterL1Track->rInv() << std::endl
                    << "tp input pt: " << tmp_matchtp_pt << " rInv: " << tmp_matcht_rInv << std::endl
                    << " track output pt: " << track.momentum().perp() << " rInv: " << track.rInv() << std::endl;
        */
      }
    }
    else if(smartPixelsEmulatorMode_ == "correctionlibRegression") {
      if (my_tp.isNull() || (!my_tp.isNull() && my_tp->pt() <= 1.95)) {
        //if no tracking particle is matched to the track, make no changes, i.e. passthroughFloat behavior
        L1Track track = L1Track(iterL1Track->rInv(),
                                iterL1Track->phi(),
                                iterL1Track->tanL(),
                                iterL1Track->z0(),
                                iterL1Track->d0(),
                                iterL1Track->chi2XY(), //or chi2XYRed()
                                iterL1Track->chi2Z(), //or chi2ZRed()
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
        // pt consistency
        /*track.setStubPtConsistency(
          StubPtConsistency::getConsistency(track, theTrackerGeom, tTopo, settings_.bfield(), settings_.nHelixPar()));*/ //TOTEST w/ settings
        track.setTrackWordBits();
        //add the track to the output collection
        outputTracks->push_back(track);
      }
      else {
	// correct the track parameters towards the tracking particle truth level based on the parameterized toy detector
        // double thePT = std::abs(MagConstant / theRInv_ * aBField / 100.0);  // Rinv is in cm-1

        // auto tmp_matchtp_rInv = my_tp->charge() * MagConstant * b_field / (tmp_matchtp_pt * 100.0);
        double iterL1Track_pt = my_tp->charge() * MagConstant * b_field / (iterL1Track->rInv() * 100.0);
        // auto tmp_matchtp_tanL = my_tp->p4().pz() / tmp_matchtp_pt;
        double iterL1Track_eta = std::asinh(iterL1Track->tanL());;

	std::vector<std::variant<int,double,std::string>> inputs = {};
	// inputs.emplace_back(fast_relevant_syst_for_shape_corr.at(hadronFlavour.at(i)));
	// inputs.emplace_back(std::clamp(abs(static_cast<double>(eta.at(i))), 0., eta_max-0.001)); //copy nanoAOD-tools clamping, but give it the proper eta max... eps=1.e-3
	// inputs.emplace_back(std::clamp(static_cast<double>(pt.at(i)), 20.0001, 9999.9999)); //need to parse the corrector to get the true pt bounds...eps=1.e-4
	// inputs.emplace_back(disc.at(i));
	// auto val = cMap->evaluate(inputs);
	inputs.emplace_back(tmp_matchtp_pt);
	inputs.emplace_back(tmp_matchtp_eta);
	inputs.emplace_back(tmp_matchtp_phi);
	inputs.emplace_back(tmp_matchtp_z0);
	inputs.emplace_back(tmp_matchtp_d0);
	inputs.emplace_back(tp_track_match); //encodes the matching flags as bits, 0:isUnknown,1:isLooselyGenuine,2:isGenuine,3:isCombinatoric
	// inputs.emplace_back(iterL1Track->pt());
	inputs.emplace_back(iterL1Track_pt);
	// inputs.emplace_back(iterL1Track->eta());
	inputs.emplace_back(iterL1Track_eta);
	inputs.emplace_back(iterL1Track->phi());
	inputs.emplace_back(iterL1Track->z0());
	inputs.emplace_back(iterL1Track->d0());


	// match the original tp phi
	// auto clib_phi = tmp_matchtp_phi;
	auto clib_phi = tmp_matchtp_phi + cMap_phi->evaluate(inputs);

	// match the original tanL under the assumption that the pt_new / pt_old scaling applies to the pz_new / pz_old, ergo cancelling in tanL calculation
        // double iterL1Track_eta = std::asinh(iterL1Track->tanL()); --> tanL = sinh(eta)
	auto clib_eta = my_tp->p4().eta() + cMap_eta->evaluate(inputs);
	auto clib_tanL = std::sinh(clib_eta);

	// auto tmp_pt = tmp_matchtp_pt; //cMap_pt->evaluate(inputs);
	auto clib_pt = tmp_matchtp_pt + cMap_pt->evaluate(inputs);
	auto clib_rInv = my_tp->charge() * MagConstant * b_field / (clib_pt * 100.0);

	//FIXME: update to dedicated z0 estimate when not using swizzled d0_smear * z0_track_tp_difference
	auto clib_z0 = tmp_matchtp_z0 + cMap_z0->evaluate(inputs);

	// auto tmp_d0 = tmp_matchtp_d0; //cMap_d0->evaluate(inputs);
	auto clib_d0 = tmp_matchtp_d0 + cMap_d0->evaluate(inputs);
	if (iterL1Track->nFitPars() == 4)
	  clib_d0 = 0; // Reset to 0 if we're looking at a 4-parameter track


        L1Track track = L1Track(clib_rInv,
                                clib_phi,
                                clib_tanL,
                                clib_z0,
                                clib_d0,
                                iterL1Track->chi2XY(), // Keep from original track?
                                iterL1Track->chi2Z(), // Keep from original track?
                                iterL1Track->trkMVA1(), // Keep from original track?
                                iterL1Track->trkMVA2(), // Keep from original track?
                                iterL1Track->trkMVA3(), // Keep from original track?
                                iterL1Track->hitPattern(), // Keep from original track?
                                iterL1Track->nFitPars(), // Keep from original track for sure
                                b_field
        );
        track.setPhiSector(iterL1Track->phiSector());
        track.setEtaSector(iterL1Track->etaSector());
        track.setTrackSeedType(iterL1Track->trackSeedType());
        track.setStubRefs(iterL1Track->getStubRefs());
        // pt consistency
        track.setChi2BendRed(
			     StubPtConsistency::getConsistency(track, theTrackerGeom, tTopo, b_field, iterL1Track->nFitPars()));
        track.setTrackWordBits();
        //auto oldChi2Bend = iterL1Track->stubPtConsistency();
        //auto newChi2Bend = track.stubPtConsistency();
        //std::cout << "change bendChi2 % " << ((newChi2Bend - oldChi2Bend) / oldChi2Bend) << std::endl;
        /* bchi2 = pd.read_csv("change_bendchi2.txt")
        bchi2 = bchi2.tp_bendch2_minus_oldchi2_dividedby_oldchi2
        np.min(bchi2), np.max(bchi2), np.mean(bchi2), np.std(bchi2)
        (np.float64(-0.945288), np.float64(7.85453), np.float64(0.01088359448426543), np.float64(0.2033839357486676)) */
        //add the track to the output collection
        outputTracks->push_back(track);
        /*
        if (tmp_matchtp_pt > 1.95 && abs(iterL1Track->momentum().perp() - tmp_matchtp_pt)/tmp_matchtp_pt > 0.5)
          std::cout << "track input pt: " << iterL1Track->momentum().perp() << " rInv: " << iterL1Track->rInv() << std::endl
                    << "tp input pt: " << tmp_matchtp_pt << " rInv: " << tmp_matcht_rInv << std::endl
                    << " track output pt: " << track.momentum().perp() << " rInv: " << track.rInv() << std::endl;
        */

	//DEBUG prints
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
		    // << " clib_pt=" << cMap_pt->evaluate(inputs) << " clib_rInv=" <<  my_tp->charge() * MagConstant * b_field / (cMap_pt->evaluate(inputs) * 100.0)
		    // << " clib_phi=" << cMap_phi->evaluate(inputs)
		    // << " clib_d0" << cMap_d0->evaluate(inputs)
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
	} // end debug logging
      }
    } // end correctionlibRegression path
    else if(smartPixelsEmulatorMode_ == "seedlessRefit") {
      // ------------------------------------------------------------------------------------------
      // Tier-2 interim refit: project the OT track into BPIX, window-collect the
      // REAL pixel digis, classify each via PixelDigiSimLink, synthesize angle
      // measurements (parent-truth incidence ⊕ PixelAV response payload), then
      // Kalman-update the OT track helix, starting from its own covariance.
      // Exactly one output track per input track (refit or passthrough fallback).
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
      // The OT track's TTTrackAssociator TP: the reference for selHitClass.
      const int drOTTpKey = my_tp.isNull() ? -1 : drTpKey(*my_tp);
      // Owners (dominant-TP keys, -1 none) of the IT clusters the refit accepts.
      std::vector<int> drAcceptedTpKeys;

      // ---- sidecar accumulators (spec §2): one hitInfo entry per valid layer
      // crossing attempted (whether or not a hit is accepted), one trackInfo
      // entry per track. Filled below and appended to the sidecar under the 1:1
      // invariant. layerHitMask (bits 0-3 IL1-IL4, 4-7 ID1-ID4) feeds the compact word.
      std::vector<smartpixels::SmartPixelsRefitHitInfo> drHitInfo;
      smartpixels::SmartPixelsRefitTrackInfo drTrackInfo;
      uint8_t drLayerHitMask = 0;
      unsigned drMaxWindowMult = 0;
      bool drAnyWindowTruncated = false;
      // Refit-BDT sum-of-squared-pull accumulators (spec §6a features 5-8),
      // summed over all applied scalar updates across the track's crossings.
      double drSumPullX2 = 0., drSumPullY2 = 0., drSumPullAlpha2 = 0., drSumPullBeta2 = 0.;

      // ---- OT track state (INVR, PHI0, TANL, Z0, D0) and covariance ----
      ROOT::Math::SVector<double, 5> a;
      a[0] = iterL1Track->rInv();
      a[1] = iterL1Track->momentum().phi();
      a[2] = iterL1Track->tanL();
      a[3] = iterL1Track->z0();
      a[4] = (seedlessRefitOTNPar_ == 5 && iterL1Track->nFitPars() == 5) ? tmp_trk_d0 : 0.0;
      // OT track snapshot for the refit-BDT parameter deltas (spec §6a features 11-15).
      const ROOT::Math::SVector<double, 5> aOT = a;

      // The starting covariance is ALWAYS the OT fit's own helixCovMat. There is no
      // parametrized alternative: a fixed diagonal is not the OT fit's
      // uncertainty, it silently substitutes for a missing one, and every
      // measurement that depends on the OT covariance (window sizing, pull widths,
      // layer ordering, the MS term) is meaningless under it.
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
          // Schema-evolved old-layout file tracks carry a default (all-zero)
          // covariance; refitting from a singular one would be garbage. Fall
          // back to passthrough for this track and count it — endStream throws
          // if EVERY track looked like this (wrong trackInputMode).
          otCovOK = false;
          ++seedlessRefitZeroCovTracks_;
        }
      }
      // 4-par OT tracks carry no d0 information: weak prior so the IT hits determine d0.
      if (seedlessRefitOTNPar_ == 4 || !(C(4, 4) > 0.))
        C(4, 4) = std::max(C(4, 4), 0.25);  // (0.5 cm)^2

      // OT covariance snapshot, taken AFTER the weak-d0 prior so it is the
      // covariance the fit actually starts from. C is destroyed in place by the
      // updates (C -= K v^T) and never restored, so anything that needs the
      // starting uncertainty -- the single-shot projection cone here, and the
      // shift/log-det diagnostics to come -- must keep its own copy.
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

      // OT projection + its cone, from the UNMODIFIED OT track helix, onto the crossing's module (both refit
      // versions). Recomputed per crossing rather than cached because crossLayer resolves the module from the
      // helix, and the OT track may cross a DIFFERENT module than the updated state does -- silently comparing
      // across modules would corrupt every band count derived from it.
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
        // Cone sigma: sqrt(diag(H C_OT H^T)) with H the numerical Jacobian of (localx, localy) at the OT track
        // state. Same one-sided-difference scheme and same same-module guard as the v2 update Jacobian.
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
      // Last surface that actually constrained the state (its index in drPath), and its
      // radius: the process-noise lever arm is measured from there, not from the previous
      // loop iteration (surfaces can be skipped, inactive, or yield no hit).
      int drPrevPath = -1;
      double drPrevLayerR = -1.;

      // The IT surfaces in PATH ORDER along the OT track (transverse arc length from the
      // POCA): every TBPX layer, and each disc in scope whose plane the OT helix meets within
      // the disc's radial extent. A layer the OT helix does not reach keeps its radial place
      // (inside |d0|: first; beyond the turning radius: last), since the updated state may
      // reach it. For a track that meets no disc this is L1..L4, the barrel-only order.
      // nTraversed counts the surfaces up to and including this one that the scattering
      // material between two constraints is charged for: a surface counts when the OT helix
      // meets it within its module extent (barrel |z|, disc radius; widened by
      // kTraversedMargin), so a layer inside |d0|, beyond the turning radius or passed beyond
      // the barrel's ends (between the discs, at |eta| > ~1.7) is not charged.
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
        // seedlessRefit v3: the engine on the OT track's own helix and covariance in the nano's
        // conventions (phi(), d0()), as the replay reads them. The engine never sees truth; the
        // TRUTH-ONLY labels below only describe its choices in the sidecar.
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
            // TRUTH-ONLY labels of the chosen cluster (the parallel truth collection, index-aligned)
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
        // Visit order per seedlessRefitLayerOrder_ along drPath. Sidecar hitInfo records are
        // pushed in VISIT order, so their sequence documents how the fit actually
        // proceeded; every consumer selects on hitInfo.layer, never on position.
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

          // ---- MULTIPLE-SCATTERING PROCESS NOISE -------------------------------
          // Inflate C for the material traversed since the last constraint, BEFORE
          // projecting, so it is visible to both S = H C H^T + sigma^2 and the gain.
          //
          // WHY IT IS NEEDED. C is filled from the OT track, shrunk by every update
          // (C -= K v^T) and never grows: there is no propagation step at all,
          // because the state IS the 5 helix parameters and "propagating" is
          // crossLayer re-evaluating the same helix at another radius. The measured
          // consequence is that correct-hit pull widths follow VISIT ORDER, not layer
          // identity -- the first-visited layer sits at ~1.0 because it is projected
          // with the honest OT covariance, and everything after it degrades (4.1,
          // 5.4, 7.8 under the old inside-out order).
          //
          // MATERIAL IS KEYED TO GEOMETRY, NOT TO MEASUREMENTS. The particle scatters
          // in every surface it crosses, including uninstrumented ones and ones that
          // happened to yield no hit, so the budget is accrued over the surfaces
          // TRAVERSED between the two constraint points rather than per update. A disc
          // is charged the same theta0 as a layer (see the disc note below).
          //
          // STRUCTURE FROM PHYSICS, SCALE FROM DATA. A kink of projected SPACE angle
          // theta at radius r_s leaves the momentum magnitude alone, so rInv is
          // untouched; it rotates the direction and shifts the impact parameters that
          // keep the trajectory passing through r_s. In TTTrack's own conventions
          // (POCA = (d0 sin phi0, -d0 cos phi0), so d0 = x0 sin phi0 - y0 cos phi0):
          //     azimuthal:    d(phi0) = theta sec(lam),     d(d0) = +r_s * d(phi0)
          //     dip:          d(tanL) = theta sec^2(lam),   d(z0) = -r_s * d(tanL)
          // (the transverse momentum is p cos(lam), so an azimuthal kink theta turns
          // phi by theta / cos(lam); d(tanL) = sec^2 d(lam)). Q = theta^2 (J_T J_T^T +
          // J_L J_L^T), rank 2, with theta = multScattTerm / p per traversed surface.
          // The kink Jacobian depends only on the transverse radius r_s of the kink point
          // (d(d0) = r_s d(phi0), d(z0) = -s d(tanL) with s ~ r_s), so it holds unchanged
          // for a kink on a disc. DISCS: one theta0 per disc as per layer. The layer term
          // has no incidence (path-length) factor, and the disc keeps that convention. Not
          // tuned for discs: the reconstruction geometry gives a TFPX module 1.34% X0 at
          // normal incidence against 1.48-1.85% for the TBPX layers.
          // multScattTerm keeps TMTT's KalmanMultiScattTerm value (0.00075 rad*GeV):
          // TMTT uses it as the TRANSVERSE deflection per pT, and multScattTerm / p *
          // sec(lam) is exactly that, so the azimuthal term is unchanged in magnitude.
          // Applied to the STATE covariance rather than by inflating the measurement
          // error, so the emitted outCov stays honest for downstream vertexing and
          // tagging.
          //
          // HISTORY (2026-09-23): the first version (f629627) had d(d0) = -r_s theta,
          // which is the reco::TrackBase::dxy convention (dxy = -d0 here): it moved the
          // crossing AT the kink by a median 33 um and inflated the lever arm to
          // ~(r + r_s). It also used theta = multScattTerm / pT with d(tanL) = theta
          // sec^2, overstating the dip term by sec(lam).
          if (seedlessRefitApplyProcessNoise_ && nUpdates > 0 && drPrevLayerR > 0.) {
            const double ptNow = std::abs(MagConstant * b_field / (a[0] * 100.0));
            const int nCross = std::max(1, std::abs(drPath[ip].nTraversed - drPath[drPrevPath].nTraversed));
            if (ptNow > 1e-3) {
              const double sec2 = 1.0 + a[2] * a[2];
              const double sec = std::sqrt(sec2);
              const double pNow = ptNow * sec;
              const double theta0 = seedlessRefitMultScattTerm_ / pNow;  // projected space angle
              const double var = theta0 * theta0 * static_cast<double>(nCross);
              const double rs = drPrevLayerR;  // kink sits at the material, i.e. the
                                               // last surface crossed, giving the lever
                                               // arm to the surface now being predicted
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
            // Predicted-angle clamp (spec §6b hygiene) or genuine off-acceptance.
            // Count the clamp activations for the endStream report (attribute a
            // rejected crossing to the clamp when the unclamped projection WOULD have
            // been valid but exceeded the predicted-angle bound).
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

          // A valid crossing was attempted: start its sidecar record now (spec §2 -
          // one hitInfo entry per valid crossing, whether or not a hit is accepted).
          smartpixels::SmartPixelsRefitHitInfo hi;
          hi.layer = static_cast<uint8_t>(surface);
          hi.detId = cx.detId;
          // Running projection: cx IS the current state's crossing, so this is free.
          hi.projLocalX = static_cast<float>(cx.local.x());
          hi.projLocalY = static_cast<float>(cx.local.y());
          hi.projCotAlpha = static_cast<float>(cx.cotAlpha);
          hi.projCotBeta = static_cast<float>(cx.cotBeta);
          fillOTProjection(hi, surface, cx.detId);

          // ---- linearized measurement model h(a) = (localx, localy, cotAlpha, cotBeta) ----
          // Numerical Jacobian against the SAME shared projector (consistency by
          // construction). One-sided differences; if a perturbation falls off the
          // nominal module, try the other side; else the column stays zero
          // (parameter locally unobservable).
          //
          // COMPUTED HERE, ABOVE THE WINDOW COLLECT, rather than after the hit is
          // chosen. H is a property of the CROSSING -- state, layer, module -- and has
          // no dependence on which cluster wins, so its old position was incidental.
          // Hoisting it is what lets projSig* below be recorded on the ~10% of
          // crossings whose window comes up empty and which `continue` out before any
          // update. Those are precisely the SPARSE crossings, so measuring the cone
          // only where a hit exists would bias occupancy HIGH -- the direction that
          // flatters the combinatorics answer.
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
          // jacobianMaxAbs (spec §6b): any Jacobian entry above the bound (or
          // non-finite) makes that PARAMETER column locally unobservable -- zero it
          // exactly like the same-module guard above. Physical |H| stays <~200 on the
          // PU study; near-grazing crossings blow a column up (observed to ~900) or
          // yield NaN/Inf. Column-zeroing keeps the update well-posed for the other
          // parameters. FPGA-fidelity handle: finite-precision hardware bounds |H|.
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

          // Running projected track uncertainty at this crossing, sqrt(H C H^T), taken
          // BEFORE any update on this layer but AFTER the multiple-scattering Q has
          // been added. Identical construction to projOTSig* above except that it
          // uses the CURRENT covariance instead of COT, so the two together bracket
          // exactly what the refit buys: naive OT cone vs outsideIn refit-order cone.
          // Track-only, with no cluster CPE term, matching projOTSig* semantics --
          // any consumer comparing against a cluster must add the cluster error itself.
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

          // ---- window-collect + classify CLUSTERS (readout order, FPGA truncation) ----
          // One candidate per reconstructed cluster, not per fired pixel: a pixel is
          // not a measurement, and one inclined particle fires several of them. The
          // position and its uncertainty come from the pixel CPE (Lorentz- and
          // angle-corrected, template errors), which is both the honest "what the
          // sensor produced" and the fix for the pitch/sqrt(12) error model.
          struct HitCand {
            double x = 0., y = 0.;
            double ex = 0., ey = 0.;          // reco position uncertainty from the CPE
            uint8_t sizeX = 0, sizeY = 0;     // cluster extent in pixels
            double charge = 0.;               // cluster charge [ADC]
            double cotA = -999., cotB = -999.;
            double sigA = 0., sigB = 0.;
            bool hasA = false, hasB = false;  // per-angle validity (a real payload may be alpha-only)
            double sel = 0.;
            int8_t cls = 2;                   // dominant-contributor class: 0 sameTP, 1 otherTP, 2 noise
            double chargeFrac = -999.;        // dominant contributor's share of the charge (truth-only)
            bool merged = false;              // a second TP contributes > clusterMergeFrac
            double parCotA = -999., parCotB = -999.;  // parent local angles (truth-only)
            int32_t clusterIdx = -1;          // row in the untruncated cluster nano table
            int tpKey = -1;                   // dominant contributor's TP key (truth-only)
          };
          std::vector<HitCand> cands;
          bool windowTruncated = false;
          // Candidates come from SmartPixelsRecHits: CPE position + error AND the
          // SENSOR ANGLE ESTIMATE, produced once upstream by
          // SmartPixelsRecHitProducer. The synthesis used to be inlined here, four
          // loops deep on a function-local struct, which made it unreusable and left
          // the truth-angle derivation duplicated in the payload analyzer with
          // nothing enforcing agreement. Truth for the selHitClass label comes from
          // the parallel truth collection, index-aligned by construction.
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
                windowTruncated = true;  // combinatorics truncation in readout order (hardware-like)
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

              // Sensor angle estimate. The grazing cap is applied HERE: the emu source
              // reports every angle (a value-dependent validity flag would tell class C
              // from class T), and for the payload source, which already clears
              // hasAlpha/hasBeta beyond the same bound upstream, this is a no-op.
              cand.cotA = rh.cotAlpha();
              cand.cotB = rh.cotBeta();
              cand.sigA = rh.sigAlpha();
              cand.sigB = rh.sigBeta();
              cand.hasA = rh.hasAlpha() && std::abs(cand.cotA) <= seedlessRefitMeasAngleMaxAbs_;
              cand.hasB = rh.hasBeta() && std::abs(cand.cotB) <= seedlessRefitMeasAngleMaxAbs_;
              seedlessRefitClampedMeasAngles_ += (rh.hasAlpha() && !cand.hasA) + (rh.hasBeta() && !cand.hasB);

              // TRUTH-ONLY class, by TrackingParticle IDENTITY rather than SimTrack
              // id: a TP owns several g4Tracks. 2 = no TP at all (noise-like).
              cand.tpKey = tr.hasTp() ? static_cast<int>(tr.dominantTp().key()) : -1;
              cand.cls = !tr.hasTp() ? int8_t(2) : (cand.tpKey == drOTTpKey ? int8_t(0) : int8_t(1));

              // Selection chi2 against the prediction (position always; angles when enabled+valid).
              // Per-hit CPE uncertainties, not a per-module pitch/sqrt(12) constant:
              // the selection metric is now the same quantity the KF divides by.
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

          // Crossing-level occupancy (post-truncation) recorded on the hit info.
          hi.windowMult = static_cast<uint16_t>(cands.size());
          if (windowTruncated) {
            hi.flags |= smartpixels::hitflag::kWindowTruncated;
            drAnyWindowTruncated = true;
          }
          drMaxWindowMult = std::max<unsigned>(drMaxWindowMult, cands.size());
          ++drTrackInfo.nCrossings;

          if (cands.empty()) {
            // Valid crossing, no hit: sidecar record kept (selected-hit fields stay
            // at their -999.f / class -1 sentinels), no KF update.
            drHitInfo.push_back(hi);
            continue;
          }
          const auto bestIt = std::min_element(
              cands.begin(), cands.end(), [](const HitCand& p, const HitCand& q) { return p.sel < q.sel; });
          const HitCand& best = *bestIt;
          // selChi2Margin (spec §2): runner-up minus best selection chi2 (>=0),
          // a hardware-plausible measure of how unambiguous the hit choice was.
          // Sentinel -999.f when the window held fewer than 2 candidates (no runner-up).
          double drSelChi2Margin = -999.;
          if (cands.size() >= 2) {
            double runnerUp = std::numeric_limits<double>::infinity();
            for (auto it = cands.begin(); it != cands.end(); ++it)
              if (it != bestIt && it->sel < runnerUp)
                runnerUp = it->sel;
            drSelChi2Margin = runnerUp - best.sel;  // >= 0 by construction
          }

          // ---- sequential scalar Kalman updates (diagonal R; FPGA-friendly form) ----
          // Per-scalar pull (r/sqrt(S), computed BEFORE the state update) and chi2
          // increment (r^2/S), captured for the sidecar. k: 0=x 1=y 2=alpha 3=beta.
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
            // chi2UpdateGate (spec §6b): a scalar update whose r^2/S exceeds the gate
            // is a numerical pathology (near-grazing crossing -> non-physical predicted
            // angle and/or blown-up Jacobian column, innovation up to ~1e3 cot-units).
            // Skip it ENTIRELY: no state/covariance change, no chi2 contribution, pull
            // stays sentinel. This is a numerical-pathology gate, NOT an outlier/quality
            // gate -- physical wrong-hit contamination (r^2/S <= ~2e6 on the PU study) is
            // the BDT's signal and is left untouched. The hit still counts as accepted.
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

          // ---- fill the accepted-hit sidecar record (spec §2) ----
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
          // Refit-BDT sum-of-squared-pull features (spec §6a features 5-8).
          if (applied[0]) drSumPullX2 += pull[0] * pull[0];
          if (applied[1]) drSumPullY2 += pull[1] * pull[1];
          if (applied[2]) drSumPullAlpha2 += pull[2] * pull[2];
          if (applied[3]) drSumPullBeta2 += pull[3] * pull[3];
          // Per-dimension chi2 increments (spec §2); a non-applied update contributes 0.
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

          // Compact-word layer bitmask + per-track chi2 totals (spec §2/§3).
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
        }  // surface loop
      }

      // TRUTH-ONLY match: the TP owning a strict majority (> 50%) of the output track's weight,
      // each OT stub cluster 1/2 point (a stub = 1 point) and each accepted IT cluster 1 point
      // (IT clusters only when the refit is kept). A cluster's owner is its dominant contributor
      // (OT: TTClusterAssociationMap, dominantTrackingParticle; IT: charge); ownerless clusters
      // count in the denominator. Weights are counted in half points to stay integral.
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
        // 1:1 passthrough fallback (exact copy, original covariance included).
        // Sidecar: status bit0 unset, EMPTY hitInfo, zeros elsewhere (spec §2).
        outputTracks->push_back(*iterL1Track);
        smartpixels::SmartPixelsRefitTrackInfo pt;  // all zero / status bit0 unset
        if (otCovOK)
          pt.status |= smartpixels::trackstatus::kOTCovOK;
        // the producer version and the disc-going flag describe the collection, refit or not
        pt.refitVersion = drTrackInfo.refitVersion;
        pt.status |= drTrackInfo.status & smartpixels::trackstatus::kDiscGoing;
        pt.chi2IncXTot = 0.f;
        pt.chi2IncYTot = 0.f;
        pt.chi2IncAlphaTot = 0.f;
        pt.chi2IncBetaTot = 0.f;
        drSetMajorityMatch(pt, {});
        sidecar->trackInfo.push_back(pt);
        sidecar->hitInfo.emplace_back();  // empty per spec
      } else {
        L1Track::CovMat outCov;
        for (int i = 0; i < 5; ++i)
          for (int j = 0; j <= i; ++j)
            outCov(i, j) = static_cast<float>(C(i, j));

        // Refit-quality BDT score (spec §6a). When a model is loaded, assemble
        // REFIT_BDT_FEATURES v0 (17 ordered features, all in-flight/full-fidelity)
        // and evaluate; the score REPLACES the trkMVA1 ctor slot on this refit
        // track. Empty model -> keep the input track's trkMVA1 (current behavior).
        // Passthrough tracks are never scored (handled in the fallback branch).
        double refitTrkMVA1 = iterL1Track->trkMVA1();
        if (seedlessRefitBdt_) {
          // Features 9/10 are the r-phi (X+Alpha) and r-z (Y+Beta) combinations.
          const auto posOr0 = [](float v) { return (v < -900.f) ? 0. : static_cast<double>(v); };
          const double chi2RPhiTot = posOr0(drTrackInfo.chi2IncXTot) + posOr0(drTrackInfo.chi2IncAlphaTot);
          const double chi2RZTot = posOr0(drTrackInfo.chi2IncYTot) + posOr0(drTrackInfo.chi2IncBetaTot);
          std::vector<float> feats = {
              static_cast<float>(drTrackInfo.nCrossings),               // 0
              static_cast<float>(nAcceptedHits),                        // 1
              static_cast<float>(drLayerHitMask),                       // 2
              static_cast<float>(drMaxWindowMult),                      // 3
              static_cast<float>(drAnyWindowTruncated ? 1 : 0),         // 4
              static_cast<float>(drSumPullX2),                          // 5
              static_cast<float>(drSumPullY2),                          // 6
              static_cast<float>(drSumPullAlpha2),                      // 7
              static_cast<float>(drSumPullBeta2),                       // 8
              static_cast<float>(chi2RPhiTot),                          // 9
              static_cast<float>(chi2RZTot),                            // 10
              static_cast<float>(a[0] - aOT[0]),                      // 11 dRinv
              static_cast<float>(a[1] - aOT[1]),                      // 12 dPhi
              static_cast<float>(a[2] - aOT[2]),                      // 13 dTanl
              static_cast<float>(a[3] - aOT[3]),                      // 14 dZ0
              static_cast<float>(a[4] - aOT[4]),                      // 15 dD0
              static_cast<float>(iterL1Track->trkMVA1())};              // 16 seedTrkMVA1
          // v1 (spec §6a v1): append the INPUT track's classic-7 TrackQuality hw
          // features (indices 17-23), decoded bit-exactly as trkquality.py does
          // on the raw nano hw columns (getXxxBits() -> two's-complement / raw
          // bin index; nStubs = getStubRefs().size(); nlaymiss over hitPattern()).
          if (seedlessRefitBdtNFeatures_ == kRefitBdtNFeaturesV1) {
            feats.push_back(static_cast<float>(twosComplement(iterL1Track->getTanlBits(), 16)));   // 17 tanl
            feats.push_back(static_cast<float>(twosComplement(iterL1Track->getZ0Bits(), 12)));     // 18 z0_scaled
            feats.push_back(static_cast<float>(iterL1Track->getBendChi2Bits()));                   // 19 bendchi2_bin
            feats.push_back(static_cast<float>(iterL1Track->getStubRefs().size()));                // 20 nstub
            feats.push_back(static_cast<float>(nlaymissInterior(iterL1Track->hitPattern(), 7)));   // 21 nlaymiss_interior
            feats.push_back(static_cast<float>(iterL1Track->getChi2RPhiBits()));                   // 22 chi2rphi_bin
            feats.push_back(static_cast<float>(iterL1Track->getChi2RZBits()));                     // 23 chi2rz_bin
          }
          refitTrkMVA1 = seedlessRefitBdt_->decision_function(feats).at(0);
        }

        // nFitPars kept from the input; the refit d0/covariance live in the
        // float members either way (trackword packs d0 only for nPar=5).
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

        // Finalize the per-track sidecar record (spec §2).
        drTrackInfo.status |= smartpixels::trackstatus::kRefitPerformed;
        drTrackInfo.status |= smartpixels::trackstatus::kOTCovOK;
        if (drAnyWindowTruncated)
          drTrackInfo.status |= smartpixels::trackstatus::kAnyWindowTruncated;
        drTrackInfo.nAcceptedHits = static_cast<uint8_t>(nAcceptedHits);
        drTrackInfo.nKFUpdates = static_cast<uint8_t>(nUpdates);
        drTrackInfo.layerHitMask = drLayerHitMask;  // popcount == nAcceptedHits (spec §2)
        drTrackInfo.maxWindowMult = static_cast<uint16_t>(drMaxWindowMult);

        // chi2 of the ACCEPTED IT hits against OT track vs refit parameters. The OT
        // side reuses the stored projOT* (same crossing, same module, already
        // module-matched); the refit side re-projects the final helix and requires
        // the SAME module, so a hit whose module moved under the refit is skipped
        // rather than compared across frames.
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

        // shiftChi2 and logDetRatio from the OT vs final covariance.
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
    } // end seedlessRefit path

    // Summary info for track changes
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
	// std::cout << "Skipping matched track resolution for pt below threshold: pt=" << my_tp->pt() << " eta=" << my_tp->eta() << std::endl;
      }
    } // end if (
  }  //end track loop
  //DEBUG
  if (DebugMode && (long unsigned int)this_l1track != outputTracks->size()){
    edm::LogVerbatim("SmartPixelsTrackProducer") << "(L1SmartPixelsTrackProducer.cc) Mismatch!!\n\tthis_l1track counter = " << this_l1track << std::endl
						 << "\n\toutputTracks->size() = " << outputTracks->size() << std::endl;
  
  //DEBUG
    edm::LogVerbatim("SmartPixelsTrackProducer") << "(L1SmartPixelsTrackProducer.cc) Event unmatched_tracks: " << unmatched_tracks << " matched_tracks: " << matched_tracks << std::endl;
  }
  // 1:1 output-sync invariant (spec §1): exactly one output track per input
  // track, and (in seedlessRefit) sidecar sizes equal to the track count. This
  // contract is what keeps every externally-synced collection (PF/Puppi track
  // refs, DispVertex indices, the truth table) valid row-wise. Fail LOUDLY.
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
}  // end of produce()

// FILLDESCRIPTIONS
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
  desc.add<std::string>("smartPixelsActiveLayers", "0000")->setComment("Active SmartPixels surfaces: character k switches barrel layer ILk AND disc IDk, '0000' is none active, '1111' is all active, '0110' has IL2+IL3 and ID2+ID3 active. seedlessRefit skips inactive surfaces");
  desc.add<edm::FileInPath>("smartPixelsCorrectionSet")->setComment("Name of json file containing the correctionlib set used for smartPixelsEmulatorMode (correctionlibRegression | correctionlibTPToySmear )");
  // --- seedlessRefit (Tier 2) ---
  desc.add<std::vector<double>>("seedlessRefitWindowRPhi", std::vector<double>{0.05, 0.17, 0.5, 0.9})
      ->setComment("per-layer r-phi search-window half-widths [cm] (TBPX L1-L4; ~q68 of the 2-5 GeV extrapolation spread)");
  desc.add<std::vector<double>>("seedlessRefitWindowZ", std::vector<double>{0.45, 0.35, 0.25, 0.2})
      ->setComment("per-layer z search-window half-widths [cm] (TBPX L1-L4)");
  desc.add<std::vector<double>>("seedlessRefitWindowDiscRPhi", std::vector<double>{0.2, 0.2, 0.2, 0.2})
      ->setComment("per-disc r-phi (module-local x) search-window half-widths [cm] (ID1-ID4)");
  desc.add<std::vector<double>>("seedlessRefitWindowDiscR", std::vector<double>{0.3, 0.3, 0.3, 0.3})
      ->setComment("per-disc radial (module-local y) search-window half-widths [cm] (ID1-ID4)");
  desc.add<std::string>("seedlessRefitDiscScope", "sp")
      ->setComment("discs the refit visits, as the rec-hit discScope: none (barrel only) | sp (ID1-ID4); "
                   "tfpx/all visit ID1-ID4 too (TFPX 5-8 and TEPX are not SmartPixels surfaces)");
  desc.add<int>("seedlessRefitMinHits", 1)->setComment("min attached IT hits to emit a refit track (else passthrough copy)");
  desc.add<std::string>("seedlessRefitUseAngles", "alphaBeta")
      ->setComment("which synthesized angles enter the refit: none | alpha | alphaBeta (alphaBeta = the intended "
                   "production setting; none/alpha are ablations)");
  desc.add<int>("seedlessRefitMaxHitsPerWindow", 8)
      ->setComment("combinatorics truncation: max in-window CLUSTERS kept per layer (readout order). This is a "
                   "LATENCY model of the match stage, not a fidelity knob: every surviving candidate costs time "
                   "in the ~1 us refit budget.");
  desc.add<double>("seedlessRefitClusterMergeFrac", 0.1)
      ->setComment("TRUTH-ONLY diagnostic: runner-up charge share above which a cluster is flagged merged "
                   "(hitflag::kClusterMerged). Such a cluster has a biased position and an ill-defined angle.");
  desc.add<int>("seedlessRefitMaxKFUpdates", 8)->setComment("max Kalman surface updates applied (8 = every IT surface)");
  desc.add<std::string>("seedlessRefitGainMode", "full")->setComment("full (exact gains) | lut (RESERVED table-driven placeholder)");
  desc.add<double>("seedlessRefitJacobianMaxAbs", 1.0e4)
      ->setComment("FPGA-fidelity KF guard: any |H[k][j]| above this bound (or non-finite) zeroes that "
                   "Jacobian column (parameter locally unobservable). Physical |H|<~200 on the PU study; "
                   "1e4 leaves the physical+fake bulk untouched and only bounds grazing-crossing divergence.");
  desc.add<double>("seedlessRefitChi2UpdateGate", 2.0e6)
      ->setComment("FPGA-fidelity KF guard: a scalar update with r^2/S above this gate is skipped entirely "
                   "(no state/cov change, no chi2 contribution, pull sentinel; the hit still counts as accepted). "
                   "Numerical-pathology gate ONLY - the physical wrong-hit-contamination ceiling is ~1.9e6, so "
                   "2e6 removes only the non-physical tail (up to ~1e10) and does NOT gate genuine wrong hits. "
                   "Backstop to the grazing-angle clamps.");
  desc.add<double>("seedlessRefitMeasAngleMaxAbs", 12.0)
      ->setComment("LOAD-BEARING grazing clamp (spec §6b): a measured |cotAlpha|/|cotBeta| above this bound "
                   "is not used by the refit (THAT ANGLE only: no selection term, no update, no chi2; the hit "
                   "keeps its position; the sidecar hasAlpha/hasBeta record the use). Applied here because the "
                   "emu source reports every angle; a no-op for the payload source, whose rec hits already clear "
                   "hasAlpha/hasBeta beyond the same bound. Default 12 preserves the O(1-6) wrong-hit signal.");
  desc.add<double>("seedlessRefitPredAngleMaxAbs", 12.0)
      ->setComment("secondary hygiene grazing clamp (spec §6b): a predicted crossing |cotAlpha|/|cotBeta| "
                   "above this bound invalidates the crossing at the projector (no window, no sidecar record). "
                   "Rejects the ~18 non-physical predicted crossings (up to |cotAlpha| 51.8); NOT the gate driver.");
  desc.add<bool>("seedlessRefitApplyProcessNoise", true)
      ->setComment("inflate the state covariance for multiple scattering between constraint "
                   "points. Without it C never grows and correct-hit pulls follow VISIT ORDER "
                   "rather than layer identity (first-visited ~1.0, later layers 4-8).");
  desc.add<double>("seedlessRefitMultScattTerm", 0.00075)
      ->setComment("projected multiple-scattering angle per traversed layer = term / pT [rad*GeV]. "
                   "TMTT's KalmanMultiScattTerm convention and default value, but applied to the "
                   "STATE covariance rather than by inflating the measurement error, so the "
                   "emitted outCov is honest for downstream vertexing and tagging.");
  desc.add<bool>("seedlessRefitStoreOTProjection", true)
      ->setComment("store projOTLocalX/Y, projOTSigX/Y and projOTCotAlpha/Beta per crossing: "
                   "the UNMODIFIED OT track projection and its covariance-derived cone. Costs one "
                   "extra crossLayer plus a 5-point Jacobian per crossing. Needed by the "
                   "combinatorics study; disable for timing measurements.");
  desc.add<std::string>("seedlessRefitLayerOrder", "outsideIn")
      ->setComment("IT layer visit order for the Kalman loop: outsideIn (L4->L1, default) | insideOut (L1->L4). "
                   "The OT track is an OT-only fit, so the projection to a layer carries the unmodelled multiple "
                   "scattering accumulated between that layer and the innermost OT layer, which grows inward. "
                   "outsideIn commits the first update - the one that collapses the covariance - on the "
                   "least-extrapolated projection. insideOut instead takes the tightest r-phi window first. "
                   "Affects hit selection and the refit result, NOT the set of layers considered.");
  desc.add<int>("seedlessRefitOTNPar", 5)->setComment("OT track parameters entering the KF: 4 | 5");
  desc.add<std::string>("seedlessRefitPixelavAngleSet", "")->setComment("PixelAV angle-response correctionlib payload path (REQUIRED for seedlessRefit)");
  desc.add<std::string>("seedlessRefitSmarthitFakeSet", "")->setComment("optional smarthit_fake payload (inclusive noise-angle model)");
  desc.add<std::string>("seedlessRefitSmarthitTrueSet", "")
      ->setComment("RESERVED: smarthit_true payload path. NOT consumed by Tier-2 (position from real "
                   "digis, angle from PixelAV; smarthit_true only characterizes true hits). Kept for a future "
                   "SmartPixels ASIC on-chip readout-inefficiency model (smarthit_true_eff). If non-empty, "
                   "the producer emits a LogWarning (category SmartPixelsStackAUnused) and loads nothing.");
  desc.add<std::string>("seedlessRefitBdtModel", "")
      ->setComment("optional refit-quality BDT: conifer JSON over REFIT_BDT_FEATURES (spec §6a). The assembly is "
                   "selected by the model's n_features: 17 = v0, 24 = v1 (v0 + the classic-7 TrackQuality hw "
                   "features of the input track). Empty = keep the input trkMVA1. When set, the score replaces the "
                   "refit track's trkMVA1 ctor slot (+ track-word MVA bits); n_features must be 17 or 24 or it throws.");
  desc.add<std::string>("seedlessRefitPreset", "v2")
      ->setComment("v2 (the producer's original refit) | v3 (the replay's calibrated arm INN-D with the two-layer "
                   "hit choice: seedlessRefitV3, doc/RefitV3Design.md)");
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
        ->setComment("a quantization scenario of the output payload (truncfloat, trunc4744, trunc4444): its "
                     "position and angle errors, quantization variances and flag rule; empty = refit v3 as it is");
    v3.add<std::string>("quantPayloadManifest", "")
        ->setComment("FileInPath of the output payload (data/smartpixels_outputs/<set>/manifest.json)");
    v3.add<edm::InputTag>("rangeGroupInputTag", edm::InputTag(""))
        ->setComment("the emulator's per-cluster range groups (SmartPixelsOutputEmulator:rangeGroup)");
    desc.add<edm::ParameterSetDescription>("seedlessRefitV3", v3);
  }
  desc.add<edm::InputTag>("smartPixelsRecHitInputTag", edm::InputTag("spixSmartPixelsRecHits"))
      ->setComment("IT pixel rec hits used as the refit hit candidates. Default is the SmartPixels-owned "
                   "spixPixelRecHits, clustered from pixelDigiInputTag so that cluster -> digi channel -> "
                   "simlink truth is consistent by construction; point elsewhere only deliberately.");
  desc.add<edm::InputTag>("smartPixelsRecHitTruthInputTag", edm::InputTag("spixSmartPixelsRecHits"))
      ->setComment("the rec hits' truth and angle knob: their producer (SmartPixelsRecHitProducer); the "
                   "quantization scenarios' rec hits come from SmartPixelsOutputEmulator, index-aligned with it");
  descriptions.addWithDefaultLabel(desc);
}
///////////////////////////
// DEFINE THIS AS A PLUG-IN
DEFINE_FWK_MODULE(L1SmartPixelsTrackProducer);
