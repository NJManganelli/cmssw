// SmartPixelsTruthDumper: the truth of every particle crossing an Inner Tracker pixel module (TBPX, TFPX, TEPX),
// for the SmartPixels sensor team. Four flat TTrees -- crossings, particles, sensors, and an events index -- that
// test/truthDumpToParquet.py turns into parquet. Column definitions, units and conventions: the schema note,
// ~/smartpixels/doc-archive/smartpixels-truth-dump/README.md.
//
// WHERE THE TRUTH COMES FROM. g4SimHits PSimHits exist for the hard interaction only: pileup is mixed in at
// digitization from separate files and its PSimHits are not persisted. What digitization keeps for every
// interaction is the PixelDigiSimLink (which G4 track put which fraction of a pixel's charge) and the
// TrackingParticles above the mixing threshold. So a crossing has one of three sources:
//  0 sim hit      one entry per IT PSimHit. A (particle, module) pair can hold several: loopers re-entering, and
//                 secondaries Geant4 did not save (delta rays, conversion electrons), whose hits carry the trackId
//                 of their saved ancestor (hit_by_secondary flags them).
//  1 helix        a linked pair without a sim hit whose particle is a charged TrackingParticle: the TP helix
//                 (smartpixels::TpHelix: uniform bz at the origin, no scattering, no energy loss -- the model of the
//                 nano's tpLocalCotAlpha/Beta) crossed with the module mid-plane, the crossing nearest the particle's
//                 charge centroid on the module; entry/exit on the two sensor faces along the local straight line.
//  2 charge only  a linked pair with neither (below the TP threshold, neutral, or no TP): the charge centroid only.
//                 Switchable (chargeOnlyCrossings).
// Every entry carries the particle's digitized charge on its module (link fraction x digi ADC).
//
// FRAME. Module-local coordinates of the geometry this job builds; the config switches the alignment off, which is
// the frame the digitizer (idealForDigi) and the PSimHits use. cotAlpha = local px/pz, cotBeta = local py/pz.

#include "CommonTools/UtilAlgos/interface/TFileService.h"
#include "DataFormats/Common/interface/DetSetVector.h"
#include "DataFormats/DetId/interface/DetId.h"
#include "DataFormats/GeometryCommonDetAlgo/interface/MeasurementPoint.h"
#include "DataFormats/GeometrySurface/interface/Bounds.h"
#include "DataFormats/GeometryVector/interface/GlobalPoint.h"
#include "DataFormats/GeometryVector/interface/GlobalVector.h"
#include "DataFormats/GeometryVector/interface/LocalPoint.h"
#include "DataFormats/GeometryVector/interface/LocalVector.h"
#include "DataFormats/HepMCCandidate/interface/GenParticle.h"
#include "DataFormats/HepMCCandidate/interface/GenParticleFwd.h"
#include "DataFormats/SiPixelDetId/interface/PixelSubdetector.h"
#include "DataFormats/SiPixelDigi/interface/PixelDigi.h"
#include "DataFormats/TrackerCommon/interface/TrackerTopology.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/EventSetup.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/one/EDAnalyzer.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/ServiceRegistry/interface/Service.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "Geometry/CommonTopologies/interface/PixelGeomDetUnit.h"
#include "Geometry/CommonTopologies/interface/PixelTopology.h"
#include "Geometry/Records/interface/TrackerDigiGeometryRecord.h"
#include "Geometry/Records/interface/TrackerTopologyRcd.h"
#include "Geometry/TrackerGeometryBuilder/interface/TrackerGeometry.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsSurface.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsTpHelix.h"
#include "MagneticField/Engine/interface/MagneticField.h"
#include "MagneticField/Records/interface/IdealMagneticFieldRecord.h"
#include "SimDataFormats/EncodedEventId/interface/EncodedEventId.h"
#include "SimDataFormats/Track/interface/SimTrackContainer.h"
#include "SimDataFormats/TrackerDigiSimLink/interface/PixelDigiSimLink.h"
#include "SimDataFormats/TrackingAnalysis/interface/TrackingParticle.h"
#include "SimDataFormats/TrackingAnalysis/interface/TrackingVertex.h"
#include "SimDataFormats/TrackingHit/interface/PSimHitContainer.h"
#include "SimDataFormats/Vertex/interface/SimVertexContainer.h"

#include "TTree.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {
  constexpr float kNaN = std::numeric_limits<float>::quiet_NaN();
  constexpr uint8_t kSimHit = 0, kHelix = 1, kChargeOnly = 2;
  constexpr uint8_t kKinSimTrack = 0, kKinTp = 1, kKinNone = 2;
  constexpr uint8_t kEndNone = 0, kEndTpDecay = 1, kEndSimVertex = 2;

  // particle key = (EncodedEventId raw << 32) | G4 track id: the pair a PixelDigiSimLink and a PSimHit carry.
  // G4 track ids start at 1, so key 0 never names a particle.
  inline uint64_t pkey(uint32_t eid, uint32_t tid) { return (static_cast<uint64_t>(eid) << 32) | tid; }

  inline bool isHardEid(const EncodedEventId& e) { return e.bunchCrossing() == 0 && e.event() == 0; }

  inline bool isInnerTracker(DetId did) {
    return did.det() == DetId::Tracker &&
           (did.subdetId() == PixelSubdetector::PixelBarrel || did.subdetId() == PixelSubdetector::PixelEndcap);
  }

  // G4 process subtypes that end the parent track at a SimVertex: annihilation, photo-electric, conversion,
  // hadronic inelastic, capture, fission, hadron/lepton at rest, decay, radioactive decay
  inline bool endsTrack(unsigned proc) {
    switch (proc) {
      case 5: case 12: case 14: case 121: case 131: case 141: case 151: case 152: case 201: case 210:
        return true;
      default:
        return false;
    }
  }

  struct Crossing {
    uint64_t key = 0;
    uint32_t detId = 0;
    uint8_t source = kSimHit;
    uint8_t pairIndex = 0, pairEntries = 1;  // sim hits of the same (particle, module) pair, by time of flight
    float entry[3] = {kNaN, kNaN, kNaN}, exit[3] = {kNaN, kNaN, kNaN}, mid[3] = {kNaN, kNaN, kNaN};
    float gmid[3] = {kNaN, kNaN, kNaN};
    float p = kNaN, dir[3] = {kNaN, kNaN, kNaN}, gp[3] = {kNaN, kNaN, kNaN}, cotA = kNaN, cotB = kNaN;
    float eloss = kNaN, tof = kNaN;
    int16_t process = -1;
    int32_t hitPdg = 0;
    bool bySecondary = false;
    uint16_t nPix = 0;
    float charge = kNaN, qx = kNaN, qy = kNaN;
    float hxDist = kNaN, hxCotA = kNaN, hxCotB = kNaN, hxX = kNaN, hxY = kNaN;
  };

  struct Particle {
    uint64_t key = 0;
    int16_t bx = 0;
    uint16_t puIndex = 0;
    uint32_t g4Id = 0;
    bool hard = false;
    uint8_t kinSource = kKinNone;
    int32_t pdgId = 0;
    int8_t charge = 0;
    float mass = kNaN, pt = kNaN, eta = kNaN, phi = kNaN, px = kNaN, py = kNaN, pz = kNaN;
    float vx = kNaN, vy = kNaN, vz = kNaN, vt = kNaN;
    float ex = kNaN, ey = kNaN, ez = kNaN, et = kNaN;
    uint8_t endSource = kEndNone;
    int32_t genIndex = -1;
    int16_t genStatus = -1;
    bool generatorMade = false, origin = false;  // origin: production vertex known
    int32_t parentPdgId = 0;
    uint64_t parentKey = 0;
    bool parentInTable = false;
    int32_t tpIndex = -1;
    uint16_t nCrossings = 0;
  };

  struct Sensor {
    uint32_t detId = 0;
    uint8_t subdet = 0, surface = 0, is3D = 0;
    int16_t layer = 0, ladder = 0, module = 0, disc = 0, side = 0, ring = 0, panel = 0;
    float c[3], ex[3], ey[3], ez[3];
    float thickness, pitchX, pitchY, halfWidth, halfLength, activeWidth, activeLength;
    int16_t nRows, nCols;
    float bGlobal[3], bLocal[3], normalDotRadial, normalDotZ, tilt;
  };

  template <typename V>
  inline void set3(float* o, const V& v) {
    o[0] = v.x();
    o[1] = v.y();
    o[2] = v.z();
  }
}  // namespace

class SmartPixelsTruthDumper : public edm::one::EDAnalyzer<edm::one::SharedResources> {
public:
  explicit SmartPixelsTruthDumper(const edm::ParameterSet&);
  static void fillDescriptions(edm::ConfigurationDescriptions&);
  void analyze(const edm::Event&, const edm::EventSetup&) override;
  void endJob() override;

private:
  void book();
  void fillSensors(const TrackerGeometry&, const TrackerTopology&, const MagneticField&);
  // TrackingVertex time = bx * bunch spacing [ns] + the vertex's own time [s]
  float vertexTimeNs(double t, int bx) const {
    return static_cast<float>((t - bunchSpacing_ * bx) * 1e9 + bunchSpacing_ * bx);
  }
  static void setDirection(Crossing& c, const PixelGeomDetUnit& det, const LocalVector& unitDir, double p);

  std::vector<edm::EDGetTokenT<std::vector<PSimHit>>> simHitTokens_;
  const edm::EDGetTokenT<edm::SimTrackContainer> simTrackToken_;
  const edm::EDGetTokenT<edm::SimVertexContainer> simVertexToken_;
  const edm::EDGetTokenT<std::vector<TrackingParticle>> tpToken_;
  const edm::EDGetTokenT<edm::DetSetVector<PixelDigiSimLink>> simLinkToken_;
  const edm::EDGetTokenT<edm::DetSetVector<PixelDigi>> digiToken_;
  const edm::EDGetTokenT<reco::GenParticleCollection> genToken_;
  const edm::EDGetTokenT<std::vector<int>> genBarcodeToken_;
  const edm::ESGetToken<TrackerGeometry, TrackerDigiGeometryRecord> geomToken_;
  const edm::ESGetToken<TrackerTopology, TrackerTopologyRcd> topoToken_;
  const edm::ESGetToken<MagneticField, IdealMagneticFieldRecord> fieldToken_;
  const double helixStep_, bunchSpacing_;
  const bool chargeOnly_;

  bool sensorsDone_ = false;
  TTree *xTree_ = nullptr, *pTree_ = nullptr, *sTree_ = nullptr, *eTree_ = nullptr;
  unsigned run_ = 0, lumi_ = 0;
  unsigned long long event_ = 0;
  Crossing x_;
  Particle p_;
  Sensor s_;
  // events index
  unsigned long long firstCrossing_ = 0, firstParticle_ = 0;
  unsigned nCrossings_ = 0, nParticles_ = 0, nBySource_[3] = {0, 0, 0};
  unsigned nSimHitsIT_ = 0, nLinkPairs_ = 0, nLinkPairsHard_ = 0, nLinkPairsHardNoSimHit_ = 0;
  unsigned nLinkPairsPileup_ = 0, nLinkPairsPileupChargedTp_ = 0, nHelixMiss_ = 0, nSimHitNoDet_ = 0;
  // job totals (loud-failure checks and the endJob summary)
  unsigned long long totBySource_[3] = {0, 0, 0}, totLinkPairs_ = 0, totHelixMiss_ = 0, totHardNoSimHit_ = 0;
  unsigned long long totGenMismatch_ = 0, totParticles_ = 0, totGeneratorMadeNoGen_ = 0;
};

SmartPixelsTruthDumper::SmartPixelsTruthDumper(const edm::ParameterSet& cfg)
    : simTrackToken_(consumes(cfg.getParameter<edm::InputTag>("simTracks"))),
      simVertexToken_(consumes(cfg.getParameter<edm::InputTag>("simVertices"))),
      tpToken_(consumes(cfg.getParameter<edm::InputTag>("trackingParticles"))),
      simLinkToken_(consumes(cfg.getParameter<edm::InputTag>("pixelDigiSimLinks"))),
      digiToken_(consumes(cfg.getParameter<edm::InputTag>("pixelDigis"))),
      genToken_(consumes(cfg.getParameter<edm::InputTag>("genParticles"))),
      genBarcodeToken_(consumes(cfg.getParameter<edm::InputTag>("genParticles"))),
      geomToken_(esConsumes()),
      topoToken_(esConsumes()),
      fieldToken_(esConsumes()),
      helixStep_(cfg.getParameter<double>("helixStep")),
      bunchSpacing_(cfg.getParameter<double>("bunchSpacing")),
      chargeOnly_(cfg.getParameter<bool>("chargeOnlyCrossings")) {
  for (const auto& t : cfg.getParameter<std::vector<edm::InputTag>>("simHits"))
    simHitTokens_.push_back(consumes<std::vector<PSimHit>>(t));
  usesResource("TFileService");
  book();
}

void SmartPixelsTruthDumper::book() {
  edm::Service<TFileService> fs;
  xTree_ = fs->make<TTree>("crossings", "one entry per (particle, IT module) crossing; source 0 sim hit, 1 helix, 2 charge only");
  pTree_ = fs->make<TTree>("particles", "one entry per particle with at least one crossing");
  sTree_ = fs->make<TTree>("sensors", "one entry per IT pixel module");
  eTree_ = fs->make<TTree>("events", "per-event index into crossings/particles and truth-source counts");
  auto F3 = [](TTree* t, const char* n, float* v) {
    for (int k = 0; k < 3; ++k) {
      const std::string b = std::string(n) + "_" + "xyz"[k];
      t->Branch(b.c_str(), v + k, (b + "/F").c_str());
    }
  };
  auto F = [](TTree* t, const char* n, float* v) { t->Branch(n, v, (std::string(n) + "/F").c_str()); };
  for (TTree* t : {xTree_, pTree_, eTree_}) {
    t->Branch("run", &run_, "run/i");
    t->Branch("lumi", &lumi_, "lumi/i");
    t->Branch("event", &event_, "event/l");
  }
  TTree* t = xTree_;
  t->Branch("particle_key", &x_.key, "particle_key/l");
  t->Branch("detId", &x_.detId, "detId/i");
  t->Branch("source", &x_.source, "source/b");
  t->Branch("pair_index", &x_.pairIndex, "pair_index/b");
  t->Branch("pair_entries", &x_.pairEntries, "pair_entries/b");
  F3(t, "local_entry", x_.entry);
  F3(t, "local_exit", x_.exit);
  F3(t, "local_mid", x_.mid);
  F3(t, "global_mid", x_.gmid);
  F(t, "p", &x_.p);
  F3(t, "local_dir", x_.dir);
  F3(t, "global_p", x_.gp);
  F(t, "cot_alpha", &x_.cotA);
  F(t, "cot_beta", &x_.cotB);
  F(t, "energy_loss", &x_.eloss);
  F(t, "tof", &x_.tof);
  t->Branch("process_type", &x_.process, "process_type/S");
  t->Branch("hit_pdgId", &x_.hitPdg, "hit_pdgId/I");
  t->Branch("hit_by_secondary", &x_.bySecondary, "hit_by_secondary/O");
  t->Branch("n_pixels", &x_.nPix, "n_pixels/s");
  F(t, "charge_adc", &x_.charge);
  F(t, "charge_local_x", &x_.qx);
  F(t, "charge_local_y", &x_.qy);
  F(t, "helix_dist", &x_.hxDist);
  F(t, "helix_cot_alpha", &x_.hxCotA);
  F(t, "helix_cot_beta", &x_.hxCotB);
  F(t, "helix_local_x", &x_.hxX);
  F(t, "helix_local_y", &x_.hxY);

  t = pTree_;
  t->Branch("particle_key", &p_.key, "particle_key/l");
  t->Branch("bx", &p_.bx, "bx/S");
  t->Branch("pileup_index", &p_.puIndex, "pileup_index/s");
  t->Branch("g4_track_id", &p_.g4Id, "g4_track_id/i");
  t->Branch("hard", &p_.hard, "hard/O");
  t->Branch("kinematics_source", &p_.kinSource, "kinematics_source/b");
  t->Branch("pdgId", &p_.pdgId, "pdgId/I");
  t->Branch("charge", &p_.charge, "charge/B");
  F(t, "mass", &p_.mass);
  F(t, "pt", &p_.pt);
  F(t, "eta", &p_.eta);
  F(t, "phi", &p_.phi);
  F(t, "px", &p_.px);
  F(t, "py", &p_.py);
  F(t, "pz", &p_.pz);
  F(t, "vertex_x", &p_.vx);
  F(t, "vertex_y", &p_.vy);
  F(t, "vertex_z", &p_.vz);
  F(t, "vertex_t", &p_.vt);
  F(t, "end_x", &p_.ex);
  F(t, "end_y", &p_.ey);
  F(t, "end_z", &p_.ez);
  F(t, "end_t", &p_.et);
  t->Branch("end_source", &p_.endSource, "end_source/b");
  t->Branch("gen_index", &p_.genIndex, "gen_index/I");
  t->Branch("gen_status", &p_.genStatus, "gen_status/S");
  t->Branch("generator_made", &p_.generatorMade, "generator_made/O");
  t->Branch("vertex_known", &p_.origin, "vertex_known/O");
  t->Branch("parent_pdgId", &p_.parentPdgId, "parent_pdgId/I");
  t->Branch("parent_key", &p_.parentKey, "parent_key/l");
  t->Branch("parent_in_table", &p_.parentInTable, "parent_in_table/O");
  t->Branch("tp_index", &p_.tpIndex, "tp_index/I");
  t->Branch("n_crossings", &p_.nCrossings, "n_crossings/s");

  t = sTree_;
  t->Branch("detId", &s_.detId, "detId/i");
  t->Branch("subdet", &s_.subdet, "subdet/b");
  t->Branch("surface", &s_.surface, "surface/b");
  t->Branch("layer", &s_.layer, "layer/S");
  t->Branch("ladder", &s_.ladder, "ladder/S");
  t->Branch("module", &s_.module, "module/S");
  t->Branch("disc", &s_.disc, "disc/S");
  t->Branch("side", &s_.side, "side/S");
  t->Branch("ring", &s_.ring, "ring/S");
  t->Branch("panel", &s_.panel, "panel/S");
  t->Branch("is3D", &s_.is3D, "is3D/b");
  F3(t, "centre", s_.c);
  F3(t, "local_x_axis", s_.ex);
  F3(t, "local_y_axis", s_.ey);
  F3(t, "local_z_axis", s_.ez);
  F(t, "thickness", &s_.thickness);
  F(t, "pitch_x", &s_.pitchX);
  F(t, "pitch_y", &s_.pitchY);
  t->Branch("n_rows", &s_.nRows, "n_rows/S");
  t->Branch("n_columns", &s_.nCols, "n_columns/S");
  F(t, "half_width", &s_.halfWidth);
  F(t, "half_length", &s_.halfLength);
  F(t, "active_width", &s_.activeWidth);
  F(t, "active_length", &s_.activeLength);
  F3(t, "b_global", s_.bGlobal);
  F3(t, "b_local", s_.bLocal);
  F(t, "normal_dot_radial", &s_.normalDotRadial);
  F(t, "normal_dot_z", &s_.normalDotZ);
  F(t, "tilt", &s_.tilt);

  t = eTree_;
  t->Branch("first_crossing", &firstCrossing_, "first_crossing/l");
  t->Branch("n_crossings", &nCrossings_, "n_crossings/i");
  t->Branch("first_particle", &firstParticle_, "first_particle/l");
  t->Branch("n_particles", &nParticles_, "n_particles/i");
  t->Branch("n_simhit", &nBySource_[kSimHit], "n_simhit/i");
  t->Branch("n_helix", &nBySource_[kHelix], "n_helix/i");
  t->Branch("n_charge_only", &nBySource_[kChargeOnly], "n_charge_only/i");
  t->Branch("n_simhits_it", &nSimHitsIT_, "n_simhits_it/i");
  t->Branch("n_link_pairs", &nLinkPairs_, "n_link_pairs/i");
  t->Branch("n_link_pairs_hard", &nLinkPairsHard_, "n_link_pairs_hard/i");
  t->Branch("n_link_pairs_hard_no_simhit", &nLinkPairsHardNoSimHit_, "n_link_pairs_hard_no_simhit/i");
  t->Branch("n_link_pairs_pileup", &nLinkPairsPileup_, "n_link_pairs_pileup/i");
  t->Branch("n_link_pairs_pileup_charged_tp", &nLinkPairsPileupChargedTp_, "n_link_pairs_pileup_charged_tp/i");
  t->Branch("n_helix_miss", &nHelixMiss_, "n_helix_miss/i");
  t->Branch("n_simhit_no_det", &nSimHitNoDet_, "n_simhit_no_det/i");
}

void SmartPixelsTruthDumper::setDirection(Crossing& c, const PixelGeomDetUnit& det, const LocalVector& d, double p) {
  set3(c.dir, d);
  c.p = p;
  set3(c.gp, det.toGlobal(d) * p);
  if (d.z() != 0.f) {
    c.cotA = d.x() / d.z();
    c.cotB = d.y() / d.z();
  }
}

void SmartPixelsTruthDumper::fillSensors(const TrackerGeometry& geom, const TrackerTopology& topo, const MagneticField& field) {
  sensorsDone_ = true;
  for (const auto* det : geom.detUnits()) {
    const DetId did = det->geographicalId();
    if (!isInnerTracker(did))
      continue;
    const auto* pdu = dynamic_cast<const PixelGeomDetUnit*>(det);
    if (pdu == nullptr)
      continue;
    const bool disc = did.subdetId() == PixelSubdetector::PixelEndcap;
    s_ = Sensor();
    s_.detId = did.rawId();
    s_.subdet = did.subdetId();
    s_.surface = smartpixels::surfaceCode(did, topo, 4, 99);
    // Phase-2 PXF: pxfBlade is the ring; pxfDisk runs 1-8 TFPX, then 9-12 TEPX
    s_.layer = disc ? 0 : topo.pxbLayer(did);
    s_.ladder = disc ? 0 : topo.pxbLadder(did);
    s_.module = disc ? topo.pxfModule(did) : topo.pxbModule(did);
    s_.disc = disc ? topo.pxfDisk(did) : 0;
    s_.side = disc ? topo.pxfSide(did) : 0;
    s_.ring = disc ? topo.pxfBlade(did) : 0;
    s_.panel = disc ? topo.pxfPanel(did) : 0;
    const auto mtype = geom.getDetectorType(did);
    s_.is3D = (mtype == TrackerGeometry::ModuleType::Ph2PXB3D || mtype == TrackerGeometry::ModuleType::Ph2PXF3D);
    const auto& surf = pdu->surface();
    const GlobalPoint c = surf.position();
    const GlobalVector ex = surf.toGlobal(LocalVector(1, 0, 0)), ey = surf.toGlobal(LocalVector(0, 1, 0)),
                       ez = surf.toGlobal(LocalVector(0, 0, 1));
    set3(s_.c, c);
    set3(s_.ex, ex);
    set3(s_.ey, ey);
    set3(s_.ez, ez);
    const auto& t = pdu->specificTopology();
    s_.thickness = surf.bounds().thickness();
    s_.pitchX = t.pitch().first;
    s_.pitchY = t.pitch().second;
    s_.nRows = t.nrows();
    s_.nCols = t.ncolumns();
    s_.halfWidth = 0.5 * surf.bounds().width();
    s_.halfLength = 0.5 * surf.bounds().length();
    s_.activeWidth = t.nrows() * t.pitch().first;
    s_.activeLength = t.ncolumns() * t.pitch().second;
    const GlobalVector b = field.inTesla(c);
    set3(s_.bGlobal, b);
    set3(s_.bLocal, surf.toLocal(b));
    const double r = std::hypot(c.x(), c.y());
    s_.normalDotRadial = r > 0 ? (ez.x() * c.x() + ez.y() * c.y()) / r : kNaN;
    s_.normalDotZ = ez.z();
    s_.tilt = std::acos(std::min(1.f, std::abs(disc ? s_.normalDotZ : s_.normalDotRadial)));
    sTree_->Fill();
  }
}

void SmartPixelsTruthDumper::analyze(const edm::Event& iEvent, const edm::EventSetup& iSetup) {
  const auto& geom = iSetup.getData(geomToken_);
  const auto& topo = iSetup.getData(topoToken_);
  const auto& field = iSetup.getData(fieldToken_);
  if (!sensorsDone_)
    fillSensors(geom, topo, field);
  const double bz = field.inTesla(GlobalPoint(0, 0, 0)).z();

  const auto& simTracks = iEvent.get(simTrackToken_);
  const auto& simVertices = iEvent.get(simVertexToken_);
  const auto& tps = iEvent.get(tpToken_);
  const auto& links = iEvent.get(simLinkToken_);
  const auto& digis = iEvent.get(digiToken_);
  const auto& gens = iEvent.get(genToken_);
  const auto& genBarcodes = iEvent.get(genBarcodeToken_);
  if (genBarcodes.size() != gens.size())
    throw cms::Exception("SmartPixelsTruthDumper")
        << "genParticles barcodes (" << genBarcodes.size() << ") and particles (" << gens.size() << ") differ";
  run_ = iEvent.id().run();
  lumi_ = iEvent.id().luminosityBlock();
  event_ = iEvent.id().event();

  // ---- lookups
  std::unordered_map<uint64_t, std::pair<int, int>> tpOf;  // key -> (TP index, position among its g4Tracks)
  for (size_t i = 0; i < tps.size(); ++i) {
    const uint32_t e = tps[i].eventId().rawId();
    int k = 0;
    for (const auto& g4 : tps[i].g4Tracks())
      tpOf.emplace(pkey(e, g4.trackId()), std::make_pair(static_cast<int>(i), k++));
  }
  std::unordered_map<uint32_t, size_t> stOf;  // hard-interaction SimTracks by G4 id (g4SimHits holds no pileup)
  for (size_t i = 0; i < simTracks.size(); ++i)
    if (isHardEid(simTracks[i].eventId()))
      stOf.emplace(simTracks[i].trackId(), i);
  std::unordered_map<int, size_t> genOf;  // HepMC barcode -> genParticles index
  for (size_t i = 0; i < genBarcodes.size(); ++i)
    genOf.emplace(genBarcodes[i], i);
  std::unordered_map<uint32_t, size_t> endOf;  // G4 id -> earliest SimVertex that ends it
  for (size_t i = 0; i < simVertices.size(); ++i) {
    const SimVertex& v = simVertices[i];
    if (v.noParent() || !endsTrack(v.processType()))
      continue;
    const auto it = endOf.find(v.parentIndex());
    if (it == endOf.end() || v.position().t() < simVertices[it->second].position().t())
      endOf[v.parentIndex()] = i;
  }

  nSimHitsIT_ = nLinkPairs_ = nLinkPairsHard_ = nLinkPairsHardNoSimHit_ = 0;
  nLinkPairsPileup_ = nLinkPairsPileupChargedTp_ = nHelixMiss_ = nSimHitNoDet_ = 0;
  std::vector<Crossing> xs;
  std::map<std::pair<uint32_t, uint64_t>, std::vector<size_t>> simPairs;  // (detId, key) -> sim-hit entries

  // ---- 1. sim hits
  for (const auto& tok : simHitTokens_)
    for (const PSimHit& h : iEvent.get(tok)) {
      const DetId did(h.detUnitId());
      if (!isInnerTracker(did))  // the pixel collections also hold the Outer Tracker PS macro-pixel sensors
        continue;
      const auto* pdu = dynamic_cast<const PixelGeomDetUnit*>(geom.idToDetUnit(did));
      if (pdu == nullptr) {
        ++nSimHitNoDet_;
        continue;
      }
      ++nSimHitsIT_;
      Crossing c;
      c.key = pkey(h.eventId().rawId(), h.trackId());
      c.detId = did.rawId();
      c.source = kSimHit;
      set3(c.entry, h.entryPoint());
      set3(c.exit, h.exitPoint());
      set3(c.mid, h.localPosition());
      set3(c.gmid, pdu->toGlobal(h.localPosition()));
      const LocalVector seg = h.exitPoint() - h.entryPoint();
      if (seg.mag() > 0)
        setDirection(c, *pdu, seg.unit(), h.pabs());
      else
        c.p = h.pabs();
      c.eloss = h.energyLoss();
      c.tof = h.tof();
      c.process = h.processType();
      c.hitPdg = h.particleType();
      // the helix of the same particle, for measuring how good the helix source is
      const auto tit = tpOf.find(c.key);
      if (tit != tpOf.end() && tps[tit->second.first].charge() != 0) {
        const smartpixels::TpHelix hx(tps[tit->second.first], bz);
        const GlobalPoint gm = pdu->toGlobal(h.localPosition());
        const auto hc = smartpixels::helixPlaneCrossing(hx, pdu->surface(), gm, helixStep_);
        if (hc.s >= 0) {
          const LocalPoint lp = pdu->toLocal(hx.pos(hc.s));
          const LocalVector ld = pdu->toLocal(hx.dir(hc.s));
          c.hxDist = hc.dist;
          c.hxX = lp.x();
          c.hxY = lp.y();
          if (ld.z() != 0.f) {
            c.hxCotA = ld.x() / ld.z();
            c.hxCotB = ld.y() / ld.z();
          }
        }
      }
      simPairs[{c.detId, c.key}].push_back(xs.size());
      xs.push_back(c);
    }
  for (auto& [pr, idx] : simPairs) {
    std::stable_sort(idx.begin(), idx.end(), [&](size_t a, size_t b) { return xs[a].tof < xs[b].tof; });
    for (size_t k = 0; k < idx.size(); ++k) {
      xs[idx[k]].pairIndex = static_cast<uint8_t>(std::min<size_t>(k, 255));
      xs[idx[k]].pairEntries = static_cast<uint8_t>(std::min<size_t>(idx.size(), 255));
    }
  }

  // ---- 2. charge per (particle, module) from the sim links; helix or charge-only entries where no sim hit exists
  for (const auto& ds : links) {
    const DetId did(ds.detId());
    if (!isInnerTracker(did))
      continue;
    const auto* pdu = dynamic_cast<const PixelGeomDetUnit*>(geom.idToDetUnit(did));
    if (pdu == nullptr)
      continue;
    const auto& ptopo = pdu->specificTopology();
    std::unordered_map<unsigned, int> adcOf;
    const auto dit = digis.find(did);
    if (dit != digis.end())
      for (const auto& d : *dit)
        adcOf[d.channel()] = d.adc();
    struct Group {
      unsigned n = 0;
      double q = 0, qx = 0, qy = 0, ux = 0, uy = 0;
    };
    std::map<uint64_t, Group> groups;
    for (const auto& lk : ds) {
      Group& g = groups[pkey(lk.eventId().rawId(), lk.SimTrackId())];
      const auto rc = PixelDigi::channelToPixel(lk.channel());
      const LocalPoint lp = ptopo.localPosition(MeasurementPoint(rc.first + 0.5, rc.second + 0.5));
      const auto a = adcOf.find(lk.channel());
      const double w = lk.fraction() * (a == adcOf.end() ? 0. : a->second);
      ++g.n;
      g.q += w;
      g.qx += w * lp.x();
      g.qy += w * lp.y();
      g.ux += lp.x();
      g.uy += lp.y();
    }
    for (const auto& [key, g] : groups) {
      ++nLinkPairs_;
      const bool hard = isHardEid(EncodedEventId(static_cast<uint32_t>(key >> 32)));
      if (hard)
        ++nLinkPairsHard_;
      else
        ++nLinkPairsPileup_;
      const float cx = g.q > 0 ? g.qx / g.q : g.ux / g.n, cy = g.q > 0 ? g.qy / g.q : g.uy / g.n;
      const auto sp = simPairs.find({did.rawId(), key});
      if (sp != simPairs.end()) {
        for (size_t i : sp->second) {
          xs[i].nPix = std::min<unsigned>(g.n, 65535);
          xs[i].charge = g.q;
          xs[i].qx = cx;
          xs[i].qy = cy;
        }
        continue;
      }
      if (hard)
        ++nLinkPairsHardNoSimHit_;
      Crossing c;
      c.key = key;
      c.detId = did.rawId();
      c.nPix = std::min<unsigned>(g.n, 65535);
      c.charge = g.q;
      c.qx = cx;
      c.qy = cy;
      const LocalPoint lc(cx, cy, 0.);
      const GlobalPoint gc = pdu->toGlobal(lc);
      bool helix = false;
      const auto tit = tpOf.find(key);
      if (tit != tpOf.end() && tps[tit->second.first].charge() != 0) {
        if (!hard)
          ++nLinkPairsPileupChargedTp_;
        const TrackingParticle& tp = tps[tit->second.first];
        const smartpixels::TpHelix hx(tp, bz);
        const auto hc = smartpixels::helixPlaneCrossing(hx, pdu->surface(), gc, helixStep_);
        if (hc.s >= 0) {
          helix = true;
          c.source = kHelix;
          const GlobalPoint gm = hx.pos(hc.s);
          const LocalPoint lm = pdu->toLocal(gm);
          const LocalVector ld = pdu->toLocal(hx.dir(hc.s)).unit();
          set3(c.mid, lm);
          set3(c.gmid, gm);
          if (ld.z() != 0.f) {
            const double t = 0.5 * pdu->surface().bounds().thickness() / std::abs(ld.z());
            set3(c.entry, lm - t * ld);
            set3(c.exit, lm + t * ld);
          }
          setDirection(c, *pdu, ld, tp.p());
          c.hxDist = hc.dist;
        } else
          ++nHelixMiss_;
      }
      if (!helix) {
        if (!chargeOnly_)
          continue;
        c.source = kChargeOnly;
        set3(c.mid, lc);
        set3(c.gmid, gc);
      }
      xs.push_back(c);
    }
  }

  // ---- 3. particles
  std::map<uint64_t, Particle> parts;
  for (const auto& c : xs)
    ++parts[c.key].nCrossings;
  for (auto& [key, p] : parts) {
    const uint32_t eraw = static_cast<uint32_t>(key >> 32);
    const EncodedEventId eid(eraw);
    p.key = key;
    p.bx = eid.bunchCrossing();
    p.puIndex = eid.event();
    p.g4Id = static_cast<uint32_t>(key & 0xffffffffu);
    p.hard = isHardEid(eid);
    const auto tit = tpOf.find(key);
    p.tpIndex = tit != tpOf.end() ? tit->second.first : -1;
    const auto sit = p.hard ? stOf.find(p.g4Id) : stOf.end();
    if (sit != stOf.end()) {
      const SimTrack& st = simTracks[sit->second];
      const auto& m = st.momentum();
      p.kinSource = kKinSimTrack;
      p.pdgId = st.type();
      p.charge = static_cast<int8_t>(std::lround(st.charge()));
      p.mass = m.M();
      p.pt = m.pt();
      p.eta = m.eta();
      p.phi = m.phi();
      p.px = m.px();
      p.py = m.py();
      p.pz = m.pz();
      if (!st.noVertex() && static_cast<size_t>(st.vertIndex()) < simVertices.size()) {
        const SimVertex& v = simVertices[st.vertIndex()];
        p.origin = true;
        p.vx = v.position().x();
        p.vy = v.position().y();
        p.vz = v.position().z();
        p.vt = v.position().t() * 1e9;  // SimVertex time is in seconds
        p.generatorMade = v.noParent();
        if (!v.noParent()) {
          p.parentKey = pkey(eraw, v.parentIndex());
          const auto ps = stOf.find(v.parentIndex());
          if (ps != stOf.end())
            p.parentPdgId = simTracks[ps->second].type();
        }
      }
      if (!st.noGenpart()) {
        const auto g = genOf.find(st.genpartIndex());
        // accept the link only for the generator particle itself (same species, same momentum)
        if (g != genOf.end() && gens[g->second].pdgId() == st.type() &&
            std::abs(gens[g->second].p() - m.P()) <= 1e-3 * std::max(1., m.P())) {
          p.genIndex = g->second;
          p.genStatus = gens[g->second].status();
        } else if (p.generatorMade)
          ++totGenMismatch_;
      }
      if (p.generatorMade && p.genIndex < 0)
        ++totGeneratorMadeNoGen_;
      const auto e = endOf.find(p.g4Id);
      if (e != endOf.end()) {
        const auto& ep = simVertices[e->second].position();
        p.endSource = kEndSimVertex;
        p.ex = ep.x();
        p.ey = ep.y();
        p.ez = ep.z();
        p.et = ep.t() * 1e9;
      }
    } else if (tit != tpOf.end()) {
      const TrackingParticle& tp = tps[tit->second.first];
      const SimTrack& g4 = tp.g4Tracks()[tit->second.second];
      const auto& m = g4.momentum();
      p.kinSource = kKinTp;
      p.pdgId = tp.pdgId();
      p.charge = static_cast<int8_t>(tp.charge());
      p.mass = m.M();
      p.pt = m.pt();
      p.eta = m.eta();
      p.phi = m.phi();
      p.px = m.px();
      p.py = m.py();
      p.pz = m.pz();
      const TrackingVertexRef& pv = tp.parentVertex();
      // a TP's production vertex is that of its first g4Track; later g4Tracks (merged bremsstrahlung) start elsewhere
      if (pv.isNonnull() && tit->second.second == 0) {
        p.origin = true;
        p.vx = pv->position().x();
        p.vy = pv->position().y();
        p.vz = pv->position().z();
        p.vt = vertexTimeNs(pv->position().t(), p.bx);
        if (!pv->g4Vertices().empty()) {
          const SimVertex& sv = pv->g4Vertices().front();
          p.generatorMade = sv.noParent();
          if (!sv.noParent())
            p.parentKey = pkey(eraw, sv.parentIndex());
        }
        if (!pv->sourceTracks().empty())
          p.parentPdgId = pv->sourceTracks()[0]->pdgId();
      }
      if (!tp.genParticles().empty()) {
        const reco::GenParticleRef g = tp.genParticles()[0];
        p.genIndex = g.key();
        p.genStatus = g->status();
      }
      if (!tp.decayVertices().empty()) {
        const auto& dp = tp.decayVertices()[0]->position();
        p.endSource = kEndTpDecay;
        p.ex = dp.x();
        p.ey = dp.y();
        p.ez = dp.z();
        p.et = vertexTimeNs(dp.t(), p.bx);
      }
    }
  }
  for (auto& [key, p] : parts)
    p.parentInTable = p.parentKey != 0 && parts.count(p.parentKey) > 0;
  for (auto& c : xs)
    if (c.source == kSimHit) {
      const Particle& p = parts[c.key];
      c.bySecondary = p.kinSource != kKinNone && c.hitPdg != p.pdgId;
    }

  // ---- 4. write: crossings by detId (then particle, source, time order), particles by key
  std::stable_sort(xs.begin(), xs.end(), [](const Crossing& a, const Crossing& b) {
    if (a.detId != b.detId)
      return a.detId < b.detId;
    if (a.key != b.key)
      return a.key < b.key;
    if (a.source != b.source)
      return a.source < b.source;
    return a.pairIndex < b.pairIndex;
  });
  firstCrossing_ = xTree_->GetEntries();
  firstParticle_ = pTree_->GetEntries();
  nBySource_[0] = nBySource_[1] = nBySource_[2] = 0;
  for (const auto& c : xs) {
    x_ = c;
    ++nBySource_[c.source];
    xTree_->Fill();
  }
  for (const auto& [key, p] : parts) {
    p_ = p;
    pTree_->Fill();
  }
  nCrossings_ = xs.size();
  nParticles_ = parts.size();
  eTree_->Fill();
  for (int k = 0; k < 3; ++k)
    totBySource_[k] += nBySource_[k];
  totLinkPairs_ += nLinkPairs_;
  totHelixMiss_ += nHelixMiss_;
  totHardNoSimHit_ += nLinkPairsHardNoSimHit_;
  totParticles_ += parts.size();
}

void SmartPixelsTruthDumper::endJob() {
  edm::LogPrint("SmartPixelsTruthDumper") << "crossings: sim hit " << totBySource_[kSimHit] << ", helix "
                                          << totBySource_[kHelix] << ", charge only " << totBySource_[kChargeOnly]
                                          << "; linked pairs " << totLinkPairs_ << " (hard without sim hit "
                                          << totHardNoSimHit_ << ", helix misses " << totHelixMiss_ << "); particles "
                                          << totParticles_ << " (generator-made without a generator link "
                                          << totGeneratorMadeNoGen_ << ", rejected generator links "
                                          << totGenMismatch_ << ")";
  // truth is the whole point of this job: an input without it must not produce a quietly empty dump
  if (totBySource_[kSimHit] == 0 || totLinkPairs_ == 0)
    throw cms::Exception("SmartPixelsTruthDumper")
        << "no IT sim hits (" << totBySource_[kSimHit] << ") or no IT sim links (" << totLinkPairs_
        << "): the input lacks the truth this dump needs";
}

void SmartPixelsTruthDumper::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<std::vector<edm::InputTag>>("simHits",
                                       {edm::InputTag("g4SimHits", "TrackerHitsPixelBarrelLowTof"),
                                        edm::InputTag("g4SimHits", "TrackerHitsPixelBarrelHighTof"),
                                        edm::InputTag("g4SimHits", "TrackerHitsPixelEndcapLowTof"),
                                        edm::InputTag("g4SimHits", "TrackerHitsPixelEndcapHighTof")});
  desc.add<edm::InputTag>("simTracks", edm::InputTag("g4SimHits"));
  desc.add<edm::InputTag>("simVertices", edm::InputTag("g4SimHits"));
  desc.add<edm::InputTag>("trackingParticles", edm::InputTag("mix", "MergedTrackTruth"));
  desc.add<edm::InputTag>("pixelDigiSimLinks", edm::InputTag("simSiPixelDigis", "Pixel"));
  desc.add<edm::InputTag>("pixelDigis", edm::InputTag("simSiPixelDigis", "Pixel"));
  desc.add<edm::InputTag>("genParticles", edm::InputTag("genParticles"))
      ->setComment("the reco::GenParticle collection and its HepMC barcode list (std::vector<int>), same label");
  desc.add<double>("helixStep", 0.2)->setComment("transverse scan step [cm] of the helix-plane root search");
  desc.add<double>("bunchSpacing", 25.)
      ->setComment("[ns]; TrackingVertex times hold bx * spacing [ns] plus the vertex's own time in seconds");
  desc.add<bool>("chargeOnlyCrossings", true)
      ->setComment("write linked (particle, module) pairs that have neither a sim hit nor a charged TrackingParticle");
  descriptions.addWithDefaultLabel(desc);
}

DEFINE_FWK_MODULE(SmartPixelsTruthDumper);
