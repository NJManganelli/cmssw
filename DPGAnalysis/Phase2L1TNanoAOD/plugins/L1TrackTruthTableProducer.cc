// Extension of an L1 track table: nStubs and, from the TTTrackAssociationMap, the truth flags and the matched
// TrackingParticle's parameters at the point of closest approach to the beamline (-999 when unmatched).
// The track table must use the same collection with no cut.
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/EventSetup.h"
#include "FWCore/Framework/interface/ESHandle.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/stream/EDProducer.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"

#include "DPGAnalysis/Phase2L1TNanoAOD/interface/L1TPRowLink.h"
#include "DataFormats/GeometryVector/interface/GlobalPoint.h"
#include "DataFormats/L1TrackTrigger/interface/TTTrack.h"
#include "DataFormats/L1TrackTrigger/interface/TTTypes.h"
#include "DataFormats/Math/interface/deltaPhi.h"
#include "DataFormats/NanoAOD/interface/FlatTable.h"
#include "MagneticField/Engine/interface/MagneticField.h"
#include "MagneticField/Records/interface/IdealMagneticFieldRecord.h"
#include "SimDataFormats/Associations/interface/TTTrackAssociationMap.h"

#include "CLHEP/Units/PhysicalConstants.h"

#include <cmath>

class L1TrackTruthTableProducer : public edm::stream::EDProducer<> {
public:
  using L1Track = TTTrack<Ref_Phase2TrackerDigi_>;
  using L1TrackCollection = std::vector<L1Track>;
  using AssocMap = TTTrackAssociationMap<Ref_Phase2TrackerDigi_>;

  explicit L1TrackTruthTableProducer(const edm::ParameterSet& cfg)
      : tracksToken_(consumes<L1TrackCollection>(cfg.getParameter<edm::InputTag>("tracks"))),
        assocToken_(consumes<AssocMap>(cfg.getParameter<edm::InputTag>("truthAssociation"))),
        tpRowMapToken_(consumes<edm::ValueMap<int>>(cfg.getParameter<edm::InputTag>("tpRowMap"))),
        bFieldToken_(esConsumes<MagneticField, IdealMagneticFieldRecord>()),
        trackTableName_(cfg.getParameter<std::string>("trackTableName")) {
    produces<nanoaod::FlatTable>();
  }

  void produce(edm::Event& iEvent, const edm::EventSetup& iSetup) override {
    auto tracksHandle = iEvent.getHandle(tracksToken_);
    auto assocHandle = iEvent.getHandle(assocToken_);
    const auto tpRowMapHandle = iEvent.getHandle(tpRowMapToken_);
    const edm::ValueMap<int>* tpRowMap = tpRowMapHandle.isValid() ? tpRowMapHandle.product() : nullptr;

    const auto& bField = iSetup.getData(bFieldToken_);
    const float b_field = bField.inTesla(GlobalPoint(0.f, 0.f, 0.f)).z();
    const float cLight = CLHEP::c_light / 1.0E5;
    const float convertRtoPt = cLight * b_field;

    const size_t nTracks = tracksHandle.isValid() ? tracksHandle->size() : 0;
    std::vector<uint8_t> nStubs(nTracks, 0);
    std::vector<bool> genuine(nTracks, false), loose(nTracks, false), combinatoric(nTracks, false),
        unknown(nTracks, false);
    std::vector<float> tpPt(nTracks, -1.f), tpEta(nTracks, 0.f);
    std::vector<int32_t> tpPdgId(nTracks, 0), tpIdx(nTracks, assocHandle.isValid() ? -1 : -2);
    std::vector<bool> tpFromHardInteraction(nTracks, false);
    constexpr float kSentinel = -999.f;
    std::vector<float> tpPhi(nTracks, kSentinel), tpTanL(nTracks, kSentinel), tpCharge(nTracks, kSentinel);
    std::vector<float> tpPhi0(nTracks, kSentinel), tpD0(nTracks, kSentinel), tpZ0(nTracks, kSentinel);
    std::vector<float> tpRInv(nTracks, kSentinel);
    std::vector<float> tpVx(nTracks, kSentinel), tpVy(nTracks, kSentinel), tpVz(nTracks, kSentinel);

    for (size_t i = 0; i < nTracks; ++i) {
      const auto& track = (*tracksHandle)[i];
      nStubs[i] = track.getStubRefs().size();
      if (assocHandle.isValid()) {
        edm::Ptr<L1Track> ptr(tracksHandle, i);
        genuine[i] = assocHandle->isGenuine(ptr);
        loose[i] = assocHandle->isLooselyGenuine(ptr);
        combinatoric[i] = assocHandle->isCombinatoric(ptr);
        unknown[i] = assocHandle->isUnknown(ptr);
        const auto& tp = assocHandle->findTrackingParticlePtr(ptr);
        tpIdx[i] = l1tnano::tpIdx(tpRowMap, tp);
        if (tp.isNonnull()) {
          const float pt = tp->pt();
          const float phi = tp->phi();
          const float charge = static_cast<float>(tp->charge());
          const float vx = tp->vx();
          const float vy = tp->vy();
          const float vz = tp->vz();
          tpPt[i] = pt;
          tpEta[i] = tp->eta();
          tpPdgId[i] = tp->pdgId();
          tpFromHardInteraction[i] = (tp->eventId().event() == 0) && (tp->eventId().bunchCrossing() == 0);
          tpPhi[i] = phi;
          tpTanL[i] = std::sinh(tp->eta());  // tanL = pz/pt = sinh(eta)
          tpCharge[i] = charge;
          tpVx[i] = vx;
          tpVy[i] = vy;
          tpVz[i] = vz;
          // Propagation to the point of closest approach to the beamline, as in L1TrackNtupleMaker;
          // d0 follows the TTTrack sign convention.
          if (pt > 0.f && charge != 0.f) {
            tpRInv[i] = charge * convertRtoPt / pt;
            const float delx = -vx;
            const float dely = -vy;
            const float r2_inv = charge * convertRtoPt / pt / 2.0f;
            const float x0p = delx - (1.f / (2.f * r2_inv) * std::sin(phi));
            const float y0p = dely + (1.f / (2.f * r2_inv) * std::cos(phi));
            const float rp = std::sqrt(x0p * x0p + y0p * y0p);
            tpD0[i] = charge * rp - (1.f / (2.f * r2_inv));
            // phi at the point of closest approach, the one a helix built with d0 and z0 needs
            tpPhi0[i] = std::atan2(-r2_inv * x0p, r2_inv * y0p);
            const float delphi = reco::deltaPhi(phi, tpPhi0[i]);
            tpZ0[i] = vz + std::sinh(tp->eta()) * delphi / (2.0f * r2_inv);
          }
        }
      }
    }

    auto table = std::make_unique<nanoaod::FlatTable>(nTracks, trackTableName_, false, true);
    table->addColumn<uint8_t>("nStubs", nStubs, "number of stubs on the track");
    table->addColumn<bool>("genuine", genuine, "all stubs from the same TrackingParticle (TTTrackAssociationMap)");
    table->addColumn<bool>("looselyGenuine", loose, "at most one stub unmatched (TTTrackAssociationMap)");
    table->addColumn<bool>("combinatoric", combinatoric, "combinatoric fake (TTTrackAssociationMap)");
    table->addColumn<bool>("unknown", unknown, "no truth association (TTTrackAssociationMap)");
    table->addColumn<float>("tpPt", tpPt, "matched TrackingParticle pt (-1 if none)");
    table->addColumn<float>("tpEta", tpEta, "matched TrackingParticle eta");
    table->addColumn<int32_t>("tpPdgId", tpPdgId, "matched TrackingParticle pdgId");
    table->addColumn<int32_t>("tpIdx",
                              tpIdx,
                              std::string("TP of TTTrackAssociationMap::findTrackingParticlePtr, non-null iff "
                                          "looselyGenuine (one TP contributes to every stub except at most one, PS or 2S): ") +
                                  l1tnano::tpIdxDoc());
    table->addColumn<bool>(
        "tpFromHardInteraction", tpFromHardInteraction, "matched TrackingParticle from the hard interaction");
    table->addColumn<float>("tp_pt", tpPt, "matched TP pt (=tpPt; -999 if unmatched via tp_d0 gate)");
    table->addColumn<float>("tp_eta", tpEta, "matched TP eta (=tpEta)");
    table->addColumn<float>("tp_phi", tpPhi, "matched TP phi at production (rad); -999 if unmatched");
    table->addColumn<float>("tp_phi0",
                            tpPhi0,
                            "matched TP phi (rad) at the POCA to the beamline, the helix phi0 that goes with "
                            "tp_d0/tp_z0 (compare to L1TTrack_phi); -999 if unmatched");
    table->addColumn<float>("tp_tanL", tpTanL, "matched TP tanLambda = sinh(eta); -999 if unmatched");
    table->addColumn<float>("tp_charge", tpCharge, "matched TP charge; -999 if unmatched");
    table->addColumn<float>("tp_rInv",
                            tpRInv,
                            "matched TP curvature 1/R (1/cm) = tp_charge * c_light/1e5 * Bz(0,0,0) / tp_pt, the "
                            "L1TTrack_rInv convention (c_light/1e5 * Bz = 0.0114 GeV/cm at 3.8 T); -999 if unmatched "
                            "or neutral");
    table->addColumn<float>(
        "tp_d0",
        tpD0,
        "matched TP transverse impact parameter (cm) at POCA to the beamline, curvature-aware; "
        "sign matches L1TTrack_d0 (d0=x0*sin(phi)-y0*cos(phi)); nonzero for displaced/b-tracks; -999 if unmatched");
    table->addColumn<float>(
        "tp_z0", tpZ0, "matched TP longitudinal impact parameter z0 (cm) at POCA to the beamline; -999 if unmatched");
    table->addColumn<float>("tp_vx", tpVx, "matched TP production vertex x (cm); -999 if unmatched");
    table->addColumn<float>("tp_vy", tpVy, "matched TP production vertex y (cm); -999 if unmatched");
    table->addColumn<float>("tp_vz", tpVz, "matched TP production vertex z (cm); -999 if unmatched");
    iEvent.put(std::move(table));
  }

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<edm::InputTag>("tracks", edm::InputTag("l1tTTTracksFromTrackletEmulation", "Level1TTTracks"));
    desc.add<edm::InputTag>("truthAssociation", edm::InputTag("TTTrackAssociatorFromPixelDigis", "Level1TTTracks"));
    desc.add<edm::InputTag>("tpRowMap", edm::InputTag("l1tTrackingParticleTable"))
        ->setComment("L1TTP key -> row map from L1TrackingParticleTableProducer; tpIdx = -2 when absent");
    desc.add<std::string>("trackTableName", "L1TTrack");
    descriptions.addWithDefaultLabel(desc);
  }

private:
  const edm::EDGetTokenT<L1TrackCollection> tracksToken_;
  const edm::EDGetTokenT<AssocMap> assocToken_;
  const edm::EDGetTokenT<edm::ValueMap<int>> tpRowMapToken_;
  const edm::ESGetToken<MagneticField, IdealMagneticFieldRecord> bFieldToken_;
  const std::string trackTableName_;
};

DEFINE_FWK_MODULE(L1TrackTruthTableProducer);
