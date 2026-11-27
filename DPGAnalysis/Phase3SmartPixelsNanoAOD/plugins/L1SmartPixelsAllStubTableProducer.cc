// Table of the complete OT stub collection the L1 track finder reads, unfiltered and in collection order,
// so that the index in the table equals the TTStubRef key (the track-stub link tables rely on it).

#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/stream/EDProducer.h"
#include "FWCore/Framework/interface/EventSetup.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/Exception.h"

#include "DPGAnalysis/Phase2L1TNanoAOD/interface/L1TPRowLink.h"
#include "DataFormats/Common/interface/DetSetVectorNew.h"
#include "DataFormats/L1TrackTrigger/interface/TTStub.h"
#include "DataFormats/L1TrackTrigger/interface/TTTypes.h"
#include "DataFormats/NanoAOD/interface/FlatTable.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsOTClusterTruth.h"
#include "SimDataFormats/Associations/interface/TTClusterAssociationMap.h"
#include "SimDataFormats/Associations/interface/TTStubAssociationMap.h"
#include "SimDataFormats/TrackingAnalysis/interface/TrackingParticle.h"

#include "DataFormats/TrackerCommon/interface/TrackerTopology.h"
#include "Geometry/TrackerGeometryBuilder/interface/TrackerGeometry.h"
#include "Geometry/Records/interface/TrackerDigiGeometryRecord.h"
#include "Geometry/Records/interface/TrackerTopologyRcd.h"
#include "Geometry/CommonTopologies/interface/GeomDet.h"
#include "Geometry/CommonTopologies/interface/Topology.h"
// Phase-2 OT reuses the strip-tracker subdetId numbering: barrel is TOB, endcap is TID.
#include "DataFormats/SiStripDetId/interface/StripSubdetector.h"

#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

class L1SmartPixelsAllStubTableProducer : public edm::stream::EDProducer<> {
public:
  explicit L1SmartPixelsAllStubTableProducer(const edm::ParameterSet& cfg)
      : stubsToken_(consumes<TTStubDetSetVec>(cfg.getParameter<edm::InputTag>("stubs"))),
        geomToken_(esConsumes<TrackerGeometry, TrackerDigiGeometryRecord>()),
        topoToken_(esConsumes<TrackerTopology, TrackerTopologyRcd>()),
        tableName_(cfg.getParameter<std::string>("tableName")),
        doTruth_(cfg.getParameter<bool>("doTruth")) {
    if (doTruth_) {
      truthToken_ = consumes<TTStubAssociationMap<Ref_Phase2TrackerDigi_>>(
          cfg.getParameter<edm::InputTag>("stubTruth"));
      clusterTruthToken_ = consumes<TTClusterAssociationMap<Ref_Phase2TrackerDigi_>>(
          cfg.getParameter<edm::InputTag>("clusterTruth"));
      tpRowMapToken_ = consumes<edm::ValueMap<int>>(cfg.getParameter<edm::InputTag>("tpRowMap"));
    }
    produces<nanoaod::FlatTable>();
  }

  void produce(edm::Event& iEvent, const edm::EventSetup& iSetup) override {
    // A handle is needed to form the TTStubRef that queries the association map.
    edm::Handle<TTStubDetSetVec> stubHandle;
    iEvent.getByToken(stubsToken_, stubHandle);
    const auto& stubs = *stubHandle;
    const TrackerGeometry& geom = iSetup.getData(geomToken_);
    const TrackerTopology& topo = iSetup.getData(topoToken_);

    edm::Handle<TTStubAssociationMap<Ref_Phase2TrackerDigi_>> truth;
    edm::Handle<TTClusterAssociationMap<Ref_Phase2TrackerDigi_>> clusterTruth;
    edm::Handle<edm::ValueMap<int>> tpRowMapHandle;
    if (doTruth_) {
      iEvent.getByToken(truthToken_, truth);
      iEvent.getByToken(clusterTruthToken_, clusterTruth);
      iEvent.getByToken(tpRowMapToken_, tpRowMapHandle);
    }
    const edm::ValueMap<int>* tpRowMap = tpRowMapHandle.isValid() ? tpRowMapHandle.product() : nullptr;

    std::vector<int32_t> tpIdx, tpIdxInner, tpIdxOuter;
    std::vector<float> tpPt;
    std::vector<bool> tpGenuine, tpCombinatoric, tpUnknown;

    std::vector<uint8_t> layer;
    std::vector<bool> isBarrel, isPS, isTilted, isFlipped;
    std::vector<uint32_t> detId;
    std::vector<float> x, y, z, r, phi, bend, innerStrip;

    for (auto ds = stubs.begin(); ds != stubs.end(); ++ds) {
      for (auto st = ds->begin(); st != ds->end(); ++st) {
        // Global position of the inner cluster, as L1TrackNtupleMaker defines the stub position.
        const DetId did = geom.idToDet(st->clusterRef(0)->getDetId())->geographicalId();
        const MeasurementPoint coords = st->clusterRef(0)->findAverageLocalCoordinatesCentered();
        const GeomDet* det = geom.idToDet(did);
        const GlobalPoint pos = det->surface().toGlobal(det->topology().localPosition(coords));
        // Flipped as L1FPGATrackProducer derives it: the outer cluster is closer to the origin than the inner one.
        const GeomDet* detOuter = geom.idToDet(st->clusterRef(1)->getDetId());
        const GlobalPoint posOuter = detOuter->surface().toGlobal(
            detOuter->topology().localPosition(st->clusterRef(1)->findAverageLocalCoordinatesCentered()));

        const bool barrel = (did.subdetId() == StripSubdetector::TOB);
        const TTStubRef ref = edmNew::makeRefTo(stubHandle, st);
        if (ref.key() != detId.size())
          throw cms::Exception("SmartPixelsStubRowKeyMismatch")
              << tableName_ << " row " << detId.size() << " holds stub key " << ref.key()
              << "; otStubIdx on the on-track stub tables assumes row == key";
        const int lay = static_cast<int>(topo.layer(did));
        const Phase2Tracker::BarrelModuleTilt tilt = topo.barrelTiltTypeP2(did);

        detId.push_back(did.rawId());
        isBarrel.push_back(barrel);
        isPS.push_back(geom.getDetectorType(did) == TrackerGeometry::ModuleType::Ph2PSP);
        isTilted.push_back(barrel && (tilt == Phase2Tracker::BarrelModuleTilt::tiltedZminus ||
                                      tilt == Phase2Tracker::BarrelModuleTilt::tiltedZplus));
        layer.push_back(static_cast<uint8_t>(barrel ? lay : 10 + lay));
        x.push_back(pos.x());
        y.push_back(pos.y());
        z.push_back(pos.z());
        r.push_back(std::hypot(pos.x(), pos.y()));
        phi.push_back(std::atan2(pos.y(), pos.x()));
        bend.push_back(static_cast<float>(st->bendFE()));
        innerStrip.push_back(static_cast<float>(st->innerClusterPosition()));
        isFlipped.push_back(posOuter.mag() < pos.mag());

        if (doTruth_) {
          const edm::Ptr<TrackingParticle> tp = truth->findTrackingParticlePtr(ref);
          tpIdx.push_back(l1tnano::tpIdx(tpRowMap, tp));
          tpIdxInner.push_back(
              l1tnano::tpIdx(tpRowMap, smartpixels::dominantTrackingParticle(*clusterTruth, st->clusterRef(0))));
          tpIdxOuter.push_back(
              l1tnano::tpIdx(tpRowMap, smartpixels::dominantTrackingParticle(*clusterTruth, st->clusterRef(1))));
          tpPt.push_back(tp.isNull() ? -999.f : static_cast<float>(tp->pt()));
          tpGenuine.push_back(truth->isGenuine(ref));
          tpCombinatoric.push_back(truth->isCombinatoric(ref));
          tpUnknown.push_back(truth->isUnknown(ref));
        }
      }
    }

    auto tab = std::make_unique<nanoaod::FlatTable>(detId.size(), tableName_, false, false);
    tab->addColumn<uint8_t>("layer", layer,
                            "tracker layer/disk id: barrel L1..L6 = 1..6, endcap disk d = 10+d");
    tab->addColumn<bool>("isBarrel", isBarrel, "stub in the OT barrel (TOB) vs endcap");
    tab->addColumn<bool>("isPS", isPS,
                         "PS module (macro-pixel + strip sensors; lower sensor of type Ph2PSP), false = 2S "
                         "(strip + strip). The L1 track finder's per-stub isPSmodule (trackerDTC::Setup): disk "
                         "seeds take PS stubs only, and a 2S disk stub carries no measured r there");
    tab->addColumn<bool>("isTilted", isTilted,
                         "barrel module in a tilted ring (TrackerTopology::barrelTiltTypeP2 tiltedZminus or "
                         "tiltedZplus; only the PS layers L1-L3 have them), false for flat barrel rings and "
                         "every endcap module. The L1 track finder's per-stub tiltedBarrel, which scales the "
                         "KF's z variance");
    tab->addColumn<uint32_t>("detId", detId, "module rawId carrying the stub");
    tab->addColumn<float>("x", x, "stub global x [cm]");
    tab->addColumn<float>("y", y, "stub global y [cm]");
    tab->addColumn<float>("z", z, "stub global z [cm]");
    tab->addColumn<float>("r", r, "stub global cylindrical r = hypot(x,y) [cm]");
    tab->addColumn<float>("phi", phi, "stub global phi = atan2(y,x) [rad], full float");
    tab->addColumn<float>("bend", bend,
                          "stub FE bend, TTStub::bendFE(): the strip displacement between the two sensors in "
                          "full-strip units, half-strip granularity (the OT's analogue of the SmartPixels "
                          "cotAlpha). The track finder reads the back-end bend code instead (bendBE, encoded "
                          "per module; the bend field of L1TOTStubDTC's DTC word)",
                          /*mantissaBits=*/12);
    tab->addColumn<float>("innerStrip", innerStrip,
                          "TTStub::innerClusterPosition(): the inner cluster's position across the strips, in strip "
                          "units (the L1TStub strip of the track finder). With isFlipped it gives the hardware fit's "
                          "2S disc correction alpha = +-((int)innerStrip - 509.5) * pitch / r^2 (L1TStub::alpha)");
    tab->addColumn<bool>("isFlipped", isFlipped,
                         "module flipped: the outer cluster's global position is closer to the origin than the inner "
                         "one's (L1FPGATrackProducer isFlipped); it sets the sign of the 2S disc alpha");
    if (doTruth_) {
      tab->addColumn<int32_t>("tpIdx", tpIdx,
                              std::string("TRUTH-ONLY, the stub's principal TP (TTStubAssociationMap::"
                                          "findTrackingParticlePtr, non-null iff tpGenuine): ") +
                                  l1tnano::tpIdxDoc());
      tab->addColumn<int32_t>("tpIdxInner", tpIdxInner,
                              std::string("TRUTH-ONLY, owner of the stub's INNER-sensor cluster (TTStub clusterRef(0), "
                                          "the lower sensor of the stack): its dominant contributor in the "
                                          "TTClusterAssociationMap (largest summed TP pT over its strip simlinks; "
                                          "equals findTrackingParticlePtr for a genuine cluster, also set for a "
                                          "combinatoric one). Same encoding: ") +
                                  l1tnano::tpIdxDoc());
      tab->addColumn<int32_t>("tpIdxOuter", tpIdxOuter,
                              std::string("TRUTH-ONLY, owner of the stub's OUTER-sensor cluster (TTStub clusterRef(1), "
                                          "the upper sensor), defined as tpIdxInner. Same encoding: ") +
                                  l1tnano::tpIdxDoc());
      tab->addColumn<float>("tpPt", tpPt, "TRUTH-ONLY: pT [GeV] of the associated TP", 10);
      tab->addColumn<bool>("tpGenuine", tpGenuine,
                           "TRUTH-ONLY: both clusters from the same TP");
      tab->addColumn<bool>("tpCombinatoric", tpCombinatoric,
                           "TRUTH-ONLY: clusters from DIFFERENT TPs -- a genuinely fake stub");
      tab->addColumn<bool>("tpUnknown", tpUnknown,
                           "TRUTH-ONLY: no TP association (noise, or out-of-time pileup)");
    }
    tab->setDoc(
        "EVERY Outer-Tracker stub offered to the L1 track finder (no trackIdx: most of these "
        "are on no track, which is the point). Post front-end pT gate, so already the reduced "
        "collection the finder receives. Use with L1TSmartPixelsCluster for IT-vs-OT "
        "combinatorics; the on-track subset is L1TTrackStub / L1TExtTrackStub, whose otStubIdx is "
        "the row here (row == TTStubRef key).");
    iEvent.put(std::move(tab));
  }

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<edm::InputTag>("stubs", edm::InputTag("TTStubsFromPhase2TrackerDigis", "StubAccepted"))
        ->setComment("the stub collection the tracklet chain consumes");
    desc.add<std::string>("tableName", "L1TOTStub");
    desc.add<bool>("doTruth", true)
        ->setComment("add the truth-only tp columns");
    desc.add<edm::InputTag>("stubTruth",
                            edm::InputTag("TTStubAssociatorFromPixelDigis", "StubAccepted"))
        ->setComment("stub truth association, given without a process name");
    desc.add<edm::InputTag>("clusterTruth",
                            edm::InputTag("TTClusterAssociatorFromPixelDigis", "ClusterAccepted"))
        ->setComment("cluster truth association behind tpIdxInner and tpIdxOuter, given without a process name");
    desc.add<edm::InputTag>("tpRowMap", edm::InputTag("l1tTrackingParticleTable"))
        ->setComment("L1TTP key -> row map from L1TrackingParticleTableProducer; tpIdx = -2 when absent");
    descriptions.addWithDefaultLabel(desc);
  }

private:
  const edm::EDGetTokenT<TTStubDetSetVec> stubsToken_;
  const edm::ESGetToken<TrackerGeometry, TrackerDigiGeometryRecord> geomToken_;
  const edm::ESGetToken<TrackerTopology, TrackerTopologyRcd> topoToken_;
  edm::EDGetTokenT<TTStubAssociationMap<Ref_Phase2TrackerDigi_>> truthToken_;
  edm::EDGetTokenT<TTClusterAssociationMap<Ref_Phase2TrackerDigi_>> clusterTruthToken_;
  edm::EDGetTokenT<edm::ValueMap<int>> tpRowMapToken_;
  const std::string tableName_;
  const bool doTruth_;
};

DEFINE_FWK_MODULE(L1SmartPixelsAllStubTableProducer);
