#include "DataFormats/L1TrackTrigger/interface/TTTrack.h"
#include "DataFormats/L1TrackTrigger/interface/TTTypes.h"
#include "DataFormats/Phase3SmartPixels/interface/SmartPixelsFrames.h"
#include "DataFormats/Phase3SmartPixels/interface/SmartPixelsRecHit.h"
#include "DataFormats/TrackerCommon/interface/TrackerTopology.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/EventSetup.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "Geometry/CommonTopologies/interface/PixelGeomDetUnit.h"
#include "Geometry/Records/interface/TrackerDigiGeometryRecord.h"
#include "Geometry/Records/interface/TrackerTopologyRcd.h"
#include "Geometry/TrackerGeometryBuilder/interface/TrackerGeometry.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBL.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsSurface.h"
#include "MagneticField/Engine/interface/MagneticField.h"
#include "MagneticField/Records/interface/IdealMagneticFieldRecord.h"

#include <cmath>
#include <memory>

namespace {
  using L1Track = TTTrack<Ref_Phase2TrackerDigi_>;
  using L1TrackCollection = std::vector<L1Track>;
  namespace bg = smartpixels::brgbl;

  int chainSurface(unsigned code) {
    if (code >= 1 && code <= 4)
      return code - 1;
    if (code >= smartpixels::kDiscSurfaceOffset + 1 && code <= smartpixels::kDiscSurfaceOffset + 4)
      return code - smartpixels::kDiscSurfaceOffset + 3;
    return -1;
  }
}  // namespace

class L1SmartPixelsBRGBLTrackProducer : public edm::global::EDProducer<> {
public:
  explicit L1SmartPixelsBRGBLTrackProducer(const edm::ParameterSet&);
  void produce(edm::StreamID, edm::Event&, const edm::EventSetup&) const override;
  void endJob() override;
  static void fillDescriptions(edm::ConfigurationDescriptions&);

private:
  const edm::EDGetTokenT<L1TrackCollection> tracksToken_;
  const edm::EDGetTokenT<SmartPixelsRecHitCollection> recHitsToken_;
  const edm::ESGetToken<TrackerGeometry, TrackerDigiGeometryRecord> geomToken_;
  const edm::ESGetToken<TrackerTopology, TrackerTopologyRcd> topoToken_;
  const edm::ESGetToken<MagneticField, IdealMagneticFieldRecord> fieldToken_;
  const int expectedOTFitParameters_;
  const unsigned maxLayer_, maxDisk_;
  const std::unique_ptr<const bg::Payload> payload_;
  const bg::Chain chain_;
  const edm::EDPutTokenT<L1TrackCollection> tracksPut_;
  const edm::EDPutTokenT<std::vector<TTTrackRef>> otPut_;
  const edm::EDPutTokenT<smartpixels::BRGBLSidecar> sidecarPut_;
};

L1SmartPixelsBRGBLTrackProducer::L1SmartPixelsBRGBLTrackProducer(const edm::ParameterSet& cfg)
    : tracksToken_(consumes(cfg.getParameter<edm::InputTag>("tracks"))),
      recHitsToken_(consumes(cfg.getParameter<edm::InputTag>("recHits"))),
      geomToken_(esConsumes()),
      topoToken_(esConsumes()),
      fieldToken_(esConsumes()),
      expectedOTFitParameters_(cfg.getParameter<int>("expectedOTFitParameters")),
      maxLayer_(cfg.getParameter<unsigned>("maxLayer")),
      maxDisk_(smartpixels::discScopeMaxDisk(cfg.getParameter<std::string>("discScope"))),
      payload_(std::make_unique<const bg::Payload>(cfg.getParameter<std::string>("payloadManifest"))),
      chain_(*payload_, cfg.getParameter<bool>("readWidths")),
      tracksPut_(produces<L1TrackCollection>("Level1TTTracks")),
      otPut_(produces<std::vector<TTTrackRef>>("Level1TTTracks")),
      sidecarPut_(produces<smartpixels::BRGBLSidecar>()) {
  edm::LogInfo("SmartPixelsBRGBL") << "payload " << payload_->manifestPath << " (manifest md5 " << payload_->manifestMd5
                                   << "): " << payload_->finalTable->size() << " final and "
                                   << payload_->step1Table->size() << " step-1 coefficient sets";
}

void L1SmartPixelsBRGBLTrackProducer::produce(edm::StreamID, edm::Event& iEvent, const edm::EventSetup& iSetup) const {
  const auto tracksHandle = iEvent.getHandle(tracksToken_);
  const auto& recHits = iEvent.get(recHitsToken_);
  const auto& geom = iSetup.getData(geomToken_);
  const auto& topo = iSetup.getData(topoToken_);
  const double bField = iSetup.getData(fieldToken_).inTesla(GlobalPoint(0, 0, 0)).z();

  // The clusters in cluster-table order, so that every index points at its table entry; a cluster the sensor does
  // not send keeps its index unused.
  const auto order = smartpixels::clusterTableOrder(recHits, topo, maxLayer_, maxDisk_);
  if (order.size() != recHits.size())
    throw cms::Exception("SmartPixelsBRGBL") << recHits.size() - order.size()
                                             << " rec-hit modules lie outside the cluster table's scope";
  bg::ClusterStore store;
  int index = 0;
  for (const auto& [dsv, surf] : order) {
    const int s = chainSurface(surf);
    const auto* pdu = s >= 0 ? dynamic_cast<const PixelGeomDetUnit*>(geom.idToDet(DetId(dsv.detId()))) : nullptr;
    for (const auto& rh : dsv) {
      const int i = index++;
      if (pdu == nullptr || rh.notSent())
        continue;
      const auto gc = smartpixels::toGlobalCylindrical(pdu->toGlobal(rh.localPosition()));
      const auto gd = smartpixels::toGlobalDirection(*pdu, rh.cotAlpha(), rh.cotBeta(), rh.sigAlpha(), rh.sigBeta());
      store.add(s,
                gc.z,
                bg::Cluster{gc.r, gc.phi, gc.z, gd.valid ? gd.dirPhi : -999., gd.valid ? gd.dirCotTheta : -999., i});
    }
  }
  store.finalize();

  const auto& ot = *tracksHandle;
  L1TrackCollection out;
  std::vector<TTTrackRef> refs;
  smartpixels::BRGBLSidecar sidecar;
  out.reserve(ot.size());
  refs.reserve(ot.size());
  sidecar.trackInfo.reserve(ot.size());
  sidecar.surfaceInfo.reserve(bg::kNSurf * ot.size());
  constexpr std::array<int, bg::kNPar> kToTTTrack{{bg::kRInv, bg::kPhi0, bg::kTanL, bg::kZ0, bg::kD0}};
  for (size_t it = 0; it < ot.size(); ++it) {
    const L1Track& trk = ot[it];
    if (trk.nFitPars() != expectedOTFitParameters_)
      throw cms::Exception("SmartPixelsBRGBL") << "OT track with " << trk.nFitPars() << " fit parameters; "
                                               << expectedOTFitParameters_ << " expected";
    bg::OTTrack t;
    t.p = {trk.d0(), trk.z0(), trk.rInv(), trk.phi(), trk.tanL()};
    t.pt = trk.momentum().perp();
    t.eta = std::asinh(trk.tanL());
    const auto& cov = trk.helixCovMat();
    t.inputs = {float(trk.rInv()),
                float(trk.phi()),
                float(trk.tanL()),
                float(trk.z0()),
                float(trk.d0()),
                float(cov(0, 0)),
                float(cov(1, 1)),
                float(cov(2, 2)),
                float(cov(3, 3)),
                float(cov(4, 4)),
                float(trk.chi2XYRed()),
                float(trk.chi2ZRed()),
                float(trk.chi2BendRed()),
                float(trk.getStubRefs().size()),
                float(trk.trkMVA1())};
    for (int b = 0; b < 7; ++b)
      t.inputs[15 + b] = (trk.hitPattern() >> b) & 1;

    const bg::TrackResult res = chain_.run(t, store);

    L1Track::CovMat outCov;
    if (res.keptSet) {
      for (int a = 0; a < bg::kNPar; ++a)
        for (int b = a; b < bg::kNPar; ++b) {
          const int i = kToTTTrack[a], j = kToTTTrack[b];
          outCov(a, b) = res.keptSet->cov(i, j) * res.mirror(i) * res.mirror(j);
        }
    } else
      outCov = cov;
    L1Track track(res.fit[bg::kRInv],
                  res.fit[bg::kPhi0],
                  res.fit[bg::kTanL],
                  res.fit[bg::kZ0],
                  res.fit[bg::kD0],
                  trk.chi2XY(),
                  trk.chi2Z(),
                  trk.trkMVA1(),
                  trk.trkMVA2(),
                  trk.trkMVA3(),
                  trk.hitPattern(),
                  trk.nFitPars(),
                  bField,
                  trk.phiSector(),
                  trk.etaSector(),
                  trk.chi2BendRed(),
                  trk.trackSeedType(),
                  outCov);
    track.setStubRefs(trk.getStubRefs());
    track.setTrackWordBits();
    out.push_back(std::move(track));
    refs.emplace_back(tracksHandle, it);
    sidecar.trackInfo.push_back(res.info);
    sidecar.surfaceInfo.insert(sidecar.surfaceInfo.end(), res.surfaces.begin(), res.surfaces.end());
  }
  iEvent.emplace(tracksPut_, std::move(out));
  iEvent.emplace(otPut_, std::move(refs));
  iEvent.emplace(sidecarPut_, std::move(sidecar));
}

void L1SmartPixelsBRGBLTrackProducer::endJob() {
  const auto made = payload_->finalTable->misses() + payload_->step1Table->misses();
  if (made > 0)
    edm::LogWarning("SmartPixelsBRGBL") << made << " coefficient sets were made on the fly for keys outside the "
                                        << "payload's reachable list (final " << payload_->finalTable->misses()
                                        << ", step 1 " << payload_->step1Table->misses() << ")";
  else
    edm::LogInfo("SmartPixelsBRGBL") << "no coefficient set was made outside the payload's reachable list";
}

void L1SmartPixelsBRGBLTrackProducer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<edm::InputTag>("tracks", edm::InputTag("l1tTTTracksFromTrackletEmulation", "Level1TTTracks"));
  desc.add<edm::InputTag>("recHits", edm::InputTag("spixSmartPixelsRecHits"));
  desc.add<std::string>("payloadManifest", "L1Trigger/Phase3SmartPixels/data/brgbl_v1/manifest.json")
      ->setComment("plain path or FileInPath of the payload manifest");
  desc.add<bool>("readWidths", true)->setComment("the board's read widths on the outer surfaces");
  desc.add<int>("expectedOTFitParameters", 5);
  desc.add<unsigned>("maxLayer", 4)->setComment("as the cluster table, so the cluster indices are its entries");
  desc.add<std::string>("discScope", "all");
  descriptions.addWithDefaultLabel(desc);
}

DEFINE_FWK_MODULE(L1SmartPixelsBRGBLTrackProducer);
