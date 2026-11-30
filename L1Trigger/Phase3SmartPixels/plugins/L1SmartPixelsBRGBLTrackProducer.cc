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
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsSurface.h"
#include "L1Trigger/Phase3SmartPixels/plugins/SmartPixelsBRGBLTTTrack.h"
#include "MagneticField/Engine/interface/MagneticField.h"
#include "MagneticField/Records/interface/IdealMagneticFieldRecord.h"

#include <atomic>
#include <chrono>
#include <cmath>
#include <memory>

namespace {
  namespace bg = smartpixels::brgbl;
  using bg::L1Track;
  using bg::L1TrackCollection;

  std::unique_ptr<const bg::Payload> loadPayload(const std::string& manifest) {
    const auto start = std::chrono::steady_clock::now();
    auto p = std::make_unique<const bg::Payload>(manifest);
    const std::chrono::duration<double> seconds = std::chrono::steady_clock::now() - start;
    edm::LogInfo("SmartPixelsBRGBL") << "payload " << p->manifestPath << " (manifest md5 " << p->manifestMd5
                                     << "): " << p->finalTable->size() << " final-fit entries, "
                                     << p->step1Table->size() << " step-1 keys (" << p->step1Table->invalid()
                                     << " invalid), built in " << seconds.count() << " s";
    return p;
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
  mutable std::atomic<unsigned long long> tracks_{0}, notReached_{0}, maximumCost_{0}, nonFinite_{0};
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
      payload_(loadPayload(cfg.getParameter<std::string>("payloadManifest"))),
      chain_(*payload_, cfg.getParameter<bool>("readWidths")),
      tracksPut_(produces<L1TrackCollection>("Level1TTTracks")),
      otPut_(produces<std::vector<TTTrackRef>>("Level1TTTracks")),
      sidecarPut_(produces<smartpixels::BRGBLSidecar>()) {}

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
    throw cms::Exception("Configuration")
        << recHits.size() - order.size() << " rec-hit modules lie outside the cluster table's scope";
  bg::ClusterStore store;
  int index = 0;
  for (const auto& [dsv, surf] : order) {
    const int s = smartpixels::surfaceIndex(surf);
    const auto* pdu = s >= 0 ? dynamic_cast<const PixelGeomDetUnit*>(geom.idToDet(DetId(dsv.detId()))) : nullptr;
    for (const auto& rh : dsv) {
      const int i = index++;
      if (pdu == nullptr || rh.notSent())
        continue;
      const auto gc = smartpixels::toGlobalCylindrical(pdu->toGlobal(rh.localPosition()));
      const auto gd = smartpixels::toGlobalDirection(*pdu, rh.cotAlpha(), rh.cotBeta(), rh.sigAlpha(), rh.sigBeta());
      store.add(s,
                gc.z,
                bg::Cluster{gc.r,
                            gc.phi,
                            gc.z,
                            gd.valid ? gd.dirPhi : bg::kNoDirection,
                            gd.valid ? gd.dirCotTheta : bg::kNoDirection,
                            i});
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
  for (size_t it = 0; it < ot.size(); ++it) {
    const L1Track& trk = ot[it];
    if (trk.nFitPars() != expectedOTFitParameters_)
      throw cms::Exception("Configuration")
          << "OT track with " << trk.nFitPars() << " fit parameters; " << expectedOTFitParameters_ << " expected";
    const bg::OTTrack t = bg::otTrack(trk);
    const bg::TrackResult res = chain_.run(t, store);

    if (t.finite) {
      L1Track::CovMat outCov;
      for (int a = 0; a < bg::kNPar; ++a)
        outCov(a, a) = res.info.variance[bg::kTTTrackOrder[a]];
      out.push_back(bg::withParameters(trk, res.fit, bField, outCov));
    } else {
      out.push_back(trk);
      ++nonFinite_;
    }
    refs.emplace_back(tracksHandle, it);
    notReached_ += (res.info.status & smartpixels::brgblstatus::kClusterNotReached) != 0;
    maximumCost_ += (res.info.status & smartpixels::brgblstatus::kMaximumCost) != 0;
    sidecar.trackInfo.push_back(res.info);
    sidecar.surfaceInfo.insert(sidecar.surfaceInfo.end(), res.surfaces.begin(), res.surfaces.end());
  }
  tracks_ += ot.size();
  iEvent.emplace(tracksPut_, std::move(out));
  iEvent.emplace(otPut_, std::move(refs));
  iEvent.emplace(sidecarPut_, std::move(sidecar));
}

void L1SmartPixelsBRGBLTrackProducer::endJob() {
  edm::LogInfo("SmartPixelsBRGBL") << tracks_.load() << " tracks; " << notReached_.load()
                                   << " with a cluster the OT helix does not reach, " << maximumCost_.load()
                                   << " whose kept combination is at the maximum cost, " << nonFinite_.load()
                                   << " passed through with a non-finite field";
}

void L1SmartPixelsBRGBLTrackProducer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<edm::InputTag>("tracks", edm::InputTag("l1tTTTracksFromTrackletEmulation", "Level1TTTracks"));
  desc.add<edm::InputTag>("recHits", edm::InputTag("spixSmartPixelsRecHits"));
  desc.add<std::string>("payloadManifest",
                        "L1Trigger/Phase3SmartPixels/data/brgbl_v1_four_surface_integer_canon_v6_mva/manifest.json")
      ->setComment("plain path or FileInPath of the payload manifest");
  desc.add<bool>("readWidths", true)->setComment("the board's read widths on the outer surfaces");
  desc.add<int>("expectedOTFitParameters", 5);
  desc.add<unsigned>("maxLayer", 4)->setComment("as the cluster table, so the cluster indices are its entries");
  desc.add<std::string>("discScope", "all");
  descriptions.add("l1tSmartPixelsBRGBLTrackProducer", desc);
}

DEFINE_FWK_MODULE(L1SmartPixelsBRGBLTrackProducer);
