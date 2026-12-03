// Produces what a SmartPixels sensor sends in each quantization scenario: one SmartPixelsRecHitCollection per
// scenario with every input cluster in its original DetSet order (a cluster the cap removes is flagged, not
// dropped), and one range-group vector per event in the same order.

#include "DataFormats/Common/interface/Handle.h"
#include "DataFormats/DetId/interface/DetId.h"
#include "DataFormats/GeometrySurface/interface/Bounds.h"
#include "DataFormats/GeometryVector/interface/GlobalPoint.h"
#include "DataFormats/GeometryVector/interface/GlobalVector.h"
#include "DataFormats/GeometryVector/interface/LocalPoint.h"
#include "DataFormats/GeometryVector/interface/LocalVector.h"
#include "DataFormats/NanoAOD/interface/FlatTable.h"
#include "DataFormats/Phase3SmartPixels/interface/SmartPixelsRecHit.h"
#include "DataFormats/Phase3SmartPixels/interface/SmartPixelsRecHitTruth.h"
#include "DataFormats/TrackerCommon/interface/TrackerTopology.h"
#include "FWCore/Common/interface/Provenance.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/EventSetup.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/FileInPath.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "Geometry/CommonTopologies/interface/PixelGeomDetUnit.h"
#include "Geometry/Records/interface/TrackerDigiGeometryRecord.h"
#include "Geometry/Records/interface/TrackerTopologyRcd.h"
#include "Geometry/TrackerGeometryBuilder/interface/TrackerGeometry.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsOutputEmulator.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsSurface.h"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cmath>
#include <memory>
#include <mutex>
#include <string>
#include <unordered_map>
#include <vector>

namespace so = smartpixels::outputs;

class SmartPixelsOutputEmulator : public edm::global::EDProducer<> {
public:
  explicit SmartPixelsOutputEmulator(const edm::ParameterSet& cfg);
  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions);
  void produce(edm::StreamID, edm::Event& event, const edm::EventSetup& setup) const override;
  void endJob() override;

private:
  void checkGeometry(const TrackerGeometry& geom, const TrackerTopology& topo) const;

  const edm::EDGetTokenT<SmartPixelsRecHitCollection> recHitToken_;
  const edm::EDGetTokenT<SmartPixelsRecHitTruthCollection> truthToken_;
  const edm::ESGetToken<TrackerGeometry, TrackerDigiGeometryRecord> geomToken_;
  const edm::ESGetToken<TrackerTopology, TrackerTopologyRcd> topoToken_;
  const std::vector<std::string> scenarioNames_;
  const bool testOutputs_;
  so::Payload payload_;
  std::vector<so::Scenario> scenarios_;
  mutable std::atomic<unsigned long long> nClusters_{0}, nClassT_{0};
  mutable std::atomic<bool> sourceChecked_{false};
  mutable std::once_flag geometryChecked_;
};

SmartPixelsOutputEmulator::SmartPixelsOutputEmulator(const edm::ParameterSet& cfg)
    : recHitToken_(consumes<SmartPixelsRecHitCollection>(cfg.getParameter<edm::InputTag>("smartPixelsRecHits"))),
      truthToken_(
          consumes<SmartPixelsRecHitTruthCollection>(cfg.getParameter<edm::InputTag>("smartPixelsRecHitTruth"))),
      geomToken_(esConsumes()),
      topoToken_(esConsumes()),
      scenarioNames_(cfg.getParameter<std::vector<std::string>>("scenarios")),
      testOutputs_(cfg.getParameter<bool>("testOutputs")) {
  payload_.load(edm::FileInPath(cfg.getParameter<std::string>("payloadManifest")).fullPath());
  for (const auto& name : scenarioNames_) {
    const auto it = payload_.scenarios.find(name);
    if (it == payload_.scenarios.end())
      throw cms::Exception("Configuration") << "SmartPixelsOutputEmulator: unknown quantization scenario '" << name
                                            << "' (the payload defines the trunc scenarios only)";
    scenarios_.push_back(it->second);
  }
  const auto truncfloat = payload_.scenarios.find("truncfloat");
  for (const auto& c : cfg.getParameter<std::vector<edm::ParameterSet>>("truncfloatCaps")) {
    if (truncfloat == payload_.scenarios.end())
      throw cms::Exception("Configuration")
          << "SmartPixelsOutputEmulator: truncfloatCaps, but the payload has no truncfloat";
    so::Scenario s = truncfloat->second;
    s.name = c.getParameter<std::string>("name");
    if (s.name.empty() || payload_.scenarios.count(s.name))
      throw cms::Exception("Configuration") << "SmartPixelsOutputEmulator: truncfloatCaps name '" << s.name
                                            << "' is empty or a payload scenario's";
    s.capPerSubarea = c.getParameter<int>("capPerSubarea");
    if (s.capPerSubarea < 1 || s.capPerSubarea > payload_.capPerSubarea)
      throw cms::Exception("Configuration") << "SmartPixelsOutputEmulator: truncfloatCaps " << s.name << ": a cap of "
                                            << s.capPerSubarea << ", outside 1-" << payload_.capPerSubarea;
    if (std::any_of(scenarios_.begin(), scenarios_.end(), [&](const auto& x) { return x.name == s.name; }))
      throw cms::Exception("Configuration") << "SmartPixelsOutputEmulator: scenario " << s.name << " given twice";
    scenarios_.push_back(s);
  }
  for (const auto& s : scenarios_) {
    produces<SmartPixelsRecHitCollection>(s.name);
    if (testOutputs_)
      produces<nanoaod::FlatTable>("test" + s.name);
  }
  produces<std::vector<uint16_t>>("rangeGroup");
}

void SmartPixelsOutputEmulator::produce(edm::StreamID, edm::Event& event, const edm::EventSetup& setup) const {
  const auto& geom = setup.getData(geomToken_);
  const auto& topo = setup.getData(topoToken_);
  const auto recHitHandle = event.getHandle(recHitToken_);
  const auto& recHits = *recHitHandle;
  const auto& truth = event.get(truthToken_);
  std::call_once(geometryChecked_, [&] { checkGeometry(geom, topo); });
  if (!sourceChecked_.exchange(true)) {
    const auto& rhCfg = edm::parameterSet(recHitHandle.provenance()->stable(), event.processHistory());
    if (rhCfg.getParameter<std::string>("angleSource") != "emu")
      throw cms::Exception("Configuration")
          << "SmartPixelsOutputEmulator: the rec hits' angleSource is '"
          << rhCfg.getParameter<std::string>("angleSource") << "'; the quantization scenarios need 'emu'";
  }
  std::vector<so::ClusterIn> in;
  in.reserve(recHits.dataSize());
  for (const auto& ds : recHits) {
    const DetId did(ds.detId());
    const auto ts = truth.find(ds.detId());
    if (ts == truth.end() || ts->size() != ds.size())
      throw cms::Exception("SmartPixelsRecHitTruthMisaligned")
          << "SmartPixelsOutputEmulator: rec hits and truth disagree on det " << ds.detId();
    const auto* pdu = dynamic_cast<const PixelGeomDetUnit*>(geom.idToDet(did));
    if (pdu == nullptr)
      throw cms::Exception("SmartPixelsOutputEmulator") << "no pixel geometry for det " << ds.detId();
    const GlobalVector ex = pdu->toGlobal(LocalVector(1., 0., 0.)), ez = pdu->toGlobal(LocalVector(0., 0., 1.));
    for (size_t j = 0; j < ds.size(); ++j) {
      const auto& rh = ds[j];
      const auto& tr = (*ts)[j];
      so::ClusterIn c;
      c.detId = ds.detId();
      c.idxInDet = static_cast<int>(j);
      c.localX = rh.localPosition().x();
      c.localY = rh.localPosition().y();
      c.cotAlpha = rh.cotAlpha();
      c.cotBeta = rh.cotBeta();
      c.hasAlpha = rh.hasAlpha();
      c.hasBeta = rh.hasBeta();
      c.emuClass = tr.emuClass();
      c.trueCotAlpha = tr.trueCotAlpha();
      c.trueCotBeta = tr.trueCotBeta();
      const auto gp = pdu->toGlobal(rh.localPosition());
      c.globalR = std::hypot(gp.x(), gp.y());
      c.globalPhi = std::atan2(gp.y(), gp.x());
      c.globalZ = gp.z();
      c.ex = {ex.x(), ex.y(), ex.z()};
      c.ez = {ez.x(), ez.y(), ez.z()};
      in.push_back(c);
    }
  }
  so::Emulator emu(payload_);
  std::vector<so::ClusterBase> base;
  emu.base(event.id().run(), event.luminosityBlock(), event.id().event(), in, base);
  unsigned long long nT = 0;
  for (const auto& b : base)
    nT += b.classT;
  nClusters_ += in.size();
  nClassT_ += nT;

  auto rangeGroup = std::make_unique<std::vector<uint16_t>>();
  rangeGroup->reserve(base.size());
  for (const auto& b : base)
    rangeGroup->push_back(so::Emulator::packRangeGroup(b));
  if (rangeGroup->size() != recHits.dataSize())
    throw cms::Exception("LogicError") << "SmartPixelsOutputEmulator: range-group size differs from the rec hits'";

  std::vector<size_t> tableRow;
  if (testOutputs_) {
    std::unordered_map<uint32_t, size_t> first;
    size_t k = 0;
    for (const auto& ds : recHits) {
      first[ds.detId()] = k;
      k += ds.size();
    }
    for (const auto& [ds, surf] : smartpixels::clusterTableOrder(recHits, topo, 4, 4))
      for (size_t j = 0; j < ds.size(); ++j)
        tableRow.push_back(first.at(ds.detId()) + j);
    if (tableRow.size() != in.size())
      throw cms::Exception("Configuration") << "SmartPixelsOutputEmulator: testOutputs needs every rec hit in the "
                                               "cluster table's scope (discScope sp, maxLayer 4)";
  }

  for (const auto& s : scenarios_) {
    auto out = std::make_unique<SmartPixelsRecHitCollection>();
    std::vector<so::ClusterOut> outs;
    if (testOutputs_)
      outs.reserve(in.size());
    size_t k = 0;
    for (const auto& ds : recHits) {
      SmartPixelsRecHitCollection::FastFiller fill(*out, ds.detId());
      for (size_t j = 0; j < ds.size(); ++j, ++k) {
        const auto& rh = ds[j];
        const so::ClusterOut o = emu.emulate(s, in[k], base[k]);
        SmartPixelsRecHit q(
            LocalPoint(static_cast<float>(o.localX), static_cast<float>(o.localY), rh.localPosition().z()),
            rh.localPositionError(),
            rh.detId(),
            rh.sizeX(),
            rh.sizeY(),
            rh.size(),
            rh.charge(),
            rh.cluster());
        q.setAngles(static_cast<float>(o.cotAlpha),
                    static_cast<float>(o.cotBeta),
                    rh.sigAlpha(),
                    rh.sigBeta(),
                    o.hasAlpha,
                    o.hasBeta);
        // the saturation flags describe the emulated angle, which a class-T angle and a quantized angle replace
        const bool replacedA = base[k].classT || (s.bitsB > 0 && o.hasAlpha);
        const bool replacedB = base[k].classT || (s.bitsA > 0 && o.hasBeta);
        q.setSaturation(rh.satAlpha() && !replacedA, rh.satBeta() && !replacedB);
        q.setRangeFlags(o.flagAlpha, o.flagBeta);
        q.setNotSent(!o.sent);
        fill.push_back(q);
        if (testOutputs_)
          outs.push_back(o);
      }
    }
    if (testOutputs_) {
      const size_t n = in.size();
      std::vector<int32_t> sent(n), tx(n), ty(n), link(n), pool(n), signA(n), signB(n), cls(n), drawPos(n), exact(n),
          ix(n), iy(n), codeA(n), codeB(n), flagA(n), flagB(n);
      std::vector<uint32_t> det(n);
      std::vector<uint16_t> idx(n);
      for (size_t r = 0; r < n; ++r) {
        const size_t i = tableRow[r];
        const auto& b = base[i];
        const auto& o = outs[i];
        det[r] = in[i].detId;
        idx[r] = static_cast<uint16_t>(in[i].idxInDet);
        sent[r] = o.sent;
        tx[r] = b.tx;
        ty[r] = b.ty;
        link[r] = b.link;
        pool[r] = b.pool;
        signA[r] = b.sA < 0. ? -1 : 1;
        signB[r] = b.sB < 0. ? -1 : 1;
        cls[r] = b.classT;
        drawPos[r] = static_cast<int32_t>(b.drawPos);
        exact[r] = b.exactCell;
        ix[r] = static_cast<int32_t>(o.ixLocalX);
        iy[r] = static_cast<int32_t>(o.iyLocalY);
        codeA[r] = o.codeAlpha;
        codeB[r] = o.codeBeta;
        flagA[r] = o.flagAlpha;
        flagB[r] = o.flagBeta;
      }
      const std::string t = "TEST-ONLY (" + s.name + " emulator output, cluster-table order): ";
      std::string suffix = s.name;
      suffix[0] = static_cast<char>(std::toupper(static_cast<unsigned char>(suffix[0])));
      auto tab = std::make_unique<nanoaod::FlatTable>(n, "L1TSmartPixelsClusterOut" + suffix, false, false);
      tab->addColumn<uint32_t>("detId", det, t + "module rawId");
      tab->addColumn<uint16_t>("idxInDet", idx, t + "position of the cluster within its module");
      tab->addColumn<int32_t>(
          "sent", sent, t + "1 = sent (the cap of " + std::to_string(s.capPerSubarea) + " per 2.4 mm sub-area by pT)");
      tab->addColumn<int32_t>("tx", tx, t + "sub-area index along CMS local x from the module edge");
      tab->addColumn<int32_t>("ty", ty, t + "sub-area index along CMS local y from the module edge");
      tab->addColumn<int32_t>("link", link, t + "link code surface*10000 + ring*100 + (globalZ > 0)*10 + facing");
      tab->addColumn<int32_t>("rangeGroup", pool, t + "range group (pool) of the link");
      tab->addColumn<int32_t>("signA", signA, t + "range-group sign of SmartPixels alpha (CMS cotBeta)");
      tab->addColumn<int32_t>("signB", signB, t + "range-group sign of SmartPixels beta (CMS cotAlpha)");
      tab->addColumn<int32_t>("classT", cls, "TEST-ONLY TRUTH-ONLY: the cluster has angle truth (network draw)");
      tab->addColumn<int32_t>(
          "drawPos", drawPos, "TEST-ONLY TRUTH-ONLY: draw-order position of the network residual, -1 none");
      tab->addColumn<int32_t>("exactCell", exact, "TEST-ONLY TRUTH-ONLY: the true-angle cell had >= 20 entries");
      tab->addColumn<int32_t>("ixLocalX", ix, t + "position code index along CMS local x (0 if not quantized)");
      tab->addColumn<int32_t>("iyLocalY", iy, t + "position code index along CMS local y (0 if not quantized)");
      tab->addColumn<int32_t>("codeAlpha", codeA, t + "CMS cotAlpha (SmartPixels beta) angle code");
      tab->addColumn<int32_t>("codeBeta", codeB, t + "CMS cotBeta (SmartPixels alpha) angle code");
      tab->addColumn<int32_t>("flagAlpha", flagA, t + "CMS cotAlpha range flag: -1 under, +1 over");
      tab->addColumn<int32_t>("flagBeta", flagB, t + "CMS cotBeta range flag: -1 under, +1 over");
      event.put(std::move(tab), "test" + s.name);
    }
    event.put(std::move(out), s.name);
  }
  event.put(std::move(rangeGroup), "rangeGroup");
}

void SmartPixelsOutputEmulator::checkGeometry(const TrackerGeometry& geom, const TrackerTopology& topo) const {
  size_t inScope = 0;
  for (const auto* det : geom.detUnits()) {
    const DetId id = det->geographicalId();
    if (id.det() != DetId::Tracker)
      continue;
    const unsigned surf = smartpixels::surfaceCode(id, topo, 4, 4);
    if (surf == 0)
      continue;
    ++inScope;
    const so::ModuleInfo* m = payload_.module(id.rawId());
    if (m == nullptr)
      throw cms::Exception("SmartPixelsOutputPayload")
          << "module " << id.rawId() << " (surface " << surf << ") is not in the output payload's module table";
    const bool disc = smartpixels::isDiscSurface(surf);
    const int ring = disc ? static_cast<int>(topo.pxfBlade(id)) : static_cast<int>(topo.pxbModule(id));
    const GlobalPoint o = det->toGlobal(LocalPoint(0., 0., 0.));
    const GlobalVector ez = det->toGlobal(LocalVector(0., 0., 1.));
    const int facing =
        disc ? (ez.z() > 0.f) : (static_cast<double>(ez.x()) * o.x() + static_cast<double>(ez.y()) * o.y() > 0.);
    const Bounds& b = det->surface().bounds();
    if (m->surface != static_cast<int>(surf) || m->disc != disc || m->ring != ring || m->facing != facing ||
        std::abs(m->hw - 0.5 * b.width()) > 1e-6 || std::abs(m->hl - 0.5 * b.length()) > 1e-6)
      throw cms::Exception("SmartPixelsOutputPayload")
          << "module " << id.rawId() << ": the payload has surface/ring/facing/hw/hl " << m->surface << "/" << m->ring
          << "/" << m->facing << "/" << m->hw << "/" << m->hl << ", the geometry " << surf << "/" << ring << "/"
          << facing << "/" << 0.5 * b.width() << "/" << 0.5 * b.length();
  }
  if (inScope != payload_.modules().size())
    throw cms::Exception("SmartPixelsOutputPayload")
        << "the geometry has " << inScope << " modules on IL1-IL4, ID1-ID4, "
        << "the payload's module table " << payload_.modules().size();
}

void SmartPixelsOutputEmulator::endJob() {
  if (nClusters_ > 0 && nClassT_ == 0)
    throw cms::Exception("SmartPixelsTruthMissing")
        << "SmartPixelsOutputEmulator: " << nClusters_ << " clusters and none with angle truth: the trunc quantization "
        << "scenarios would carry the CNN stand-in's angle everywhere";
}

void SmartPixelsOutputEmulator::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<edm::InputTag>("smartPixelsRecHits", edm::InputTag("spixSmartPixelsRecHits"));
  desc.add<edm::InputTag>("smartPixelsRecHitTruth", edm::InputTag("spixSmartPixelsRecHits"));
  desc.add<std::string>("payloadManifest", "L1Trigger/Phase3SmartPixels/data/smartpixels_outputs/v2/manifest.json")
      ->setComment("FileInPath of the output payload (network library, link tables, size-blind errors)");
  desc.add<std::vector<std::string>>("scenarios", {"truncfloat", "trunc4744", "trunc4444"});
  edm::ParameterSetDescription cap;
  cap.add<std::string>("name");
  cap.add<int>("capPerSubarea");
  desc.addVPSet("truncfloatCaps", cap, {})
      ->setComment("further outputs named here: truncfloat with a lower cap of clusters per sub-area");
  desc.add<bool>("testOutputs", false)
      ->setComment(
          "Test only: also produce one table of the emulator's integer outputs per scenario.");
  descriptions.add("spixSmartPixelsOutputs", desc);
}

DEFINE_FWK_MODULE(SmartPixelsOutputEmulator);
