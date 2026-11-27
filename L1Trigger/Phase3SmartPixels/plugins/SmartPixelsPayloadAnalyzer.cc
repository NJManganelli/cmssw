// -*- C++ -*-
// Writes one tree entry per L1 track crossing of an inner-tracker barrel layer: the in-window pixel digis with their
// truth class and parent angles in the module frame (cotAlpha = p_x / p_z, cotBeta = p_y / p_z).

#include "FWCore/Framework/interface/Frameworkfwd.h"
#include "FWCore/Framework/interface/one/EDAnalyzer.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/EventSetup.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "FWCore/ServiceRegistry/interface/Service.h"
#include "FWCore/Utilities/interface/InputTag.h"
#include "FWCore/Utilities/interface/EDGetToken.h"
#include "FWCore/Utilities/interface/ESGetToken.h"
#include "CommonTools/UtilAlgos/interface/TFileService.h"

#include "DataFormats/Common/interface/Handle.h"
#include "DataFormats/Common/interface/DetSetVector.h"
#include "DataFormats/Common/interface/Ptr.h"
#include "DataFormats/DetId/interface/DetId.h"
#include "DataFormats/SiPixelDetId/interface/PixelSubdetector.h"
#include "DataFormats/SiPixelDigi/interface/PixelDigi.h"
#include "DataFormats/TrackerCommon/interface/TrackerTopology.h"
#include "DataFormats/L1TrackTrigger/interface/TTTypes.h"
#include "DataFormats/L1TrackTrigger/interface/TTTrack.h"
#include "DataFormats/GeometryVector/interface/GlobalPoint.h"
#include "DataFormats/GeometryVector/interface/GlobalVector.h"
#include "DataFormats/GeometryVector/interface/LocalPoint.h"
#include "DataFormats/GeometryVector/interface/LocalVector.h"
#include "DataFormats/GeometryCommonDetAlgo/interface/MeasurementPoint.h"

#include "SimDataFormats/TrackerDigiSimLink/interface/PixelDigiSimLink.h"
#include "SimDataFormats/TrackingAnalysis/interface/TrackingParticle.h"
#include "SimDataFormats/Track/interface/SimTrackContainer.h"
#include "SimDataFormats/Vertex/interface/SimVertexContainer.h"
#include "SimDataFormats/Associations/interface/TTTrackAssociationMap.h"

#include "Geometry/TrackerGeometryBuilder/interface/TrackerGeometry.h"
#include "Geometry/CommonTopologies/interface/PixelGeomDetUnit.h"
#include "Geometry/CommonTopologies/interface/PixelTopology.h"
#include "Geometry/CommonTopologies/interface/GeomDet.h"
#include "Geometry/Records/interface/TrackerDigiGeometryRecord.h"
#include "Geometry/Records/interface/TrackerTopologyRcd.h"
#include "MagneticField/Engine/interface/MagneticField.h"
#include "MagneticField/Records/interface/IdealMagneticFieldRecord.h"

#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsHelixProjector.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsParentMap.h"
#include "SimDataFormats/TrackingHit/interface/PSimHitContainer.h"
#include "FWCore/Utilities/interface/Exception.h"

#include "TTree.h"

#include <cmath>
#include <iostream>
#include <map>
#include <set>
#include <vector>
#include <string>

namespace {
  constexpr int kMaxWinDigis = 256;
  constexpr int kClassSameTP = 0;
  constexpr int kClassOtherTP = 1;
  constexpr int kClassNoise = 2;
}  // namespace

class SmartPixelsPayloadAnalyzer : public edm::one::EDAnalyzer<edm::one::SharedResources> {
public:
  explicit SmartPixelsPayloadAnalyzer(const edm::ParameterSet&);
  ~SmartPixelsPayloadAnalyzer() override = default;

  static void fillDescriptions(edm::ConfigurationDescriptions&);

private:
  void analyze(const edm::Event&, const edm::EventSetup&) override;

  const edm::EDGetTokenT<std::vector<TTTrack<Ref_Phase2TrackerDigi_>>> trackToken_;
  const edm::EDGetTokenT<TTTrackAssociationMap<Ref_Phase2TrackerDigi_>> assocToken_;
  const edm::EDGetTokenT<std::vector<TrackingParticle>> tpToken_;
  const edm::EDGetTokenT<edm::DetSetVector<PixelDigi>> digiToken_;
  const edm::EDGetTokenT<edm::DetSetVector<PixelDigiSimLink>> simlinkToken_;
  const edm::EDGetTokenT<edm::SimTrackContainer> simTrackToken_;
  const edm::EDGetTokenT<edm::SimVertexContainer> simVertexToken_;
  const edm::EDGetTokenT<std::vector<PSimHit>> simHitToken_;

  const edm::ESGetToken<TrackerGeometry, TrackerDigiGeometryRecord> geomToken_;
  const edm::ESGetToken<TrackerTopology, TrackerTopologyRcd> topoToken_;
  const edm::ESGetToken<MagneticField, IdealMagneticFieldRecord> fieldToken_;

  // Window half-widths in module-local x and y [cm], indexed by layer - 1.
  const std::vector<double> windowRPhi_;
  const std::vector<double> windowZ_;
  const int nLayers_;
  const bool debug_;

  smartpixels::HelixProjector projector_;

  TTree* tree_ = nullptr;

  int b_event_ = 0;
  float b_trk_pt_ = 0, b_trk_eta_ = 0, b_trk_phi_ = 0, b_trk_chi2_ = 0;
  int b_trk_charge_ = 0, b_trk_nstub_ = 0;
  int b_trk_tpMatched_ = 0;
  float b_tp_pt_ = 0, b_tp_eta_ = 0;

  int b_layer_ = 0;
  unsigned int b_detid_ = 0;
  float b_exp_localx_ = 0, b_exp_localy_ = 0;      // [cm]
  float b_trk_cotAlpha_ = 0, b_trk_cotBeta_ = 0;
  float b_bx_ = 0, b_by_ = 0, b_bz_ = 0;           // [T]

  int b_nWinDigi_ = 0;
  int b_digi_class_[kMaxWinDigis];
  float b_digi_localx_[kMaxWinDigis], b_digi_localy_[kMaxWinDigis];
  float b_digi_resx_[kMaxWinDigis], b_digi_resy_[kMaxWinDigis];
  int b_digi_adc_[kMaxWinDigis];
  float b_digi_parCotAlpha_[kMaxWinDigis], b_digi_parCotBeta_[kMaxWinDigis];  // -999 if none
  int b_nSimHit_ = 0;                                 // PSimHits of the matched TP on the crossed module
  float b_sim_localx_ = -999.f, b_sim_localy_ = -999.f;  // the one nearest the crossing
};

SmartPixelsPayloadAnalyzer::SmartPixelsPayloadAnalyzer(const edm::ParameterSet& iConfig)
    : trackToken_(consumes<std::vector<TTTrack<Ref_Phase2TrackerDigi_>>>(
          iConfig.getParameter<edm::InputTag>("l1TracksInputTag"))),
      assocToken_(consumes<TTTrackAssociationMap<Ref_Phase2TrackerDigi_>>(
          iConfig.getParameter<edm::InputTag>("mcTruthTrackInputTag"))),
      tpToken_(consumes<std::vector<TrackingParticle>>(
          iConfig.getParameter<edm::InputTag>("trackingParticleInputTag"))),
      digiToken_(consumes<edm::DetSetVector<PixelDigi>>(
          iConfig.getParameter<edm::InputTag>("pixelDigiInputTag"))),
      simlinkToken_(consumes<edm::DetSetVector<PixelDigiSimLink>>(
          iConfig.getParameter<edm::InputTag>("pixelDigiSimLinkInputTag"))),
      simTrackToken_(consumes<edm::SimTrackContainer>(
          iConfig.getParameter<edm::InputTag>("simTrackInputTag"))),
      simVertexToken_(consumes<edm::SimVertexContainer>(
          iConfig.getParameter<edm::InputTag>("simVertexInputTag"))),
      simHitToken_(consumes<std::vector<PSimHit>>(
          iConfig.getParameter<edm::InputTag>("simHitInputTag"))),
      geomToken_(esConsumes<TrackerGeometry, TrackerDigiGeometryRecord>()),
      topoToken_(esConsumes<TrackerTopology, TrackerTopologyRcd>()),
      fieldToken_(esConsumes<MagneticField, IdealMagneticFieldRecord>()),
      windowRPhi_(iConfig.getParameter<std::vector<double>>("windowRPhi")),
      windowZ_(iConfig.getParameter<std::vector<double>>("windowZ")),
      nLayers_(iConfig.getParameter<int>("nLayers")),
      debug_(iConfig.getParameter<bool>("debug")) {
  usesResource(TFileService::kSharedResource);

  if (windowRPhi_.size() != 4 || windowZ_.size() != 4)
    throw cms::Exception("Configuration")
        << "windowRPhi/windowZ must each have exactly 4 per-layer entries (TBPX L1-L4), got "
        << windowRPhi_.size() << "/" << windowZ_.size() << ".";

  edm::Service<TFileService> fs;
  tree_ = fs->make<TTree>("crossings", "SmartPixels payload: one row per L1Track x TBPX-layer crossing");

  tree_->Branch("event", &b_event_, "event/I");
  tree_->Branch("trk_pt", &b_trk_pt_, "trk_pt/F");
  tree_->Branch("trk_eta", &b_trk_eta_, "trk_eta/F");
  tree_->Branch("trk_phi", &b_trk_phi_, "trk_phi/F");
  tree_->Branch("trk_charge", &b_trk_charge_, "trk_charge/I");
  tree_->Branch("trk_chi2", &b_trk_chi2_, "trk_chi2/F");
  tree_->Branch("trk_nstub", &b_trk_nstub_, "trk_nstub/I");
  tree_->Branch("trk_tpMatched", &b_trk_tpMatched_, "trk_tpMatched/I");
  tree_->Branch("tp_pt", &b_tp_pt_, "tp_pt/F");
  tree_->Branch("tp_eta", &b_tp_eta_, "tp_eta/F");

  tree_->Branch("layer", &b_layer_, "layer/I");
  tree_->Branch("detid", &b_detid_, "detid/i");
  tree_->Branch("exp_localx", &b_exp_localx_, "exp_localx/F");
  tree_->Branch("exp_localy", &b_exp_localy_, "exp_localy/F");
  tree_->Branch("trk_cotAlpha", &b_trk_cotAlpha_, "trk_cotAlpha/F");
  tree_->Branch("trk_cotBeta", &b_trk_cotBeta_, "trk_cotBeta/F");
  tree_->Branch("b_localx", &b_bx_, "b_localx/F");
  tree_->Branch("b_localy", &b_by_, "b_localy/F");
  tree_->Branch("b_localz", &b_bz_, "b_localz/F");

  tree_->Branch("nWinDigi", &b_nWinDigi_, "nWinDigi/I");
  tree_->Branch("digi_class", b_digi_class_, "digi_class[nWinDigi]/I");
  tree_->Branch("digi_localx", b_digi_localx_, "digi_localx[nWinDigi]/F");
  tree_->Branch("digi_localy", b_digi_localy_, "digi_localy[nWinDigi]/F");
  tree_->Branch("digi_resx", b_digi_resx_, "digi_resx[nWinDigi]/F");
  tree_->Branch("digi_resy", b_digi_resy_, "digi_resy[nWinDigi]/F");
  tree_->Branch("digi_adc", b_digi_adc_, "digi_adc[nWinDigi]/I");
  tree_->Branch("digi_parCotAlpha", b_digi_parCotAlpha_, "digi_parCotAlpha[nWinDigi]/F");
  tree_->Branch("digi_parCotBeta", b_digi_parCotBeta_, "digi_parCotBeta[nWinDigi]/F");

  tree_->Branch("nSimHit", &b_nSimHit_, "nSimHit/I");
  tree_->Branch("sim_localx", &b_sim_localx_, "sim_localx/F");
  tree_->Branch("sim_localy", &b_sim_localy_, "sim_localy/F");
}

void SmartPixelsPayloadAnalyzer::analyze(const edm::Event& iEvent, const edm::EventSetup& iSetup) {
  const TrackerGeometry& geom = iSetup.getData(geomToken_);
  const TrackerTopology& topo = iSetup.getData(topoToken_);
  const MagneticField& field = iSetup.getData(fieldToken_);

  edm::Handle<std::vector<TTTrack<Ref_Phase2TrackerDigi_>>> tracks;
  iEvent.getByToken(trackToken_, tracks);
  edm::Handle<TTTrackAssociationMap<Ref_Phase2TrackerDigi_>> assoc;
  iEvent.getByToken(assocToken_, assoc);
  edm::Handle<edm::DetSetVector<PixelDigi>> digis;
  iEvent.getByToken(digiToken_, digis);
  edm::Handle<edm::DetSetVector<PixelDigiSimLink>> simlinks;
  iEvent.getByToken(simlinkToken_, simlinks);
  edm::Handle<edm::SimTrackContainer> simTracks;
  iEvent.getByToken(simTrackToken_, simTracks);
  edm::Handle<std::vector<PSimHit>> simHits;
  iEvent.getByToken(simHitToken_, simHits);
  std::map<unsigned int, std::vector<const PSimHit*>> simHitsByDet;
  for (const auto& sh : *simHits)
    simHitsByDet[sh.detUnitId()].push_back(&sh);

  b_event_ = iEvent.id().event();

  edm::Handle<std::vector<TrackingParticle>> tps;
  iEvent.getByToken(tpToken_, tps);
  const smartpixels::ParentMomentumMap parentMom = smartpixels::buildParentMomentumMap(*tps, simTracks.product());

  const double bz0 = field.inTesla(GlobalPoint(0, 0, 0)).z();

  projector_.build(geom, topo, nLayers_);

  int nCrossingsThisEvent = 0;
  std::cout << "[SmartPixelsPayloadAnalyzer] event " << b_event_ << " nTracks=" << tracks->size() << std::endl;

  for (size_t itrk = 0; itrk < tracks->size(); ++itrk) {
    const auto& trk = (*tracks)[itrk];
    edm::Ptr<TTTrack<Ref_Phase2TrackerDigi_>> trkPtr(tracks, itrk);

    b_trk_pt_ = trk.momentum().perp();
    b_trk_eta_ = trk.momentum().eta();
    b_trk_phi_ = trk.momentum().phi();
    b_trk_charge_ = (trk.rInv() > 0) ? 1 : -1;
    b_trk_chi2_ = trk.chi2();
    b_trk_nstub_ = static_cast<int>(trk.getStubRefs().size());

    std::set<unsigned int> matchedSimIds;
    EncodedEventId matchedEvtId;
    b_trk_tpMatched_ = 0;
    b_tp_pt_ = -999;
    b_tp_eta_ = -999;
    edm::Ptr<TrackingParticle> tp = assoc->findTrackingParticlePtr(trkPtr);
    if (tp.isNonnull()) {
      b_trk_tpMatched_ = 1;
      b_tp_pt_ = tp->p4().pt();
      b_tp_eta_ = tp->p4().eta();
      matchedEvtId = tp->eventId();
      for (const auto& g4 : tp->g4Tracks())
        matchedSimIds.insert(g4.trackId());
    }

    const double rInv = trk.rInv();
    const double phi0 = trk.momentum().phi();
    const double x0 = trk.POCA().x();
    const double y0 = trk.POCA().y();
    const double z0 = trk.z0();
    const double tanL = trk.tanL();
    (void)bz0;

    smartpixels::HelixParams hp;
    hp.rInv = rInv;
    hp.phi0 = phi0;
    hp.x0 = x0;
    hp.y0 = y0;
    hp.z0 = z0;
    hp.tanL = tanL;
    hp.pt = b_trk_pt_;

    for (int l = 0; l < nLayers_; ++l) {
      const smartpixels::Crossing cx = projector_.crossLayer(hp, l + 1, field);
      if (!cx.valid)
        continue;

      const PixelGeomDetUnit* pixDet = cx.det;
      const PixelTopology& pixTopo = pixDet->specificTopology();
      const DetId detId(cx.detId);
      const LocalPoint bestLocal = cx.local;
      const GeomDet* best = pixDet;

      b_trk_cotAlpha_ = cx.cotAlpha;
      b_trk_cotBeta_ = cx.cotBeta;
      b_bx_ = cx.bLocalX;
      b_by_ = cx.bLocalY;
      b_bz_ = cx.bLocalZ;

      b_layer_ = l + 1;
      b_detid_ = cx.detId;
      b_exp_localx_ = bestLocal.x();
      b_exp_localy_ = bestLocal.y();

      b_nWinDigi_ = 0;
      const auto digiSet = digis->find(detId.rawId());
      if (digiSet != digis->end()) {
        std::map<unsigned int, const PixelDigiSimLink*> linkByChannel;
        const auto linkSet = simlinks->find(detId.rawId());
        if (linkSet != simlinks->end()) {
          for (const auto& lk : *linkSet) {
            auto it = linkByChannel.find(lk.channel());
            if (it == linkByChannel.end() || it->second->fraction() < lk.fraction())
              linkByChannel[lk.channel()] = &lk;
          }
        }

        for (const auto& digi : *digiSet) {
          const LocalPoint dlp =
              pixTopo.localPosition(MeasurementPoint(digi.row() + 0.5, digi.column() + 0.5));
          const double dx = dlp.x() - bestLocal.x();
          const double dy = dlp.y() - bestLocal.y();
          if (std::abs(dx) > windowRPhi_[l] || std::abs(dy) > windowZ_[l])
            continue;
          if (b_nWinDigi_ >= kMaxWinDigis)
            break;

          int cls = kClassNoise;
          float parCotA = -999.f, parCotB = -999.f;
          auto lit = linkByChannel.find(digi.channel());
          if (lit != linkByChannel.end()) {
            const PixelDigiSimLink* lk = lit->second;
            const bool sameTP =
                b_trk_tpMatched_ && (lk->eventId() == matchedEvtId) && matchedSimIds.count(lk->SimTrackId());
            cls = sameTP ? kClassSameTP : kClassOtherTP;
            // angle from the parent's momentum at its production vertex, not at the crossing
            auto mit = parentMom.find({lk->eventId().rawId(), lk->SimTrackId()});
            if (mit != parentMom.end()) {
              const auto& pm = mit->second;
              const GlobalVector pgv(pm.px(), pm.py(), pm.pz());
              const LocalVector plv = best->toLocal(pgv);
              const double ppz = (std::abs(plv.z()) > 1e-9) ? plv.z() : 1e-9;
              parCotA = plv.x() / ppz;
              parCotB = plv.y() / ppz;
            }
          }

          const int idx = b_nWinDigi_;
          b_digi_class_[idx] = cls;
          b_digi_localx_[idx] = dlp.x();
          b_digi_localy_[idx] = dlp.y();
          b_digi_resx_[idx] = dx;
          b_digi_resy_[idx] = dy;
          b_digi_adc_[idx] = digi.adc();
          b_digi_parCotAlpha_[idx] = parCotA;
          b_digi_parCotBeta_[idx] = parCotB;
          ++b_nWinDigi_;
        }
      }

      b_nSimHit_ = 0;
      b_sim_localx_ = -999.f;
      b_sim_localy_ = -999.f;
      const auto shIt = simHitsByDet.find(cx.detId);
      if (b_trk_tpMatched_ && shIt != simHitsByDet.end()) {
        double bestD2 = 1e18;
        for (const PSimHit* sh : shIt->second) {
          if (!matchedSimIds.count(sh->trackId()))
            continue;
          ++b_nSimHit_;
          const auto slp = sh->localPosition();
          const double dxs = slp.x() - bestLocal.x();
          const double dys = slp.y() - bestLocal.y();
          const double d2 = dxs * dxs + dys * dys;
          if (d2 < bestD2) {
            bestD2 = d2;
            b_sim_localx_ = slp.x();
            b_sim_localy_ = slp.y();
          }
        }
      }

      if (debug_) {
        edm::LogInfo("SmartPixelsPayloadAnalyzer")
            << "trk " << itrk << " layer " << (l + 1) << " detid " << detId.rawId() << " matched "
            << b_trk_tpMatched_ << " nWinDigi " << b_nWinDigi_ << " cotAlpha " << b_trk_cotAlpha_ << " cotBeta "
            << b_trk_cotBeta_;
      }

      tree_->Fill();
      ++nCrossingsThisEvent;
    }
  }
  std::cout << "[SmartPixelsPayloadAnalyzer] event " << b_event_ << " crossings filled=" << nCrossingsThisEvent
            << std::endl;
}

void SmartPixelsPayloadAnalyzer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<edm::InputTag>("l1TracksInputTag", edm::InputTag("l1tTTTracksFromTrackletEmulation", "Level1TTTracks"));
  desc.add<edm::InputTag>("mcTruthTrackInputTag", edm::InputTag("TTTrackAssociatorFromPixelDigis", "Level1TTTracks"));
  desc.add<edm::InputTag>("trackingParticleInputTag", edm::InputTag("mix", "MergedTrackTruth"));
  desc.add<edm::InputTag>("pixelDigiInputTag", edm::InputTag("simSiPixelDigis", "Pixel"));
  desc.add<edm::InputTag>("pixelDigiSimLinkInputTag", edm::InputTag("simSiPixelDigis", "Pixel"));
  desc.add<edm::InputTag>("simTrackInputTag", edm::InputTag("g4SimHits"));
  desc.add<edm::InputTag>("simVertexInputTag", edm::InputTag("g4SimHits"));
  desc.add<edm::InputTag>("simHitInputTag", edm::InputTag("g4SimHits", "TrackerHitsPixelBarrelLowTof"));
  // Wide enough to capture the full residual distribution.
  desc.add<std::vector<double>>("windowRPhi", std::vector<double>{0.15, 0.5, 1.5, 2.7});
  desc.add<std::vector<double>>("windowZ", std::vector<double>{0.7, 0.6, 0.5, 0.4});
  desc.add<int>("nLayers", 4);
  desc.add<bool>("debug", false);
  descriptions.add("smartPixelsPayloadAnalyzer", desc);
}

DEFINE_FWK_MODULE(SmartPixelsPayloadAnalyzer);
