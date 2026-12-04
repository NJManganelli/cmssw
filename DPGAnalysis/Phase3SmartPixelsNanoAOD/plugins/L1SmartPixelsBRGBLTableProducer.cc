#include "DataFormats/L1TrackTrigger/interface/TTTrack.h"
#include "DataFormats/L1TrackTrigger/interface/TTTypes.h"
#include "DataFormats/NanoAOD/interface/FlatTable.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLHelix.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLPayloadFiles.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLSidecar.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLWord.h"

#include <nlohmann/json.hpp>

#include <array>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace {
  using L1TrackCollection = std::vector<TTTrack<Ref_Phase2TrackerDigi_>>;
  namespace bg = smartpixels::brgbl;
  constexpr std::array<const char*, bg::kNPar> kParName{{"d0", "z0", "rInv", "phi0", "tanL"}};
}  // namespace

class L1SmartPixelsBRGBLTableProducer : public edm::global::EDProducer<> {
public:
  explicit L1SmartPixelsBRGBLTableProducer(const edm::ParameterSet&);
  void produce(edm::StreamID, edm::Event&, const edm::EventSetup&) const override;
  static void fillDescriptions(edm::ConfigurationDescriptions&);

private:
  const edm::EDGetTokenT<L1TrackCollection> tracksToken_;
  const edm::EDGetTokenT<std::vector<TTTrackRef>> otToken_;
  const edm::EDGetTokenT<smartpixels::BRGBLSidecar> sidecarToken_;
  edm::EDGetTokenT<std::vector<smartpixels::BRGBLTrackMVA>> mvaToken_;
  edm::EDGetTokenT<L1TrackCollection> correctedToken_;
  const std::string trackTable_, surfaceTable_, linkTable_, clusterTable_, otTrackTable_;
  std::unique_ptr<const bg::mva::Word> word_;
};

L1SmartPixelsBRGBLTableProducer::L1SmartPixelsBRGBLTableProducer(const edm::ParameterSet& cfg)
    : tracksToken_(consumes(cfg.getParameter<edm::InputTag>("tracks"))),
      otToken_(consumes(cfg.getParameter<edm::InputTag>("tracks"))),
      sidecarToken_(consumes(edm::InputTag(cfg.getParameter<edm::InputTag>("tracks").label()))),
      trackTable_(cfg.getParameter<std::string>("trackTableName")),
      surfaceTable_(cfg.getParameter<std::string>("surfaceTableName")),
      linkTable_(cfg.getParameter<std::string>("linkTableName")),
      clusterTable_(cfg.getParameter<std::string>("clusterTableName")),
      otTrackTable_(cfg.getParameter<std::string>("otTrackTableName")) {
  const std::string mvaLabel = cfg.getParameter<std::string>("mvas");
  if (!mvaLabel.empty()) {
    mvaToken_ = consumes(edm::InputTag(mvaLabel));
    correctedToken_ = consumes(edm::InputTag(mvaLabel, "Level1TTTracksCorrected"));
    const bg::PayloadFiles files(cfg.getParameter<std::string>("payloadManifest"));
    word_ = std::make_unique<const bg::mva::Word>(files.json(cfg.getParameter<std::string>("wordLayout")),
                                                  cfg.getParameter<int>("setNumberBits"));
  }
  produces<nanoaod::FlatTable>("track");
  produces<nanoaod::FlatTable>("surface");
  produces<nanoaod::FlatTable>("link");
}

void L1SmartPixelsBRGBLTableProducer::produce(edm::StreamID, edm::Event& iEvent, const edm::EventSetup&) const {
  const auto& tracks = iEvent.get(tracksToken_);
  const auto& ot = iEvent.get(otToken_);
  const auto& sc = iEvent.get(sidecarToken_);
  const size_t n = tracks.size();
  if (ot.size() != n || sc.trackInfo.size() != n || sc.surfaceInfo.size() != bg::kNSurf * n)
    throw cms::Exception("SmartPixelsSyncBroken") << trackTable_ << ": the tracks and the sidecar disagree";

  auto trk = std::make_unique<nanoaod::FlatTable>(n, trackTable_, false, true);
  std::vector<int32_t> otIdx;
  std::vector<int16_t> entryNumber, kept, pairType, entryZ0Class, addressRule;
  std::vector<uint16_t> status;
  std::vector<uint8_t> nOuter1, nOuterProj, nCoord, attached, fitPattern, fitLadder, crossed, entryPattern, etaBin,
      ptBin, entryLadder, skips, rereferenceKept, rangeClipped;
  std::vector<float> chi2Step1, chi2Proj, chi2, pairScore;
  std::vector<std::vector<float>> step(5), var(5), radii(bg::kNRadii);
  for (size_t i = 0; i < n; ++i) {
    const auto& t = sc.trackInfo[i];
    otIdx.push_back(ot[i].key());
    status.push_back(t.status);
    nOuter1.push_back(t.nOuterStep1);
    nOuterProj.push_back(t.nOuterProjection);
    chi2Step1.push_back(t.chi2Step1);
    chi2Proj.push_back(t.chi2Projection);
    chi2.push_back(t.chi2);
    nCoord.push_back(t.nCoordinates);
    attached.push_back(t.attachedPattern);
    fitPattern.push_back(t.fitPattern);
    fitLadder.push_back(t.fitLadder);
    crossed.push_back(t.crossedPattern);
    entryNumber.push_back(t.entryNumber);
    entryPattern.push_back(t.entryPattern);
    etaBin.push_back(t.entryEtaBin);
    ptBin.push_back(t.entryPtBin);
    entryZ0Class.push_back(t.entryZ0Class);
    entryLadder.push_back(t.entryLadder);
    addressRule.push_back(t.addressRule);
    kept.push_back(t.keptCombination);
    skips.push_back(t.skipsByChoice);
    rereferenceKept.push_back(t.rereferenceKept);
    rangeClipped.push_back(t.rangeClipped);
    pairType.push_back(t.pairType);
    pairScore.push_back(t.pairScore);
    for (int k = 0; k < 5; ++k) {
      step[k].push_back(t.stepCorrection[k]);
      var[k].push_back(t.variance[k]);
    }
    for (int k = 0; k < bg::kNRadii; ++k)
      radii[k].push_back(t.radii[k]);
  }
  trk->addColumn<int32_t>("l1TrackIdx", otIdx, "index of the OT track in " + otTrackTable_);
  trk->addColumn<uint16_t>("status",
                           status,
                           "bits: 0 fit performed, 1 outer check fired, 2 step 1 on its first surface alone, 3 a "
                           "window over its slots, 4 a read width exceeded, 5 no step-1 fit or no combination, 6 kept "
                           "combination at the maximum cost, 7 a fitted parameter at the output range, 8 a word of "
                           "the other-ladder move saturated, 9 a cluster the OT helix does not reach, 10 a non-finite "
                           "field (the OT track passed through)");
  trk->addColumn<uint8_t>("nOuterStep1", nOuter1, "outer clusters in the step-1 fit");
  trk->addColumn<uint8_t>("nOuterProjection", nOuterProj, "outer clusters in the projection after the outer check");
  trk->addColumn<float>("chi2Step1", chi2Step1, "step-1 chi2 (-1 without outer clusters)");
  trk->addColumn<float>("chi2Projection", chi2Proj, "chi2 of the projection (-1 without outer clusters)");
  trk->addColumn<float>("chi2", chi2, "chi2 word of the kept combination (-999 without a combination)");
  trk->addColumn<uint8_t>("nCoordinates", nCoord, "fitted coordinates (2 per cluster)");
  trk->addColumn<uint8_t>("attachedPattern", attached, "bits IL1-IL4, ID1-ID4: cluster attached, in the fit or not");
  trk->addColumn<uint8_t>("fitPattern", fitPattern, "bits IL1-IL4, ID1-ID4: cluster in the fit");
  trk->addColumn<uint8_t>("fitLadder", fitLadder, "bits IL1-IL4: fitted cluster on the outer ladder");
  trk->addColumn<uint8_t>("crossedPattern", crossed, "bits IL1-IL4, ID1-ID4: surface crossed");
  trk->addColumn<int16_t>("entryNumber", entryNumber, "final-fit entry read (-1 none)");
  trk->addColumn<uint8_t>("entryPattern", entryPattern, "surfaces of the entry read");
  trk->addColumn<uint8_t>("entryEtaBin", etaBin, "|eta| bin of 0.1 of the entry read");
  trk->addColumn<uint8_t>("entryPtBin", ptBin, "pT bin of the entry read");
  trk->addColumn<int16_t>("entryZ0Class", entryZ0Class, "z0 class of the entry read (-1 none)");
  trk->addColumn<uint8_t>("entryLadder", entryLadder, "ladder bits of the entry read");
  trk->addColumn<int16_t>(
      "addressRule",
      addressRule,
      "address-table rule: 0 own pattern, 1 a containing one, 2 of a neighbouring place, 3 the most "
      "surfaces shared (-1 none)");
  trk->addColumn<int16_t>("keptCombination", kept, "kept combination, 0-26 (-1 none available)");
  trk->addColumn<uint8_t>("skipsByChoice", skips, "surfaces left empty by the price rule");
  trk->addColumn<uint8_t>("rereferenceKept",
                          rereferenceKept,
                          "bits IL1-IL4, ID1-ID4: a used cluster the fitted helix does not reach (exact arc length "
                          "only): its phi-direction residual, or in the sensor frame its slopes, kept against the "
                          "reference helix");
  trk->addColumn<uint8_t>("rangeClipped",
                          rangeClipped,
                          "bits 0-3: the fitted |d0|, |z0|, |1/R|, |tan lambda| at the output range (the word's "
                          "rangeClipped is their OR)");
  trk->addColumn<int16_t>("pairType", pairType, "first crossed outer surface: 0 barrel, 1 disc, -1 none");
  trk->addColumn<float>("pairScore", pairScore, "best disc pair score (-999 none)");
  for (int k = 0; k < 5; ++k) {
    trk->addColumn<float>(std::string("stepCorrection_") + kParName[k], step[k], "projection minus OT track");
    trk->addColumn<float>(std::string("variance_") + kParName[k],
                          var[k],
                          "variance of the stored fit used, or the prior's without a fitted cluster");
  }
  for (int k = 0; k < bg::kNRadii; ++k)
    trk->addColumn<float>("radius" + std::to_string(k), radii[k], "crossed surfaces of the fit, inward first (-999)");

  if (word_) {
    const auto& mva = iEvent.get(mvaToken_);
    const auto& corr = iEvent.get(correctedToken_);
    if (mva.size() != n || corr.size() != n)
      throw cms::Exception("SmartPixelsSyncBroken") << trackTable_ << ": the MVA records and the tracks disagree";
    std::vector<uint8_t> valid, window;
    std::vector<float> clean;
    std::vector<std::vector<float>> logSig(5), start(3), dcorr(5), cpar(5);
    std::vector<std::vector<int32_t>> codes(word_->fields().size());
    for (size_t i = 0; i < n; ++i) {
      const auto& m = mva[i];
      valid.push_back(m.valid);
      window.push_back(m.window);
      clean.push_back(m.clean);
      for (int k = 0; k < 5; ++k) {
        logSig[k].push_back(m.logSigma[k]);
        dcorr[k].push_back(m.correction[k]);
      }
      for (int k = 0; k < 3; ++k)
        start[k].push_back(m.start[k]);
      const auto& c = corr[i];
      const double p[5] = {c.d0(), c.z0(), c.rInv(), c.phi(), c.tanL()};
      for (int k = 0; k < 5; ++k)
        cpar[k].push_back(p[k]);
      const auto cd = word_->unpack({{m.word[0], m.word[1], m.word[2]}});
      for (size_t f = 0; f < cd.size(); ++f)
        codes[f].push_back(cd[f]);
    }
    trk->addColumn<uint8_t>(
        "mvaValid",
        valid,
        "bits: 0 six-output network, 1 corrections, 2 word, 3 clean logit from the passthrough tree");
    trk->addColumn<uint8_t>("mvaWindow", window, "0 prompt, 1 displaced (|fit d0| beyond the payload's window)");
    trk->addColumn<float>("mvaClean", clean, "clean-track logit (the passthrough tree without a fitted cluster)");
    for (int k = 0; k < bg::kNPar; ++k)
      trk->addColumn<float>(std::string("mvaLogSigma_") + kParName[k], logSig[k], "predicted log width");
    const char* thr[3] = {"0p01", "0p1", "first"};
    for (int k = 0; k < 3; ++k)
      trk->addColumn<float>(std::string("mvaStart_") + thr[k],
                            start[k],
                            "logit of a production radius beyond 0.01 cm, 0.1 cm or the first crossing");
    for (int k = 0; k < 5; ++k) {
      trk->addColumn<float>(std::string("mvaCorrection_") + kParName[k], dcorr[k], "correction added to the fit");
      trk->addColumn<float>(std::string("corrected_") + kParName[k], cpar[k], "fit plus correction");
    }
    for (size_t f = 0; f < word_->fields().size(); ++f)
      trk->addColumn<int32_t>("hw_" + word_->fields()[f].name, codes[f], "output-word field code");
  }
  trk->setDoc("BR-GBL fit of each OT track: sidecar, MVA outputs and output-word fields");

  std::vector<int32_t> sTrack, sCluster;
  std::vector<uint8_t> sSurface, sFlags, sChoice;
  std::vector<uint16_t> sWin;
  std::vector<float> sTop, sSecond, su, sv, sr, sz, sdct, sdph, spu, spv, scu, scv;
  std::vector<int32_t> lTrack, lCluster;
  std::vector<uint8_t> lSurface;
  for (size_t i = 0; i < n; ++i)
    for (int s = 0; s < bg::kNSurf; ++s) {
      const auto& x = sc.surfaceInfo[bg::kNSurf * i + s];
      sTrack.push_back(i);
      sSurface.push_back(s);
      sFlags.push_back(x.flags);
      sChoice.push_back(x.choice);
      sWin.push_back(x.windowCount);
      sCluster.push_back(x.clusterIndex);
      sTop.push_back(x.scoreTop);
      sSecond.push_back(x.scoreSecond);
      su.push_back(x.u);
      sv.push_back(x.v);
      sr.push_back(x.r);
      sz.push_back(x.z);
      sdct.push_back(x.dCotTheta);
      sdph.push_back(x.dPhi);
      spu.push_back(x.postU);
      spv.push_back(x.postV);
      scu.push_back(x.cxxU);
      scv.push_back(x.cxxV);
      if (x.clusterIndex >= 0) {
        lTrack.push_back(i);
        lSurface.push_back(s);
        lCluster.push_back(x.clusterIndex);
      }
    }
  auto surf = std::make_unique<nanoaod::FlatTable>(sTrack.size(), surfaceTable_, false, false);
  surf->addColumn<int32_t>("trackIdx", sTrack, "index of the track in " + trackTable_);
  surf->addColumn<uint8_t>("surface", sSurface, "0-7: IL1-IL4, ID1-ID4");
  surf->addColumn<uint8_t>("flags",
                           sFlags,
                           "bits: 0 crossed, 1 cluster attached, 2 left empty by the price rule, 3 window over its "
                           "slots, 4 read width exceeded, 5 in the fit, 6 second candidate moved to the entry's ladder "
                           "radius, 7 a cluster the OT helix does not reach");
  surf->addColumn<uint8_t>("choice", sChoice, "0 none, 1 top, 2 second");
  surf->addColumn<uint16_t>("windowCount", sWin, "clusters in the window");
  surf->addColumn<int32_t>("clusterIdx", sCluster, "index of the attached cluster in " + clusterTable_ + " (-1 none)");
  surf->addColumn<float>("scoreTop", sTop, "top score (a pair-chosen disc member: 1; -999 none)");
  surf->addColumn<float>("scoreSecond", sSecond, "second score (-999 none)");
  surf->addColumn<float>("u", su, "attached cluster: r dphi against the OT helix [cm]");
  surf->addColumn<float>("v",
                         sv,
                         "attached cluster: z difference at its radius against the OT helix; a fitted cluster of a "
                         "payload with the step-1 d0 as reference: moved to that d0 [cm]");
  surf->addColumn<float>("r", sr, "attached cluster radius [cm]");
  surf->addColumn<float>("z", sz, "attached cluster z [cm]");
  surf->addColumn<float>("dCotTheta", sdct, "attached cluster direction cot(theta) minus the fit's tanL");
  surf->addColumn<float>("dPhi", sdph, "attached cluster direction azimuth minus the fit's at its radius");
  surf->addColumn<float>("postU", spu, "linearized post-fit residual u [cm]");
  surf->addColumn<float>("postV", spv, "linearized post-fit residual v [cm]");
  surf->addColumn<float>("cxxU", scu, "Cov(x, x) diagonal, u [cm^2]: the entry's, or sigma^2 outside the fit");
  surf->addColumn<float>("cxxV", scv, "Cov(x, x) diagonal, v [cm^2]: the entry's, or sigma^2 outside the fit");
  surf->setDoc("BR-GBL per surface of each track, 8 entries per track");

  auto link = std::make_unique<nanoaod::FlatTable>(lTrack.size(), linkTable_, false, false);
  link->addColumn<int32_t>("trackIdx", lTrack, "index of the track in " + trackTable_);
  link->addColumn<uint8_t>("surface", lSurface, "0-7: IL1-IL4, ID1-ID4");
  link->addColumn<int32_t>("clusterIdx", lCluster, "index of the cluster in " + clusterTable_);
  link->setDoc("clusters attached to the BR-GBL track, in the fit or not, one entry per track-cluster pair");

  iEvent.put(std::move(trk), "track");
  iEvent.put(std::move(surf), "surface");
  iEvent.put(std::move(link), "link");
}

void L1SmartPixelsBRGBLTableProducer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<edm::InputTag>("tracks", edm::InputTag("l1tSmartPixelsBRGBLTrackProducer", "Level1TTTracks"));
  desc.add<std::string>("mvas", "")->setComment("label of the BR-GBL MVA producer; empty: no MVA columns");
  desc.add<std::string>("payloadManifest",
                        "L1Trigger/Phase3SmartPixels/data/brgbl_v1_four_surface_integer_elements_mva/manifest.json");
  desc.add<std::string>("wordLayout", "common_word192.json");
  desc.add<int>("setNumberBits", 12);
  desc.add<std::string>("trackTableName", "L1TSmartPixelsBRGBLTrack");
  desc.add<std::string>("surfaceTableName", "L1TSmartPixelsBRGBLSurface");
  desc.add<std::string>("linkTableName", "L1TSmartPixelsBRGBLTrackCluster");
  desc.add<std::string>("clusterTableName", "L1TSmartPixelsCluster");
  desc.add<std::string>("otTrackTableName", "L1TTrack")->setComment("the OT track table l1TrackIdx indexes");
  descriptions.add("l1tSmartPixelsBRGBLTable", desc);
}

DEFINE_FWK_MODULE(L1SmartPixelsBRGBLTableProducer);
