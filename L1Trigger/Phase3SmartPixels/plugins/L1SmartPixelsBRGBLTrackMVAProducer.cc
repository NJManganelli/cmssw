#include "CLHEP/Units/PhysicalConstants.h"
#include "CLHEP/Units/SystemOfUnits.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/EventSetup.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/MessageLogger/interface/MessageLogger.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLTrackMVA.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLWord.h"
#include "L1Trigger/Phase3SmartPixels/plugins/SmartPixelsBRGBLTTTrack.h"
#include "MagneticField/Engine/interface/MagneticField.h"
#include "MagneticField/Records/interface/IdealMagneticFieldRecord.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <memory>
#include <string>
#include <vector>

namespace {
  namespace bg = smartpixels::brgbl;
  using bg::L1Track;
  using bg::L1TrackCollection;
  using Field = bg::mva::Word::Field;

  enum WordValue {
    kWValid = 0,
    kWRInv,
    kWPhi0,
    kWTanL,
    kWZ0,
    kWD0,
    kWClean,
    kWLogSigmaD0,
    kWLogSigmaZ0,
    kWLogSigmaTanL,
    kWLogSigmaRInv,
    kWLogSigmaPhi0,
    kWStart0p01,
    kWStart0p1,
    kWStartFirst,
    kWPattern,
    kWOTChi2RPhi,
    kWOTChi2RZ,
    kWOTBendChi2,
    kWOTHitPattern,
    kWFitChi2,
    kWCrossed,
    kWSkipsByChoice,
    kNWordValues
  };
  const std::array<std::string, kNWordValues> kWordValueName{{"valid",
                                                              "rInv",
                                                              "phi0",
                                                              "tanL",
                                                              "z0",
                                                              "d0",
                                                              "clean",
                                                              "logsig_d0",
                                                              "logsig_z0",
                                                              "logsig_tanL",
                                                              "logsig_rInv",
                                                              "logsig_phi0",
                                                              "start_0p01",
                                                              "start_0p1",
                                                              "start_first",
                                                              "pattern",
                                                              "otChi2RPhi",
                                                              "otChi2RZ",
                                                              "otBendChi2",
                                                              "otHitPattern",
                                                              "fitChi2",
                                                              "crossed",
                                                              "skipsByChoice"}};

  std::vector<int> wordValues(const bg::mva::Word& word) {
    std::vector<int> out;
    for (const auto& f : word.fields()) {
      if (f.kind == Field::kZero || f.kind == Field::kSetNumber) {
        out.push_back(-1);
        continue;
      }
      const auto it = std::find(kWordValueName.begin(), kWordValueName.end(), f.name);
      if (it == kWordValueName.end())
        throw cms::Exception("Configuration") << "the word layout's field " << f.name << " has no value";
      out.push_back(it - kWordValueName.begin());
    }
    return out;
  }

  struct MVAs {
    explicit MVAs(const edm::ParameterSet& cfg)
        : files(cfg.getParameter<std::string>("payloadManifest")),
          model(files.json(files.prefix() + "model.json")),
          mvas(files, model, cfg.getParameter<bool>("corrections")),
          word(files.json(cfg.getParameter<std::string>("wordLayout")),
               mvas.outputRanges(),
               cfg.getParameter<int>("setNumberBits")),
          wordValue(wordValues(word)) {}
    const bg::PayloadFiles files;
    const bg::Model model;
    const bg::mva::TrackMVAs mvas;
    const bg::mva::Word word;
    const std::vector<int> wordValue;
  };
}  // namespace

class L1SmartPixelsBRGBLTrackMVAProducer : public edm::global::EDProducer<> {
public:
  explicit L1SmartPixelsBRGBLTrackMVAProducer(const edm::ParameterSet&);
  void produce(edm::StreamID, edm::Event&, const edm::EventSetup&) const override;
  void endJob() override;
  static void fillDescriptions(edm::ConfigurationDescriptions&);

private:
  const edm::EDGetTokenT<L1TrackCollection> tracksToken_;
  const edm::EDGetTokenT<std::vector<TTTrackRef>> otToken_;
  const edm::EDGetTokenT<smartpixels::BRGBLSidecar> sidecarToken_;
  const edm::ESGetToken<MagneticField, IdealMagneticFieldRecord> fieldToken_;
  const bool mvaAbsent_;
  const std::unique_ptr<const MVAs> mvas_;
  const edm::EDPutTokenT<std::vector<smartpixels::BRGBLTrackMVA>> mvaPut_;
  const edm::EDPutTokenT<L1TrackCollection> correctedPut_;
  mutable std::atomic<unsigned long long> outOfRange_{0};
};

L1SmartPixelsBRGBLTrackMVAProducer::L1SmartPixelsBRGBLTrackMVAProducer(const edm::ParameterSet& cfg)
    : tracksToken_(consumes(cfg.getParameter<edm::InputTag>("tracks"))),
      otToken_(consumes(cfg.getParameter<edm::InputTag>("tracks"))),
      sidecarToken_(consumes(edm::InputTag(cfg.getParameter<edm::InputTag>("tracks").label()))),
      fieldToken_(esConsumes()),
      mvaAbsent_(cfg.getParameter<bool>("mvaAbsent")),
      mvas_(mvaAbsent_ ? nullptr : std::make_unique<const MVAs>(cfg)),
      mvaPut_(produces<std::vector<smartpixels::BRGBLTrackMVA>>()),
      correctedPut_(produces<L1TrackCollection>("Level1TTTracksCorrected")) {
  if (!mvas_)
    return;
  const auto& manifest = mvas_->files.manifest();
  const int64_t sets = manifest.at("sets").at("final").get<int64_t>();
  if (sets > mvas_->word.outOfRangeCode())
    edm::LogWarning("SmartPixelsBRGBLTrackMVA")
        << sets - mvas_->word.outOfRangeCode() << " of the payload's " << sets
        << " reachable sets are out of range of the " << cfg.getParameter<int>("setNumberBits")
        << "-bit set number; their tracks get the out-of-range code";
  if (manifest.contains("mva_label"))
    edm::LogInfo("SmartPixelsBRGBLTrackMVA") << manifest.at("mva_label").get<std::string>();
}

void L1SmartPixelsBRGBLTrackMVAProducer::produce(edm::StreamID, edm::Event& iEvent, const edm::EventSetup& iSetup) const {
  const double bField = iSetup.getData(fieldToken_).inTesla(GlobalPoint(0, 0, 0)).z();
  if (mvas_) {
    const double k = CLHEP::c_light * (CLHEP::second / CLHEP::meter) / 1e11 * std::abs(bField);
    if (std::abs(k / mvas_->model.kBend() - 1) > 1e-3)
      throw cms::Exception("Configuration") << "the event setup's field gives |1/R| pT = " << k
                                            << " GeV/cm, the payload's k_bend is " << mvas_->model.kBend();
  }
  const auto& tracks = iEvent.get(tracksToken_);
  const auto& ot = iEvent.get(otToken_);
  const auto& sidecar = iEvent.get(sidecarToken_);
  if (ot.size() != tracks.size() || sidecar.trackInfo.size() != tracks.size() ||
      sidecar.surfaceInfo.size() != bg::kNSurf * tracks.size())
    throw cms::Exception("SmartPixelsSyncBroken") << "the BR-GBL tracks, their OT tracks and the sidecar disagree";
  std::vector<smartpixels::BRGBLTrackMVA> out(tracks.size());
  L1TrackCollection corrected;
  corrected.reserve(tracks.size());
  for (size_t i = 0; i < tracks.size(); ++i) {
    const L1Track& fit = tracks[i];
    const L1Track& o = *ot[i];
    if (mvaAbsent_) {
      corrected.push_back(fit);
      continue;
    }
    bg::mva::TrackView t;
    t.ot = bg::otTrack(o);
    t.fit = bg::parameters(fit);
    t.info = &sidecar.trackInfo[i];
    t.surfaces = &sidecar.surfaceInfo[bg::kNSurf * i];
    const auto r = mvas_->mvas.evaluate(t);

    auto& m = out[i];
    m.valid = smartpixels::brgblmva::kSix | (r.hasCorrections ? smartpixels::brgblmva::kCorrections : 0);
    m.window = r.window;
    m.clean = r.clean;
    for (int k = 0; k < bg::kNPar; ++k) {
      m.logSigma[k] = r.logSigma[k];
      m.correction[k] = r.correction(k);
    }
    for (int k = 0; k < bg::mva::kNStart; ++k)
      m.start[k] = r.start[k];

    bg::Params p = t.fit;
    for (int k = 0; k < bg::kNPar; ++k)
      p[k] += r.correction(k);
    L1Track c = bg::withParameters(fit, p, bField, fit.helixCovMat());

    const auto& info = sidecar.trackInfo[i];
    const bool fitted = info.status & smartpixels::brgblstatus::kFitPerformed;
    std::array<double, kNWordValues> v{};
    v[kWValid] = 1.;
    v[kWRInv] = p[bg::kRInv];
    v[kWPhi0] = c.localPhi();
    v[kWTanL] = p[bg::kTanL];
    v[kWZ0] = p[bg::kZ0];
    v[kWD0] = p[bg::kD0];
    v[kWClean] = r.clean;
    v[kWLogSigmaD0] = r.logSigma[bg::kD0];
    v[kWLogSigmaZ0] = r.logSigma[bg::kZ0];
    v[kWLogSigmaTanL] = r.logSigma[bg::kTanL];
    v[kWLogSigmaRInv] = r.logSigma[bg::kRInv];
    v[kWLogSigmaPhi0] = r.logSigma[bg::kPhi0];
    v[kWStart0p01] = r.start[bg::mva::kStart0p01];
    v[kWStart0p1] = r.start[bg::mva::kStart0p1];
    v[kWStartFirst] = r.start[bg::mva::kStartFirst];
    v[kWPattern] = info.attachedPattern;
    v[kWOTChi2RPhi] = o.getChi2RPhiBits();
    v[kWOTChi2RZ] = o.getChi2RZBits();
    v[kWOTBendChi2] = o.getBendChi2Bits();
    v[kWOTHitPattern] = o.getHitPatternBits();
    v[kWFitChi2] = fitted && info.nCoordinates > 0 ? info.chi2 / info.nCoordinates : 0.;
    v[kWCrossed] = info.crossedPattern;
    v[kWSkipsByChoice] = info.skipsByChoice;
    const int64_t setCode = fitted ? mvas_->word.setNumberCode(info.setNumber) : mvas_->word.noSetCode();
    if (setCode == mvas_->word.outOfRangeCode())
      ++outOfRange_;
    std::vector<int64_t> codes(mvas_->wordValue.size(), 0);
    for (size_t f = 0; f < codes.size(); ++f) {
      if (mvas_->word.fields()[f].kind == Field::kSetNumber)
        codes[f] = setCode;
      else if (mvas_->wordValue[f] >= 0)
        codes[f] = mvas_->word.encode(f, v[mvas_->wordValue[f]]);
    }
    const auto w = mvas_->word.pack(codes);
    for (int k = 0; k < 3; ++k)
      m.word[k] = w[k];
    m.valid |= smartpixels::brgblmva::kWord;
    corrected.push_back(std::move(c));
  }
  iEvent.emplace(mvaPut_, std::move(out));
  iEvent.emplace(correctedPut_, std::move(corrected));
}

void L1SmartPixelsBRGBLTrackMVAProducer::endJob() {
  if (mvas_)
    edm::LogInfo("SmartPixelsBRGBLTrackMVA") << outOfRange_.load() << " fitted tracks with the set number out of range";
}

void L1SmartPixelsBRGBLTrackMVAProducer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<edm::InputTag>("tracks", edm::InputTag("l1tSmartPixelsBRGBLTrackProducer", "Level1TTTracks"))
      ->setComment("the BR-GBL tracks; their OT-track references and sidecar come from the same module");
  desc.add<std::string>("payloadManifest", "L1Trigger/Phase3SmartPixels/data/brgbl_v1_complete/manifest.json");
  desc.add<std::string>("wordLayout", "common_word192.json");
  desc.add<int>("setNumberBits", 16)
      ->setComment("width of the set number; all ones: no set, all ones - 1: out of range");
  desc.add<bool>("corrections", true)->setComment("the correction network; without it the corrected tracks are the fit");
  desc.add<bool>("mvaAbsent", false)->setComment("no model for this track set: empty MVA records");
  descriptions.add("l1tSmartPixelsBRGBLTrackMVAProducer", desc);
}

DEFINE_FWK_MODULE(L1SmartPixelsBRGBLTrackMVAProducer);
