#include "DataFormats/L1TrackTrigger/interface/TTTrack.h"
#include "DataFormats/L1TrackTrigger/interface/TTTypes.h"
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
#include "MagneticField/Engine/interface/MagneticField.h"
#include "MagneticField/Records/interface/IdealMagneticFieldRecord.h"

#include <atomic>
#include <memory>

namespace {
  using L1Track = TTTrack<Ref_Phase2TrackerDigi_>;
  using L1TrackCollection = std::vector<L1Track>;
  namespace bg = smartpixels::brgbl;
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
  const bool mvaAbsent_, corrections_;
  std::unique_ptr<const bg::mva::TrackMVAs> mvas_;
  std::unique_ptr<const bg::mva::Word> word_;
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
      corrections_(cfg.getParameter<bool>("corrections")),
      mvaPut_(produces<std::vector<smartpixels::BRGBLTrackMVA>>()),
      correctedPut_(produces<L1TrackCollection>("Level1TTTracksCorrected")) {
  if (mvaAbsent_)
    return;
  const bg::PayloadFiles files(cfg.getParameter<std::string>("payloadManifest"));
  mvas_ = std::make_unique<const bg::mva::TrackMVAs>(files, corrections_);
  word_ = std::make_unique<const bg::mva::Word>(files.json(cfg.getParameter<std::string>("wordLayout")),
                                                mvas_->sixJson().at("output_ranges"),
                                                cfg.getParameter<int>("setNumberBits"));
  const int64_t sets = files.manifest().at("sets").at("final").get<int64_t>();
  if (sets > word_->outOfRangeCode())
    edm::LogWarning("SmartPixelsBRGBLTrackMVA")
        << sets - word_->outOfRangeCode() << " of the payload's " << sets << " reachable sets are out of range of the "
        << cfg.getParameter<int>("setNumberBits") << "-bit set number; their tracks get the out-of-range code";
  if (files.manifest().contains("mva_label"))
    edm::LogInfo("SmartPixelsBRGBLTrackMVA") << files.manifest().at("mva_label").get<std::string>();
}

void L1SmartPixelsBRGBLTrackMVAProducer::produce(edm::StreamID, edm::Event& iEvent, const edm::EventSetup& iSetup) const {
  const double bField = iSetup.getData(fieldToken_).inTesla(GlobalPoint(0, 0, 0)).z();
  const auto& tracks = iEvent.get(tracksToken_);
  const auto& ot = iEvent.get(otToken_);
  const auto& sidecar = iEvent.get(sidecarToken_);
  if (ot.size() != tracks.size() || sidecar.trackInfo.size() != tracks.size() ||
      sidecar.surfaceInfo.size() != bg::kNSurf * tracks.size())
    throw cms::Exception("SmartPixelsBRGBLTrackMVA") << "the BR-GBL tracks, their OT tracks and the sidecar disagree";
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
    t.ot = {o.d0(), o.z0(), o.rInv(), o.phi(), o.tanL()};
    t.fit = {fit.d0(), fit.z0(), fit.rInv(), fit.phi(), fit.tanL()};
    t.otPt = o.momentum().perp();
    t.otEta = std::asinh(o.tanL());
    const auto& cov = o.helixCovMat();
    t.otInputs = {float(o.rInv()),
                  float(o.phi()),
                  float(o.tanL()),
                  float(o.z0()),
                  float(o.d0()),
                  float(cov(0, 0)),
                  float(cov(1, 1)),
                  float(cov(2, 2)),
                  float(cov(3, 3)),
                  float(cov(4, 4)),
                  float(o.chi2XYRed()),
                  float(o.chi2ZRed()),
                  float(o.chi2BendRed()),
                  float(o.getStubRefs().size()),
                  float(o.trkMVA1())};
    for (int b = 0; b < 7; ++b)
      t.otInputs[15 + b] = (o.hitPattern() >> b) & 1;
    t.otHitPattern = o.hitPattern();
    t.info = &sidecar.trackInfo[i];
    t.surfaces = &sidecar.surfaceInfo[bg::kNSurf * i];
    const auto r = mvas_->evaluate(t);

    auto& m = out[i];
    m.valid = smartpixels::brgblmva::kSix | (r.hasCorrections ? smartpixels::brgblmva::kCorrections : 0);
    m.window = r.window;
    m.clean = r.clean;
    for (int k = 0; k < 5; ++k) {
      m.logSigma[k] = r.logSigma[k];
      m.correction[k] = r.correction(k);
    }
    for (int k = 0; k < 3; ++k)
      m.start[k] = r.start[k];

    bg::Params p = t.fit;
    for (int k = 0; k < bg::kNPar; ++k)
      p[k] += r.correction(k);
    L1Track c(p[bg::kRInv],
              p[bg::kPhi0],
              p[bg::kTanL],
              p[bg::kZ0],
              p[bg::kD0],
              fit.chi2XY(),
              fit.chi2Z(),
              fit.trkMVA1(),
              fit.trkMVA2(),
              fit.trkMVA3(),
              fit.hitPattern(),
              fit.nFitPars(),
              bField,
              fit.phiSector(),
              fit.etaSector(),
              fit.chi2BendRed(),
              fit.trackSeedType(),
              fit.helixCovMat());
    c.setStubRefs(fit.getStubRefs());
    c.setTrackWordBits();

    const auto& info = sidecar.trackInfo[i];
    const bool fitted = info.status & smartpixels::brgblstatus::kFitPerformed;
    const int64_t setCode = fitted ? word_->setNumberCode(info.setNumber) : word_->noSetCode();
    if (setCode == word_->outOfRangeCode())
      ++outOfRange_;
    const std::map<std::string, double> values{
        {"valid", 1.},
        {"rInv", p[bg::kRInv]},
        {"phi0", c.localPhi()},
        {"tanL", p[bg::kTanL]},
        {"z0", p[bg::kZ0]},
        {"d0", p[bg::kD0]},
        {"clean", r.clean},
        {"logsig_d0", r.logSigma[0]},
        {"logsig_z0", r.logSigma[1]},
        {"logsig_tanL", r.logSigma[2]},
        {"logsig_rInv", r.logSigma[3]},
        {"logsig_phi0", r.logSigma[4]},
        {"start_0p01", r.start[0]},
        {"start_0p1", r.start[1]},
        {"start_first", r.start[2]},
        {"pattern", info.attachedPattern},
        {"otChi2RPhi", o.getChi2RPhiBits()},
        {"otChi2RZ", o.getChi2RZBits()},
        {"otBendChi2", o.getBendChi2Bits()},
        {"otHitPattern", o.getHitPatternBits()},
        {"fitChi2", fitted && info.nCoordinates > 0 ? info.chi2 / info.nCoordinates : 0.},
        {"crossed", info.crossedPattern},
        {"skipsByChoice", info.skipsByChoice}};
    const auto w = word_->pack(values, setCode);
    for (int k = 0; k < 3; ++k)
      m.word[k] = w[k];
    m.valid |= smartpixels::brgblmva::kWord;
    corrected.push_back(std::move(c));
  }
  iEvent.emplace(mvaPut_, std::move(out));
  iEvent.emplace(correctedPut_, std::move(corrected));
}

void L1SmartPixelsBRGBLTrackMVAProducer::endJob() {
  if (word_)
    edm::LogInfo("SmartPixelsBRGBLTrackMVA") << outOfRange_.load() << " fitted tracks with the set number out of range";
}

void L1SmartPixelsBRGBLTrackMVAProducer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<edm::InputTag>("tracks", edm::InputTag("l1tSmartPixelsBRGBLTrackProducer", "Level1TTTracks"))
      ->setComment("the BR-GBL tracks; their OT-track references and sidecar come from the same module");
  desc.add<std::string>("payloadManifest", "L1Trigger/Phase3SmartPixels/data/brgbl_v1/manifest.json");
  desc.add<std::string>("wordLayout", "common_word192.json");
  desc.add<int>("setNumberBits", 16)
      ->setComment("width of the set number; all ones: no set, all ones - 1: out of range");
  desc.add<bool>("corrections", true)->setComment("the correction network; without it the corrected tracks are the fit");
  desc.add<bool>("mvaAbsent", false)->setComment("no model for this track set: empty MVA records");
  descriptions.addWithDefaultLabel(desc);
}

DEFINE_FWK_MODULE(L1SmartPixelsBRGBLTrackMVAProducer);
