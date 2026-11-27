// Extension table with the outputs of the track-quality BDTs (conifer), one column per configured head.
// The model inputs are computed from the OT tracks and, for the SmartPixels collection, from the refit tracks and
// their sidecar (one to one by index); a missing or non-finite input is -999.
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/FileInPath.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/Exception.h"

#include "DataFormats/L1TrackTrigger/interface/TTTrack.h"
#include "DataFormats/L1TrackTrigger/interface/TTTypes.h"
#include "DataFormats/NanoAOD/interface/FlatTable.h"
#include "DPGAnalysis/Phase3SmartPixelsNanoAOD/interface/SmartPixelsHitAggregates.h"
#include "FWCore/Utilities/interface/Digest.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsRefitSidecar.h"

#include "ap_fixed.h"
#include "conifer.h"
#include "nlohmann/json.hpp"

#include <algorithm>
#include <array>
#include <limits>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace {
  using L1Track = TTTrack<Ref_Phase2TrackerDigi_>;
  using L1TrackCollection = std::vector<L1Track>;
  constexpr float kMissing = -999.f;
  constexpr unsigned kOTFeatures = 13, kSPFeatures = 38;

  float featureValue(double x) { return std::isfinite(x) ? static_cast<float>(x) : kMissing; }
  float refitColumn(double x) { return (std::isfinite(x) && x > -998.) ? static_cast<float>(x) : kMissing; }
  double inv(double x) { return 1.0 / std::max(x, 1e-3); }

  // zero bits strictly between the lowest and the highest set bit of the lowest 7 bits
  int nmissInterior(int64_t hitPattern) {
    if (hitPattern <= 0)
      return 0;
    constexpr int width = 7;
    int first = 0, last = width - 1;
    while (first < width && !((hitPattern >> first) & 1))
      ++first;
    while (last >= 0 && !((hitPattern >> last) & 1))
      --last;
    if (first == width)  // no bit set among the lowest 7: counted as all missing
      return width;
    int n = 0;
    for (int b = first; b <= last; ++b)
      n += !((hitPattern >> b) & 1);
    return n;
  }

  std::string resolve(const std::string& path) {
    if (std::filesystem::exists(path))
      return path;
    return edm::FileInPath(path).fullPath();
  }
  struct StartRadius {
    std::unique_ptr<conifer::BDT<float, float>> bdt;
    std::vector<double> fixed, quantiles, rBarrel, zDisc;
    double zBarrel = 0., rDiscLo = 0., rDiscHi = 0., rFloor = 0.01, rMax = 60.;
    int nSlots = 6;
    std::array<bool, 4> active{};
    void load(const std::string& file, const std::string& mask) {
      std::ifstream in(file);
      const auto j = nlohmann::json::parse(in);
      nlohmann::json m;
      if (j.contains("start_radius"))
        m = j.at("start_radius");
      else {
        std::ifstream mi(std::filesystem::path(file).parent_path() / "start_radius_meta.json");
        if (!mi)
          throw cms::Exception("Configuration") << file << ": no start_radius metadata (block or start_radius_meta.json)";
        m = nlohmann::json::parse(mi);
      }
      if (j.at("n_features").get<unsigned>() != 51 || m.at("missing").get<double>() != -999.)
        throw cms::Exception("Configuration") << file << ": not the reduced start-radius model (51 inputs, missing -999)";
      fixed = m.at("thresholds").at("fixed").get<std::vector<double>>();
      quantiles = m.at("quantiles").get<std::vector<double>>();
      rBarrel = m.at("R_BARREL").get<std::vector<double>>();
      zDisc = m.at("Z_DISC").get<std::vector<double>>();
      zBarrel = m.at("Z_BARREL").get<double>();
      const auto rd = m.at("R_DISC").get<std::vector<double>>();
      rDiscLo = rd.at(0);
      rDiscHi = rd.at(1);
      rFloor = m.at("R_FLOOR").get<double>();
      rMax = m.at("R_MAX").get<double>();
      nSlots = m.at("N_SLOTS").get<int>();
      for (int k = 0; k < 4; ++k)
        active[k] = mask.at(k) == 'A';
      bdt = std::make_unique<conifer::BDT<float, float>>(file);
    }
    std::vector<double> crossings(double tanl, double z0) const {
      std::vector<double> r;
      for (int k = 0; k < 4; ++k) {
        if (!active[k])
          continue;
        if (std::abs(z0 + tanl * rBarrel[k]) <= zBarrel)
          r.push_back(rBarrel[k]);
        const double rd = ((tanl > 0) - (tanl < 0)) * zDisc[k] - z0;
        const double rr = rd / tanl;
        if (rr >= rDiscLo && rr <= rDiscHi)
          r.push_back(rr);
      }
      std::stable_sort(r.begin(), r.end());
      r.resize(nSlots, std::numeric_limits<double>::quiet_NaN());
      return r;
    }
    std::array<float, 3> evaluate(const std::vector<float>& xtrack, double tanl, double z0) const {
      const auto radii = crossings(tanl, z0);
      std::vector<double> R(fixed);
      R.insert(R.end(), radii.begin(), radii.end());
      std::vector<double> S(R.size(), 0.);
      std::vector<float> x(51);
      for (size_t t = 0; t < R.size(); ++t) {
        if (!std::isfinite(R[t]))
          continue;
        std::copy(xtrack.begin(), xtrack.end(), x.begin());
        int inside = 0;
        for (int k = 0; k < nSlots; ++k) {
          const double rel = std::log(radii[k] / R[t]);
          x[40 + k] = std::isfinite(rel) ? static_cast<float>(rel) : kMissing;
          inside += radii[k] < R[t];
        }
        x[46] = static_cast<float>(std::log(R[t]));
        x[47] = static_cast<float>(inside);
        x[48] = static_cast<float>(inside);
        x[49] = 0.f;
        x[50] = 0.f;
        const double m = bdt->decision_function(x).at(0);
        S[t] = 1. / (1. + std::exp(-m));
      }
      // the curve is made monotonic (running minimum), ends at 0 at rMax and is read linearly in ln R
      const size_t T = R.size();
      std::vector<double> lnR(T + 1), F(T + 1);
      double run = std::numeric_limits<double>::infinity();
      for (size_t t = 0; t <= T; ++t) {
        const bool fin = t < T && std::isfinite(R[t]);
        lnR[t] = std::log(t < T && fin ? R[t] : rMax);
        run = std::min(run, t < T ? (fin ? S[t] : 0.) : 0.);
        F[t] = 1. - run;
      }
      std::array<float, 3> out{};
      for (size_t i = 0; i < 3; ++i) {
        const double q = quantiles[i];
        size_t j = 0;
        for (size_t t = 0; t <= T; ++t)
          j += F[t] < q;
        j = std::min(j, T);
        const size_t k = j > 0 ? j - 1 : 0;
        const double w = j > 0 ? std::clamp((q - F[k]) / std::max(F[j] - F[k], 1e-12), 0., 1.) : 1.;
        out[i] = static_cast<float>(lnR[k] + w * (lnR[j] - lnR[k]));
      }
      return out;
    }
  };
}  // namespace

class L1SmartPixelsTrackHeadsTableProducer : public edm::global::EDProducer<> {
public:
  using BDT = conifer::BDT<float, float>;
  struct Head {
    std::string name;
    bool probability = false;
    std::map<std::string, std::unique_ptr<BDT>> models;
  };

  explicit L1SmartPixelsTrackHeadsTableProducer(const edm::ParameterSet& cfg)
      : collection_(cfg.getParameter<std::string>("collection")),
        tableName_(cfg.getParameter<std::string>("tableName")),
        prefix_(cfg.getParameter<std::string>("columnPrefix")),
        dPromptMax_(cfg.getParameter<double>("dPromptMax")),
        writeFeatures_(cfg.getParameter<bool>("writeFeatures")),
        definition_(cfg.getParameter<std::string>("inputDefinition")),
        otToken_(consumes<L1TrackCollection>(cfg.getParameter<edm::InputTag>("otTracks"))) {
    if (definition_ != "stored" && definition_ != "hitsum")
      throw cms::Exception("Configuration") << "inputDefinition must be stored or hitsum, not " << definition_;
    const std::string& definition = definition_;
    const std::string manifestPath = cfg.getParameter<std::string>("modelManifest");
    nlohmann::json manifest;
    if (!manifestPath.empty()) {
      std::ifstream min(resolve(manifestPath));
      if (!min)
        throw cms::Exception("Configuration") << "cannot read the model manifest " << manifestPath;
      manifest = nlohmann::json::parse(min);
    }
    if (collection_ != "OT" && collection_ != "SmartPixels")
      throw cms::Exception("Configuration") << "collection must be OT or SmartPixels, not " << collection_;
    const bool sp = collection_ == "SmartPixels";
    if (sp) {
      spToken_ = consumes<L1TrackCollection>(cfg.getParameter<edm::InputTag>("spTracks"));
      sidecarToken_ = consumes<smartpixels::SmartPixelsRefitSidecar>(cfg.getParameter<edm::InputTag>("sidecar"));
    }
    const std::vector<std::string> windows = sp ? std::vector<std::string>{"prompt", "displaced"}
                                                : std::vector<std::string>{"all"};
    const unsigned nFeatures = sp ? kSPFeatures : kOTFeatures;
    for (const auto& h : cfg.getParameter<std::vector<edm::ParameterSet>>("heads")) {
      Head head;
      head.name = h.getParameter<std::string>("name");
      const auto output = h.getParameter<std::string>("output");
      if (output != "margin" && output != "probability")
        throw cms::Exception("Configuration") << "head " << head.name << ": output must be margin or probability";
      head.probability = output == "probability";
      for (const auto& m : h.getParameter<std::vector<edm::ParameterSet>>("models")) {
        const auto window = m.getParameter<std::string>("window");
        if (std::find(windows.begin(), windows.end(), window) == windows.end())
          throw cms::Exception("Configuration") << "head " << head.name << ": window " << window << " is not one of "
                                                << collection_ << "'s";
        const auto file = resolve(m.getParameter<std::string>("file"));
        if (!manifest.is_null()) {
          const std::string key = m.getParameter<std::string>("manifestKey");
          if (!manifest.at("models").contains(key))
            throw cms::Exception("Configuration") << "head " << head.name << " / " << window << ": " << key
                                                  << " is not in the model manifest " << manifestPath;
          const auto& e = manifest.at("models").at(key);
          std::ifstream fin(file, std::ios::binary);
          std::ostringstream ss;
          ss << fin.rdbuf();
          const std::string got = cms::Digest(ss.str()).digest().toString();
          if (got != e.at("md5").get<std::string>())
            throw cms::Exception("Configuration")
                << "head " << head.name << " / " << window << ": " << file << " md5 " << got << " differs from the manifest's";
          if (e.at("inputs_25_27").get<std::string>() != definition)
            throw cms::Exception("Configuration")
                << "head " << head.name << " / " << window << ": the model's inputs 25-27 are defined '"
                << e.at("inputs_25_27").get<std::string>() << "', this table computes '" << definition << "'";
        }
        // conifer keeps the model's shape private: read it from the JSON (n_classes 2 = one binary output)
        std::ifstream in(file);
        const auto j = nlohmann::json::parse(in);
        const auto nf = j.at("n_features").get<unsigned>(), nc = j.at("n_classes").get<unsigned>();
        if (nf != nFeatures || (nc != 1 && nc != 2))
          throw cms::Exception("Configuration")
              << "head " << head.name << " / " << window << ": " << file << " has " << nf << " features and "
              << nc << " classes, " << collection_ << " needs " << nFeatures << " features and one output";
        head.models[window] = std::make_unique<BDT>(file);
      }
      for (const auto& w : windows)
        if (!head.models.count(w))
          throw cms::Exception("Configuration") << "head " << head.name << ": no model for window " << w;
      heads_.push_back(std::move(head));
    }
    const auto sr = cfg.getParameter<edm::ParameterSet>("startRadius");
    if (!sr.getParameter<std::string>("file").empty()) {
      if (!sp || definition_ != "hitsum")
        throw cms::Exception("Configuration") << "the start-radius head needs the SmartPixels collection and the hitsum "
                                                 "definition of the inputs";
      const auto file = resolve(sr.getParameter<std::string>("file"));
      if (!manifest.is_null()) {
        const auto& e = manifest.at("models").at(sr.getParameter<std::string>("manifestKey"));
        std::ifstream fin(file, std::ios::binary);
        std::ostringstream ss;
        ss << fin.rdbuf();
        if (cms::Digest(ss.str()).digest().toString() != e.at("md5").get<std::string>() ||
            e.at("inputs_25_27").get<std::string>() != definition)
          throw cms::Exception("Configuration") << "start radius: " << file << " md5 or input definition differs from the manifest";
      }
      startRadius_ = std::make_unique<StartRadius>();
      startRadius_->load(file, sr.getParameter<std::string>("mask"));
    }
    produces<nanoaod::FlatTable>();
  }

  void produce(edm::StreamID, edm::Event& iEvent, const edm::EventSetup&) const override {
    const auto& ot = iEvent.get(otToken_);
    const size_t n = ot.size();
    std::vector<std::vector<float>> X(n);
    for (size_t i = 0; i < n; ++i) {
      const L1Track& t = ot[i];
      const auto& C = t.helixCovMat();
      X[i] = {featureValue(inv(t.momentum().perp())),
              featureValue(t.tanL()),
              featureValue(std::abs(t.eta())),
              featureValue(t.getStubRefs().size()),
              featureValue(nmissInterior(t.hitPattern())),
              featureValue(t.chi2XYRed()),
              featureValue(t.chi2ZRed()),
              featureValue(t.chi2BendRed()),
              featureValue(t.trkMVA1()),
              featureValue(std::sqrt(std::abs(C(L1Track::INVR, L1Track::INVR)))),
              featureValue(std::sqrt(std::abs(C(L1Track::PHI0, L1Track::PHI0)))),
              featureValue(std::sqrt(std::abs(C(L1Track::TANL, L1Track::TANL)))),
              featureValue(std::sqrt(std::abs(C(L1Track::Z0, L1Track::Z0))))};
    }

    std::vector<std::string> window(n, "all");
    const L1TrackCollection* sp = nullptr;
    if (collection_ == "SmartPixels") {
      sp = &iEvent.get(spToken_);
      const auto& sidecar = iEvent.get(sidecarToken_);
      if (sp->size() != n || sidecar.trackInfo.size() != n || sidecar.hitInfo.size() != n)
        throw cms::Exception("L1SmartPixelsTrackHeads")
            << n << " OT tracks, " << sp->size() << " SmartPixels tracks and " << sidecar.trackInfo.size() << "/"
            << sidecar.hitInfo.size() << " sidecar records: they must be one to one";
      const bool hitsum = definition_ == "hitsum";
      for (size_t i = 0; i < n; ++i) {
        const L1Track &o = ot[i], &r = (*sp)[i];
        const auto& ti = sidecar.trackInfo[i];
        const auto a = smartpixels::heads::hitAggregates(sidecar.hitInfo[i]);
        auto& x = X[i];
        const double rInvRefit = inv(r.momentum().perp()), rInvOT = inv(o.momentum().perp());
        x.push_back(featureValue(rInvRefit));
        x.push_back(featureValue(r.tanL()));
        x.push_back(featureValue(std::abs(r.z0() - o.z0())));
        x.push_back(featureValue(std::abs(r.tanL() - o.tanL())));
        x.push_back(featureValue(rInvRefit - rInvOT));
        const double refit[] = {static_cast<double>((ti.status & smartpixels::trackstatus::kRefitPerformed) != 0),
                                static_cast<double>((ti.status & smartpixels::trackstatus::kAnyWindowTruncated) != 0),
                                static_cast<double>(ti.nCrossings),
                                static_cast<double>(ti.nAcceptedHits),
                                static_cast<double>(ti.layerHitMask),
                                static_cast<double>(ti.maxWindowMult),
                                hitsum ? a.chi2TotX : ti.chi2IncXTot,
                                hitsum ? a.chi2TotY : ti.chi2IncYTot,
                                hitsum ? a.chi2TotAlpha : ti.chi2IncAlphaTot,
                                hitsum ? kMissing : ti.chi2ITAtOT,  // the hitsum models were trained without it
                                ti.chi2ITAtRefit,
                                ti.shiftChi2,
                                ti.logDetRatio};
        for (const double v : refit)
          x.push_back(refitColumn(v));
        for (const double v : {a.nangle,
                               a.chi2AnglePerCl,
                               a.chi2PosPerHit,
                               a.meanWindowMult,
                               a.maxAnglePull,
                               a.secondAnglePull,
                               a.maxPosPull})
          x.push_back(featureValue(v));
        window[i] = std::abs(r.d0()) <= dPromptMax_ ? "prompt" : "displaced";
      }
    }

    std::array<std::vector<float>, 3> start;
    if (startRadius_) {
      for (auto& v : start)
        v.resize(n);
      std::vector<float> xt(40);
      for (size_t i = 0; i < n; ++i) {
        const L1Track& r = (*sp)[i];
        std::copy(X[i].begin(), X[i].begin() + kSPFeatures, xt.begin());
        const double ad0 = std::abs(r.d0());
        xt[38] = static_cast<float>(ad0);
        xt[39] = static_cast<float>(ad0 / std::max(std::sqrt(static_cast<double>(r.helixCovMat()(L1Track::D0, L1Track::D0))), 1e-6));
        for (auto& v : xt)
          if (!std::isfinite(v))
            v = kMissing;
        const auto q = startRadius_->evaluate(xt, r.tanL(), r.z0());
        for (int k = 0; k < 3; ++k)
          start[k][i] = q[k];
      }
    }
    auto table = std::make_unique<nanoaod::FlatTable>(n, tableName_, false, true);
    if (startRadius_) {
      const char* names[3] = {"startLo", "startMed", "startHi"};
      const char* pct[3] = {"16", "50", "84"};
      for (int k = 0; k < 3; ++k)
        table->addColumn<float>(prefix_ + names[k], start[k],
                                collection_ + " start-radius head (reduced cumulative form): ln(start radius / cm) at the " +
                                    pct[k] + " % point, floor 0.01 cm");
    }
    for (const auto& head : heads_) {
      std::vector<float> out(n);
      for (size_t i = 0; i < n; ++i) {
        const float m = head.models.at(window[i])->decision_function(X[i]).at(0);
        out[i] = head.probability ? 1.f / (1.f + std::exp(-m)) : m;
      }
      table->addColumn<float>(prefix_ + head.name,
                              out,
                              collection_ + " track-quality head " + head.name +
                                  (head.probability ? ": P = 1/(1+exp(-margin))" : ": margin (log sigma_hat)"));
    }
    if (writeFeatures_ && n > 0)
      for (size_t f = 0; f < X.front().size(); ++f) {
        std::vector<float> v(n);
        for (size_t i = 0; i < n; ++i)
          v[i] = X[i][f];
        table->addColumn<float>(prefix_ + "feature" + std::to_string(f), v, "TEST ONLY: model input " +
                                                                                std::to_string(f) + " (SPEC.md order)");
      }
    iEvent.put(std::move(table));
  }

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription model;
    model.add<std::string>("window")->setComment("all (OT) | prompt | displaced (SmartPixels)");
    model.add<std::string>("file")->setComment("conifer JSON; a path, or relative to the CMSSW search path");
    model.add<std::string>("manifestKey", "")->setComment("the model's key in modelManifest");
    edm::ParameterSetDescription head;
    head.add<std::string>("name");
    head.add<std::string>("output", "margin")->setComment("margin | probability (1/(1+exp(-margin)))");
    head.addVPSet("models", model, {});
    edm::ParameterSetDescription desc;
    desc.add<std::string>("collection", "SmartPixels")->setComment("OT (features 1-13) | SmartPixels (1-38)");
    desc.add<std::string>("tableName", "L1TSmartPixelsExtTrack")->setComment("the extension table's name");
    desc.add<std::string>("columnPrefix", "head_");
    desc.add<edm::InputTag>("otTracks", edm::InputTag(""))->setComment("the OT tracks (the refit's input tracks)");
    desc.add<edm::InputTag>("spTracks", edm::InputTag(""))->setComment("the refit tracks (SmartPixels only)");
    desc.add<edm::InputTag>("sidecar", edm::InputTag(""))->setComment("the refit sidecar (SmartPixels only)");
    desc.add<double>("dPromptMax", 0.02)->setComment("|d0| [cm] up to which a SmartPixels track is prompt");
    desc.addVPSet("heads", head, {});
    desc.add<bool>("writeFeatures", false)->setComment("also write the model inputs (test only)");
    desc.add<std::string>("inputDefinition", "stored")
        ->setComment("stored (the refit's chi2 totals) | hitsum (the sums of the per-hit increments)");
    edm::ParameterSetDescription sr;
    sr.add<std::string>("file", "")->setComment("the reduced start-radius model (conifer JSON); empty: none");
    sr.add<std::string>("manifestKey", "");
    sr.add<std::string>("mask", "AAAA")->setComment("the detector scenario: its active surfaces give the crossings");
    desc.add<edm::ParameterSetDescription>("startRadius", sr);
    desc.add<std::string>("modelManifest", "")
        ->setComment("the models' MANIFEST.json: each model's md5 and input definition are checked (empty: none)");
    descriptions.addWithDefaultLabel(desc);
  }

private:
  const std::string collection_, tableName_, prefix_;
  const double dPromptMax_;
  const bool writeFeatures_;
  const std::string definition_;
  const edm::EDGetTokenT<L1TrackCollection> otToken_;
  edm::EDGetTokenT<L1TrackCollection> spToken_;
  edm::EDGetTokenT<smartpixels::SmartPixelsRefitSidecar> sidecarToken_;
  std::vector<Head> heads_;
  std::unique_ptr<StartRadius> startRadius_;
};

DEFINE_FWK_MODULE(L1SmartPixelsTrackHeadsTableProducer);
