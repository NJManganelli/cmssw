#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLTrackMVA.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLWord.h"

#include "FWCore/Utilities/interface/Exception.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <unordered_map>

namespace smartpixels::brgbl::mva {

  namespace {
    constexpr std::array<int, kNSurf> kSlotsPerSurface{{8, 4, 8, 4, 8, 4, 8, 4}};
    constexpr std::array<double, 4> kDiscZ{{25.65, 32.65, 41.57, 52.97}};

    int parIndex(const std::string& n) {
      static const std::map<std::string, int> m{
          {"d0", kD0}, {"z0", kZ0}, {"rInv", kRInv}, {"phi0", kPhi0}, {"tanL", kTanL}};
      const auto it = m.find(n);
      if (it == m.end())
        throw cms::Exception("Configuration") << "unknown parameter name " << n;
      return it->second;
    }

    std::vector<std::string> quantityNames() {
      std::vector<std::string> n(kNQuantities);
      n[kQInvPt] = "inv_pt";
      n[kQTanL] = "tanL";
      n[kQAbsEta] = "abs_eta";
      n[kQNStubs] = "nStubs";
      n[kQNMissInterior] = "nmiss_interior";
      n[kQChi2XYRed] = "chi2XYRed";
      n[kQChi2ZRed] = "chi2ZRed";
      n[kQChi2BendRed] = "chi2BendRed";
      n[kQTrkMVA1] = "trkMVA1";
      n[kQSigKFRInv] = "sig_kf_rinv";
      n[kQSigKFPhi] = "sig_kf_phi";
      n[kQSigKFTanL] = "sig_kf_tanl";
      n[kQSigKFZ0] = "sig_kf_z0";
      n[kQRInvPt] = "r_inv_pt";
      n[kQRTanL] = "r_tanL";
      n[kQDZ0Refit] = "dz0_refit";
      n[kQDTanLRefit] = "dtanl_refit";
      n[kQDInvPtRefit] = "dinvpt_refit";
      n[kQBgDD0] = "bg_dd0";
      n[kQBgDZ0] = "bg_dz0";
      n[kQBgDRInv] = "bg_drinv";
      n[kQBgDPhi] = "bg_dphi";
      n[kQBgDTanL] = "bg_dtanl";
      n[kQBgChi2] = "bg_chi2";
      n[kQRefitPerformed] = "spixRefitPerformed";
      n[kQAnyWindowTruncated] = "spixAnyWindowTruncated";
      n[kQNCrossings] = "spixNCrossings";
      n[kQNAcceptedHits] = "spixNAcceptedHits";
      n[kQMaxWindowMult] = "spixMaxWindowMult";
      n[kQChi2IncXTot] = "spixChi2IncXTot";
      n[kQChi2IncYTot] = "spixChi2IncYTot";
      n[kQChi2IncAlphaTot] = "spixChi2IncAlphaTot";
      n[kQChi2IncBetaTot] = "spixChi2IncBetaTot";
      n[kQLnSvSigma2Sum] = "lnSvSigma2Sum";
      n[kQAbsFitD0] = "abs_d0";
      for (int s = 0; s < 4; ++s)
        n[kQBgLadder + s] = "bg_ladder" + std::to_string(s + 1);
      const std::array<const char*, kNPar> finalVar{{"d0", "z0", "rInv", "phi", "tanL"}};
      for (int j = 0; j < kNPar; ++j)
        n[kQFinalVar + j] = std::string("final_var_") + finalVar[j];
      const std::array<const char*, kOTHitBit0> ot{{"rInv",
                                                    "phi",
                                                    "tanL",
                                                    "z0",
                                                    "d0",
                                                    "cov_rInv",
                                                    "cov_phi",
                                                    "cov_tanL",
                                                    "cov_z0",
                                                    "cov_d0",
                                                    "chi2XYRed",
                                                    "chi2ZRed",
                                                    "chi2BendRed",
                                                    "nStubs",
                                                    "trkMVA1"}};
      for (int i = 0; i < kOTHitBit0; ++i)
        n[kQOT + i] = std::string("ot_") + ot[i];
      for (int b = 0; b < 7; ++b)
        n[kQOT + int(kOTHitBit0) + b] = "ot_hitPattern_bit" + std::to_string(b);
      const std::array<std::pair<const char*, const char*>, kNSurfaceQuantities> perSurface{{{"", "_crossed"},
                                                                                             {"", "_attached"},
                                                                                             {"", "_schi2X"},
                                                                                             {"", "_schi2Y"},
                                                                                             {"", "_schi2Alpha"},
                                                                                             {"", "_schi2Beta"},
                                                                                             {"bg_", "_used"},
                                                                                             {"bg_", "_postu"},
                                                                                             {"bg_", "_postv"},
                                                                                             {"bg_", "_dpos"},
                                                                                             {"bg_", "_s1"},
                                                                                             {"bg_", "_s2"},
                                                                                             {"bg_", "_dct"},
                                                                                             {"bg_", "_dph"}}};
      for (int s = 0; s < kNSurf; ++s)
        for (int k = 0; k < kNSurfaceQuantities; ++k)
          n[quantity(s, SurfaceQuantity(k))] = perSurface[k].first + kSurfaceName[s] + perSurface[k].second;
      return n;
    }

    std::vector<int> indices(const std::vector<Encoder>& inputs) {
      std::vector<int> out;
      for (const auto& e : inputs)
        out.push_back(quantityIndex(e.name));
      return out;
    }

    std::vector<double> pick(const Quantities& q, const std::vector<int>& idx, const std::vector<Encoder>& inputs) {
      std::vector<double> out(idx.size());
      for (size_t i = 0; i < idx.size(); ++i) {
        out[i] = q[idx[i]];
        if (!std::isfinite(out[i]))
          throw cms::Exception("SmartPixelsBRGBLTrackMVA") << "non-finite network input " << inputs[i].name;
      }
      return out;
    }
  }  // namespace

  int quantityIndex(const std::string& name) {
    static const std::unordered_map<std::string, int> index = [] {
      std::unordered_map<std::string, int> m;
      const auto names = quantityNames();
      for (int i = 0; i < kNQuantities; ++i)
        m.emplace(names[i], i);
      return m;
    }();
    const auto it = index.find(name);
    if (it == index.end())
      throw cms::Exception("Configuration") << "no definition of the network input " << name;
    return it->second;
  }

  double log2Mitchell(double v) {
    int p;
    const double m = std::frexp(v, &p);
    return (p - 1) + (2 * m - 1);
  }

  double Encoder::encode(double x) const {
    if (x <= -1e8)
      return 0.;
    double r = x;
    switch (kind) {
      case kLin:
        r = x;
        break;
      case kLog:
        r = log2Mitchell(std::max(x, 1e-300));
        break;
      case kLog1p:
        r = log2Mitchell(1 + std::max(x, 0.) / eps);
        break;
      case kLog1m:
        r = -log2Mitchell(std::max(1 - x, 0.) + std::ldexp(1., -14));
        break;
      case kSlog1p:
        r = (x > 0 ? 1. : (x < 0 ? -1. : 0.)) * log2Mitchell(1 + std::abs(x) / eps);
        break;
    }
    const double lim = std::ldexp(1., intBits - 1);
    return std::clamp(std::ldexp(r - c, k), -lim, lim);
  }

  std::vector<Encoder> encoders(const nlohmann::json& list) {
    static const std::map<std::string, Encoder::Kind> kinds{{"lin", Encoder::kLin},
                                                            {"log", Encoder::kLog},
                                                            {"log1p", Encoder::kLog1p},
                                                            {"slog1p", Encoder::kSlog1p},
                                                            {"log1m", Encoder::kLog1m}};
    std::vector<Encoder> out;
    for (const auto& e : list) {
      Encoder x;
      x.name = e.at("name").get<std::string>();
      const auto kind = kinds.find(e.at("kind").get<std::string>());
      if (kind == kinds.end())
        throw cms::Exception("Configuration") << "unknown encoder kind for " << x.name;
      x.kind = kind->second;
      x.eps = e.at("eps").get<double>();
      x.c = e.at("c").get<double>();
      x.k = e.at("k").get<int>();
      x.intBits = e.at("I").get<int>();
      x.valid = e.value("valid", -1);
      x.frac = e.at("frac").get<int>();
      out.push_back(x);
    }
    return out;
  }

  Fixed quantize(const std::vector<Encoder>& encoders, const std::vector<double>& raw, int q) {
    if (raw.size() != encoders.size())
      throw cms::Exception("SmartPixelsBRGBLTrackMVA") << raw.size() << " inputs for " << encoders.size();
    Fixed x;
    const int64_t lo = -(int64_t(1) << (q - 1)), hi = (int64_t(1) << (q - 1)) - 1;
    for (size_t j = 0; j < raw.size(); ++j) {
      x.code.push_back(std::clamp(roundHalfUp(std::ldexp(encoders[j].encode(raw[j]), encoders[j].frac)), lo, hi));
      x.frac.push_back(encoders[j].frac);
    }
    return x;
  }

  Network::Network(const nlohmann::json& j) : q_(j.at("q").get<int>()), inputs_(encoders(j.at("inputs"))) {
    if (j.value("rounding", "") != "half_up")
      throw cms::Exception("Configuration") << "the network's rounding is not half_up";
    for (const auto& [name, l] : j.at("layers").items()) {
      Layer layer;
      layer.wFrac = l.at("w_frac").get<std::vector<int>>();
      const auto weights = l.at("W_int").get<std::vector<std::vector<int>>>();
      const auto bias =
          l.at("b").is_null() ? std::vector<double>(weights.size(), 0.) : l.at("b").get<std::vector<double>>();
      if (bias.size() != weights.size())
        throw cms::Exception("Configuration") << "layer " << name << ": inconsistent widths";
      for (size_t o = 0; o < weights.size(); ++o) {
        if (weights[o].size() != layer.wFrac.size())
          throw cms::Exception("Configuration") << "layer " << name << ": inconsistent widths";
        layer.outputs.push_back({weights[o], bias[o]});
      }
      if (l.contains("act_frac") && !l.at("act_frac").is_null())
        layer.actFrac = l.at("act_frac").get<int>();
      layerNames_.push_back(name);
      layers_.push_back(std::move(layer));
    }
  }

  int Network::layer(const std::string& name) const {
    const auto it = std::find(layerNames_.begin(), layerNames_.end(), name);
    if (it == layerNames_.end())
      throw cms::Exception("Configuration") << "the network has no layer " << name;
    return it - layerNames_.begin();
  }

  std::vector<int64_t> Network::accumulate(const Layer& layer, const Fixed& x, int& acc) const {
    if (x.code.size() != layer.wFrac.size())
      throw cms::Exception("SmartPixelsBRGBLTrackMVA")
          << x.code.size() << " inputs for a layer of " << layer.wFrac.size();
    acc = std::numeric_limits<int>::min();
    for (size_t j = 0; j < x.frac.size(); ++j)
      acc = std::max(acc, x.frac[j] + layer.wFrac[j]);
    std::vector<int64_t> out;
    for (const auto& o : layer.outputs) {
      int64_t sum = 0;
      for (size_t j = 0; j < x.code.size(); ++j)
        sum += x.code[j] * o.weights[j] * (int64_t(1) << (acc - x.frac[j] - layer.wFrac[j]));
      out.push_back(sum + roundHalfUp(std::ldexp(o.bias, acc)));
    }
    return out;
  }

  std::vector<double> Network::linear(int layer, const Fixed& x) const {
    int acc;
    const auto sums = accumulate(layers_.at(layer), x, acc);
    std::vector<double> out;
    for (auto s : sums)
      out.push_back(std::ldexp(double(s), -acc));
    return out;
  }

  Fixed Network::activate(int layer, const Fixed& x) const {
    const Layer& l = layers_.at(layer);
    if (!l.actFrac)
      throw cms::Exception("Configuration") << "layer " << layerNames_[layer] << " has no activation format";
    int acc;
    const auto sums = accumulate(l, x, acc);
    Fixed h;
    const int64_t hi = (int64_t(1) << q_) - 1;
    for (auto s : sums) {
      h.code.push_back(
          std::clamp(roundHalfUp(std::ldexp(double(std::max<int64_t>(s, 0)), *l.actFrac - acc)), int64_t(0), hi));
      h.frac.push_back(*l.actFrac);
    }
    return h;
  }

  Fixed concat(const Fixed& a, const Fixed& b) {
    Fixed out = a;
    out.code.insert(out.code.end(), b.code.begin(), b.code.end());
    out.frac.insert(out.frac.end(), b.frac.begin(), b.frac.end());
    return out;
  }

  Fixed select(const Fixed& a, const std::vector<int>& idx) {
    Fixed out;
    for (int i : idx) {
      out.code.push_back(a.code.at(i));
      out.frac.push_back(a.frac.at(i));
    }
    return out;
  }

  int interiorMissingLayers(unsigned hp) {
    hp &= 0x7f;
    if (hp == 0)
      return 0;
    int first = 0, last = 6;
    while (!(hp >> first & 1))
      ++first;
    while (!(hp >> last & 1))
      --last;
    int n = 0;
    for (int b = first; b <= last; ++b)
      n += !(hp >> b & 1);
    return n;
  }

  TrackMVAs::TrackMVAs(const PayloadFiles& files, const Model& model, bool corrections) : model_(model) {
    const std::string& p = files.prefix();
    const auto sj = files.json(p + "mva_six.json");
    if (sj.at("schema").get<std::string>() != "brgbl-mva-net-1")
      throw cms::Exception("Configuration") << "unknown network schema";
    six_ = std::make_unique<Network>(sj);
    sixIdx_ = indices(six_->inputs());
    lateD0_ = encoders(sj.at("late_d0"));
    lateIdx_ = indices(lateD0_);
    skipIdx_ = sj.at("skip_idx").get<std::vector<int>>();
    trunk0_ = six_->layer("trunk0");
    trunk1_ = six_->layer("trunk1");
    sixLayer_ = six_->layer("six");
    skipLayer_ = six_->layer("skip");
    start1_ = six_->layer("start1");
    start2_ = six_->layer("start2");
    const auto order = sj.at("six_order").get<std::vector<std::string>>();
    int seen = 0;
    for (size_t i = 0; i < order.size(); ++i)
      if (order[i] != "clean") {
        const int par = parIndex(order[i]);
        sixIndex_[par] = i;
        seen |= 1 << par;
      }
    if (order.size() != kNPar + 1 || seen != (1 << kNPar) - 1)
      throw cms::Exception("Configuration") << "six_order is not clean and the five parameters";
    for (int w = 0; w < 2; ++w)
      for (int i = 0; i < 6; ++i)
        sixBase_[w][i] = sj.at("six_base").at(w).at(i).get<double>();
    for (double r : sj.at("knots_cm").get<std::vector<double>>())
      knotsLn_.push_back(std::log(r));
    windowD0_ = sj.at("window_abs_d0_cm").get<double>();
    for (const auto& [name, r] : sj.at("output_ranges").items())
      outputRanges_[name] = {{r.at(0).get<double>(), r.at(1).get<double>()}};
    for (const auto& [i, window] :
         {std::make_pair(0, "prompt"), std::make_pair(1, "displaced"), std::make_pair(2, "passthrough")}) {
      const std::string name = p + "mva_clean_" + window + ".json";
      clean_[i] = std::make_unique<Forest>(files.path(name), files.text(name));
    }
    if (corrections) {
      const auto cj = files.json(p + "mva_corr.json");
      corr_ = std::make_unique<Network>(cj);
      corrIdx_ = indices(corr_->inputs());
      l0_ = corr_->layer("l0");
      l1_ = corr_->layer("l1");
      l2_ = corr_->layer("l2");
      const auto& o = cj.at("output");
      const auto params = o.at("params").get<std::vector<std::string>>();
      if (params.size() != 5 || o.at("n_windows").get<int>() != 2)
        throw cms::Exception("Configuration") << "correction network: 2 x 5 outputs expected";
      for (int i = 0; i < 5; ++i) {
        corrParam_[i] = parIndex(params[i]);
        corrUnit_[i] = o.at("unit").at(i).get<double>();
        for (int w = 0; w < 2; ++w)
          corrScale_[w][i] = o.at("scale").at(w).at(i).get<double>();
      }
    }
    // An angle scenario's networks read exactly its variant's inputs: a removed angle's are absent, not filled.
    if (files.manifest().contains("mva_variant")) {
      const auto& v = files.manifest().at("mva_variant");
      auto names = [](const std::vector<Encoder>& e) {
        std::vector<std::string> n;
        for (const auto& x : e)
          n.push_back(x.name);
        return n;
      };
      if (names(six_->inputs()) != v.at("six_and_trees_inputs_in_order").get<std::vector<std::string>>() ||
          (corr_ && names(corr_->inputs()) != v.at("correction_inputs_in_order").get<std::vector<std::string>>()))
        throw cms::Exception("Configuration") << "the networks' inputs are not the MVA variant '"
                                              << v.at("name").get<std::string>() << "' of the manifest";
      for (const auto& f : clean_)
        if (f->nFeatures() != static_cast<int>(six_->inputs().size()))
          throw cms::Exception("Configuration") << "a clean tree's inputs are not the MVA variant's";
    }
  }

  int TrackMVAs::window(const TrackView& t) const {
    return std::abs(t.fit[kD0]) > windowD0_ ? brgblwindow::kDisplaced : brgblwindow::kPrompt;
  }

  Quantities TrackMVAs::quantities(const TrackView& t) const {
    Quantities q;
    const auto& in = t.ot.inputs;
    auto inv = [](double pt) { return 1. / std::max(pt, 1e-3); };
    const double fitPt = model_.kBend() / std::max(std::abs(t.fit[kRInv]), 1e-12);
    const double absEta = std::abs(t.ot.eta);
    const BRGBLTrackInfo& info = *t.info;
    const bool fitted = info.fitPattern != 0;
    q[kQInvPt] = inv(t.ot.pt);
    q[kQTanL] = in[kOTTanL];
    q[kQAbsEta] = absEta;
    q[kQNStubs] = in[kOTNStubs];
    q[kQNMissInterior] = interiorMissingLayers(t.ot.hitPattern);
    q[kQChi2XYRed] = in[kOTChi2XYRed];
    q[kQChi2ZRed] = in[kOTChi2ZRed];
    q[kQChi2BendRed] = in[kOTChi2BendRed];
    q[kQTrkMVA1] = in[kOTMVA1];
    q[kQSigKFRInv] = std::sqrt(std::abs(double(in[kOTVarRInv])));
    q[kQSigKFPhi] = std::sqrt(std::abs(double(in[kOTVarPhi])));
    q[kQSigKFTanL] = std::sqrt(std::abs(double(in[kOTVarTanL])));
    q[kQSigKFZ0] = std::sqrt(std::abs(double(in[kOTVarZ0])));
    q[kQRInvPt] = inv(fitPt);
    q[kQRTanL] = t.fit[kTanL];
    q[kQDZ0Refit] = std::abs(t.fit[kZ0] - t.ot.p[kZ0]);
    q[kQDTanLRefit] = std::abs(t.fit[kTanL] - t.ot.p[kTanL]);
    q[kQDInvPtRefit] = inv(fitPt) - inv(t.ot.pt);
    for (int i = 0; i < kNOTInputs; ++i)
      q[kQOT + i] = in[i];
    q[kQBgDD0] = t.fit[kD0] - t.ot.p[kD0];
    q[kQBgDZ0] = t.fit[kZ0] - t.ot.p[kZ0];
    q[kQBgDRInv] = t.fit[kRInv] - t.ot.p[kRInv];
    q[kQBgDPhi] = wrapPhi(t.fit[kPhi0] - t.ot.p[kPhi0]);
    q[kQBgDTanL] = t.fit[kTanL] - t.ot.p[kTanL];
    q[kQBgChi2] = fitted ? info.chi2 : 0.;
    bool truncated = false;
    int nCross = 0, nUsed = 0, maxWin = 0;
    double totU = 0, totV = 0, totA = 0, totB = 0, lnv = 0;
    for (int s = 0; s < kNSurf; ++s) {
      const BRGBLSurfaceInfo& si = t.surfaces[s];
      const bool crossed = si.flags & brgblflag::kCrossed, used = si.flags & brgblflag::kUsed;
      const double su = model_.sigma(s, absEta, 0), sv = model_.sigma(s, absEta, 1);
      const double sb = model_.sigma(s, absEta, 2), sa = model_.sigma(s, absEta, 3);
      nCross += crossed;
      nUsed += used;
      if (crossed) {
        maxWin = std::max<int>(maxWin, si.windowCount);
        truncated |= si.windowCount > kSlotsPerSurface[s];
      }
      const double pu = si.postU / su, pv = si.postV / sv, pb = si.dCotTheta / sb, pa = si.dPhi / sa;
      auto sq = [](double p) { return (p > 0 ? 1. : (p < 0 ? -1. : 0.)) * p * p; };
      if (used) {
        totU += pu * pu;
        totV += pv * pv;
        totA += pa * pa;
        totB += pb * pb;
        lnv += std::log(std::max(double(si.cxxU), 1e-30) / std::max(su * su, 1e-30)) +
               std::log(std::max(double(si.cxxV), 1e-30) / std::max(sv * sv, 1e-30));
      }
      const double dpos = isDisc(s) ? std::abs(si.z) - kDiscZ[s - kID1]
                                    : si.r - model_.ladderMedianRadius(s, (info.fitLadder >> s) & 1);
      q[quantity(s, kSQCrossed)] = crossed;
      q[quantity(s, kSQAttached)] = used;
      q[quantity(s, kSQSChi2X)] = used ? sq(pu) : kMissing;
      q[quantity(s, kSQSChi2Y)] = used ? sq(pv) : kMissing;
      q[quantity(s, kSQSChi2Alpha)] = used ? sq(pa) : kMissing;
      q[quantity(s, kSQSChi2Beta)] = used ? sq(pb) : kMissing;
      q[quantity(s, kSQUsed)] = used;
      q[quantity(s, kSQPostU)] = used ? si.postU : kMissing;
      q[quantity(s, kSQPostV)] = used ? si.postV : kMissing;
      q[quantity(s, kSQDPos)] = used ? dpos : kMissing;
      q[quantity(s, kSQS1)] = si.scoreTop > -998 ? si.scoreTop : 0.;
      q[quantity(s, kSQS2)] = si.scoreSecond > -998 ? si.scoreSecond : 0.;
      q[quantity(s, kSQDct)] = used ? si.dCotTheta : kMissing;
      q[quantity(s, kSQDph)] = used ? si.dPhi : kMissing;
    }
    q[kQRefitPerformed] = fitted;
    q[kQAnyWindowTruncated] = truncated;
    q[kQNCrossings] = nCross;
    q[kQNAcceptedHits] = nUsed;
    q[kQMaxWindowMult] = maxWin;
    q[kQChi2IncXTot] = totU;
    q[kQChi2IncYTot] = totV;
    q[kQChi2IncAlphaTot] = totA;
    q[kQChi2IncBetaTot] = totB;
    q[kQLnSvSigma2Sum] = lnv;
    q[kQAbsFitD0] = std::abs(t.fit[kD0]);
    for (int s = kIL1; s <= kIL4; ++s)
      q[kQBgLadder + s] = (info.fitLadder >> s) & 1;
    for (int j = 0; j < kNPar; ++j)
      q[kQFinalVar + j] = info.variance[j];
    return q;
  }

  std::vector<double> TrackMVAs::sixInputs(const Quantities& q) const { return pick(q, sixIdx_, six_->inputs()); }

  std::vector<double> TrackMVAs::correctionInputs(const Quantities& q) const {
    return pick(q, corrIdx_, corr_->inputs());
  }

  SixOutputs TrackMVAs::six(const std::vector<double>& sixInputs,
                            const Quantities& q,
                            int window,
                            double firstRadius) const {
    SixOutputs out;
    const Fixed x = six_->quantizeInputs(sixInputs);
    const Fixed h1 = six_->activate(trunk1_, six_->activate(trunk0_, x));
    auto six = six_->linear(sixLayer_, h1);
    const auto skip = six_->linear(skipLayer_, select(x, skipIdx_));
    for (size_t i = 0; i < six.size(); ++i)
      six[i] += skip[i];
    for (int i = 0; i < kNPar; ++i)
      out.logSigma[i] = six[window * 6 + sixIndex_[i]] + sixBase_[window][sixIndex_[i]];

    const Fixed d0 = quantize(lateD0_, pick(q, lateIdx_, lateD0_), six_->q());
    const auto a = six_->linear(start2_, six_->activate(start1_, concat(h1, d0)));
    auto& L = out.knots;
    L.resize(a.size());
    L[0] = a[0];
    for (size_t k = 1; k < a.size(); ++k)
      L[k] = L[k - 1] - std::abs(a[k]);
    auto read = [&](double r) {
      const double x = std::log(r);
      const int n = knotsLn_.size();
      int k = std::upper_bound(knotsLn_.begin(), knotsLn_.end(), x) - knotsLn_.begin() - 1;
      k = std::clamp(k, 0, n - 2);
      const double f = std::clamp((x - knotsLn_[k]) / (knotsLn_[k + 1] - knotsLn_[k]), 0., 1.);
      return L[k] + f * (L[k + 1] - L[k]);
    };
    out.start[kStart0p01] = read(0.01);
    out.start[kStart0p1] = read(0.1);
    out.start[kStartFirst] = firstRadius > 0 ? read(firstRadius) : -999.;
    return out;
  }

  double TrackMVAs::clean(const std::vector<double>& sixInputs, int window, bool passthrough) const {
    return clean_[passthrough ? 2 : window]->margin(std::vector<float>(sixInputs.begin(), sixInputs.end()));
  }

  CorrectionOutputs TrackMVAs::corrections(const Quantities& q, int window) const {
    CorrectionOutputs out;
    const Fixed x = corr_->quantizeInputs(correctionInputs(q));
    out.raw = corr_->linear(l2_, corr_->activate(l1_, corr_->activate(l0_, x)));
    for (int i = 0; i < 5; ++i)
      out.correction(corrParam_[i]) = out.raw[window * 5 + i] * corrScale_[window][i] / corrUnit_[i];
    return out;
  }

  Outputs TrackMVAs::evaluate(const TrackView& t) const {
    Outputs out;
    out.window = window(t);
    const Quantities q = quantities(t);
    const auto x = sixInputs(q);
    const SixOutputs s = six(x, q, out.window, t.info->radii[0]);
    out.logSigma = s.logSigma;
    out.start = s.start;
    out.passthrough = t.info->fitPattern == 0;
    out.clean = clean(x, out.window, out.passthrough);
    if (corr_) {
      out.correction = corrections(q, out.window).correction;
      out.hasCorrections = true;
    }
    return out;
  }

}  // namespace smartpixels::brgbl::mva
