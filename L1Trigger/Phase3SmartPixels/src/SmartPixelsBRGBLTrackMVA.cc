#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLTrackMVA.h"

#include "FWCore/Utilities/interface/Exception.h"

#include <algorithm>
#include <cmath>
#include <limits>

namespace smartpixels::brgbl::mva {

  namespace {
    constexpr double kSentinel = -1e9;
    constexpr double kBend = 0.0114257;
    constexpr std::array<int, kNSurf> kSlotsPerSurface{{8, 4, 8, 4, 8, 4, 8, 4}};
    constexpr std::array<double, 4> kDiscZ{{25.65, 32.65, 41.57, 52.97}};
    const std::array<std::string, kNSurf> kName{{"IL1", "IL2", "IL3", "IL4", "ID1", "ID2", "ID3", "ID4"}};

    int64_t roundHalfEven(double v) { return static_cast<int64_t>(std::nearbyint(v)); }

    int parIndex(const std::string& n) {
      static const std::map<std::string, int> m{{"d0", kD0}, {"z0", kZ0}, {"rInv", kRInv}, {"phi0", kPhi0}, {"tanL", kTanL}};
      const auto it = m.find(n);
      if (it == m.end())
        throw cms::Exception("SmartPixelsBRGBLTrackMVA") << "unknown parameter name " << n;
      return it->second;
    }
  }  // namespace

  double log2Mitchell(double v) {
    int p;
    const double m = std::frexp(v, &p);
    return (p - 1) + (2 * m - 1);
  }

  double Encoder::encode(double x) const {
    if (x <= -1e8)
      return 0.;
    double r;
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
      default:
        r = (x > 0 ? 1. : (x < 0 ? -1. : 0.)) * log2Mitchell(1 + std::abs(x) / eps);
    }
    const double lim = std::ldexp(1., I - 1);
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
        throw cms::Exception("SmartPixelsBRGBLTrackMVA") << "unknown encoder kind for " << x.name;
      x.kind = kind->second;
      x.eps = e.at("eps").get<double>();
      x.c = e.at("c").get<double>();
      x.k = e.at("k").get<int>();
      x.I = e.at("I").get<int>();
      x.valid = e.value("valid", -1);
      x.frac = e.at("frac").get<int>();
      out.push_back(x);
    }
    return out;
  }

  Network::Network(const nlohmann::json& j) : j_(j), q_(j.at("q").get<int>()), inputs_(encoders(j.at("inputs"))) {
    for (const auto& [name, l] : j.at("layers").items()) {
      Layer L;
      L.W = l.at("W_int").get<std::vector<std::vector<int>>>();
      L.wFrac = l.at("w_frac").get<std::vector<int>>();
      if (!l.at("b").is_null())
        L.b = l.at("b").get<std::vector<double>>();
      if (l.contains("act_frac") && !l.at("act_frac").is_null())
        L.actFrac = l.at("act_frac").get<int>();
      for (const auto& row : L.W)
        if (row.size() != L.wFrac.size())
          throw cms::Exception("SmartPixelsBRGBLTrackMVA") << "layer " << name << ": inconsistent widths";
      layers_.emplace(name, std::move(L));
    }
  }

  const Layer& Network::layer(const std::string& name) const {
    const auto it = layers_.find(name);
    if (it == layers_.end())
      throw cms::Exception("SmartPixelsBRGBLTrackMVA") << "the network has no layer " << name;
    return it->second;
  }

  Fixed Network::quantizeInputs(const std::vector<double>& raw) const {
    if (raw.size() != inputs_.size())
      throw cms::Exception("SmartPixelsBRGBLTrackMVA") << raw.size() << " inputs for " << inputs_.size();
    Fixed x;
    const int64_t lo = -(int64_t(1) << (q_ - 1)), hi = (int64_t(1) << (q_ - 1)) - 1;
    for (size_t j = 0; j < raw.size(); ++j) {
      const double y = inputs_[j].encode(raw[j]);
      x.code.push_back(std::clamp(roundHalfEven(std::ldexp(y, inputs_[j].frac)), lo, hi));
      x.frac.push_back(inputs_[j].frac);
    }
    return x;
  }

  std::vector<int64_t> Network::accumulate(const Layer& L, const Fixed& x, int& acc) const {
    if (x.code.size() != L.wFrac.size())
      throw cms::Exception("SmartPixelsBRGBLTrackMVA") << x.code.size() << " inputs for a layer of " << L.wFrac.size();
    acc = std::numeric_limits<int>::min();
    for (size_t j = 0; j < x.frac.size(); ++j)
      acc = std::max(acc, x.frac[j] + L.wFrac[j]);
    std::vector<int64_t> out(L.W.size(), 0);
    for (size_t o = 0; o < L.W.size(); ++o) {
      for (size_t j = 0; j < x.code.size(); ++j)
        out[o] += x.code[j] * L.W[o][j] * (int64_t(1) << (acc - x.frac[j] - L.wFrac[j]));
      if (!L.b.empty())
        out[o] += roundHalfEven(std::ldexp(L.b[o], acc));
    }
    return out;
  }

  std::vector<double> Network::linear(const std::string& name, const Fixed& x) const {
    int acc;
    const auto sums = accumulate(layer(name), x, acc);
    std::vector<double> out;
    for (auto s : sums)
      out.push_back(std::ldexp(double(s), -acc));
    return out;
  }

  Fixed Network::activate(const std::string& name, const Fixed& x) const {
    const Layer& L = layer(name);
    if (!L.actFrac)
      throw cms::Exception("SmartPixelsBRGBLTrackMVA") << "layer " << name << " has no activation format";
    int acc;
    const auto sums = accumulate(L, x, acc);
    Fixed h;
    const int64_t hi = (int64_t(1) << q_) - 1;
    for (auto s : sums) {
      h.code.push_back(std::clamp(roundHalfEven(std::ldexp(double(std::max<int64_t>(s, 0)), *L.actFrac - acc)),
                                  int64_t(0),
                                  hi));
      h.frac.push_back(*L.actFrac);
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

  TrackMVAs::TrackMVAs(const PayloadFiles& files, bool corrections) {
    const std::string& p = files.prefix();
    const auto sj = files.json(p + "mva_six.json");
    if (sj.at("schema").get<std::string>() != "brgbl-mva-net-1")
      throw cms::Exception("SmartPixelsBRGBLTrackMVA") << "unknown network schema";
    six_ = std::make_unique<Network>(sj);
    lateD0_ = encoders(sj.at("late_d0"));
    skipIdx_ = sj.at("skip_idx").get<std::vector<int>>();
    const auto order = sj.at("six_order").get<std::vector<std::string>>();
    const std::array<const char*, 5> widths{{"d0", "z0", "tanL", "rInv", "phi0"}};
    for (int i = 0; i < 5; ++i) {
      const auto it = std::find(order.begin(), order.end(), widths[i]);
      if (it == order.end() || order.size() != 6)
        throw cms::Exception("SmartPixelsBRGBLTrackMVA") << "six_order lacks " << widths[i];
      sixIndex_[i] = it - order.begin();
    }
    for (int w = 0; w < 2; ++w)
      for (int i = 0; i < 6; ++i)
        sixBase_[w][i] = sj.at("six_base").at(w).at(i).get<double>();
    for (double r : sj.at("knots_cm").get<std::vector<double>>())
      knotsLn_.push_back(std::log(r));
    windowD0_ = sj.at("window_abs_d0_cm").get<double>();
    const char* windows[2] = {"prompt", "displaced"};
    for (int w = 0; w < 2; ++w) {
      const std::string name = p + "mva_clean_" + windows[w] + ".json";
      files.text(name);
      clean_[w] = std::make_unique<Forest>(files.path(name));
    }
    const auto model = files.json(p + "model.json");
    const auto& sig = model.at("sigma_noise_cm (surface index, |eta| bin of 0.4, coordinate u/v/dcot/dphi)");
    for (int s = 0; s < kNSurf; ++s)
      for (int b = 0; b < 7; ++b)
        for (int c = 0; c < 4; ++c)
          sigma_[s][b][c] = sig.at(s).at(b).at(c).get<double>();
    for (int s = 0; s < 4; ++s)
      for (int l = 0; l < 2; ++l)
        ladderR_[s][l] = model.at("ladder_median_radius").at(s).at(l).get<double>();
    if (corrections) {
      const auto cj = files.json(p + "mva_corr.json");
      corr_ = std::make_unique<Network>(cj);
      const auto& o = cj.at("output");
      const auto params = o.at("params").get<std::vector<std::string>>();
      if (params.size() != 5 || o.at("n_windows").get<int>() != 2)
        throw cms::Exception("SmartPixelsBRGBLTrackMVA") << "correction network: 2 x 5 outputs expected";
      for (int i = 0; i < 5; ++i) {
        corrParam_[i] = parIndex(params[i]);
        corrUnit_[i] = o.at("unit").at(i).get<double>();
        for (int w = 0; w < 2; ++w)
          corrScale_[w][i] = o.at("scale").at(w).at(i).get<double>();
      }
    }
  }

  double TrackMVAs::sigmaNoise(int s, double absEta, int c) const {
    return sigma_[s][std::min(static_cast<int>(absEta / 0.4), 6)][c];
  }

  std::array<double, 2> TrackMVAs::d0Inputs(const TrackView& t) const {
    const bool fit = t.info->status & brgblstatus::kFitPerformed;
    return {std::abs(t.fit[kD0]), fit ? double(t.info->setCovDiagonal[kD0]) : double(t.otInputs[9])};
  }

  namespace {
    // Every input either network may name, from the BR-GBL track, its sidecar record and the OT track.
    std::map<std::string, double> quantities(const TrackView& t,
                                             const std::array<std::array<std::array<double, 4>, 7>, kNSurf>& sigma,
                                             const std::array<std::array<double, 2>, 4>& ladderR) {
      std::map<std::string, double> q;
      const auto& in = t.otInputs;
      auto inv = [](double pt) { return 1. / std::max(pt, 1e-3); };
      const double fitPt = kBend / std::max(std::abs(t.fit[kRInv]), 1e-12);
      const BRGBLTrackInfo& info = *t.info;
      const bool fitted = info.status & brgblstatus::kFitPerformed;
      q["inv_pt"] = inv(t.otPt);
      q["tanL"] = in[2];
      q["abs_eta"] = std::abs(t.otEta);
      q["nStubs"] = in[13];
      q["nmiss_interior"] = interiorMissingLayers(t.otHitPattern);
      q["chi2XYRed"] = in[10];
      q["chi2ZRed"] = in[11];
      q["chi2BendRed"] = in[12];
      q["trkMVA1"] = in[14];
      q["sig_kf_rinv"] = std::sqrt(std::abs(double(in[5])));
      q["sig_kf_phi"] = std::sqrt(std::abs(double(in[6])));
      q["sig_kf_tanl"] = std::sqrt(std::abs(double(in[7])));
      q["sig_kf_z0"] = std::sqrt(std::abs(double(in[8])));
      q["r_inv_pt"] = inv(fitPt);
      q["r_tanL"] = t.fit[kTanL];
      q["dz0_refit"] = std::abs(t.fit[kZ0] - t.ot[kZ0]);
      q["dtanl_refit"] = std::abs(t.fit[kTanL] - t.ot[kTanL]);
      q["dinvpt_refit"] = inv(fitPt) - inv(t.otPt);
      const char* otNames[] = {"ot_rInv", "ot_phi", "ot_tanL", "ot_z0", "ot_d0", "ot_cov_rInv", "ot_cov_phi",
                               "ot_cov_tanL", "ot_cov_z0", "ot_cov_d0", "ot_chi2XYRed", "ot_chi2ZRed",
                               "ot_chi2BendRed", "ot_nStubs", "ot_trkMVA1"};
      for (int i = 0; i < 15; ++i)
        q[otNames[i]] = in[i];
      for (int b = 0; b < 7; ++b)
        q["ot_hitPattern_bit" + std::to_string(b)] = in[15 + b];
      q["bg_dd0"] = t.fit[kD0] - t.ot[kD0];
      q["bg_dz0"] = t.fit[kZ0] - t.ot[kZ0];
      q["bg_drinv"] = t.fit[kRInv] - t.ot[kRInv];
      q["bg_dphi"] = wrapPhi(t.fit[kPhi0] - t.ot[kPhi0]);
      q["bg_dtanl"] = t.fit[kTanL] - t.ot[kTanL];
      q["bg_chi2"] = fitted ? info.chi2 : 0.;
      const int b = std::min(static_cast<int>(std::abs(t.otEta) / 0.4), 6);
      bool truncated = false;
      int nCross = 0, nUsed = 0, maxWin = 0;
      double totU = 0, totV = 0, totA = 0, totB = 0, lnv = 0;
      for (int s = 0; s < kNSurf; ++s) {
        const BRGBLSurfaceInfo& si = t.surfaces[s];
        const bool crossed = si.flags & brgblflag::kCrossed, used = si.flags & brgblflag::kUsed;
        const auto& sg = sigma[s][b];
        nCross += crossed;
        nUsed += used;
        if (crossed) {
          maxWin = std::max<int>(maxWin, si.windowCount);
          truncated |= si.windowCount > kSlotsPerSurface[s];
        }
        const double pu = si.postU / sg[0], pv = si.postV / sg[1], pb = si.dCotTheta / sg[2], pa = si.dPhi / sg[3];
        auto sq = [&](double p) { return used ? (p > 0 ? 1. : (p < 0 ? -1. : 0.)) * p * p : kSentinel; };
        if (used) {
          totU += pu * pu;
          totV += pv * pv;
          totA += pa * pa;
          totB += pb * pb;
          lnv += std::log(std::max(double(si.cxxU), 1e-30) / std::max(sg[0] * sg[0], 1e-30)) +
                 std::log(std::max(double(si.cxxV), 1e-30) / std::max(sg[1] * sg[1], 1e-30));
        }
        const std::string& n = kName[s];
        q[n + "_crossed"] = crossed;
        q[n + "_attached"] = used;
        q[n + "_schi2X"] = sq(pu);
        q[n + "_schi2Y"] = sq(pv);
        q[n + "_schi2Alpha"] = sq(pa);
        q[n + "_schi2Beta"] = sq(pb);
        const std::string g = "bg_" + n + "_";
        q[g + "used"] = used;
        q[g + "postu"] = used ? si.postU : kSentinel;
        q[g + "postv"] = used ? si.postV : kSentinel;
        const double dpos = s < 4 ? si.r - ladderR[s][(info.setCode >> s) & 1] : std::abs(si.z) - kDiscZ[s - 4];
        q[g + "dpos"] = used ? dpos : kSentinel;
        q[g + "s1"] = si.scoreTop > -998 ? si.scoreTop : 0.;
        q[g + "s2"] = si.scoreSecond > -998 ? si.scoreSecond : 0.;
        q[g + "dct"] = used ? si.dCotTheta : kSentinel;
        q[g + "dph"] = used ? si.dPhi : kSentinel;
      }
      q["spixRefitPerformed"] = info.attachedPattern > 0;
      q["spixAnyWindowTruncated"] = truncated;
      q["spixNCrossings"] = nCross;
      q["spixNAcceptedHits"] = nUsed;
      q["spixMaxWindowMult"] = maxWin;
      q["spixChi2IncXTot"] = totU;
      q["spixChi2IncYTot"] = totV;
      q["spixChi2IncAlphaTot"] = totA;
      q["spixChi2IncBetaTot"] = totB;
      q["lnSvSigma2Sum"] = lnv;
      for (int s = 0; s < 4; ++s)
        q["bg_ladder" + std::to_string(s + 1)] = (info.setCode >> s) & 1;
      const std::array<std::pair<const char*, int>, 5> vars{
          {{"rInv", kRInv}, {"phi", kPhi0}, {"tanL", kTanL}, {"z0", kZ0}, {"d0", kD0}}};
      const std::array<int, kNPar> otCov{{9, 8, 5, 6, 7}};
      for (const auto& [name, j] : vars)
        q[std::string("final_var_") + name] = fitted ? double(info.setCovDiagonal[j]) : double(in[otCov[j]]);
      return q;
    }

    std::vector<double> pick(const std::map<std::string, double>& q, const std::vector<Encoder>& inputs) {
      std::vector<double> out;
      for (const auto& e : inputs) {
        const auto it = q.find(e.name);
        if (it == q.end())
          throw cms::Exception("SmartPixelsBRGBLTrackMVA") << "no definition of the network input " << e.name;
        if (!std::isfinite(it->second))
          throw cms::Exception("SmartPixelsBRGBLTrackMVA") << "non-finite network input " << e.name;
        out.push_back(it->second);
      }
      return out;
    }
  }  // namespace

  std::vector<double> TrackMVAs::sixInputs(const TrackView& t) const {
    return pick(quantities(t, sigma_, ladderR_), six_->inputs());
  }

  std::vector<double> TrackMVAs::correctionInputs(const TrackView& t) const {
    return pick(quantities(t, sigma_, ladderR_), corr_->inputs());
  }

  Outputs TrackMVAs::evaluate(const TrackView& t) const {
    Outputs out;
    out.window = std::abs(t.fit[kD0]) > windowD0_ ? 1 : 0;
    const auto raw = sixInputs(t);
    const Fixed x = six_->quantizeInputs(raw);
    const Fixed h1 = six_->activate("trunk1", six_->activate("trunk0", x));
    auto six = six_->linear("six", h1);
    const auto skip = six_->linear("skip", select(x, skipIdx_));
    for (size_t i = 0; i < six.size(); ++i)
      six[i] += skip[i];
    for (int i = 0; i < 5; ++i)
      out.logSigma[i] = six[out.window * 6 + sixIndex_[i]] + sixBase_[out.window][sixIndex_[i]];

    const auto d0 = d0Inputs(t);
    Fixed dq;
    const int64_t lo = -(int64_t(1) << (six_->q() - 1)), hi = (int64_t(1) << (six_->q() - 1)) - 1;
    for (int i = 0; i < 2; ++i) {
      dq.code.push_back(std::clamp(roundHalfEven(std::ldexp(lateD0_[i].encode(d0[i]), lateD0_[i].frac)), lo, hi));
      dq.frac.push_back(lateD0_[i].frac);
    }
    const auto a = six_->linear("start2", six_->activate("start1", concat(h1, dq)));
    std::vector<double> L(a.size());
    L[0] = a[0];
    for (size_t k = 1; k < a.size(); ++k)
      L[k] = L[k - 1] - std::abs(a[k]);
    for (size_t k = 0; k < L.size() && k < out.knots.size(); ++k)
      out.knots[k] = L[k];
    auto read = [&](double r) {
      const double x = std::log(r);
      const int n = knotsLn_.size();
      int k = std::upper_bound(knotsLn_.begin(), knotsLn_.end(), x) - knotsLn_.begin() - 1;
      k = std::clamp(k, 0, n - 2);
      const double f = std::clamp((x - knotsLn_[k]) / (knotsLn_[k + 1] - knotsLn_[k]), 0., 1.);
      return L[k] + f * (L[k + 1] - L[k]);
    };
    out.start[0] = read(0.01);
    out.start[1] = read(0.1);
    out.start[2] = t.info->radii[0] > 0 ? read(t.info->radii[0]) : -999.f;

    std::vector<float> xf(raw.begin(), raw.end());
    out.clean = clean_[out.window]->margin(xf);

    if (corr_) {
      const Fixed xc = corr_->quantizeInputs(correctionInputs(t));
      const auto g = corr_->linear("l2", corr_->activate("l1", corr_->activate("l0", xc)));
      for (size_t i = 0; i < g.size() && i < out.rawCorrections.size(); ++i)
        out.rawCorrections[i] = g[i];
      for (int i = 0; i < 5; ++i)
        out.correction(corrParam_[i]) = g[out.window * 5 + i] * corrScale_[out.window][i] / corrUnit_[i];
      out.hasCorrections = true;
    }
    return out;
  }

  Word::Word(const nlohmann::json& layout, const nlohmann::json& mvaRanges, int setNumberBits, int totalBits) {
    static const std::map<std::string, Field::Kind> kinds{{"flag", Field::kFlag},
                                                          {"signed", Field::kSigned},
                                                          {"range", Field::kRange},
                                                          {"raw", Field::kRaw},
                                                          {"bins", Field::kBins},
                                                          {"set", Field::kSetNumber},
                                                          {"zero", Field::kZero}};
    if (setNumberBits < 1 || setNumberBits > 62)
      throw cms::Exception("Configuration") << "setNumberBits " << setNumberBits
                                            << " cannot hold the set number's two reserved codes";
    int used = 0, reserved = -1, setFields = 0;
    for (const auto& f : layout.at("fields")) {
      Field x;
      x.name = f.at("name").get<std::string>();
      x.bits = f.at("bits").get<int>();
      x.kind = kinds.at(f.at("kind").get<std::string>());
      if (x.kind == Field::kSetNumber) {
        x.bits = setNumberBits;
        noSet_ = (int64_t(1) << setNumberBits) - 1;
        ++setFields;
      }
      if (x.kind == Field::kSigned)
        x.hi = f.at("range").get<double>();
      if (x.kind == Field::kRange) {
        const auto& r = f.contains("range_from") ? mvaRanges.at(f.at("range_from").get<std::string>()) : f.at("range");
        x.lo = r.at(0).get<double>();
        x.hi = r.at(1).get<double>();
      }
      if (x.kind == Field::kBins)
        x.edges = f.at("edges").get<std::vector<double>>();
      if (x.kind == Field::kZero)
        reserved = fields_.size();
      else
        used += x.bits;
      fields_.push_back(x);
    }
    if (setFields != 1)
      throw cms::Exception("Configuration") << "the word layout has " << setFields << " set-number fields, not one";
    if (reserved < 0 || used > totalBits)
      throw cms::Exception("SmartPixelsBRGBLTrackMVA") << "the word's fields take " << used << " of " << totalBits << " bits";
    fields_[reserved].bits = totalBits - used;
  }

  int64_t Word::encode(const Field& f, double v) const {
    const int64_t top = (int64_t(1) << f.bits) - 1;
    switch (f.kind) {
      case Field::kFlag:
        return v != 0;
      case Field::kSigned: {
        const double lsb = 2 * f.hi / std::ldexp(1., f.bits);
        const int64_t half = int64_t(1) << (f.bits - 1);
        return std::clamp(roundHalfEven(v / lsb), -half, half - 1) & top;
      }
      case Field::kRange: {
        const double step = (f.hi - f.lo) / std::ldexp(1., f.bits);
        return std::clamp(static_cast<int64_t>(std::floor((v - f.lo) / step)), int64_t(0), top);
      }
      case Field::kRaw:
        return std::clamp(static_cast<int64_t>(v), int64_t(0), top);
      case Field::kBins:
        return std::clamp<int64_t>(std::upper_bound(f.edges.begin(), f.edges.end(), v) - f.edges.begin() - 1, 0, top);
      default:
        return 0;
    }
  }

  std::array<uint64_t, 3> Word::pack(const std::map<std::string, double>& values, int64_t setNumberCode) const {
    std::array<uint64_t, 3> w{};
    int pos = 0;
    for (const auto& f : fields_) {
      int64_t code = 0;
      if (f.kind == Field::kSetNumber)
        code = setNumberCode;
      else if (f.kind != Field::kZero) {
        const auto it = values.find(f.name);
        if (it == values.end())
          throw cms::Exception("SmartPixelsBRGBLTrackMVA") << "no value for the word's field " << f.name;
        code = encode(f, it->second);
      }
      for (int b = 0; b < f.bits; ++b, ++pos)
        if (code >> b & 1)
          w[pos / 64] |= uint64_t(1) << (pos % 64);
    }
    return w;
  }

  std::map<std::string, int64_t> Word::unpackCodes(const std::array<uint64_t, 3>& w) const {
    std::map<std::string, int64_t> out;
    int pos = 0;
    for (const auto& f : fields_) {
      int64_t code = 0;
      for (int b = 0; b < f.bits; ++b, ++pos)
        code |= int64_t(w[pos / 64] >> (pos % 64) & 1) << b;
      out[f.name] = code;
    }
    return out;
  }

  double Word::decode(const std::string& name, int64_t code) const {
    for (const auto& f : fields_) {
      if (f.name != name)
        continue;
      switch (f.kind) {
        case Field::kSigned: {
          const int64_t half = int64_t(1) << (f.bits - 1);
          const int64_t s = code >= half ? code - 2 * half : code;
          return s * 2 * f.hi / std::ldexp(1., f.bits);
        }
        case Field::kRange:
          return f.lo + (code + 0.5) * (f.hi - f.lo) / std::ldexp(1., f.bits);
        default:
          return code;
      }
    }
    throw cms::Exception("SmartPixelsBRGBLTrackMVA") << "the word has no field " << name;
  }

}  // namespace smartpixels::brgbl::mva
