#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLModel.h"

#include "FWCore/Utilities/interface/Exception.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <limits>

namespace smartpixels::brgbl {

  namespace {
    Mat5 mat5(const nlohmann::json& j) {
      Mat5 m;
      for (int a = 0; a < kNPar; ++a)
        for (int b = 0; b < kNPar; ++b)
          m(a, b) = j.at(a).at(b).get<double>();
      return m;
    }

    template <class T>
    Eigen::MatrixXd symmetricFromUpper(const std::vector<T>& u, int m) {
      if (u.size() != size_t(m * (m + 1) / 2))
        throw cms::Exception("Configuration")
            << "a stored symmetric matrix of " << m << " rows has " << u.size() << " numbers";
      Eigen::MatrixXd out(m, m);
      size_t k = 0;
      for (int a = 0; a < m; ++a)
        for (int b = a; b < m; ++b)
          out(a, b) = out(b, a) = u[k++];
      return out;
    }

    std::vector<int> surfacesOf(int pattern) {
      std::vector<int> out;
      for (int s = 0; s < kNSurf; ++s)
        if (pattern >> s & 1)
          out.push_back(s);
      return out;
    }

    uint32_t step1Key(int etaBin, int ptBin, int code, int pattern) {
      return uint32_t(etaBin) << 24 | uint32_t(ptBin) << 16 | uint32_t(code) << 8 | uint32_t(pattern);
    }

    uint32_t storedKey(int etaBin, int ptBin, int z0ClassPlusOne, int pattern) {
      return uint32_t(etaBin) << 24 | uint32_t(ptBin) << 16 | uint32_t(z0ClassPlusOne) << 8 | uint32_t(pattern);
    }

    // The ladder bits of the pattern's barrel surfaces, packed in surface order.
    int packedLadder(int pattern, int ladder) {
      int packed = 0, j = 0;
      for (int s = kIL1; s <= kIL4; ++s)
        if (pattern >> s & 1)
          packed |= ((ladder >> s) & 1) << j++;
      return packed;
    }

    int64_t roundWord(double x, int exponent, int bits, bool isSigned, bool& saturated) {
      const double lim = isSigned ? std::ldexp(1., bits - 1) - 1 : std::ldexp(1., bits) - 1;
      const double lo = isSigned ? -lim : 0.;
      const double w = std::nearbyint(std::ldexp(std::isfinite(x) ? x : 0., -exponent));
      if (w > lim || w < lo)
        saturated = true;
      return int64_t(std::clamp(w, lo, lim));
    }

    // Add half, then an arithmetic shift: a tie upwards.
    int64_t shiftRound(int64_t x, int shift) { return (x + (int64_t(1) << (shift - 1))) >> shift; }

    int count(int pattern, int first, int last) {
      int n = 0;
      for (int s = first; s <= last; ++s)
        n += pattern >> s & 1;
      return n;
    }

    // At most two outer and two inner surfaces: the patterns a track's fit can form.
    bool fourSurfacePattern(int pattern) {
      const int outer = (pattern >> kIL3 & 1) + (pattern >> kIL4 & 1) + (pattern >> kID3 & 1) + (pattern >> kID4 & 1);
      const int inner = count(pattern, kIL1, kIL2) + count(pattern, kID1, kID2);
      return pattern > 0 && outer <= 2 && inner <= 2;
    }

    // Every ladder code over the pattern's barrel surfaces.
    std::vector<int> ladderCodes(int pattern) {
      std::vector<int> out{0};
      for (int s = kIL1; s <= kIL4; ++s)
        if (pattern >> s & 1)
          for (size_t i = 0, n = out.size(); i < n; ++i)
            out.push_back(out[i] | 1 << s);
      return out;
    }
  }  // namespace

  Model::Model(const nlohmann::json& j) {
    for (int e = 0; e < 26; ++e) {
      priorA_[e] = mat5(j.at("prior_A").at(e));
      priorB_[e] = mat5(j.at("prior_B").at(e));
      level_[e] = j.at("level").at(e).get<double>();
    }
    levelPtMin_ = j.at("level_pt_min").get<double>();
    // The four-coordinate key, or (the angle scenarios) the kept coordinates' widths with their names: a removed
    // angle has no width.
    std::vector<int> coords{kU, kV, kDCot, kDPhi};
    const nlohmann::json* sig = nullptr;
    if (j.contains("sigma_noise_cm (surface index, |eta| bin of 0.4, coordinate u/v/dcot/dphi)"))
      sig = &j.at("sigma_noise_cm (surface index, |eta| bin of 0.4, coordinate u/v/dcot/dphi)");
    else {
      sig = &j.at("sigma_noise_cm (surface index, |eta| bin of 0.4, coordinate)");
      coords.clear();
      for (const auto& n : j.at("sigma_noise_coordinates")) {
        const std::string name = n.get<std::string>(), head = name.substr(0, name.find(' '));
        const int c = head == "u" ? kU : head == "v" ? kV : head == "dcot" ? kDCot : head == "dphi" ? kDPhi : -1;
        if (c < 0 || std::find(coords.begin(), coords.end(), c) != coords.end())
          throw cms::Exception("Configuration")
              << "the model's width coordinate '" << name << "' is unknown or repeated";
        coords.push_back(c);
      }
      if (coords.size() < 2 || coords[0] != kU || coords[1] != kV)
        throw cms::Exception("Configuration") << "the model's widths must start with u and v";
      hasWidth_ = {{true, true, false, false}};
      for (int c : coords)
        hasWidth_[c] = true;
    }
    for (auto& surface : sigma_)
      for (auto& bin : surface)
        bin.fill(std::numeric_limits<double>::quiet_NaN());
    for (int s = 0; s < kNSurf; ++s)
      for (int b = 0; b < 7; ++b) {
        if (sig->at(s).at(b).size() != coords.size())
          throw cms::Exception("Configuration") << "the model's widths have " << sig->at(s).at(b).size()
                                                << " coordinates for " << coords.size() << " named";
        for (size_t i = 0; i < coords.size(); ++i) {
          const double w = sig->at(s).at(b).at(i).get<double>();
          if (!(std::isfinite(w) && w > 0))
            throw cms::Exception("Configuration") << "the model carries a width that is not finite and positive";
          sigma_[s][b][coords[i]] = w;
        }
      }
    for (int i = 0; i < kNPar; ++i)
      step_[i] = j.at("jacobian_steps").at(i).get<double>();
    for (int s = 0; s < 4; ++s)
      ladderR_[s] = {j.at("ladder_median_radius").at(s).at(0).get<double>(),
                     j.at("ladder_median_radius").at(s).at(1).get<double>()};
    z0Edges_ = j.at("z0_class").at("edges").get<std::vector<double>>();
    kBend_ = j.at("k_bend").get<double>();
  }

  int Model::z0Class(double w) const {
    return std::upper_bound(z0Edges_.begin(), z0Edges_.end(), w) - z0Edges_.begin();
  }

  Mat5 Model::prior(double absEta, double pt) const {
    const int eb = binIndex(absEta, 0.1, 26);
    Mat5 c = priorA_[eb] + priorB_[eb] / (pt * pt);
    if (pt >= levelPtMin_) {
      c.row(kRInv) *= level_[eb];
      c.col(kRInv) *= level_[eb];
    }
    return c;
  }

  double Model::sigma(int surface, double absEta, int coordinate) const {
    return sigma_[surface][binIndex(absEta, 0.4, 7)][coordinate];
  }

  Eigen::Matrix<double, 2, kNPar> Model::jacobian(const Params& p, double r, ArcLength arc) const {
    Eigen::Matrix<double, 2, kNPar> d;
    for (int i = 0; i < kNPar; ++i) {
      Params hi = p, lo = p;
      hi[i] += step_[i];
      lo[i] -= step_[i];
      d(0, i) = -r * wrapPhi(phiAtR(r, hi) - phiAtR(r, lo)) / (2 * step_[i]);
      d(1, i) = -(zAtR(r, hi, arc) - zAtR(r, lo, arc)) / (2 * step_[i]);
    }
    return d;
  }

  Step1Table::Step1Table(const nlohmann::json& j) {
    if (j.at("schema").get<std::string>() != "brgbl-step1-table-1")
      throw cms::Exception("Configuration") << "unknown step-1 table schema";
    for (const auto& r : j.at("keys")) {
      const auto k = r.at("key").get<std::array<int, 4>>();
      std::optional<Step1Set> set;
      if (r.at("valid").get<bool>()) {
        const int m = 2 * surfacesOf(k[3]).size();
        const auto kk = r.at("K").get<std::vector<double>>();
        if (kk.size() != size_t(kNPar * m))
          throw cms::Exception("Configuration")
              << "a step-1 K of " << kk.size() << " numbers for " << m << " coordinates";
        set = Step1Set{Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>>(
                           kk.data(), kNPar, m),
                       symmetricFromUpper(r.at("P").get<std::vector<double>>(), m)};
      } else
        ++invalid_;
      sets_.emplace(step1Key(k[0], k[1], k[2], k[3]), std::move(set));
    }
    const std::array<int, 4> outer{{kIL3, kIL4, kID3, kID4}};
    for (int a = 0; a < 4; ++a)
      for (int b = a; b < 4; ++b) {
        const int pattern = 1 << outer[a] | 1 << outer[b];
        const bool disc = pattern & 0xF0;
        for (int etaBin = 0; etaBin < 26; ++etaBin)
          for (int ptBin = 0; ptBin < 4; ++ptBin)
            for (int ladder : ladderCodes(pattern))
              for (int cls = disc ? 1 : 0; cls <= (disc ? 8 : 0); ++cls)
                if (!sets_.count(step1Key(etaBin, ptBin, ladder + 16 * cls, pattern)))
                  throw cms::Exception("Configuration") << "the step-1 table lacks the key (" << etaBin << ", " << ptBin
                                                        << ", " << ladder + 16 * cls << ", " << pattern << ")";
      }
  }

  const Step1Set* Step1Table::find(int etaBin, int ptBin, int code, int pattern) const {
    const auto& set = sets_.at(step1Key(etaBin, ptBin, code, pattern));
    return set ? &*set : nullptr;
  }

  FinalTable::FinalTable(const nlohmann::json& entries,
                         const nlohmann::json& addressTable,
                         const IntegerFormat& format) {
    const int64_t storedLim = (int64_t(1) << (format.storedBits - 1)) - 1,
                  varianceLim = (int64_t(1) << format.varianceBits) - 1;
    auto inWord = [&](const std::vector<int64_t>& v) {
      return std::all_of(v.begin(), v.end(), [&](int64_t x) { return std::abs(x) <= storedLim; });
    };
    if (entries.at("schema").get<std::string>() != "brgbl-final-entries-1" ||
        addressTable.at("schema").get<std::string>() != "brgbl-final-address-1")
      throw cms::Exception("Configuration") << "unknown final-fit table schema";
    for (const auto& r : entries.at("entries")) {
      const auto k = r.at("key").get<std::array<int, 5>>();
      Entry e;
      e.etaBin = k[0];
      e.ptBin = k[1];
      e.z0ClassPlusOne = k[2];
      e.pattern = k[3];
      e.ladder = k[4];
      e.surfaces = surfacesOf(e.pattern);
      if (e.surfaces.empty() || e.surfaces.size() > size_t(kMaxFitSurfaces))
        throw cms::Exception("Configuration")
            << "final-fit entry " << entries_.size() << " has " << e.surfaces.size() << " surfaces";
      e.valid = r.at("valid").get<bool>();
      const uint32_t key = storedKey(e.etaBin, e.ptBin, e.z0ClassPlusOne, e.pattern);
      const int n = entries_.size();
      if (!first_.count(key))
        first_.emplace(key, n);
      if (n - first_.at(key) != packedLadder(e.pattern, e.ladder))
        throw cms::Exception("Configuration") << "final-fit entry " << n << " is not in bank order";
      if (e.valid) {
        const int ns = e.surfaces.size(), m = 2 * ns;
        e.unitExponent = r.at("u").get<std::vector<int>>();
        e.cxx = r.at("cxx").get<std::vector<double>>();
        const auto& fits = r.at("fits");
        if (int(e.unitExponent.size()) != m || int(e.cxx.size()) != m || int(fits.size()) != (1 << ns) - 1)
          throw cms::Exception("Configuration") << "final-fit entry " << n << " is incomplete";
        for (int g = 0; g < (1 << ns) - 1; ++g) {
          const auto& f = fits.at(g);
          StoredFit s;
          for (int j = 0; j < ns; ++j)
            if (!(g >> j & 1))
              s.positions.insert(s.positions.end(), {2 * j, 2 * j + 1});
          const int na = s.positions.size();
          s.eK = f.at("eK").get<std::array<int, kNPar>>();
          s.eP = f.at("eP").get<int>();
          s.K = f.at("K").get<std::vector<int64_t>>();
          const auto pu = f.at("P").get<std::vector<int64_t>>();
          if (int(s.K.size()) != kNPar * na || int(pu.size()) != na * (na + 1) / 2)
            throw cms::Exception("Configuration") << "final-fit entry " << n << ": a stored fit of the wrong size";
          if (!inWord(s.K) || !inWord(pu))
            throw cms::Exception("Configuration") << "final-fit entry " << n << ": a stored number beyond its word";
          s.P.assign(na * na, 0);
          size_t q = 0;
          for (int a = 0; a < na; ++a)
            for (int b = a; b < na; ++b)
              s.P[a * na + b] = s.P[b * na + a] = pu[q++];
          s.variance = f.at("var").get<std::array<int64_t, kNPar>>();
          if (std::any_of(s.variance.begin(), s.variance.end(), [&](int64_t v) { return v < 1 || v > varianceLim; }))
            throw cms::Exception("Configuration") << "final-fit entry " << n << ": a variance beyond its word";
          e.fits.push_back(std::move(s));
        }
      }
      entries_.push_back(std::move(e));
    }
    const auto shape = addressTable.at("shape").get<std::vector<int>>();
    if (shape != std::vector<int>{26, 4, 8, 256})
      throw cms::Exception("Configuration") << "the address table is not 26 x 4 x 8 x 256";
    pattern_ = addressTable.at("pat").get<std::vector<int>>();
    etaBin_ = addressTable.at("e").get<std::vector<int>>();
    z0Class_ = addressTable.at("c").get<std::vector<int>>();
    ptBin_ = addressTable.at("p").get<std::vector<int>>();
    rule_ = addressTable.at("rule").get<std::vector<int>>();
    for (const auto* a : {&pattern_, &etaBin_, &z0Class_, &ptBin_, &rule_})
      if (a->size() != 26 * 4 * 8 * 256)
        throw cms::Exception("Configuration") << "the address table is incomplete";
    for (int pattern = 1; pattern < 256; ++pattern) {
      if (!fourSurfacePattern(pattern))
        continue;
      for (int etaBin = 0; etaBin < 26; ++etaBin)
        for (int ptBin = 0; ptBin < 4; ++ptBin)
          for (int cls = 0; cls < 8; ++cls) {
            const Address a = address(etaBin, ptBin, cls, pattern);
            if (!(a.pattern & pattern))
              throw cms::Exception("Configuration") << "the address table loses every cluster of pattern " << pattern;
            const int cf = a.pattern & 0xF0 ? a.z0Class + 1 : 0;
            for (int ladder : ladderCodes(a.pattern)) {
              const int n = entryNumber(a, ladder);
              const Entry* e = size_t(n) < entries_.size() ? &entries_[n] : nullptr;
              if (!e || e->pattern != a.pattern || e->etaBin != a.etaBin || e->ptBin != a.ptBin ||
                  e->z0ClassPlusOne != cf || e->ladder != ladder || !e->valid)
                throw cms::Exception("Configuration")
                    << "the address table sends pattern " << pattern << " at (" << etaBin << ", " << ptBin << ", "
                    << cls << ") to an entry that is missing, another key's or invalid";
            }
          }
    }
  }

  FinalTable::Address FinalTable::address(int etaBin, int ptBin, int z0Class, int pattern) const {
    const int i = ((etaBin * 4 + ptBin) * 8 + z0Class) * 256 + pattern;
    return Address{pattern_[i], etaBin_[i], ptBin_[i], z0Class_[i], rule_[i]};
  }

  int FinalTable::entryNumber(const Address& a, int ladder) const {
    const bool disc = a.pattern & 0xF0;
    const auto it = first_.find(storedKey(a.etaBin, a.ptBin, disc ? a.z0Class + 1 : 0, a.pattern));
    if (it == first_.end())
      throw cms::Exception("SmartPixelsBRGBL") << "the address table points at an entry that is not stored";
    return it->second + packedLadder(a.pattern, ladder);
  }

  IntegerFit integerFit(const Entry& e, int group, const std::vector<double>& x, bool mirror, const IntegerFormat& f) {
    IntegerFit out;
    const StoredFit& s = e.fits.at(group);
    const int n = s.positions.size();
    const int64_t sLim = (int64_t(1) << (f.intBits + f.fracBits)) - 1, zLim = (int64_t(1) << (f.zBits - 1)) - 1;
    std::array<int64_t, 2 * kMaxFitSurfaces> sc{}, sf{};
    for (int i = 0; i < n; ++i) {
      const int j = s.positions[i];
      double v = x[j];
      if (!std::isfinite(v)) {
        out.undefined = true;
        v = 0;
      }
      // nearbyint rounds in the default mode, to the nearest with a tie to even: the board's rounding of s
      double q = std::nearbyint(std::ldexp(v, f.fracBits - e.unitExponent[j]));
      if (std::abs(q) > double(sLim)) {
        out.clipped = true;
        q = std::clamp(q, -double(sLim), double(sLim));
      }
      sc[i] = int64_t(q);
      sf[i] = mirror && (j & 1) ? -sc[i] : sc[i];
    }
    int64_t sum = 0;
    for (int a = 0; a < n; ++a) {
      int64_t t = 0;
      for (int b = 0; b < n; ++b)
        t += s.P[a * n + b] * sf[b];
      if (mirror && (s.positions[a] & 1))
        t = -t;
      int64_t z = shiftRound(t, f.zShift);
      if (std::abs(z) > zLim) {
        out.saturated = true;
        z = std::clamp(z, -zLim, zLim);
      }
      sum += sc[a] * z;
    }
    const int64_t top = f.chi2Max();
    const int shift = s.eP + f.zShift - 2 * f.fracBits + f.chi2FracBits;
    if (sum > 0) {
      if (shift >= 0)
        out.chi2 = shift >= 62 || sum > (top >> shift) ? top : sum << shift;
      else
        out.chi2 = -shift >= 62 ? 0 : sum >> -shift;
    }
    out.chi2 = std::min(out.chi2, top);
    if (out.atMaximumCost())
      out.chi2 = top;
    for (int p = 0; p < kNPar; ++p) {
      int64_t ks = 0;
      for (int b = 0; b < n; ++b)
        ks += s.K[p * n + b] * sf[b];
      const bool flip = mirror && (p == kZ0 || p == kTanL);
      out.d(p) = std::ldexp(double(flip ? -ks : ks), s.eK[p] - f.fracBits);
    }
    return out;
  }

  std::pair<double, double> moveDifferences(
      double rOwn, double rEntry, const Vec5& d, const MoveFormat& f, bool& saturated) {
    using W = MoveFormat;
    auto word = [&](double x, W::Word w, bool isSigned) {
      return roundWord(x, f.words[w].first, f.words[w].second, isSigned, saturated);
    };
    const int64_t dr = word(rEntry - rOwn, W::kRadiusDifference, true);
    const int64_t rm = word((rEntry + rOwn) / 2, W::kMiddleRadius, false);
    const int64_t dph = word(d(kPhi0), W::kPhi0, true);
    const int64_t drh = word(d(kRInv), W::kRInv, true);
    const int64_t dtl = word(d(kTanL), W::kTanL, true);
    const auto e = [&](W::Word w) { return f.words[w].first; };
    const int64_t direction = dph - shiftRound(rm * drh, e(W::kPhi0) - e(W::kMiddleRadius) - e(W::kRInv));
    const int64_t lim = (int64_t(1) << (f.words[W::kMoved].second - 1)) - 1;
    int64_t du = shiftRound(dr * direction, e(W::kMoved) - e(W::kRadiusDifference) - e(W::kPhi0));
    int64_t dv = shiftRound(dr * dtl, e(W::kMoved) - e(W::kRadiusDifference) - e(W::kTanL));
    if (std::abs(du) > lim || std::abs(dv) > lim)
      saturated = true;
    du = std::clamp(du, -lim, lim);
    dv = std::clamp(dv, -lim, lim);
    return {std::ldexp(double(du), e(W::kMoved)), std::ldexp(double(dv), e(W::kMoved))};
  }

}  // namespace smartpixels::brgbl
