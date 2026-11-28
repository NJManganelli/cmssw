#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLModel.h"

#include "FWCore/Utilities/interface/Exception.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <utility>

namespace smartpixels::brgbl {

  namespace {
    Mat5 mat5(const nlohmann::json& j) {
      Mat5 m;
      for (int a = 0; a < kNPar; ++a)
        for (int b = 0; b < kNPar; ++b)
          m(a, b) = j.at(a).at(b).get<double>();
      return m;
    }

    void finish(CoefSet& set, bool withCov) {
      set.valid = Eigen::LLT<Eigen::MatrixXd>(set.P).info() == Eigen::Success &&
                  (!withCov || (set.cov.diagonal().array() > 0).all());
      set.cxxDiagonal = set.P.inverse().diagonal();
    }

    Eigen::MatrixXd symmetricFromUpper(const std::vector<double>& u, int m) {
      Eigen::MatrixXd out(m, m);
      size_t k = 0;
      for (int a = 0; a < m; ++a)
        for (int b = a; b < m; ++b)
          out(a, b) = out(b, a) = u.at(k++);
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
    const auto& sig = j.at("sigma_noise_cm (surface index, |eta| bin of 0.4, coordinate u/v/dcot/dphi)");
    for (int s = 0; s < kNSurf; ++s)
      for (int b = 0; b < 7; ++b)
        for (int c = 0; c < 4; ++c)
          sigma_[s][b][c] = sig.at(s).at(b).at(c).get<double>();
    c0_ = j.at("highland").at("c0").get<double>();
    c1_ = j.at("highland").at("c1").get<double>();
    scatterScale_ = j.at("scattering_scale").get<double>();
    for (const auto& p : j.at("planes")) {
      Plane pl{};
      pl.disc = p.at("disc").get<bool>();
      pl.xx0 = p.at("xx0").get<double>();
      pl.surface = p.at("surface_index").get<int>();
      if (pl.disc) {
        pl.z = p.at("z").get<double>();
        pl.rMin = p.at("r_min").get<double>();
        pl.rMax = p.at("r_max").get<double>();
      } else {
        pl.r = p.at("r").get<double>();
        pl.halfZ = p.at("half_z").get<double>();
      }
      planes_.push_back(pl);
    }
    for (int i = 0; i < kNPar; ++i)
      step_[i] = j.at("jacobian_steps").at(i).get<double>();
    for (int s = 0; s < 4; ++s) {
      ladderR_[s] = {j.at("ladder_median_radius").at(s).at(0).get<double>(),
                     j.at("ladder_median_radius").at(s).at(1).get<double>()};
      discZ_[s] = j.at("disc_mean_abs_z").at(s).get<double>();
      setPt_[s] = j.at("set_pt").at(s).get<double>();
    }
    z0Edges_ = j.at("z0_class").at("edges").get<std::vector<double>>();
    z0Set_ = j.at("z0_class").at("set_z0").get<std::vector<double>>();
    z0SetNoClass_ = j.at("z0_class").at("set_z0_without_class").get<double>();
    kBend_ = j.at("k_bend").get<double>();
  }

  int Model::z0Class(double w) const {
    return std::upper_bound(z0Edges_.begin(), z0Edges_.end(), w) - z0Edges_.begin();
  }

  Mat5 Model::prior(double absEta, double pt) const {
    const int eb = std::min(static_cast<int>(absEta / 0.1), 25);
    Mat5 c = priorA_[eb] + priorB_[eb] / (pt * pt);
    if (pt >= levelPtMin_) {
      c.row(kRInv) *= level_[eb];
      c.col(kRInv) *= level_[eb];
    }
    return c;
  }

  double Model::sigma(int surface, double absEta, int coordinate) const {
    return sigma_[surface][std::min(static_cast<int>(absEta / 0.4), 6)][coordinate];
  }

  Eigen::Matrix<double, 2, kNPar> Model::jacobian(const Params& p, double r) const {
    Eigen::Matrix<double, 2, kNPar> d;
    for (int i = 0; i < kNPar; ++i) {
      Params hi = p, lo = p;
      hi[i] += step_[i];
      lo[i] -= step_[i];
      d(0, i) = -r * wrapPhi(phiAtR(r, hi) - phiAtR(r, lo)) / (2 * step_[i]);
      d(1, i) = -(zAtR(r, hi) - zAtR(r, lo)) / (2 * step_[i]);
    }
    return d;
  }

  Model::Kinks Model::kinks(const Params& p, double pt) const {
    const size_t n = planes_.size();
    const double tl = p[kTanL], sec2 = 1 + tl * tl, sec = std::sqrt(sec2), mom = pt * sec;
    Kinks k;
    k.on.assign(n, false);
    k.rad.assign(n, 0.);
    k.th2.assign(n, 0.);
    k.gT.assign(n, Vec5::Zero());
    k.gL.assign(n, Vec5::Zero());
    std::vector<double> x(n, 0.);
    for (size_t i = 0; i < n; ++i) {
      const Plane& pl = planes_[i];
      double r, path = 1.;
      if (pl.disc) {
        r = rAtZ((tl > 0 ? 1. : (tl < 0 ? -1. : 0.)) * pl.z, p);
        if (!(r >= pl.rMin && r <= pl.rMax))
          continue;
        path = 1. / std::max(std::abs(tl), 1e-6);
      } else {
        r = pl.r;
        if (!(std::abs(zAtR(r, p)) <= pl.halfZ))
          continue;
      }
      k.on[i] = true;
      k.rad[i] = r;
      x[i] = std::max(pl.xx0 * path * sec, 1e-12);
      const auto d = jacobian(p, r);
      k.gT[i](kPhi0) = sec;
      k.gT[i](kD0) = -sec * d(0, kPhi0) / (std::abs(d(0, kD0)) > 1e-9 ? d(0, kD0) : 1.);
      k.gL[i](kTanL) = sec2;
      k.gL[i](kZ0) = -sec2 * d(1, kTanL) / (std::abs(d(1, kZ0)) > 1e-9 ? d(1, kZ0) : 1.);
    }
    // Highland's log term on the thickness crossed so far, in crossing order.
    std::vector<size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
      return (k.on[a] ? k.rad[a] : HUGE_VAL) < (k.on[b] ? k.rad[b] : HUGE_VAL);
    });
    const double c = c0_ / mom;
    auto f = [&](double t) { return t > 0 ? c * c * t * std::pow(1 + c1_ * std::log(std::max(t, 1e-12)), 2) : 0.; };
    double cum = 0;
    for (size_t i : order) {
      if (!k.on[i])
        continue;
      k.th2[i] = scatterScale_ * std::max(f(cum + x[i]) - f(cum), 0.);
      cum += x[i];
    }
    return k;
  }

  void Model::coefficients(const Params& p, double absEta, double pt, const std::vector<int>& surfaces,
                           const std::vector<double>& radii, Eigen::MatrixXd& K, Eigen::MatrixXd& Pinv) const {
    const Mat5 ce = prior(absEta, pt);
    const Kinks kk = kinks(p, pt);
    const int ns = surfaces.size(), m = 2 * ns;
    std::vector<Eigen::Matrix<double, 2, kNPar>> d(ns);
    std::vector<Mat5> inside(ns, Mat5::Zero());
    for (int i = 0; i < ns; ++i) {
      d[i] = jacobian(p, radii[i]);
      for (size_t k = 0; k < planes_.size(); ++k)
        if (kk.on[k] && kk.rad[k] < radii[i] && planes_[k].surface != surfaces[i])
          inside[i] += kk.th2[k] * (kk.gT[k] * kk.gT[k].transpose() + kk.gL[k] * kk.gL[k].transpose());
    }
    Eigen::MatrixXd cxx(m, m), cpx(kNPar, m);
    for (int a = 0; a < m; ++a) {
      const int i = a / 2;
      const auto da = d[i].row(a % 2);
      cpx.col(a) = -(ce - inside[i]) * da.transpose();
      for (int b = a; b < m; ++b) {
        const int j = b / 2;
        const int outer = radii[i] >= radii[j] ? i : j;
        double v = da * (ce - inside[outer]) * d[j].row(b % 2).transpose();
        if (a == b)
          v += std::pow(sigma(surfaces[i], absEta, a % 2), 2);
        cxx(a, b) = cxx(b, a) = v;
      }
    }
    Pinv = cxx.inverse();
    K = cpx * Pinv;
  }

  CoefSet Model::make(const SetKey& key, bool withCov) const {
    const double eta = (key.etaBin + 0.5) * 0.1, tl = std::sinh(eta), pt = setPt_[key.ptBin];
    const double z0 = key.z0Class ? z0Set_[std::min<int>(*key.z0Class, z0Set_.size() - 1)] : z0SetNoClass_;
    std::vector<int> surfaces;
    for (int s = 0; s < kNSurf; ++s)
      if (key.pattern >> s & 1)
        surfaces.push_back(s);
    if (surfaces.empty())
      throw cms::Exception("LogicError") << "coefficient set requested for an empty pattern";
    std::array<Eigen::MatrixXd, 2> ks, ps;
    for (int q = 0; q < 2; ++q) {
      const Params p{0., z0, (q == 0 ? 1. : -1.) * kBend_ / pt, 0., tl};
      std::vector<double> radii;
      for (int s : surfaces) {
        if (isDisc(s)) {
          const double r = rAtZ(discZ_[s - kID1], p);
          radii.push_back(std::isfinite(r) ? r : 8.);
        } else
          radii.push_back(ladderR_[s][key.ladder >> s & 1]);
      }
      coefficients(p, eta, pt, surfaces, radii, ks[q], ps[q]);
    }
    CoefSet out;
    out.K = (ks[0] + ks[1]) / 2;
    out.P = (ps[0] + ps[1]) / 2;
    if (withCov) {
      const Mat5 ce = prior(eta, pt);
      for (int q = 0; q < 2; ++q) {
        const Eigen::MatrixXd cxx = ps[q].inverse();
        const Eigen::MatrixXd cpx = ks[q] * cxx;
        out.cov += (ce - out.K * cpx.transpose() - cpx * out.K.transpose() + out.K * cxx * out.K.transpose()) / 2;
      }
    }
    finish(out, withCov);
    return out;
  }

  CoefTable::CoefTable(const Model& model, const nlohmann::json& training, const nlohmann::json& keys, bool withCov)
      : model_(model), withCov_(withCov) {
    std::unordered_map<uint64_t, std::pair<SetKey, CoefSet>> trained;
    for (const auto& t : training.at("sets")) {
      const SetKey key = SetKey::fromCode(
          t.at("eta_bin").get<int>(), t.at("code").get<int>(), t.at("pt_bin").get<int>(), t.at("pattern").get<int>());
      const int m = t.at("m").get<int>();
      CoefSet set;
      const auto k = t.at("K").get<std::vector<double>>();
      set.K = Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>>(k.data(), kNPar, m);
      set.P = symmetricFromUpper(t.at("P").get<std::vector<double>>(), m);
      if (withCov)
        set.cov = symmetricFromUpper(t.at("cov").get<std::vector<double>>(), kNPar);
      set.fromTraining = true;
      finish(set, withCov);
      trained.emplace(key.packed(), std::make_pair(key, std::move(set)));
    }
    const auto& rows = keys.at("keys");
    numbered_ = rows.size();
    for (size_t i = 0; i < rows.size(); ++i) {
      const auto& r = rows[i];
      const SetKey key = SetKey::fromCode(r.at(0).get<int>(), r.at(1).get<int>(), r.at(2).get<int>(), r.at(3).get<int>());
      const auto t = trained.find(key.packed());
      CoefSet set = t != trained.end() ? std::move(t->second.second) : model_.make(key, withCov_);
      if (t != trained.end())
        trained.erase(t);
      set.number = i;
      if (!set.valid)
        invalid_.push_back(key);
      sets_.emplace(key.packed(), std::make_shared<const CoefSet>(std::move(set)));
    }
    for (auto& [packed, keyed] : trained) {
      if (!keyed.second.valid)
        invalid_.push_back(keyed.first);
      sets_.emplace(packed, std::make_shared<const CoefSet>(std::move(keyed.second)));
    }
    std::sort(invalid_.begin(), invalid_.end(), [](const SetKey& a, const SetKey& b) { return a.packed() < b.packed(); });
  }

  std::shared_ptr<const CoefSet> CoefTable::find(const SetKey& key) const {
    const auto it = sets_.find(key.packed());
    return it != sets_.end() ? it->second : nullptr;
  }

  std::shared_ptr<const CoefSet> MadeSets::get(const CoefTable& table, const SetKey& key) {
    if (auto set = table.find(key))
      return set;
    for (const auto& [t, k, set] : sets_)
      if (t == &table && k == key.packed())
        return set;
    sets_.emplace_back(&table, key.packed(), std::make_shared<const CoefSet>(table.make(key)));
    return std::get<2>(sets_.back());
  }

}  // namespace smartpixels::brgbl
