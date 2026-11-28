#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBL.h"

#include "FWCore/Utilities/interface/Exception.h"

#include "conifer.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>
#include <tuple>

namespace smartpixels::brgbl {

  namespace {
    constexpr std::array<double, 3> kPtClass{{0., 5., 10.}};

    int ptBin4(double pt) {
      constexpr std::array<double, 4> edges{{2., 3., 5., 10.}};
      const int b = std::upper_bound(edges.begin(), edges.end(), pt) - edges.begin() - 1;
      return std::clamp(b, 0, 3);
    }

    int etaBin(double absEta) { return std::min(static_cast<int>(absEta / 0.1), 25); }

    std::pair<double, double> residuals(int s, const Cluster& c, const Params& p) {
      const double u = c.r * wrapPhi(c.phi - phiAtR(c.r, p));
      const double v = isDisc(s) ? c.r - rAtZ(c.z, p) : c.z - zAtR(c.r, p);
      return {u, v};
    }
  }  // namespace

  OTWindowTable::OTWindowTable(const nlohmann::json& j, const std::string& target) {
    for (int s = 0; s < kNSurf; ++s) {
      const auto& cells = j.at("surfaces").at(kSurfaceName[s]);
      for (int c = 0; c < 26 && c < static_cast<int>(cells.size()); ++c) {
        const auto& r = cells.at(c);
        if (r.is_null() || r.empty())
          continue;
        Cell& cell = cells_[s][c];
        cell.valid = true;
        cell.w68 = {r.at("u").at(0).get<double>(), r.at("u").at(1).get<double>(), r.at("v").at(0).get<double>(),
                   r.at("v").at(1).get<double>()};
        const auto& sh = r.at("shape").at(target);
        cell.shape = {sh.at("u").at(0).get<double>(), sh.at("u").at(1).get<double>(), sh.at("v").at(0).get<double>(),
                     sh.at("v").at(1).get<double>()};
        const auto& f = r.at("f").at(target);
        for (int k = 0; k < 3; ++k)
          if (!f.at(k).is_null() && !f.at(k).empty())
            cell.f[k] = std::make_pair(f.at(k).at(0).get<double>(), f.at(k).at(1).get<double>());
      }
    }
  }

  std::optional<std::pair<double, double>> OTWindowTable::window(int surface, double pt, double absEta) const {
    const Cell& r = cells_[surface][etaBin(absEta)];
    const int k = std::upper_bound(kPtClass.begin(), kPtClass.end(), pt) - kPtClass.begin() - 1;
    if (!r.valid || k < 0 || !r.f[k])
      return std::nullopt;
    const auto [u, v] = r.shape.at(pt);
    return std::make_pair(r.f[k]->first * u, r.f[k]->second * v);
  }

  std::pair<double, double> OTWindowTable::width68(int surface, double pt, double absEta) const {
    return cells_[surface][etaBin(absEta)].w68.at(pt);
  }

  NarrowedWindowTable::NarrowedWindowTable(const nlohmann::json& j) {
    for (int s : kInner) {
      const auto& t = j.at("surfaces").at(kSurfaceName[s]);
      auto check = [&](const nlohmann::json& x, size_t n) {
        if (x.size() != n)
          throw cms::Exception("Configuration")
              << "the narrowed window table of " << kSurfaceName[s] << " is not 3 x 13 x 3 x 2";
      };
      check(t, kNOuter);
      for (int n = 0; n < kNOuter; ++n) {
        check(t.at(n), kNEtaBins);
        for (int e = 0; e < kNEtaBins; ++e) {
          check(t.at(n).at(e), kNPtClasses);
          for (int p = 0; p < kNPtClasses; ++p) {
            const auto& x = t.at(n).at(e).at(p);
            check(x, 2);
            tab_[s][n][e][p] = {x.at(0).get<double>(), x.at(1).get<double>()};
          }
        }
      }
    }
  }

  std::pair<double, double> NarrowedWindowTable::window(int surface, int nOuter, double pt, double absEta) const {
    const int eb = std::min(static_cast<int>(absEta / 0.2), kNEtaBins - 1);
    const int pb = pt < 3. ? 0 : (pt < 5. ? 1 : 2);
    return tab_[surface][std::min(nOuter, kNOuter - 1)][eb][pb];
  }

  Forest::Forest(const std::string& path, const std::string& text) : path_(path) {
    const auto j = nlohmann::json::parse(text);
    if (j.value("splitting_convention", "<=") != "<")
      throw cms::Exception("Configuration") << path << ": the forests are exported with splitting convention '<'";
    nFeatures_ = j.at("n_features").get<int>();
    bdt_ = std::make_unique<const conifer::BDT<float, float, false>>(path);
  }

  Forest::~Forest() = default;

  double Forest::margin(const std::vector<float>& x) const {
    if (static_cast<int>(x.size()) != nFeatures_)
      throw cms::Exception("SmartPixelsBRGBL") << path_ << ": " << x.size() << " inputs for " << nFeatures_;
    for (float v : x)
      if (!std::isfinite(v))
        throw cms::Exception("SmartPixelsBRGBL") << path_ << ": non-finite input";
    return bdt_->decision_function(x).at(0);
  }

  Payload::Payload(const std::string& manifest) {
    const PayloadFiles files(manifest);
    manifestPath = files.manifestPath();
    manifestMd5 = files.manifestMd5();
    const std::string& prefix = files.prefix();
    auto json = [&](const std::string& name) { return files.json(name); };
    auto forest = [&](const std::string& name) { return std::make_unique<Forest>(files.path(name), files.text(name)); };

    const auto c = json("common_constants.json");
    const auto& cr = c.at("crossing");
    for (int s = 0; s < 4; ++s) {
      constants.halfZ[s] = cr.at("barrel_module_half_z").at(kSurfaceName[s]).get<double>();
      constants.barrelR[s] = cr.at("barrel_reference_radius").at(kSurfaceName[s]).get<double>();
      constants.discZ[s] = cr.at("disc_z").at(kSurfaceName[kID1 + s]).get<double>();
      constants.ladderSplit[s] = c.at("ladder_split_radius").at(s).get<double>();
      for (int l = 0; l < 2; ++l)
        constants.crossingR[s][l] =
            cr.at("barrel_crossing_radii (ladder medians, both tested)").at(s).at(l).get<double>();
    }
    constants.discRMin = cr.at("disc_r_range").at(0).get<double>();
    constants.discRMax = cr.at("disc_r_range").at(1).get<double>();
    for (int s = 0; s < kNSurf; ++s) {
      for (const char* key : {"keep_nearest", "pair_ranker_nearest"})
        if (c.at(key).contains(kSurfaceName[s]))
          constants.keepNearest[s] = c.at(key).at(kSurfaceName[s]).get<int>();
      if (c.at("read_width").contains(kSurfaceName[s]))
        constants.readWidth[s] = c.at("read_width").at(kSurfaceName[s]).get<int>();
      if (c.at("inner_slots").contains(kSurfaceName[s]))
        constants.innerSlots[s] = c.at("inner_slots").at(kSurfaceName[s]).get<int>();
    }
    constants.scoreThreshold = c.at("score_threshold").get<double>();
    constants.pairThreshold = c.at("pair_threshold").get<double>();
    constants.price = c.at("price").get<double>();
    constants.outerCheck = c.at("outer_check_threshold (strictly above)").get<double>();
    constants.dctClip = c.at("dct_clip").get<double>();
    if (c.value("set_pattern", "") != "complete crossed pattern")
      throw cms::Exception("Configuration") << manifestPath
                                            << ": the payload's coefficient sets are not those of the complete crossed "
                                               "pattern (common_constants.json set_pattern)";

    outerWindows = std::make_unique<OTWindowTable>(json("common_windows_outer99.json"), "0.99");
    innerWindows = std::make_unique<OTWindowTable>(json("common_windows_inner98.json"), "0.98");
    narrowedWindows = std::make_unique<NarrowedWindowTable>(json(prefix + "windows_narrowed.json"));
    for (int s : {kIL3, kIL4, kIL1, kIL2, kID1, kID2})
      rankers[s] = forest(prefix + "rank_" + kSurfaceName[s] + ".json");
    pairRanker = forest(prefix + "pair_ID3ID4.json");
    model = std::make_unique<Model>(json(prefix + "model.json"));
    finalTable = std::make_unique<CoefTable>(
        *model, json(prefix + "coef_final_training.json"), json(prefix + "coef_final_keys.json"), true);
    step1Table = std::make_unique<CoefTable>(
        *model, json(prefix + "coef_step1_training.json"), json(prefix + "coef_step1_keys.json"), false);
  }

  void ClusterStore::finalize() {
    for (auto& l : lists_)
      std::stable_sort(l.begin(), l.end(), [](const Cluster& a, const Cluster& b) { return a.phi < b.phi; });
  }

  Chain::Chain(const Payload& payload, bool readWidths) : pl_(payload), readWidths_(readWidths) {}

  OTTrack makeOTTrack(const Params& p,
                      double pt,
                      const Params& variance,
                      double chi2XYRed,
                      double chi2ZRed,
                      double chi2BendRed,
                      int nStubs,
                      double trkMVA1,
                      unsigned hitPattern) {
    OTTrack t;
    t.p = p;
    t.pt = pt;
    t.eta = std::asinh(p[kTanL]);
    t.hitPattern = hitPattern;
    auto& in = t.inputs;
    in[kOTRInv] = p[kRInv];
    in[kOTPhi] = p[kPhi0];
    in[kOTTanL] = p[kTanL];
    in[kOTZ0] = p[kZ0];
    in[kOTD0] = p[kD0];
    in[kOTVarRInv] = variance[kRInv];
    in[kOTVarPhi] = variance[kPhi0];
    in[kOTVarTanL] = variance[kTanL];
    in[kOTVarZ0] = variance[kZ0];
    in[kOTVarD0] = variance[kD0];
    in[kOTChi2XYRed] = chi2XYRed;
    in[kOTChi2ZRed] = chi2ZRed;
    in[kOTChi2BendRed] = chi2BendRed;
    in[kOTNStubs] = nStubs;
    in[kOTMVA1] = trkMVA1;
    for (int b = 0; b < 7; ++b)
      in[kOTHitBit0 + b] = (hitPattern >> b) & 1;
    return t;
  }

  namespace {
    Ranking ranked(const Window& w, std::vector<double> scores) {
      std::vector<size_t> order(scores.size());
      std::iota(order.begin(), order.end(), 0);
      std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) { return scores[a] > scores[b]; });
      Ranking r;
      if (!order.empty()) {
        r.best = &w.slots[order[0]];
        r.bestScore = scores[order[0]];
      }
      if (order.size() > 1) {
        r.second = &w.slots[order[1]];
        r.secondScore = scores[order[1]];
      }
      r.scores = std::move(scores);
      return r;
    }
  }  // namespace

  std::optional<double> Chain::crossing(int s, const Params& p) const {
    const Constants& k = pl_.constants;
    if (!isDisc(s)) {
      for (double r : k.crossingR[s])
        if (std::abs(zAtR(r, p)) < k.halfZ[s])
          return k.barrelR[s];
      return std::nullopt;
    }
    const double r = rAtZ(zSide(p) * k.discZ[s - kID1], p);
    if (r > k.discRMin && r < k.discRMax)
      return r;
    return std::nullopt;
  }

  // The window's clusters in phi order from its lower edge (the read width keeps the first ones), then the nearest
  // `keep` by the distance in units of (su, sv), ties to the earlier in phi.
  Window Chain::fetch(int s,
                      const Params& ref,
                      double rRef,
                      const Params& ot,
                      double wu,
                      double wv,
                      double su,
                      double sv,
                      const ClusterStore& store,
                      int readWidth,
                      size_t keep) const {
    Window w;
    w.crossed = true;
    const auto& list = store.clusters(s, zSide(ref));
    const double phiRef = phiAtR(rRef, ref);
    const double dphi = wu / std::max(rRef - 1., 1.) + 0.02;
    const double lo = phiRef - dphi, hi = phiRef + dphi;
    std::vector<Candidate> in;
    // The list is sorted in [-pi, pi); taking the shifted ranges in this order lists the window from its lower edge
    // also when it crosses +-pi.
    for (double off : {-2 * M_PI, 0., 2 * M_PI}) {
      auto it = std::lower_bound(
          list.begin(), list.end(), lo - off, [](const Cluster& c, double x) { return c.phi < x; });
      for (; it != list.end() && it->phi + off < hi; ++it) {
        const auto [u, v] = residuals(s, *it, ref);
        if (std::abs(u) < wu && std::abs(v) < wv)
          in.push_back(Candidate{&*it, u, v, 0., 0., 0.});
      }
    }
    w.count = in.size();
    if (readWidth > 0 && static_cast<int>(in.size()) > readWidth) {
      in.resize(readWidth);
      w.readExceeded = true;
    }
    const double clip = pl_.constants.dctClip;
    for (auto& c : in) {
      c.dct = std::clamp(c.c->dirCotTheta - ref[kTanL], -clip, clip);
      c.dph = wrapPhi(c.c->dirPhi - dirPhiAtR(c.c->r, ref));
      c.dist = std::hypot(c.u / su, c.v / sv);
      c.otU = c.c->r * wrapPhi(c.c->phi - phiAtR(c.c->r, ot));
      c.otDz = c.c->z - zAtR(c.c->r, ot);
    }
    std::stable_sort(in.begin(), in.end(), [](const Candidate& a, const Candidate& b) { return a.dist < b.dist; });
    if (in.size() > keep)
      in.resize(keep);
    for (size_t i = 0; i < in.size(); ++i)
      in[i].rank = i;
    w.slots = std::move(in);
    return w;
  }

  void Chain::appendNext(std::vector<float>& x, const Candidate& c, const Windows& w, int next) {
    if (next < 0) {
      x.insert(x.end(), {kMissing, kMissing, kMissing, kMissing, -1.f});
      return;
    }
    const Candidate& n = w[next].slots.front();
    x.insert(x.end(), {float(n.u), float(n.v), float(c.u - n.u), float(c.v - n.v), float(next)});
  }

  SetKey Chain::key(const OTTrack& t, const std::vector<Point>& pts) const {
    int ladder = 0, pattern = 0;
    bool disc = false;
    for (const auto& q : pts) {
      pattern |= 1 << q.surface;
      if (isDisc(q.surface))
        disc = true;
      else if (!q.missing && q.r > pl_.constants.ladderSplit[q.surface])
        ladder |= 1 << q.surface;
    }
    const double sg = t.eta < 0 ? -1. : 1.;
    return SetKey{etaBin(std::abs(t.eta)),
                  ladder,
                  disc ? std::optional<int>(pl_.model->z0Class(t.p[kZ0] * sg)) : std::nullopt,
                  ptBin4(t.pt),
                  pattern};
  }

  Fit Chain::fit(const OTTrack& t, const std::vector<Point>& pts, const CoefTable& table, MadeSets& made) const {
    Fit f;
    if (pts.empty())
      return f;
    const double sg = t.eta < 0 ? -1. : 1.;
    f.key = key(t, pts);
    f.set = made.get(table, f.key);
    f.m = 2 * pts.size();
    Eigen::VectorXd x(f.m);
    for (size_t i = 0; i < pts.size(); ++i) {
      x(2 * i) = pts[i].u;
      x(2 * i + 1) = sg * pts[i].dz;
    }
    f.mirror << 1., sg, 1., 1., sg;
    f.d = f.mirror.cwiseProduct(f.set->K * x);
    f.z = f.set->P * x;
    f.chi2 = x.dot(f.z);
    return f;
  }

  void Fit::remove(const std::vector<int>& rows, double& dchi2, Vec5& dd) const {
    removeCoordinates(set->K, set->P, z, rows, dchi2, dd);
    dd = mirror.cwiseProduct(dd);
  }

  namespace {
    // K_R and P_RR of the coordinates `rows`.
    std::pair<Eigen::MatrixXd, Eigen::MatrixXd> removalBlocks(const Eigen::MatrixXd& K,
                                                              const Eigen::MatrixXd& P,
                                                              const std::vector<int>& rows) {
      const int n = rows.size();
      Eigen::MatrixXd kr(kNPar, n), prr(n, n);
      for (int a = 0; a < n; ++a) {
        kr.col(a) = K.col(rows[a]);
        for (int b = 0; b < n; ++b)
          prr(a, b) = P(rows[a], rows[b]);
      }
      return {kr, prr};
    }
  }  // namespace

  void removeCoordinates(const Eigen::MatrixXd& K,
                         const Eigen::MatrixXd& P,
                         const Eigen::VectorXd& z,
                         const std::vector<int>& rows,
                         double& dchi2,
                         Vec5& dd) {
    dchi2 = 0;
    dd.setZero();
    if (rows.empty())
      return;
    const auto [kr, prr] = removalBlocks(K, P, rows);
    Eigen::VectorXd zr(rows.size());
    for (size_t a = 0; a < rows.size(); ++a)
      zr(a) = z(rows[a]);
    const Eigen::VectorXd w = prr.ldlt().solve(zr);
    dchi2 = zr.dot(w);
    dd = kr * w;
  }

  Mat5 removedCovariance(const Eigen::MatrixXd& K, const Eigen::MatrixXd& P, const std::vector<int>& rows) {
    if (rows.empty())
      return Mat5::Zero();
    const auto [kr, prr] = removalBlocks(K, P, rows);
    return kr * prr.ldlt().solve(kr.transpose());
  }

  TrackResult Chain::run(const OTTrack& t, const ClusterStore& store) const {
    MadeSets made;
    const Windows w1 = otWindows(t, store);
    const OuterStage outer = rankOuter(t, w1);
    const Projection p = project(t, outer, made);
    const Windows w5 = innerWindows(t, p, store);
    const Rankings inner = rankInner(t, p, w5);
    const Combinations c = combine(t, crossedPattern(w1, w5), outer, inner, made);
    return result(t, w1, outer, p, w5, inner, c);
  }

  int Chain::crossedPattern(const Windows& w1, const Windows& w5) {
    int pattern = 0;
    for (int s = 0; s < kNSurf; ++s)
      if ((isOuter(s) ? w1[s] : w5[s]).crossed)
        pattern |= 1 << s;
    return pattern;
  }

  Windows Chain::otWindows(const OTTrack& t, const ClusterStore& store) const {
    const Constants& k = pl_.constants;
    const double absEta = std::abs(t.eta);
    Windows w;
    for (int s = 0; s < kNSurf; ++s) {
      const OTWindowTable& tab = isOuter(s) ? *pl_.outerWindows : *pl_.innerWindows;
      const auto rRef = crossing(s, t.p);
      if (!rRef)
        continue;
      const auto win = tab.window(s, t.pt, absEta);
      if (!win || !std::isfinite(win->first) || !std::isfinite(win->second))
        continue;
      const auto [su, sv] = tab.width68(s, t.pt, absEta);
      w[s] = fetch(s,
                   t.p,
                   *rRef,
                   t.p,
                   win->first,
                   win->second,
                   su,
                   sv,
                   store,
                   readWidths_ && isOuter(s) ? k.readWidth[s] : 0,
                   isOuter(s) ? k.keepNearest[s] : 1);
    }
    return w;
  }

  OuterStage Chain::rankOuter(const OTTrack& t, const Windows& w) const {
    OuterStage out;
    for (int s : {kIL3, kIL4}) {
      int next = -1;
      for (int n = s + 1; n < kNSurf && next < 0; ++n)
        if (!w[n].slots.empty())
          next = n;
      std::vector<double> scores;
      for (const auto& c : w[s].slots) {
        std::vector<float> x{float(c.u), float(c.v), float(c.dct), float(c.dph)};
        x.insert(x.end(), t.inputs.begin(), t.inputs.end());
        x.push_back(w[s].count);
        appendNext(x, c, w, next);
        scores.push_back(pl_.rankers[s]->probability(x));
      }
      out.rankings[s] = ranked(w[s], std::move(scores));
      const Ranking& r = out.rankings[s];
      out.kept[s] = {r.bestScore >= pl_.constants.scoreThreshold ? r.best : nullptr, r.bestScore, r.secondScore};
    }
    rankPairs(t, w, out);
    return out;
  }

  void Chain::rankPairs(const OTTrack& t, const Windows& w, OuterStage& out) const {
    int firstOuter = -1;
    for (int s : kOuter)
      if (w[s].crossed && firstOuter < 0)
        firstOuter = s;
    out.pairType = firstOuter < 0 ? -1 : (isDisc(firstOuter) ? 1 : 0);
    if (out.pairType != 1)
      return;
    bool barrel = false, disc = false;
    for (int s = 0; s < kNSurf; ++s)
      (isDisc(s) ? disc : barrel) |= w[s].crossed;
    const float region = barrel && disc ? 2.f : (disc ? 1.f : 0.f);
    const double tl = t.p[kTanL];
    auto members = [&](int s) {
      std::vector<int> m{w[s].crossed ? kPairNone : kPairNotCrossed};
      for (size_t i = 0; i < w[s].slots.size(); ++i)
        m.push_back(i);
      return m;
    };
    double best = -1;
    const Candidate *ba = nullptr, *bb = nullptr;
    for (int ia : members(kID3))
      for (int ib : members(kID4)) {
        if (ia < 0 && ib < 0)
          continue;
        const Candidate* a = ia >= 0 ? &w[kID3].slots[ia] : nullptr;
        const Candidate* b = ib >= 0 ? &w[kID4].slots[ib] : nullptr;
        std::vector<float> x;
        for (auto [c, code, s] : {std::make_tuple(a, ia, int(kID3)), std::make_tuple(b, ib, int(kID4))}) {
          if (c)
            x.insert(x.end(), {float(c->u), float(c->v), float(c->dct), float(c->dph), float(c->rank), 1.f});
          else
            x.insert(x.end(), {kMissing, kMissing, kMissing, kMissing, -1.f, code == kPairNotCrossed ? -1.f : 0.f});
          x.push_back(w[s].count);
        }
        x.insert(x.end(), t.inputs.begin(), t.inputs.end());
        if (a && b) {
          const double dr = b->c->r - a->c->r, dz = b->c->z - a->c->z;
          const double drs = chordDr(dr);
          const double slopeRPhi = (b->u - a->u) / drs, cotChord = dz / drs;
          x.insert(x.end(), {float(b->u - a->u), float(b->v - a->v), float(slopeRPhi), float(cotChord - tl)});
          for (const Candidate* m : {a, b})
            x.insert(x.end(), {float(m->dph - slopeRPhi), float(m->dct + tl - cotChord)});
        } else
          x.insert(x.end(), 8, kMissing);
        x.push_back(1.f);
        x.push_back(region);
        const double sc = pl_.pairRanker->probability(x);
        out.pairs.push_back(PairRow{{{ia, ib}}, sc});
        if (sc > best) {
          best = sc;
          ba = a;
          bb = b;
        }
      }
    if (ba || bb)
      out.pairScore = best;
    if (best >= pl_.constants.pairThreshold) {
      if (ba)
        out.kept[kID3] = {ba, 1., -999};
      if (bb)
        out.kept[kID4] = {bb, 1., -999};
    }
  }

  Projection Chain::project(const OTTrack& t, const OuterStage& outer, MadeSets& made) const {
    Projection p;
    std::vector<Point> pts;
    for (int s : kOuter)
      if (const Candidate* c = outer.kept[s].cluster)
        pts.push_back({s, c->otU, c->otDz, c->c->r, c->c->z});
    p.step1 = fit(t, pts, *pl_.step1Table, made);
    if (p.step1.set && !p.step1.set->valid) {
      p.invalidSetAvoided = true;
      p.step1 = Fit();
      pts.clear();
    }
    p.nOuter = pts.size();
    p.nProjection = p.nOuter;
    p.chi2Step1 = p.nOuter > 0 ? p.step1.chi2 : -1.;
    p.chi2 = p.chi2Step1;
    p.correction = p.step1.d;
    double best = -1;
    int bestI = -1;
    Vec5 bestDd = Vec5::Zero();
    for (int i = 0; i < std::min(p.nOuter, 2); ++i) {
      double dchi;
      Vec5 dd;
      p.step1.remove({2 * i, 2 * i + 1}, dchi, dd);
      p.removalChi2[i] = dchi;
      if (dchi > best) {
        best = dchi;
        bestI = i;
        bestDd = dd;
      }
    }
    if (best > pl_.constants.outerCheck) {
      p.checkFired = true;
      p.checkedSurface = pts[bestI].surface;
      p.nProjection = p.nOuter - 1;
      if (p.nProjection == 0) {
        p.correction.setZero();
        p.chi2 = -1.;
      } else {
        p.correction = p.step1.d - bestDd;
        p.chi2 = p.step1.chi2 - best;
      }
    }
    for (int i = 0; i < kNPar; ++i)
      p.track[i] = t.p[i] + p.correction(i);
    return p;
  }

  Windows Chain::innerWindows(const OTTrack& t, const Projection& p, const ClusterStore& store) const {
    const double absEta = std::abs(t.eta);
    Windows w;
    for (int s : kInner) {
      const auto rRef = crossing(s, p.track);
      if (!rRef)
        continue;
      double wu, wv;
      if (p.nProjection == 0) {
        const auto win = pl_.innerWindows->window(s, t.pt, absEta);
        if (!win)
          continue;
        std::tie(wu, wv) = *win;
      } else
        std::tie(wu, wv) = pl_.narrowedWindows->window(s, p.nProjection, t.pt, absEta);
      if (!std::isfinite(wu) || !std::isfinite(wv))
        continue;
      w[s] = fetch(s, p.track, *rRef, t.p, wu, wv, wu, wv, store, 0, pl_.constants.innerSlots[s]);
    }
    return w;
  }

  Rankings Chain::rankInner(const OTTrack& t, const Projection& p, const Windows& w) const {
    Rankings out;
    for (int j = 0; j < 4; ++j) {
      const int s = kInner[j];
      int next = -1;
      for (int n = j + 1; n < 4 && next < 0; ++n)
        if (!w[kInner[n]].slots.empty())
          next = kInner[n];
      std::vector<double> scores;
      for (const auto& c : w[s].slots) {
        std::vector<float> x{float(c.u), float(c.v), float(c.dct), float(c.dph)};
        x.insert(x.end(), t.inputs.begin(), t.inputs.end());
        for (int i = 0; i < kNPar; ++i)
          x.push_back(p.correction(i));
        x.push_back(p.nProjection);
        x.push_back(p.chi2);
        x.push_back(w[s].count);
        appendNext(x, c, w, next);
        scores.push_back(pl_.rankers[s]->probability(x));
      }
      out[s] = ranked(w[s], std::move(scores));
    }
    return out;
  }

  const Candidate* Chain::innerTop(const Ranking& r) const {
    return r.bestScore >= pl_.constants.scoreThreshold ? r.best : nullptr;
  }

  int Chain::innerOption(int s, const std::vector<int>& innerPair, const std::array<int, 2>& options) {
    for (size_t j = 0; j < innerPair.size(); ++j)
      if (innerPair[j] == s)
        return options[j];
    return 0;
  }

  const Candidate* Chain::clusterOf(int s, int option, const OuterStage& outer, const Rankings& inner) const {
    if (isOuter(s))
      return outer.kept[s].cluster;
    if (option == 1 && inner[s].second)
      return inner[s].second;
    return innerTop(inner[s]);
  }

  // Every fit reads the set of the complete pattern (the crossed surfaces and those with a cluster); a crossed surface
  // without a cluster is removed with the chosen skips in one removal.
  Combinations Chain::combine(
      const OTTrack& t, int crossed, const OuterStage& outer, const Rankings& inner, MadeSets& made) const {
    Combinations cb;
    for (int s : kOuter)
      if (outer.kept[s].cluster && cb.outerPair.size() < 2)
        cb.outerPair.push_back(s);
    for (int s : kInner)
      if (innerTop(inner[s]) && cb.innerPair.size() < 2)
        cb.innerPair.push_back(s);
    for (int b = 0; b < 4; ++b) {
      for (int s = 0; s < kNSurf; ++s) {
        if (const Candidate* c = clusterOf(s, innerOption(s, cb.innerPair, {{b / 2, b % 2}}), outer, inner))
          cb.basePoints[b].push_back({s, c->otU, c->otDz, c->c->r, c->c->z});
        else if (crossed >> s & 1)
          cb.basePoints[b].push_back({s, 0., 0., 0., 0., true});
      }
      cb.bases[b] = fit(t, cb.basePoints[b], *pl_.finalTable, made);
    }
    for (const auto& q : cb.basePoints[0])
      if (!isOuter(q.surface) && cb.completeInnerPair.size() < 2)
        cb.completeInnerPair.push_back(q.surface);
    auto inCompleteInnerPair = [&](int s) {
      return std::find(cb.completeInnerPair.begin(), cb.completeInnerPair.end(), s) != cb.completeInnerPair.end();
    };
    for (const auto& q : cb.basePoints[0])
      cb.uncovered |= q.missing && !isOuter(q.surface) && !inCompleteInnerPair(q.surface);
    cb.chi2.fill(std::numeric_limits<double>::infinity());
    cb.cost.fill(std::numeric_limits<double>::infinity());
    // No set exists for an empty complete pattern, so no combination is available.
    if (cb.basePoints[0].empty())
      return cb;
    constexpr std::array<std::array<int, 2>, 3> kOuterOptions{{{{0, 0}}, {{0, 2}}, {{2, 0}}}};
    double bestCost = std::numeric_limits<double>::infinity();
    for (int combination = 0; combination < kNCombinations; ++combination) {
      const auto& oo = kOuterOptions[combination / 9];
      const std::array<int, 2> io{{combination % 9 / 3, combination % 3}};
      const int b = (io[0] == 2 ? 0 : io[0]) * 2 + (io[1] == 2 ? 0 : io[1]);
      const Fit& base = cb.bases[b];
      const auto& pts = cb.basePoints[b];
      std::vector<int> removed;
      int skips = 0;
      bool pairShift = false;
      auto drop = [&](int s) {
        const int i =
            std::find_if(pts.begin(), pts.end(), [s](const Point& q) { return q.surface == s; }) - pts.begin();
        removed.push_back(2 * i);
        removed.push_back(2 * i + 1);
        ++skips;
      };
      for (int j = 0; j < 2; ++j) {
        if (oo[j] == 2 && j < static_cast<int>(cb.outerPair.size()))
          drop(cb.outerPair[j]);
        if (io[j] == 2 && j < static_cast<int>(cb.innerPair.size())) {
          drop(cb.innerPair[j]);
          pairShift |= !inCompleteInnerPair(cb.innerPair[j]);
        }
      }
      for (size_t i = 0; i < pts.size(); ++i)
        if (pts[i].missing) {
          removed.push_back(2 * i);
          removed.push_back(2 * i + 1);
        }
      cb.skips[combination] = skips;
      if (pairShift) {
        cb.pairShiftUnavailable = true;
        continue;
      }
      if (!base.set->valid)
        continue;
      double dchi = 0;
      Vec5 dd = Vec5::Zero();
      if (static_cast<int>(removed.size()) == base.m) {
        dchi = base.chi2;
        dd = base.d;
      } else
        base.remove(removed, dchi, dd);
      const double chi = base.chi2 - dchi;
      const double cost = chi + pl_.constants.price * skips;
      cb.chi2[combination] = chi;
      cb.cost[combination] = cost;
      if (cost < bestCost) {
        bestCost = cost;
        cb.best = combination;
        cb.bestBase = b;
        cb.bestRemoved = removed;
        cb.correction = base.d - dd;
        cb.bestChi2 = chi;
        cb.outerOption = oo;
        cb.innerOption = io;
        cb.skipsByChoice = skips;
      }
    }
    return cb;
  }

  TrackResult Chain::result(const OTTrack& t,
                            const Windows& w1,
                            const OuterStage& outer,
                            const Projection& p,
                            const Windows& w5,
                            const Rankings& inner,
                            const Combinations& cb) const {
    const Constants& k = pl_.constants;
    TrackResult res;
    res.info.pairType = outer.pairType;
    res.info.pairScore = outer.pairScore;
    res.info.nOuterStep1 = p.nOuter;
    res.info.chi2Step1 = p.chi2Step1;
    res.info.nOuterProjection = p.nProjection;
    res.info.chi2Projection = p.chi2;
    if (p.checkFired)
      res.info.status |= brgblstatus::kOuterCheckFired;
    for (int i = 0; i < kNPar; ++i)
      res.info.stepCorrection[i] = p.correction(i);
    res.projection = p.track;
    res.info.keptCombination = cb.best;
    res.info.skipsByChoice = cb.skipsByChoice;
    if (p.invalidSetAvoided || cb.best < 0)
      res.info.status |= brgblstatus::kInvalidSetAvoided;
    if (cb.uncovered)
      res.info.status |= brgblstatus::kUncoveredSurface;
    if (cb.pairShiftUnavailable)
      res.info.status |= brgblstatus::kPairShiftUnavailable;
    for (int i = 0; i < kNPar; ++i)
      res.fit[i] = t.p[i] + cb.correction(i);
    std::vector<Point> kept;
    for (int s = 0; s < kNSurf; ++s) {
      const int opt = innerOption(s, cb.innerPair, cb.innerOption);
      bool skipped = opt == 2;
      for (size_t j = 0; j < cb.outerPair.size(); ++j)
        if (cb.outerPair[j] == s)
          skipped = cb.outerOption[j] == 2;
      const Window& win = isOuter(s) ? w1[s] : w5[s];
      auto& si = res.surfaces[s];
      si.windowCount = win.count;
      if (win.crossed)
        si.flags |= brgblflag::kCrossed;
      if (win.readExceeded) {
        si.flags |= brgblflag::kReadWidthExceeded;
        res.info.status |= brgblstatus::kAnyReadWidthExceeded;
      }
      if (win.crossed && win.count > (isOuter(s) ? k.keepNearest[s] : k.innerSlots[s])) {
        si.flags |= brgblflag::kWindowOverSlots;
        res.info.status |= brgblstatus::kAnyWindowOverSlots;
      }
      si.scoreTop = isOuter(s) ? outer.kept[s].score : inner[s].bestScore;
      si.scoreSecond = isOuter(s) ? outer.kept[s].second : inner[s].secondScore;
      const Candidate* c = clusterOf(s, opt, outer, inner);
      if (!c || cb.best < 0)
        continue;
      if (skipped) {
        si.flags |= brgblflag::kLeftEmptyByPrice;
        continue;
      }
      si.flags |= brgblflag::kUsed;
      si.choice = !isOuter(s) && opt == 1 && c == inner[s].second ? brgblchoice::kSecond : brgblchoice::kTop;
      si.clusterIndex = c->c->index;
      si.u = c->otU;
      si.v = c->otDz;
      si.r = c->c->r;
      si.z = c->c->z;
      const Params& ref = isOuter(s) ? t.p : p.track;
      si.dCotTheta = c->dct + ref[kTanL] - res.fit[kTanL];
      si.dPhi = wrapPhi(c->dph + dirPhiAtR(c->c->r, ref) - dirPhiAtR(c->c->r, res.fit));
      kept.push_back({s, c->otU, c->otDz, c->c->r, c->c->z});
    }
    res.fitPerformed = !kept.empty();
    res.info.nCoordinates = 2 * kept.size();
    for (const auto& q : kept)
      res.info.attachedPattern |= 1 << q.surface;
    if (res.fitPerformed) {
      const Fit& entry = cb.bases[cb.bestBase];
      const auto& entryPoints = cb.basePoints[cb.bestBase];
      res.info.status |= brgblstatus::kFitPerformed;
      res.info.chi2 = cb.bestChi2;
      const Mat5 cov = entry.set->cov + removedCovariance(entry.set->K, entry.set->P, cb.bestRemoved);
      for (int i = 0; i < kNPar; ++i)
        for (int j = 0; j < kNPar; ++j)
          res.covariance(i, j) = cov(i, j) * entry.mirror(i) * entry.mirror(j);
      res.info.setEtaBin = entry.key.etaBin;
      res.info.setPtBin = entry.key.ptBin;
      res.info.setCode = entry.key.code();
      res.info.setNumber = entry.set->number.value_or(-1);
      res.info.z0Class = entry.key.z0Class.value_or(-1);
      for (int i = 0; i < kNPar; ++i)
        res.info.setCovDiagonal[i] = cov(i, i);
      const Eigen::VectorXd& cxx = entry.set->cxxDiagonal;
      const Vec5 bestD = cb.correction;
      for (const auto& q : kept) {
        const int i = std::find_if(entryPoints.begin(),
                                   entryPoints.end(),
                                   [&](const Point& e) { return e.surface == q.surface; }) -
                      entryPoints.begin();
        auto& si = res.surfaces[q.surface];
        si.cxxU = cxx(2 * i);
        si.cxxV = cxx(2 * i + 1);
        const auto D = pl_.model->jacobian(t.p, q.r);
        si.postU = q.u + D.row(0).dot(bestD);
        si.postV = q.dz + D.row(1).dot(bestD);
      }
    }
    res.info.crossedPattern = crossedPattern(w1, w5);
    auto madeOnTheFly = [](const Fit& f) { return f.set && !f.set->number && !f.set->fromTraining; };
    if (madeOnTheFly(p.step1) || std::any_of(cb.bases.begin(), cb.bases.end(), madeOnTheFly))
      res.info.status |= brgblstatus::kSetMadeOnTheFly;

    std::array<double, kNSurf> radii;
    for (int s = 0; s < kNSurf; ++s)
      radii[s] = crossing(s, res.fit).value_or(std::numeric_limits<double>::infinity());
    std::sort(radii.begin(), radii.end());
    for (int i = 0; i < kNRadii; ++i)
      if (std::isfinite(radii[i]))
        res.info.radii[i] = radii[i];
    return res;
  }

}  // namespace smartpixels::brgbl
