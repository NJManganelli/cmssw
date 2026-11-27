#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBL.h"

#include "FWCore/ParameterSet/interface/FileInPath.h"
#include "FWCore/Utilities/interface/Digest.h"
#include "FWCore/Utilities/interface/Exception.h"

#include "conifer.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <sstream>
#include <tuple>

namespace smartpixels::brgbl {

  namespace {
    const std::array<std::string, kNSurf> kName{{"IL1", "IL2", "IL3", "IL4", "ID1", "ID2", "ID3", "ID4"}};
    constexpr std::array<double, 3> kPtClass{{0., 5., 10.}};

    std::string readFile(const std::string& path) {
      std::ifstream in(path, std::ios::binary);
      if (!in)
        throw cms::Exception("SmartPixelsBRGBL") << "cannot read " << path;
      std::ostringstream ss;
      ss << in.rdbuf();
      return ss.str();
    }

    std::string resolve(const std::string& path) {
      if (std::filesystem::exists(path))
        return path;
      return edm::FileInPath(path).fullPath();
    }

    int ptBin4(double pt) {
      constexpr std::array<double, 4> edges{{2., 3., 5., 10.}};
      const int b = std::upper_bound(edges.begin(), edges.end(), pt) - edges.begin() - 1;
      return std::clamp(b, 0, 3);
    }

    int etaBin(double absEta) { return std::min(static_cast<int>(absEta / 0.1), 25); }

    double sign(double x) { return x > 0 ? 1. : (x < 0 ? -1. : 0.); }

    // u = r dphi; v = dz on the barrel and dr on the discs.
    std::pair<double, double> residuals(int s, const Cluster& c, const Params& p) {
      const double u = c.r * wrapPhi(c.phi - phiAtR(c.r, p));
      const double v = isDisc(s) ? c.r - rAtZ(c.z, p) : c.z - zAtR(c.r, p);
      return {u, v};
    }
  }  // namespace

  OTWindowTable::OTWindowTable(const nlohmann::json& j, const std::string& target) {
    for (int s = 0; s < kNSurf; ++s) {
      const auto& rows = j.at("surfaces").at(kName[s]);
      for (int c = 0; c < 26 && c < static_cast<int>(rows.size()); ++c) {
        const auto& r = rows.at(c);
        if (r.is_null() || r.empty())
          continue;
        Row& row = rows_[s][c];
        row.valid = true;
        row.w68 = {r.at("u").at(0).get<double>(), r.at("u").at(1).get<double>(), r.at("v").at(0).get<double>(),
                   r.at("v").at(1).get<double>()};
        const auto& sh = r.at("shape").at(target);
        row.shape = {sh.at("u").at(0).get<double>(), sh.at("u").at(1).get<double>(), sh.at("v").at(0).get<double>(),
                     sh.at("v").at(1).get<double>()};
        const auto& f = r.at("f").at(target);
        for (int k = 0; k < 3; ++k)
          if (!f.at(k).is_null() && !f.at(k).empty())
            row.f[k] = std::make_pair(f.at(k).at(0).get<double>(), f.at(k).at(1).get<double>());
      }
    }
  }

  std::optional<std::pair<double, double>> OTWindowTable::window(int surface, double pt, double absEta) const {
    const Row& r = rows_[surface][etaBin(absEta)];
    const int k = std::upper_bound(kPtClass.begin(), kPtClass.end(), pt) - kPtClass.begin() - 1;
    if (!r.valid || k < 0 || !r.f[k])
      return std::nullopt;
    return std::make_pair(r.f[k]->first * std::hypot(r.shape[0], r.shape[1] / pt),
                          r.f[k]->second * std::hypot(r.shape[2], r.shape[3] / pt));
  }

  std::pair<double, double> OTWindowTable::width68(int surface, double pt, double absEta) const {
    const Row& r = rows_[surface][etaBin(absEta)];
    return {std::hypot(r.w68[0], r.w68[1] / pt), std::hypot(r.w68[2], r.w68[3] / pt)};
  }

  NarrowedWindowTable::NarrowedWindowTable(const nlohmann::json& j) {
    for (int s : kInner) {
      for (const auto& n : j.at("surfaces").at(kName[s]))
        for (const auto& e : n)
          for (const auto& p : e)
            for (const auto& x : p)
              tab_[s].push_back(x.get<double>());
      if (tab_[s].size() != 3 * 13 * 3 * 2)
        throw cms::Exception("SmartPixelsBRGBL")
            << "narrowed window table of " << kName[s] << " has " << tab_[s].size() << " values";
    }
  }

  std::pair<double, double> NarrowedWindowTable::window(int surface, int nOuter, double pt, double absEta) const {
    const int eb = std::min(static_cast<int>(absEta / 0.2), 12);
    const int pb = pt < 3. ? 0 : (pt < 5. ? 1 : 2);
    const size_t i = ((std::min(nOuter, 2) * 13 + eb) * 3 + pb) * 2;
    return {tab_[surface][i], tab_[surface][i + 1]};
  }

  Forest::Forest(const std::string& path) : path_(path) {
    const auto j = nlohmann::json::parse(readFile(path));
    if (j.value("splitting_convention", "<=") != "<")
      throw cms::Exception("SmartPixelsBRGBL") << path << ": the forests are exported with splitting convention '<'";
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

  PayloadFiles::PayloadFiles(const std::string& manifest) : manifestPath_(resolve(manifest)) {
    const std::string text = readFile(manifestPath_);
    manifestMd5_ = cms::Digest(text).digest().toString();
    manifest_ = nlohmann::json::parse(text);
    if (manifest_.at("schema").get<std::string>() != "brgbl-payload-1")
      throw cms::Exception("SmartPixelsBRGBL") << manifestPath_ << ": unknown payload schema";
    dir_ = std::filesystem::path(manifestPath_).parent_path().string();
    prefix_ = manifest_.at("file_prefix").get<std::string>();
  }

  std::string PayloadFiles::path(const std::string& name) const {
    const auto& files = manifest_.at("files");
    if (!files.contains(name) || files.at(name).at("role").get<std::string>() != "payload")
      throw cms::Exception("SmartPixelsBRGBL") << manifestPath_ << " lists no payload file " << name;
    return (std::filesystem::path(dir_) / name).string();
  }

  std::string PayloadFiles::text(const std::string& name) const {
    const std::string p = path(name);
    std::string t = readFile(p);
    if (cms::Digest(t).digest().toString() != manifest_.at("files").at(name).at("md5").get<std::string>())
      throw cms::Exception("SmartPixelsBRGBL") << p << ": md5 differs from the manifest's";
    return t;
  }

  Payload::Payload(const std::string& manifest) {
    const PayloadFiles files(manifest);
    manifestPath = files.manifestPath();
    manifestMd5 = files.manifestMd5();
    const std::string& prefix = files.prefix();
    auto json = [&](const std::string& name) { return files.json(name); };
    auto checked = [&](const std::string& name) {
      files.text(name);
      return files.path(name);
    };

    const auto c = json("common_constants.json");
    const auto& cr = c.at("crossing");
    for (int s = 0; s < 4; ++s) {
      constants.halfZ[s] = cr.at("barrel_module_half_z").at(kName[s]).get<double>();
      constants.barrelR[s] = cr.at("barrel_reference_radius").at(kName[s]).get<double>();
      constants.discZ[s] = cr.at("disc_z").at(kName[s + 4]).get<double>();
      constants.ladderSplit[s] = c.at("ladder_split_radius").at(s).get<double>();
      for (int l = 0; l < 2; ++l)
        constants.crossingR[s][l] =
            cr.at("barrel_crossing_radii (ladder medians, both tested)").at(s).at(l).get<double>();
    }
    constants.discRMin = cr.at("disc_r_range").at(0).get<double>();
    constants.discRMax = cr.at("disc_r_range").at(1).get<double>();
    for (int s = 0; s < kNSurf; ++s) {
      for (const char* key : {"keep_nearest", "pair_ranker_nearest"})
        if (c.at(key).contains(kName[s]))
          constants.keepNearest[s] = c.at(key).at(kName[s]).get<int>();
      if (c.at("read_width").contains(kName[s]))
        constants.readWidth[s] = c.at("read_width").at(kName[s]).get<int>();
      if (c.at("inner_slots").contains(kName[s]))
        constants.innerSlots[s] = c.at("inner_slots").at(kName[s]).get<int>();
    }
    constants.scoreThreshold = c.at("score_threshold").get<double>();
    constants.pairThreshold = c.at("pair_threshold").get<double>();
    constants.price = c.at("price").get<double>();
    constants.outerCheck = c.at("outer_check_threshold (strictly above)").get<double>();
    constants.dctClip = c.at("dct_clip").get<double>();

    outerWindows = std::make_unique<OTWindowTable>(json("common_windows_outer99.json"), "0.99");
    innerWindows = std::make_unique<OTWindowTable>(json("common_windows_inner98.json"), "0.98");
    narrowedWindows = std::make_unique<NarrowedWindowTable>(json(prefix + "windows_narrowed.json"));
    for (int s : {2, 3, 0, 1, 4, 5})
      rankers[s] = std::make_unique<Forest>(checked(prefix + "rank_" + kName[s] + ".json"));
    pairRanker = std::make_unique<Forest>(checked(prefix + "pair_ID3ID4.json"));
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

  bool Chain::crossing(int s, const Params& p, double& rRef) const {
    const Constants& k = pl_.constants;
    if (!isDisc(s)) {
      rRef = k.barrelR[s];
      for (double r : k.crossingR[s])
        if (std::abs(zAtR(r, p)) < k.halfZ[s])
          return true;
      return false;
    }
    const double r = rAtZ(sign(p[kTanL]) * k.discZ[s - 4], p);
    const bool ok = std::isfinite(r) && r > k.discRMin && r < k.discRMax;
    rRef = ok ? r : 5.;
    return ok;
  }

  // The window's clusters in phi order from its lower edge (the read width keeps the first ones), then the nearest
  // `keep` by the distance in units of (su, sv), ties to the earlier in phi.
  Chain::Window Chain::fetch(int s, const Params& ref, double rRef, const Params& ot, double wu, double wv, double su,
                             double sv, const ClusterStore& store, int readWidth, size_t keep) const {
    Window w;
    w.crossed = true;
    const auto& list = store.clusters(s, ref[kTanL] >= 0 ? 1 : -1);
    const double phiRef = phiAtR(rRef, ref);
    const double dphi = wu / std::max(rRef - 1., 1.) + 0.02;
    const double lo = phiRef - dphi, hi = phiRef + dphi;
    std::vector<Candidate> in;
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
      c.uOT = c.c->r * wrapPhi(c.c->phi - phiAtR(c.c->r, ot));
      c.vOT = c.c->z - zAtR(c.c->r, ot);
    }
    std::stable_sort(in.begin(), in.end(), [](const Candidate& a, const Candidate& b) { return a.dist < b.dist; });
    if (in.size() > keep)
      in.resize(keep);
    for (size_t i = 0; i < in.size(); ++i)
      in[i].rank = i;
    w.slots = std::move(in);
    return w;
  }

  void Chain::appendNext(std::vector<float>& x, const Candidate& c, const std::array<Window, kNSurf>& w, int next) {
    if (next < 0) {
      x.insert(x.end(), {kMissing, kMissing, kMissing, kMissing, -1.f});
      return;
    }
    const Candidate& n = w[next].slots.front();
    x.insert(x.end(), {float(n.u), float(n.v), float(c.u - n.u), float(c.v - n.v), float(next)});
  }

  Chain::Fit Chain::fit(const OTTrack& t, const std::vector<Point>& pts, const CoefTable& table,
                        bool& madeOnTheFly) const {
    Fit f;
    if (pts.empty())
      return f;
    const double sg = t.eta < 0 ? -1. : 1.;
    int ladder = 0, pattern = 0;
    bool disc = false;
    for (const auto& q : pts) {
      pattern |= 1 << q.surface;
      if (isDisc(q.surface))
        disc = true;
      else if (q.r > pl_.constants.ladderSplit[q.surface])
        ladder |= 1 << q.surface;
    }
    const int cls = disc ? pl_.model->z0Class(t.p[kZ0] * sg) + 1 : 0;
    f.key = SetKey{etaBin(std::abs(t.eta)), ladder + 16 * cls, ptBin4(t.pt), pattern};
    const unsigned long long before = table.misses();
    f.set = table.get(f.key);
    madeOnTheFly = madeOnTheFly || table.misses() != before;
    f.m = 2 * pts.size();
    Eigen::VectorXd fin(f.m), x(f.m);
    for (size_t i = 0; i < pts.size(); ++i) {
      fin(2 * i) = 1.;
      fin(2 * i + 1) = sg;
      x(2 * i) = pts[i].u;
      x(2 * i + 1) = pts[i].v;
    }
    f.fout << 1., sg, 1., 1., sg;
    f.K = (f.set->K.array() * (f.fout * fin.transpose()).array()).matrix();
    f.P = (f.set->P.array() * (fin * fin.transpose()).array()).matrix();
    f.d = f.K * x;
    f.z = f.P * x;
    f.chi2 = x.dot(f.z);
    return f;
  }

  void removeCoordinates(const Eigen::MatrixXd& K, const Eigen::MatrixXd& P, const Eigen::VectorXd& z,
                         const std::vector<int>& rows, double& dchi2, Vec5& dd) {
    dchi2 = 0;
    dd.setZero();
    if (rows.empty())
      return;
    const int n = rows.size();
    Eigen::MatrixXd prr(n, n), kr(kNPar, n);
    Eigen::VectorXd zr(n);
    for (int a = 0; a < n; ++a) {
      zr(a) = z(rows[a]);
      kr.col(a) = K.col(rows[a]);
      for (int b = 0; b < n; ++b)
        prr(a, b) = P(rows[a], rows[b]);
    }
    const Eigen::VectorXd w = prr.ldlt().solve(zr);
    dchi2 = zr.dot(w);
    dd = kr * w;
  }

  TrackResult Chain::run(const OTTrack& t, const ClusterStore& store, Trace* trace) const {
    const Constants& k = pl_.constants;
    const double absEta = std::abs(t.eta);
    TrackResult res;
    bool madeOnTheFly = false;
    if (trace) {
      *trace = Trace{};
      trace->outerChoice.fill(-1);
      trace->innerTop.fill(-1);
      trace->innerSecond.fill(-1);
    }

    // Stage 1: OT-only windows on every surface; the outer ones keep what their rankers read, the others slot 0.
    std::array<Window, kNSurf> w1;
    for (int s = 0; s < kNSurf; ++s) {
      const OTWindowTable& tab = isOuter(s) ? *pl_.outerWindows : *pl_.innerWindows;
      double rRef;
      if (!crossing(s, t.p, rRef))
        continue;
      const auto win = tab.window(s, t.pt, absEta);
      if (!win || !std::isfinite(win->first) || !std::isfinite(win->second))
        continue;
      const auto [su, sv] = tab.width68(s, t.pt, absEta);
      w1[s] = fetch(s, t.p, rRef, t.p, win->first, win->second, su, sv, store,
                    readWidths_ && isOuter(s) ? k.readWidth[s] : 0, isOuter(s) ? k.keepNearest[s] : 1);
      if (trace)
        for (const auto& c : w1[s].slots)
          trace->slots1[s].push_back(c.c->index);
    }

    // Stage 2: the single scorers on IL3 and IL4, whose next surface runs over all eight in index order.
    struct Choice {
      const Candidate* c = nullptr;
      double score = -999, second = -999;
    };
    std::array<Choice, kNSurf> outer;
    for (int s : {2, 3}) {
      int next = -1;
      for (int n = s + 1; n < kNSurf && next < 0; ++n)
        if (!w1[n].slots.empty())
          next = n;
      std::vector<std::pair<double, const Candidate*>> sc;
      for (const auto& c : w1[s].slots) {
        std::vector<float> x{float(c.u), float(c.v), float(c.dct), float(c.dph)};
        x.insert(x.end(), t.inputs.begin(), t.inputs.end());
        x.push_back(w1[s].count);
        appendNext(x, c, w1, next);
        sc.emplace_back(pl_.rankers[s]->probability(x), &c);
        if (trace)
          trace->scores1[s].push_back(sc.back().first);
      }
      std::stable_sort(sc.begin(), sc.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
      if (!sc.empty()) {
        outer[s].score = sc[0].first;
        if (sc[0].first >= k.scoreThreshold)
          outer[s].c = sc[0].second;
      }
      if (sc.size() > 1)
        outer[s].second = sc[1].first;
    }

    // The disc pair ranker, for tracks whose first crossed outer surface is a disc.
    int firstOuter = -1;
    for (int s : kOuter)
      if (w1[s].crossed && firstOuter < 0)
        firstOuter = s;
    res.info.pairType = firstOuter < 0 ? -1 : (isDisc(firstOuter) ? 1 : 0);
    if (res.info.pairType == 1) {
      bool barrel = false, disc = false;
      for (int s = 0; s < kNSurf; ++s)
        (isDisc(s) ? disc : barrel) |= w1[s].crossed;
      const float region = barrel && disc ? 2.f : (disc ? 1.f : 0.f);
      const double tl = t.p[kTanL];
      auto members = [&](int s) {
        std::vector<int> m{w1[s].crossed ? -1 : -2};
        for (size_t i = 0; i < w1[s].slots.size(); ++i)
          m.push_back(i);
        return m;
      };
      double best = -1;
      const Candidate *ba = nullptr, *bb = nullptr;
      for (int ia : members(6))
        for (int ib : members(7)) {
          if (ia < 0 && ib < 0)
            continue;
          const Candidate* a = ia >= 0 ? &w1[6].slots[ia] : nullptr;
          const Candidate* b = ib >= 0 ? &w1[7].slots[ib] : nullptr;
          std::vector<float> x;
          for (auto [c, code, s] : {std::make_tuple(a, ia, 6), std::make_tuple(b, ib, 7)}) {
            if (c)
              x.insert(x.end(), {float(c->u), float(c->v), float(c->dct), float(c->dph), float(c->rank), 1.f});
            else
              x.insert(x.end(), {kMissing, kMissing, kMissing, kMissing, -1.f, code == -2 ? -1.f : 0.f});
            x.push_back(w1[s].count);
          }
          x.insert(x.end(), t.inputs.begin(), t.inputs.end());
          if (a && b) {
            const double dr = b->c->r - a->c->r, dz = b->c->z - a->c->z;
            const double drs = std::abs(dr) > 0.05 ? dr : (dr + 1e-12 > 0 ? 0.05 : -0.05);
            const double slopeRPhi = (b->u - a->u) / drs, cotChord = dz / drs;
            x.insert(x.end(), {float(b->u - a->u), float(b->v - a->v), float(slopeRPhi), float(cotChord - tl)});
            for (const Candidate* m : {a, b})
              x.insert(x.end(), {float(m->dph - slopeRPhi), float(m->dct + tl - cotChord)});
          } else
            x.insert(x.end(), 8, kMissing);
          x.push_back(1.f);
          x.push_back(region);
          const double sc = pl_.pairRanker->probability(x);
          if (trace) {
            trace->pairMembers.push_back({{a ? a->c->index : ia, b ? b->c->index : ib}});
            trace->pairScores.push_back(sc);
          }
          if (sc > best) {
            best = sc;
            ba = a;
            bb = b;
          }
        }
      if (ba || bb)
        res.info.pairScore = best;
      if (best >= k.pairThreshold) {
        if (ba)
          outer[6] = {ba, 1., -999};
        if (bb)
          outer[7] = {bb, 1., -999};
      }
    }
    if (trace)
      for (int s : kOuter)
        trace->outerChoice[s] = outer[s].c ? outer[s].c->c->index : -1;

    // Stage 3: the step-1 fit on the outer clusters.
    std::vector<Point> outerPts;
    for (int s : kOuter)
      if (outer[s].c) {
        const Candidate& c = *outer[s].c;
        outerPts.push_back({s, c.uOT, c.vOT, c.c->r, c.c->z});
      }
    const Fit f1 = fit(t, outerPts, *pl_.step1Table, madeOnTheFly);
    const int nOuter = outerPts.size();
    res.info.nOuterStep1 = nOuter;
    res.info.chi2Step1 = nOuter > 0 ? f1.chi2 : -1.;

    // Stage 4: the outer check by subtraction on the first two outer clusters; a 1 -> 0 removal leaves the OT track.
    Vec5 proj = f1.d;
    double chiProj = res.info.chi2Step1;
    int nProj = nOuter;
    {
      double best = -1;
      int bestI = -1;
      Vec5 bestDd = Vec5::Zero();
      for (int i = 0; i < std::min(nOuter, 2); ++i) {
        double dchi;
        Vec5 dd;
        removeCoordinates(f1.K, f1.P, f1.z, {2 * i, 2 * i + 1}, dchi, dd);
        if (trace)
          trace->removalChi2[i] = dchi;
        if (dchi > best) {
          best = dchi;
          bestI = i;
          bestDd = dd;
        }
      }
      if (best > k.outerCheck) {
        res.info.status |= brgblstatus::kOuterCheckFired;
        if (trace)
          trace->checkedSurface = outerPts[bestI].surface;
        nProj = nOuter - 1;
        if (nProj == 0) {
          proj.setZero();
          chiProj = -1.;
        } else {
          proj = f1.d - bestDd;
          chiProj = f1.chi2 - best;
        }
      }
    }
    res.info.nOuterProjection = nProj;
    res.info.chi2Projection = chiProj;
    for (int i = 0; i < kNPar; ++i) {
      res.info.stepCorrection[i] = proj(i);
      res.projection[i] = t.p[i] + proj(i);
    }
    const Params& t1 = res.projection;

    // Stage 5: the inner windows around the projection, looked up with the OT track's pT and |eta|.
    std::array<Window, kNSurf> w5;
    for (int s : kInner) {
      double rRef;
      if (!crossing(s, t1, rRef))
        continue;
      double wu, wv;
      if (nProj == 0) {
        const auto win = pl_.innerWindows->window(s, t.pt, absEta);
        if (!win)
          continue;
        std::tie(wu, wv) = *win;
      } else
        std::tie(wu, wv) = pl_.narrowedWindows->window(s, nProj, t.pt, absEta);
      if (!std::isfinite(wu) || !std::isfinite(wv))
        continue;
      w5[s] = fetch(s, t1, rRef, t.p, wu, wv, wu, wv, store, 0, k.innerSlots[s]);
      if (trace)
        for (const auto& c : w5[s].slots)
          trace->slots5[s].push_back(c.c->index);
    }

    // Stage 6: the inner rankers; the next surface runs IL1 -> IL2 -> ID1 -> ID2.
    struct InnerChoice {
      const Candidate *top = nullptr, *second = nullptr;
      double sTop = -999, sSecond = -999;
    };
    std::array<InnerChoice, kNSurf> inner;
    for (int j = 0; j < 4; ++j) {
      const int s = kInner[j];
      int next = -1;
      for (int n = j + 1; n < 4 && next < 0; ++n)
        if (!w5[kInner[n]].slots.empty())
          next = kInner[n];
      std::vector<std::pair<double, const Candidate*>> sc;
      for (const auto& c : w5[s].slots) {
        std::vector<float> x{float(c.u), float(c.v), float(c.dct), float(c.dph)};
        x.insert(x.end(), t.inputs.begin(), t.inputs.end());
        for (int i = 0; i < kNPar; ++i)
          x.push_back(proj(i));
        x.push_back(nProj);
        x.push_back(chiProj);
        x.push_back(w5[s].count);
        appendNext(x, c, w5, next);
        sc.emplace_back(pl_.rankers[s]->probability(x), &c);
        if (trace)
          trace->scores5[s].push_back(sc.back().first);
      }
      std::stable_sort(sc.begin(), sc.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
      if (!sc.empty()) {
        inner[s].sTop = sc[0].first;
        if (sc[0].first >= k.scoreThreshold)
          inner[s].top = sc[0].second;
      }
      if (sc.size() > 1) {
        inner[s].second = sc[1].second;
        inner[s].sSecond = sc[1].first;
      }
      if (trace) {
        trace->innerTop[s] = sc.empty() ? -1 : sc[0].second->c->index;
        trace->innerSecond[s] = sc.size() > 1 ? sc[1].second->c->index : -1;
      }
    }

    // Stage 7: four base fits (top or second on the first two used inner surfaces), the 27 combinations by
    // subtraction (outer 00, 02, 20 x inner 00 ... 22, where 2 leaves the surface out), the first cheapest kept.
    std::vector<int> outerPair, innerPair;
    for (int s : kOuter)
      if (outer[s].c && outerPair.size() < 2)
        outerPair.push_back(s);
    for (int s : kInner)
      if (inner[s].top && innerPair.size() < 2)
        innerPair.push_back(s);
    auto option = [&](int s, const std::array<int, 2>& io) {
      for (size_t j = 0; j < innerPair.size(); ++j)
        if (innerPair[j] == s)
          return io[j];
      return 0;
    };
    auto clusterOf = [&](int s, int opt) -> const Candidate* {
      if (isOuter(s))
        return outer[s].c;
      if (opt == 1 && inner[s].second)
        return inner[s].second;
      return inner[s].top;
    };
    struct Base {
      Fit f;
      std::vector<int> surfaces;
    };
    std::array<Base, 4> bases;
    for (int b = 0; b < 4; ++b) {
      std::vector<Point> pts;
      for (int s = 0; s < kNSurf; ++s) {
        const Candidate* c = clusterOf(s, option(s, {{b / 2, b % 2}}));
        if (!c)
          continue;
        pts.push_back({s, c->uOT, c->vOT, c->c->r, c->c->z});
        bases[b].surfaces.push_back(s);
      }
      bases[b].f = fit(t, pts, *pl_.finalTable, madeOnTheFly);
    }
    constexpr std::array<std::array<int, 2>, 3> kOuterOptions{{{{0, 0}}, {{0, 2}}, {{2, 0}}}};
    double bestCost = std::numeric_limits<double>::infinity(), bestChi = 0;
    int best = 0;
    Vec5 bestD = Vec5::Zero();
    std::array<int, 2> bestOuterOpt{}, bestInnerOpt{};
    for (int combination = 0; combination < 27; ++combination) {
      const auto& oo = kOuterOptions[combination / 9];
      const std::array<int, 2> io{{combination % 9 / 3, combination % 3}};
      const Base& base = bases[(io[0] == 2 ? 0 : io[0]) * 2 + (io[1] == 2 ? 0 : io[1])];
      std::vector<int> removed;
      int skips = 0;
      auto drop = [&](int s) {
        const int i = std::find(base.surfaces.begin(), base.surfaces.end(), s) - base.surfaces.begin();
        removed.push_back(2 * i);
        removed.push_back(2 * i + 1);
        ++skips;
      };
      for (int j = 0; j < 2; ++j) {
        if (oo[j] == 2 && j < static_cast<int>(outerPair.size()))
          drop(outerPair[j]);
        if (io[j] == 2 && j < static_cast<int>(innerPair.size()))
          drop(innerPair[j]);
      }
      double dchi = 0;
      Vec5 dd = Vec5::Zero();
      if (base.f.m > 0)
        removeCoordinates(base.f.K, base.f.P, base.f.z, removed, dchi, dd);
      const double chi = (base.f.m > 0 ? base.f.chi2 : 0.) - dchi;
      const double cost = chi + k.price * skips;
      if (trace) {
        trace->chi2[combination] = chi;
        trace->cost[combination] = cost;
        trace->skips[combination] = skips;
      }
      if (cost < bestCost) {
        bestCost = cost;
        best = combination;
        bestD = base.f.d - dd;
        bestChi = chi;
        bestOuterOpt = oo;
        bestInnerOpt = io;
        res.info.skipsByChoice = skips;
      }
    }
    res.info.keptCombination = best;

    // Stage 8: the kept clusters, the fitted track (phi0 not wrapped) and the per-surface record.
    for (int i = 0; i < kNPar; ++i)
      res.fit[i] = t.p[i] + bestD(i);
    std::vector<Point> kept;
    for (int s = 0; s < kNSurf; ++s) {
      const int opt = option(s, bestInnerOpt);
      bool skipped = opt == 2;
      for (size_t j = 0; j < outerPair.size(); ++j)
        if (outerPair[j] == s)
          skipped = bestOuterOpt[j] == 2;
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
      si.scoreTop = isOuter(s) ? outer[s].score : inner[s].sTop;
      si.scoreSecond = isOuter(s) ? outer[s].second : inner[s].sSecond;
      const Candidate* c = clusterOf(s, opt);
      if (!c)
        continue;
      if (skipped) {
        si.flags |= brgblflag::kLeftEmptyByPrice;
        continue;
      }
      si.flags |= brgblflag::kUsed;
      si.choice = !isOuter(s) && opt == 1 && c == inner[s].second ? 2 : 1;
      si.clusterIndex = c->c->index;
      si.u = c->uOT;
      si.v = c->vOT;
      si.r = c->c->r;
      si.z = c->c->z;
      const Params& ref = isOuter(s) ? t.p : t1;
      si.dCotTheta = c->dct + ref[kTanL] - res.fit[kTanL];
      si.dPhi = wrapPhi(c->dph + dirPhiAtR(c->c->r, ref) - dirPhiAtR(c->c->r, res.fit));
      kept.push_back({s, c->uOT, c->vOT, c->c->r, c->c->z});
    }
    const Fit fk = fit(t, kept, *pl_.finalTable, madeOnTheFly);
    res.fitPerformed = fk.m > 0;
    res.info.nCoordinates = fk.m;
    if (res.fitPerformed) {
      res.info.status |= brgblstatus::kFitPerformed;
      res.info.chi2 = bestChi;
      res.keptSet = fk.set;
      res.mirror = fk.fout;
      res.info.setEtaBin = fk.key.etaBin;
      res.info.setPtBin = fk.key.ptBin;
      res.info.setCode = fk.key.code;
      res.info.setNumber = fk.set->number;
      res.info.attachedPattern = fk.key.pattern;
      res.info.z0Class = fk.key.code >= 16 ? fk.key.code / 16 - 1 : -1;
      for (int i = 0; i < kNPar; ++i)
        res.info.setCovDiagonal[i] = fk.set->cov(i, i);
      const Eigen::VectorXd cxx = fk.P.inverse().diagonal();
      for (size_t i = 0; i < kept.size(); ++i) {
        auto& si = res.surfaces[kept[i].surface];
        si.cxxU = cxx(2 * i);
        si.cxxV = cxx(2 * i + 1);
        const auto D = pl_.model->jacobian(t.p, kept[i].r);
        si.postU = kept[i].u + D.row(0).dot(bestD);
        si.postV = kept[i].v + D.row(1).dot(bestD);
      }
    }
    for (int s = 0; s < kNSurf; ++s)
      if (res.surfaces[s].flags & brgblflag::kCrossed)
        res.info.crossedPattern |= 1 << s;
    if (madeOnTheFly)
      res.info.status |= brgblstatus::kSetMadeOnTheFly;

    std::array<double, kNSurf> radii;
    for (int s = 0; s < kNSurf; ++s) {
      double r;
      radii[s] = crossing(s, res.fit, r) ? r : std::numeric_limits<double>::infinity();
    }
    std::sort(radii.begin(), radii.end());
    for (int i = 0; i < kNRadii; ++i)
      if (std::isfinite(radii[i]))
        res.info.radii[i] = radii[i];
    return res;
  }

}  // namespace smartpixels::brgbl
