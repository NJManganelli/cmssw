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

    int etaBin(double absEta) { return binIndex(absEta, 0.1, 26); }

    std::pair<double, double> residuals(int s, const Cluster& c, const Params& p, ArcLength arc) {
      const double u = c.r * wrapPhi(c.phi - phiAtR(c.r, p));
      const double v = isDisc(s) ? c.r - rAtZ(c.z, p, arc) : c.z - zAtR(c.r, p, arc);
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
        cell.w68 = {r.at("u").at(0).get<double>(),
                    r.at("u").at(1).get<double>(),
                    r.at("v").at(0).get<double>(),
                    r.at("v").at(1).get<double>()};
        const auto& sh = r.at("shape").at(target);
        cell.shape = {sh.at("u").at(0).get<double>(),
                      sh.at("u").at(1).get<double>(),
                      sh.at("v").at(0).get<double>(),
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
    const int eb = binIndex(absEta, 0.2, kNEtaBins);
    const int pb = pt < 3. ? 0 : (pt < 5. ? 1 : 2);
    return tab_[surface][std::min(nOuter, kNOuter - 1)][eb][pb];
  }

  Forest::Forest(const std::string& path, const std::string& text) : path_(path) {
    const auto j = nlohmann::json::parse(text);
    if (j.value("splitting_convention", "<=") != "<")
      throw cms::Exception("Configuration") << path << ": the forests are exported with splitting convention '<'";
    nFeatures_ = j.at("n_features").get<int>();
    used_.assign(nFeatures_, false);
    for (const auto& tree : j.at("trees"))
      for (const auto& t : tree)
        for (const auto& f : t.at("feature")) {
          const int k = f.get<int>();
          if (k >= nFeatures_)
            throw cms::Exception("Configuration") << path << ": a split on feature " << k << " of " << nFeatures_;
          if (k >= 0)
            used_[k] = true;
        }
    bdt_ = std::make_unique<const conifer::BDT<float, float, false>>(path);
  }

  Forest::~Forest() = default;

  double Forest::margin(const std::vector<float>& x) const {
    if (static_cast<int>(x.size()) != nFeatures_)
      throw cms::Exception("SmartPixelsBRGBL") << path_ << ": " << x.size() << " inputs for " << nFeatures_;
    for (int k = 0; k < nFeatures_; ++k)
      if (used_[k] && !std::isfinite(x[k]))
        throw cms::Exception("SmartPixelsBRGBL") << path_ << ": non-finite input " << k;
    return bdt_->decision_function(x).at(0);
  }

  namespace {
    // The words of the integer format must leave positive shifts and fit 64-bit sums of at most eight products.
    void checkFormats(const Constants& c) {
      const IntegerFormat& f = c.integer;
      auto refuse = [](const char* what) { throw cms::Exception("Configuration") << "integer format: " << what; };
      if (f.zShift < 1 || f.storedBits < 2 || f.intBits < 1 || f.fracBits < 1 || f.zBits < 1 || f.varianceBits < 1 ||
          f.chi2Bits < 1 || f.chi2Bits > 62)
        refuse("a width or shift out of range");
      if (f.intBits + f.fracBits + f.storedBits + 3 > 62 || f.intBits + f.fracBits + f.zBits + 3 > 62)
        refuse("the sums do not fit 64 bits");
      using W = MoveFormat;
      const auto e = [&](W::Word w) { return c.move.words[w].first; };
      if (e(W::kPhi0) - e(W::kMiddleRadius) - e(W::kRInv) < 1 ||
          e(W::kMoved) - e(W::kRadiusDifference) - e(W::kPhi0) < 1 ||
          e(W::kMoved) - e(W::kRadiusDifference) - e(W::kTanL) < 1)
        refuse("a shift of the other-ladder move is not positive");
      for (const auto& [exponent, bits] : c.move.words)
        if (bits < 2 || bits > 30)
          refuse("a word of the other-ladder move out of range");
    }
  }  // namespace

  Payload::Payload(const std::string& manifest) : files(manifest) {
    const std::string& manifestPath = files.manifestPath();
    const std::string& prefix = files.prefix();
    auto json = [&](const std::string& name) { return files.json(name); };
    auto forest = [&](const std::string& name) { return std::make_unique<Forest>(files.path(name), files.text(name)); };

    // A pre4 payload names its chain's rules; a payload without them is an earlier one, with the earlier rules.
    if (files.manifest().contains("arc_length"))
      throw cms::Exception("Configuration") << manifestPath << ": the arc length is read from chain_version";
    if (files.manifest().contains("chain_version")) {
      const auto& cv = files.manifest().at("chain_version");
      auto choice = [&](const std::string& key, const std::vector<std::string>& known) {
        const nlohmann::json none;
        const auto& v = cv.is_object() && cv.contains(key) ? cv.at(key) : none;
        if (!v.is_string() || std::find(known.begin(), known.end(), v.get<std::string>()) == known.end())
          throw cms::Exception("Configuration") << manifestPath << ": chain_version \"" << key << "\" is " << v.dump();
        return v.get<std::string>();
      };
      choice("chain version", {"pre4"});
      if (choice("arc_length", {"exact", "d0_free"}) == "exact")
        arcLength = ArcLength::kExact;
      if (choice("final_fit_reference", {"step1_d0", "ot"}) == "step1_d0")
        finalFitReference = FinalFitReference::kStep1D0;
      choice("narrowed_window_fit", {"drop_undefined_dense", "legacy"});
      // required of a detector scenario's payload; the chain implements AAAA's round lists only
      if (files.offSurfaces() || cv.contains("switched_off_window"))
        choice("switched_off_window", {"zero"});
      if (files.offSurfaces() || cv.contains("round_lists"))
        choice("round_lists", {"aaaa"});
    } else if (files.offSurfaces())
      throw cms::Exception("Configuration")
          << manifestPath << ": the payload of " << files.detectorScenario() << " names no chain_version";
    if (files.manifest().contains("angle_inputs")) {
      const auto& a = files.manifest().at("angle_inputs");
      if (a.at("form").get<std::string>().rfind("local", 0) != 0)
        throw cms::Exception("Configuration") << manifestPath << ": an angle form other than 'local'";
      angleForm = AngleForm::kLocal;
      keepAlpha = keepBeta = false;
      for (const auto& k : a.at("kept_slopes")) {
        const std::string n = k.get<std::string>();
        if (n.rfind("bending", 0) == 0)
          keepAlpha = true;
        else if (n.rfind("non-bending", 0) == 0)
          keepBeta = true;
        else
          throw cms::Exception("Configuration") << manifestPath << ": unknown kept slope '" << n << "'";
      }
    }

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
    constants.outerCheck = c.at("outer_check_threshold (strictly above)").get<double>();
    constants.dctClip = c.at("dct_clip").get<double>();
    if (c.value("set_pattern", "") != "four surfaces chosen by the clusters")
      throw cms::Exception("Configuration")
          << manifestPath
          << ": the payload's final-fit table is not that of the four surfaces chosen "
             "by the clusters (common_constants.json set_pattern)";
    const auto& ff = c.at("final_fit");
    IntegerFormat& f = constants.integer;
    f.storedBits = ff.at("stored_bits").get<int>();
    f.intBits = ff.at("difference_integer_bits").get<int>();
    f.fracBits = ff.at("difference_fraction_bits").get<int>();
    f.zShift = ff.at("z_shift").get<int>();
    f.zBits = ff.at("z_bits").get<int>();
    f.chi2Bits = ff.at("chi2_bits").get<int>();
    f.chi2FracBits = ff.at("chi2_fraction_bits").get<int>();
    f.varianceBits = ff.at("variance_bits").get<int>();
    const double price = ff.at("price").get<double>();
    constants.priceWord = std::llround(std::ldexp(price, f.chi2FracBits));
    if (std::ldexp(double(constants.priceWord), -f.chi2FracBits) != price)
      throw cms::Exception("Configuration") << "the price " << price << " is not a value of the chi2 word";
    const auto range = ff.at("output_range (d0, z0, 1/R, tanL)").get<std::array<double, 4>>();
    constants.outputRange = {{range[0], range[1], range[2], std::numeric_limits<double>::infinity(), range[3]}};
    constants.varianceUnit = ff.at("variance_unit (d0, z0, 1/R, phi0, tanL)").get<std::array<double, kNPar>>();
    const auto& mw = ff.at("move").at("words (last place exponent, bits)");
    const std::array<const char*, MoveFormat::kNWords> moveWords{{"radius difference",
                                                                  "middle radius",
                                                                  "phi0 correction",
                                                                  "1/R correction",
                                                                  "tan lambda correction",
                                                                  "moved amount"}};
    for (int w = 0; w < MoveFormat::kNWords; ++w)
      constants.move.words[w] = {mw.at(moveWords[w]).at(0).get<int>(), mw.at(moveWords[w]).at(1).get<int>()};
    checkFormats(constants);

    outerWindows = std::make_unique<OTWindowTable>(json("common_windows_outer99.json"), "0.99");
    innerWindows = std::make_unique<OTWindowTable>(json("common_windows_inner98.json"), "0.98");
    narrowedWindows = std::make_unique<NarrowedWindowTable>(json(prefix + "windows_narrowed.json"));
    for (int s : {kIL3, kIL4, kIL1, kIL2, kID1, kID2})
      rankers[s] = forest(prefix + "rank_" + kSurfaceName[s] + ".json");
    pairRanker = forest(prefix + "pair_ID3ID4.json");
    model = std::make_unique<Model>(json(prefix + "model.json"));
    if (model->hasWidth(Model::kDCot) != keepBeta || model->hasWidth(Model::kDPhi) != keepAlpha)
      throw cms::Exception("Configuration") << manifestPath << ": the model's angle widths are not the kept slopes'";
    if (model->nZ0Classes() != 8)
      throw cms::Exception("Configuration")
          << "the model has " << model->nZ0Classes() << " z0 classes; the address table has 8";
    finalTable = std::make_unique<FinalTable>(
        json(prefix + "final_entries.json"), json(prefix + "final_address.json"), constants.integer);
    step1Table = std::make_unique<Step1Table>(json(prefix + "step1_table.json"));
  }

  std::pair<double, double> predictedSlopes(const Cluster& c, const Params& p, ArcLength arc) {
    const double ph = dirPhiAtR(c.r, p, arc);
    const std::array<double, 3> t{{std::cos(ph), std::sin(ph), p[kTanL]}};
    auto dot = [&](const std::array<double, 3>& e) { return t[0] * e[0] + t[1] * e[1] + t[2] * e[2]; };
    const double tn = dot(c.ez);
    if (!(std::abs(tn) > 1e-12))
      return {std::numeric_limits<double>::quiet_NaN(), std::numeric_limits<double>::quiet_NaN()};
    return {dot(c.ex) / tn, dot(c.ey) / tn};
  }

  void ClusterStore::add(int surface, double z, Cluster c) {
    if (!std::isfinite(c.r) || !std::isfinite(c.phi) || !std::isfinite(c.z))
      return;
    if (!std::isfinite(c.dirPhi) || !std::isfinite(c.dirCotTheta))
      c.dirPhi = c.dirCotTheta = kNoDirection;
    lists_[slot(surface, z >= 0 ? 1 : -1)].push_back(c);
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
    t.finite = std::isfinite(pt) && pt > 0 &&
               std::all_of(p.begin(), p.end(), [](double x) { return std::isfinite(x); }) &&
               std::all_of(in.begin(), in.end(), [](float x) { return std::isfinite(x); });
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
        if (std::abs(zAtR(r, p, pl_.arcLength)) < k.halfZ[s])
          return k.barrelR[s];
      return std::nullopt;
    }
    const double r = rAtZ(zSide(p) * k.discZ[s - kID1], p, pl_.arcLength);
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
      auto it =
          std::lower_bound(list.begin(), list.end(), lo - off, [](const Cluster& c, double x) { return c.phi < x; });
      for (; it != list.end() && it->phi + off < hi; ++it) {
        const auto [u, v] = residuals(s, *it, ref, pl_.arcLength);
        if (std::abs(u) < wu && std::abs(v) < wv &&
            (pl_.arcLength == ArcLength::kD0Free || std::isfinite(sAtR(it->r, ref, pl_.arcLength))))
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
      if (pl_.angleForm == AngleForm::kLocal) {
        // each kept slope against the reference track's predicted slope; NaN for a slope not sent or removed
        const auto [pa, pb] = predictedSlopes(*c.c, ref, pl_.arcLength);
        c.dct = std::clamp(c.c->cotBeta - pb, -clip, clip);
        c.dph = c.c->cotAlpha - pa;
      } else {
        c.dct = std::clamp(c.c->dirCotTheta - ref[kTanL], -clip, clip);
        c.dph = wrapPhi(c.c->dirPhi - dirPhiAtR(c.c->r, ref, pl_.arcLength));
      }
      c.dist = std::hypot(c.u / su, c.v / sv);
      c.otU = c.c->r * wrapPhi(c.c->phi - phiAtR(c.c->r, ot));
      c.otDz = c.c->z - zAtR(c.c->r, ot, pl_.arcLength);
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

  Fit Chain::step1Fit(const OTTrack& t, const std::vector<Point>& pts) const {
    Fit f;
    int ladder = 0, pattern = 0;
    bool disc = false;
    for (const auto& q : pts) {
      pattern |= 1 << q.surface;
      if (isDisc(q.surface))
        disc = true;
      else
        ladder |= ladderBit(q.surface, q.r);
    }
    const double sg = t.eta < 0 ? -1. : 1.;
    const int code = ladder + (disc ? 16 * (pl_.model->z0Class(t.p[kZ0] * sg) + 1) : 0);
    f.set = pl_.step1Table->find(etaBin(std::abs(t.eta)), ptBin4(t.pt), code, pattern);
    if (!f.set)
      return f;
    Eigen::VectorXd x(2 * pts.size());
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

  void removeCoordinates(const Eigen::MatrixXd& K,
                         const Eigen::MatrixXd& P,
                         const Eigen::VectorXd& z,
                         const std::vector<int>& rows,
                         double& dchi2,
                         Vec5& dd) {
    dchi2 = 0;
    dd.setZero();
    const int n = rows.size();
    if (n == 0)
      return;
    Eigen::MatrixXd kr(kNPar, n), prr(n, n);
    Eigen::VectorXd zr(n);
    for (int a = 0; a < n; ++a) {
      kr.col(a) = K.col(rows[a]);
      zr(a) = z(rows[a]);
      for (int b = 0; b < n; ++b)
        prr(a, b) = P(rows[a], rows[b]);
    }
    const Eigen::VectorXd w = prr.ldlt().solve(zr);
    dchi2 = zr.dot(w);
    dd = kr * w;
  }

  uint8_t rangeClipped(const Params& fit, const std::array<double, kNPar>& range) {
    constexpr std::array<int, 4> kClipped{{kD0, kZ0, kRInv, kTanL}};
    uint8_t mask = 0;
    for (size_t b = 0; b < kClipped.size(); ++b)
      if (std::abs(fit[kClipped[b]]) >= range[kClipped[b]])
        mask |= 1 << b;
    return mask;
  }

  bool reaches(int surface, double r, double z, const Params& ot, ArcLength arc, double d0Step) {
    const double d0 = ot[kD0], rInv = ot[kRInv];
    const double arg = (d0 + rInv * (r * r + d0 * d0) / 2) / (r * (1 + rInv * d0));
    const bool arcReached =
        arc == ArcLength::kExact ? r >= std::abs(d0) + d0Step && 1 + rInv * d0 > 0 : std::abs(rInv * r / 2) <= 1;
    return std::abs(arg) <= 1 && arcReached && (!isDisc(surface) || std::isfinite(rAtZ(z, ot, arc)));
  }

  TrackResult Chain::run(const OTTrack& t, const ClusterStore& store) const {
    if (!t.finite)
      return passThrough(t);
    const Windows w1 = otWindows(t, store);
    const OuterStage outer = rankOuter(t, w1);
    const Projection p = project(t, outer);
    const Windows w5 = innerWindows(t, p, store);
    const Rankings inner = rankInner(t, p, w5);
    return result(t, w1, outer, p, w5, inner, finalFit(t, outer, p, inner));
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
      if (pl_.files.offSurfaces() >> s & 1)
        continue;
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
    for (int s : kOuter)
      if (const Candidate* c = out.kept[s].cluster;
          c && !(reaches(s, c->c->r, c->c->z, t.p, pl_.arcLength, pl_.model->jacobianStep(kD0)) &&
                 std::isfinite(c->otU) && std::isfinite(c->otDz))) {
        out.kept[s].cluster = nullptr;
        out.notReached[s] = true;
      }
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
          // a removed angle's member input is missing in every row, present member or not
          if (!pl_.keepBeta)
            x[x.size() - 4] = std::numeric_limits<float>::quiet_NaN();
          if (!pl_.keepAlpha)
            x[x.size() - 3] = std::numeric_limits<float>::quiet_NaN();
          x.push_back(w[s].count);
        }
        x.insert(x.end(), t.inputs.begin(), t.inputs.end());
        if (a && b) {
          const double dr = b->c->r - a->c->r, dz = b->c->z - a->c->z;
          const double drs = chordDr(dr);
          const double slopeRPhi = (b->u - a->u) / drs, cotChord = dz / drs;
          x.insert(x.end(), {float(b->u - a->u), float(b->v - a->v), float(slopeRPhi), float(cotChord - tl)});
          // the measured direction against the chord exists only in the global form
          if (pl_.angleForm == AngleForm::kLocal)
            x.insert(x.end(), 4, kMissing);
          else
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

  Projection Chain::project(const OTTrack& t, const OuterStage& outer) const {
    Projection p;
    std::vector<Point> pts;
    for (int s : kOuter)
      if (const Candidate* c = outer.kept[s].cluster; c && pts.size() < 2)
        pts.push_back({s, c->otU, c->otDz, c->c->r, c->c->z});
    if (!pts.empty()) {
      p.step1 = step1Fit(t, pts);
      if (!p.step1.set && pts.size() > 1) {
        pts.resize(1);
        p.step1 = step1Fit(t, pts);
        p.firstSurfaceOnly = p.step1.set != nullptr;
      }
      if (!p.step1.set) {
        p.invalidSetAvoided = true;
        pts.clear();
      }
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
      if (pl_.files.offSurfaces() >> s & 1)
        continue;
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
      Window& win = w[s];
      win = fetch(s, p.track, *rRef, t.p, wu, wv, wu, wv, store, 0, pl_.constants.innerSlots[s]);
      const auto end = std::remove_if(win.slots.begin(), win.slots.end(), [&](const Candidate& c) {
        return !(reaches(s, c.c->r, c.c->z, t.p, pl_.arcLength, pl_.model->jacobianStep(kD0)) && std::isfinite(c.otU) &&
                 std::isfinite(c.otDz));
      });
      win.notReached = end != win.slots.end();
      win.slots.erase(end, win.slots.end());
      for (size_t i = 0; i < win.slots.size(); ++i)
        win.slots[i].rank = i;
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

  void Chain::priorVariances(double absEta, double pt, BRGBLTrackInfo& info) const {
    const Constants& k = pl_.constants;
    const Mat5 prior = pl_.model->prior(absEta, pt);
    const double lim = std::ldexp(1., k.integer.varianceBits) - 1;
    for (int i = 0; i < kNPar; ++i)
      info.variance[i] = std::clamp(std::nearbyint(prior(i, i) / k.varianceUnit[i]), 1., lim) * k.varianceUnit[i];
  }

  // A track with a non-finite field keeps its parameters; its variances are the prior's at |eta| 0 and the lowest pT
  // bin edge, a fixed place.
  TrackResult Chain::passThrough(const OTTrack& t) const {
    TrackResult res;
    res.fit = t.p;
    res.projection = t.p;
    res.info.status = brgblstatus::kNonFiniteInput;
    priorVariances(0., 2., res.info);
    return res;
  }

  const Candidate* Chain::top(int s, const OuterStage& outer, const Rankings& inner) const {
    return isOuter(s) ? outer.kept[s].cluster : innerTop(inner[s]);
  }

  // The pairs are the surfaces of the fit that have a cluster, in surface order; a combination's leave-out options
  // index into them, and a surface of the entry without a cluster joins the left-out group at no price.
  FinalFit Chain::finalFit(const OTTrack& t, const OuterStage& outer, const Projection& p, const Rankings& inner) const {
    const Constants& k = pl_.constants;
    const FinalTable& table = *pl_.finalTable;
    FinalFit f;
    f.chi2.fill(k.integer.chi2Max());
    f.cost.fill(std::numeric_limits<int64_t>::max());
    f.option.fill(-1);
    for (const auto& surfaces : {kOuter, kInner}) {
      int n = 0;
      for (int s : surfaces)
        if (top(s, outer, inner) && n < 2) {
          f.chosenPattern |= 1 << s;
          ++n;
        }
    }
    if (!f.chosenPattern)
      return f;
    const bool step1Reference = pl_.finalFitReference == FinalFitReference::kStep1D0;
    if (step1Reference)
      f.arcTerm = t.p[kTanL] * (t.p[kD0] * t.p[kD0] - p.track[kD0] * p.track[kD0]) / 2.;
    const double sg = t.eta < 0 ? -1. : 1.;
    f.address =
        table.address(etaBin(std::abs(t.eta)), ptBin4(t.pt), pl_.model->z0Class(t.p[kZ0] * sg), f.chosenPattern);
    f.fitSurfaces = f.chosenPattern & f.address.pattern;
    std::array<int, kNSurf> pairIndex{};
    std::vector<int> outerPair, innerPair;
    int ladder = 0;
    for (int s = 0; s < kNSurf; ++s)
      if (f.fitSurfaces >> s & 1) {
        auto& pair = isOuter(s) ? outerPair : innerPair;
        pairIndex[s] = pair.size();
        pair.push_back(s);
        if (!isDisc(s))
          ladder |= ladderBit(s, top(s, outer, inner)->c->r);
      }
    f.entry = table.entryNumber(f.address, ladder);
    const Entry& e = table.entry(f.entry);
    const int ns = e.surfaces.size();
    constexpr std::array<std::array<int, 2>, 3> kOuterOptions{{{{0, 0}}, {{0, 2}}, {{2, 0}}}};
    auto option = [&](int c, int s) {
      return isOuter(s) ? kOuterOptions[c / 9][pairIndex[s]] : std::array<int, 2>{{c % 9 / 3, c % 3}}[pairIndex[s]];
    };
    std::array<std::pair<double, double>, kNSurf> move{};
    std::array<bool, kNSurf> otherLadder{}, moveSaturated{};
    std::array<Vec5, kNCombinations> d;
    std::array<int, kNCombinations> group{};
    std::vector<double> x(2 * ns);
    for (int c = 0; c < kNCombinations; ++c) {
      if (c == 1) {
        const Vec5 direction = f.chi2[0] < k.integer.chi2Max() ? d[0] : Vec5::Zero();
        for (int s : innerPair) {
          const Candidate *a = top(s, outer, inner), *b = inner[s].second;
          if (isDisc(s) || !b || ladderBit(s, a->c->r) == ladderBit(s, b->c->r))
            continue;
          otherLadder[s] = true;
          const double rEntry = pl_.model->ladderMedianRadius(s, ladderBit(s, a->c->r) ? 1 : 0);
          bool saturated = false;
          move[s] = moveDifferences(b->c->r, rEntry, direction, k.move, saturated);
          moveSaturated[s] = saturated;
        }
      }
      int skips = 0;
      for (int j = 0; j < ns; ++j) {
        const int s = e.surfaces[j];
        x[2 * j] = x[2 * j + 1] = 0;
        if (!(f.fitSurfaces >> s & 1)) {
          group[c] |= 1 << j;
          continue;
        }
        if (option(c, s) == 2) {
          group[c] |= 1 << j;
          ++skips;
          continue;
        }
        const bool second = option(c, s) == 1 && inner[s].second;
        const Candidate* cl = second ? inner[s].second : top(s, outer, inner);
        x[2 * j] = cl->otU + (second ? move[s].first : 0.);
        const double v = step1Reference ? cl->otDz - f.arcTerm / cl->c->r : cl->otDz;
        x[2 * j + 1] = v + (second ? move[s].second : 0.);
      }
      IntegerFit r;
      if (group[c] != (1 << ns) - 1)
        r = integerFit(e, group[c], x, t.eta < 0, k.integer);
      f.skips[c] = skips;
      f.chi2[c] = r.chi2;
      f.atMaximumCost[c] = r.atMaximumCost();
      f.cost[c] = r.chi2 + k.priceWord * skips;
      d[c] = r.d;
      if (f.best < 0 || f.cost[c] < f.cost[f.best])
        f.best = c;
    }
    f.correction = d[f.best];
    f.group = group[f.best];
    f.skipsByChoice = f.skips[f.best];
    for (int s = 0; s < kNSurf; ++s)
      if (f.fitSurfaces >> s & 1) {
        f.option[s] = option(f.best, s) == 1 && !inner[s].second ? 0 : option(f.best, s);
        if (otherLadder[s] && f.option[s] == 1) {
          f.moved[s] = true;
          f.moveSaturated |= moveSaturated[s];
        }
      }
    return f;
  }

  TrackResult Chain::result(const OTTrack& t,
                            const Windows& w1,
                            const OuterStage& outer,
                            const Projection& p,
                            const Windows& w5,
                            const Rankings& inner,
                            const FinalFit& f) const {
    const Constants& k = pl_.constants;
    const double absEta = std::abs(t.eta);
    TrackResult res;
    auto& info = res.info;
    info.pairType = outer.pairType;
    info.pairScore = outer.pairScore;
    info.nOuterStep1 = p.nOuter;
    info.chi2Step1 = p.chi2Step1;
    info.nOuterProjection = p.nProjection;
    info.chi2Projection = p.chi2;
    if (p.checkFired)
      info.status |= brgblstatus::kOuterCheckFired;
    if (p.firstSurfaceOnly)
      info.status |= brgblstatus::kStep1FirstSurfaceOnly;
    for (int i = 0; i < kNPar; ++i)
      info.stepCorrection[i] = p.correction(i);
    res.projection = p.track;
    info.keptCombination = f.best;
    info.skipsByChoice = f.best >= 0 ? f.skipsByChoice : 0;
    if (p.invalidSetAvoided || f.best < 0)
      info.status |= brgblstatus::kInvalidSetAvoided;
    if (f.best >= 0 && f.atMaximumCost[f.best])
      info.status |= brgblstatus::kMaximumCost;
    if (f.moveSaturated)
      info.status |= brgblstatus::kMoveSaturated;
    if (f.entry >= 0) {
      const Entry& e = pl_.finalTable->entry(f.entry);
      info.entryNumber = f.entry;
      info.entryPattern = e.pattern;
      info.entryEtaBin = e.etaBin;
      info.entryPtBin = e.ptBin;
      info.entryZ0Class = e.z0ClassPlusOne - 1;
      info.entryLadder = e.ladder;
      info.addressRule = f.address.rule;
    }
    for (int i = 0; i < kNPar; ++i) {
      const double v = t.p[i] + f.correction(i);
      res.fit[i] = std::clamp(v, -k.outputRange[i], k.outputRange[i]);
      if (res.fit[i] != v)
        info.status |= brgblstatus::kOutputSaturated;
    }
    info.rangeClipped = rangeClipped(res.fit, k.outputRange);
    Vec5 shift;
    for (int i = 0; i < kNPar; ++i)
      shift(i) = res.fit[i] - t.p[i];

    const Entry* entry = f.best >= 0 ? &pl_.finalTable->entry(f.entry) : nullptr;
    for (int s = 0; s < kNSurf; ++s) {
      const Window& win = isOuter(s) ? w1[s] : w5[s];
      auto& si = res.surfaces[s];
      si.windowCount = win.count;
      if (win.crossed)
        si.flags |= brgblflag::kCrossed;
      if (win.readExceeded) {
        si.flags |= brgblflag::kReadWidthExceeded;
        info.status |= brgblstatus::kAnyReadWidthExceeded;
      }
      if (win.crossed && win.count > (isOuter(s) ? k.keepNearest[s] : k.innerSlots[s])) {
        si.flags |= brgblflag::kWindowOverSlots;
        info.status |= brgblstatus::kAnyWindowOverSlots;
      }
      if (isOuter(s) ? outer.notReached[s] : win.notReached) {
        si.flags |= brgblflag::kNotReached;
        info.status |= brgblstatus::kClusterNotReached;
      }
      si.scoreTop = isOuter(s) ? outer.kept[s].score : inner[s].bestScore;
      si.scoreSecond = isOuter(s) ? outer.kept[s].second : inner[s].secondScore;

      const Candidate* c = top(s, outer, inner);
      if (!c)
        continue;
      const bool inFitSurfaces = f.fitSurfaces >> s & 1;
      if (inFitSurfaces) {
        if (f.option[s] == 2) {
          si.flags |= brgblflag::kLeftEmptyByPrice;
          continue;
        }
        if (f.option[s] == 1) {
          c = inner[s].second;
          si.choice = brgblchoice::kSecond;
        } else
          si.choice = brgblchoice::kTop;
        si.flags |= brgblflag::kUsed | brgblflag::kInFit;
        if (f.moved[s])
          si.flags |= brgblflag::kMoved;
        const int j = std::find(entry->surfaces.begin(), entry->surfaces.end(), s) - entry->surfaces.begin();
        si.cxxU = entry->cxx[2 * j];
        si.cxxV = entry->cxx[2 * j + 1];
        info.fitPattern |= 1 << s;
        if (!isDisc(s))
          info.fitLadder |= ladderBit(s, c->c->r);
      } else {
        si.choice = brgblchoice::kTop;
        si.flags |= brgblflag::kUsed;
        si.cxxU = std::pow(pl_.model->sigma(s, absEta, 0), 2);
        si.cxxV = std::pow(pl_.model->sigma(s, absEta, 1), 2);
      }
      info.attachedPattern |= 1 << s;
      si.clusterIndex = c->c->index;
      // a cluster of the kept combination carries the z difference the fit used
      const double v = inFitSurfaces && pl_.finalFitReference == FinalFitReference::kStep1D0
                           ? c->otDz - f.arcTerm / c->c->r
                           : c->otDz;
      si.u = c->otU;
      si.v = v;
      si.r = c->c->r;
      si.z = c->c->z;
      const Params& ref = isOuter(s) ? t.p : p.track;
      const bool kept = pl_.arcLength == ArcLength::kExact && !std::isfinite(sAtR(c->c->r, res.fit, pl_.arcLength));
      if (kept)
        info.rereferenceKept |= 1 << s;
      if (pl_.angleForm == AngleForm::kLocal) {
        // re-referenced to the fitted track in the module frame: + pred(ref) - pred(fit), per slope
        si.dCotTheta = c->dct;
        si.dPhi = c->dph;
        if (!kept) {
          const auto [paRef, pbRef] = predictedSlopes(*c->c, ref, pl_.arcLength);
          const auto [paFit, pbFit] = predictedSlopes(*c->c, res.fit, pl_.arcLength);
          si.dCotTheta = c->dct + pbRef - pbFit;
          si.dPhi = c->dph + paRef - paFit;
        }
      } else {
        si.dCotTheta = c->dct + ref[kTanL] - res.fit[kTanL];
        si.dPhi =
            kept
                ? wrapPhi(c->dph)
                : wrapPhi(c->dph + dirPhiAtR(c->c->r, ref, pl_.arcLength) - dirPhiAtR(c->c->r, res.fit, pl_.arcLength));
      }
      const auto D = pl_.model->jacobian(t.p, c->c->r, pl_.arcLength);
      si.postU = c->otU + D.row(0).dot(shift);
      si.postV = v + D.row(1).dot(shift);
    }
    for (int s = 0; s < kNSurf; ++s)
      info.nCoordinates += 2 * (info.fitPattern >> s & 1);
    if (f.best >= 0)
      info.chi2 = std::ldexp(double(f.chi2[f.best]), -k.integer.chi2FracBits);
    if (info.fitPattern) {
      info.status |= brgblstatus::kFitPerformed;
      for (int i = 0; i < kNPar; ++i)
        info.variance[i] = double(entry->fits[f.group].variance[i]) * k.varianceUnit[i];
    } else
      priorVariances(absEta, t.pt, info);
    info.crossedPattern = crossedPattern(w1, w5);

    std::array<double, kNSurf> radii;
    for (int s = 0; s < kNSurf; ++s)
      radii[s] = crossing(s, res.fit).value_or(std::numeric_limits<double>::infinity());
    std::sort(radii.begin(), radii.end());
    for (int i = 0; i < kNRadii; ++i)
      if (std::isfinite(radii[i]))
        info.radii[i] = radii[i];
    return res;
  }

}  // namespace smartpixels::brgbl
