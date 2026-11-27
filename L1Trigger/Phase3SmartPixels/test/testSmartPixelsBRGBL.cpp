#include "catch2/catch_all.hpp"
#include "FWCore/ParameterSet/interface/FileInPath.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBL.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLTrackMVA.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLWord.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>

using namespace smartpixels::brgbl;

namespace {
  const std::string kManifest = "L1Trigger/Phase3SmartPixels/data/brgbl_v1/manifest.json";

  const Payload& payload() {
    static const Payload p(kManifest);
    return p;
  }

  double maxAbs(const Eigen::MatrixXd& m) { return m.cwiseAbs().maxCoeff(); }

  std::vector<int> slotClusters(const Window& w) {
    std::vector<int> out;
    for (const auto& c : w.slots)
      out.push_back(c.c->index);
    return out;
  }

  Eigen::MatrixXd upper(const std::vector<double>& u, int m) {
    Eigen::MatrixXd out(m, m);
    size_t k = 0;
    for (int a = 0; a < m; ++a)
      for (int b = a; b < m; ++b)
        out(a, b) = out(b, a) = u.at(k++);
    return out;
  }
}  // namespace

TEST_CASE("brgbl helix", "[brgbl]") {
  const Params p{0.012, -1.3, 0.0025, 2.9, 1.7};
  CHECK(phiAtR(2.85, p) == Catch::Approx(2.892227065440718).epsilon(1e-12));
  CHECK(zAtR(10.33, p) == Catch::Approx(16.261488035314095).epsilon(1e-12));
  CHECK(dirPhiAtR(10.33, p) == Catch::Approx(2.874174282301009).epsilon(1e-12));
  CHECK(rAtZ(25.65, p) == Catch::Approx(15.85190367243873).epsilon(1e-12));
  CHECK(rAtZ(41.57, p) == Catch::Approx(25.21347105502164).epsilon(1e-12));
  CHECK(std::isnan(rAtZ(-25.65, p)));
  CHECK(wrapPhi(3.5) == Catch::Approx(-2.7831853071795862).epsilon(1e-14));
  CHECK(wrapPhi(M_PI) == Catch::Approx(-M_PI).epsilon(1e-14));
}

TEST_CASE("brgbl removal by subtraction equals the fit without the coordinates", "[brgbl]") {
  Eigen::MatrixXd A(6, 6);
  A << 4, 1, 0.5, 0.2, 0.1, 0, 1, 3, 0.3, 0.1, 0, 0.2, 0.5, 0.3, 5, 1, 0.4, 0.1, 0.2, 0.1, 1, 2, 0.3, 0.2, 0.1, 0, 0.4,
      0.3, 3, 0.5, 0, 0.2, 0.1, 0.2, 0.5, 2;
  Eigen::MatrixXd cpx(kNPar, 6);
  for (int i = 0; i < kNPar; ++i)
    for (int j = 0; j < 6; ++j)
      cpx(i, j) = 0.1 * (i + 1) - 0.05 * j;
  Eigen::VectorXd x(6);
  x << 0.3, -0.2, 0.5, 0.1, -0.4, 0.25;
  const Eigen::MatrixXd P = A.inverse(), K = cpx * P;
  double dchi;
  Vec5 dd;
  removeCoordinates(K, P, P * x, {2, 3}, dchi, dd);
  const std::vector<int> keep{0, 1, 4, 5};
  Eigen::MatrixXd Ar(4, 4), cr(kNPar, 4);
  Eigen::VectorXd xr(4);
  for (int a = 0; a < 4; ++a) {
    xr(a) = x(keep[a]);
    cr.col(a) = cpx.col(keep[a]);
    for (int b = 0; b < 4; ++b)
      Ar(a, b) = A(keep[a], keep[b]);
  }
  const Eigen::MatrixXd Pr = Ar.inverse();
  CHECK(x.dot(P * x) - dchi == Catch::Approx(xr.dot(Pr * xr)).epsilon(1e-10));
  const Vec5 dr = cr * Pr * xr;
  for (int i = 0; i < kNPar; ++i)
    CHECK((K * x - dd)(i) == Catch::Approx(dr(i)).margin(1e-12));
}

TEST_CASE("brgbl coefficient model against the Python sets", "[brgbl]") {
  const Payload& pl = payload();
  CHECK(pl.finalTable->size() == 38766);
  CHECK(pl.step1Table->size() == 1488);
  const std::string refPath =
      edm::FileInPath("L1Trigger/Phase3SmartPixels/data/brgbl_v1/AAAA_notruncfloat_both-angles_coef_model_reference.json")
          .fullPath();
  std::ifstream in(refPath);
  const auto ref = nlohmann::json::parse(in);
  for (const char* kind : {"final", "step1"}) {
    const bool withCov = std::string(kind) == "final";
    double worst = 0;
    for (const auto& r : ref.at(kind)) {
      const SetKey key = SetKey::fromCode(
          r.at("eta_bin").get<int>(), r.at("code").get<int>(), r.at("pt_bin").get<int>(), r.at("pattern").get<int>());
      const int m = r.at("m").get<int>();
      const CoefSet got = pl.model->make(key, withCov);
      const auto k = r.at("K").get<std::vector<double>>();
      const Eigen::MatrixXd K =
          Eigen::Map<const Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>>(k.data(), kNPar, m);
      const Eigen::MatrixXd P = upper(r.at("P").get<std::vector<double>>(), m);
      REQUIRE(got.K.cols() == m);
      worst = std::max(worst, maxAbs(got.K - K) / maxAbs(K));
      worst = std::max(worst, maxAbs(got.P - P) / maxAbs(P));
      if (withCov) {
        const Eigen::MatrixXd C = upper(r.at("cov").get<std::vector<double>>(), kNPar);
        for (int i = 0; i < kNPar; ++i)
          worst = std::max(worst, std::abs(got.cov(i, i) - C(i, i)) / std::abs(C(i, i)));
      }
    }
    INFO(kind << " sets: largest relative difference " << worst);
    CHECK(worst < 1e-6);
  }
}

TEST_CASE("brgbl coefficient table: a key outside the reachable list is made once per track", "[brgbl]") {
  const Payload& pl = payload();
  MadeSets made;
  const SetKey odd{25, 15, 7, 3, 0xff};
  CHECK(odd.code() == 15 + 16 * 8);
  CHECK(SetKey::fromCode(25, 15 + 16 * 8, 3, 0xff).packed() == odd.packed());
  CHECK(!pl.finalTable->find(odd));
  std::shared_ptr<const CoefSet> s;
  REQUIRE_NOTHROW(s = made.get(*pl.finalTable, odd));
  CHECK(!s->number);
  CHECK(s->K.cols() == 16);
  CHECK(made.get(*pl.finalTable, odd) == s);
  CHECK(made.get(*pl.step1Table, odd) != s);
  const SetKey known{0, 0, std::nullopt, 0, 1};
  REQUIRE(pl.finalTable->find(known));
  CHECK(pl.finalTable->find(known)->number.has_value());
  CHECK(made.get(*pl.finalTable, known) == pl.finalTable->find(known));
}

TEST_CASE("brgbl z0 class edges and crossings", "[brgbl]") {
  const Payload& pl = payload();
  CHECK(pl.model->z0Class(-1e3) == 0);
  CHECK(pl.model->z0Class(-0.0732421875) == 4);
  CHECK(pl.model->z0Class(-0.0732421875 - 1e-9) == 3);
  CHECK(pl.model->z0Class(1e3) == 7);
  const Chain chain(pl, true);
  Params p{0., 0., 0., 0., 0.};
  const double s1 = sAtR(3.3035, 0.);
  p[kZ0] = 19.93 - 0.1 * s1;
  p[kTanL] = 0.1;
  CHECK(chain.crossing(0, p).has_value());
  p[kZ0] = 19.95 - 0.1 * sAtR(2.7778, 0.);
  CHECK(!chain.crossing(0, p).has_value());
  p = Params{0., 0., 0., 0., 25.65 / 3.01};
  REQUIRE(chain.crossing(4, p).has_value());
  CHECK(*chain.crossing(4, p) == Catch::Approx(3.01).epsilon(1e-9));
  p[kTanL] = 25.65 / 2.99;
  CHECK(!chain.crossing(4, p).has_value());
  p[kTanL] = -25.65 / 16.49;
  CHECK(chain.crossing(4, p).has_value());
  p[kTanL] = -25.65 / 16.51;
  CHECK(!chain.crossing(4, p).has_value());
}

TEST_CASE("brgbl chain: the window wraps at +-pi", "[brgbl]") {
  const Payload& pl = payload();
  const Chain chain(pl, true);
  OTTrack t;
  t.p = {0., 0., 1e-4, M_PI - 0.0006, 0.};
  t.pt = 0.0114257 / 1e-4;
  t.eta = 0.;
  ClusterStore store;
  const double r = 10.33, phiRef = phiAtR(r, t.p);
  store.add(2, 0., Cluster{r, phiRef + 0.0002, 0., 0., 0., 0});
  store.add(2, 0., Cluster{r, -M_PI + 0.00005, 0., 0., 0., 1});
  store.add(2, 0., Cluster{r, 0.5, 0., 0., 0., 2});
  store.finalize();
  const Windows w = chain.otWindows(t, store);
  CHECK(w[2].count == 2);
  CHECK(slotClusters(w[2]) == std::vector<int>{0, 1});
}

TEST_CASE("brgbl chain: a disc window reads only the track's side", "[brgbl]") {
  const Payload& pl = payload();
  const Chain chain(pl, true);
  OTTrack t;
  t.p = {0., 0., 1e-4, 0.3, 2.};
  t.pt = 0.0114257 / 1e-4;
  t.eta = std::asinh(2.);
  const double r = rAtZ(25.65, t.p), phi = phiAtR(r, t.p);
  ClusterStore store;
  store.add(4, -25.65, Cluster{r, phi, -25.65, 0., 0., 0});
  store.add(4, 25.65, Cluster{r, phi, 25.65, 0., 0., 1});
  store.finalize();
  CHECK(slotClusters(chain.otWindows(t, store)[4]) == std::vector<int>{1});
}

TEST_CASE("brgbl manifest refusals", "[brgbl]") {
  const std::filesystem::path src = std::filesystem::path(edm::FileInPath(kManifest).fullPath()).parent_path();
  const std::filesystem::path tmp = std::filesystem::temp_directory_path() / "brgbl_manifest_test";
  std::filesystem::remove_all(tmp);
  std::filesystem::create_directories(tmp);
  for (const auto& e : std::filesystem::directory_iterator(src))
    if (e.path().filename() != "manifest.json")
      std::filesystem::create_symlink(e.path(), tmp / e.path().filename());
  std::ifstream in(src / "manifest.json");
  auto man = nlohmann::json::parse(in);
  auto write = [&](const nlohmann::json& j) { std::ofstream(tmp / "manifest.json") << j.dump(); };
  auto wrong = man;
  wrong["files"]["common_constants.json"]["md5"] = "00000000000000000000000000000000";
  write(wrong);
  CHECK_THROWS(Payload((tmp / "manifest.json").string()));
  std::filesystem::remove(tmp / "common_constants.json");
  write(man);
  CHECK_THROWS(Payload((tmp / "manifest.json").string()));
  std::filesystem::remove_all(tmp);
}

TEST_CASE("brgbl track MVAs: Mitchell's log2 and the encoders", "[brgbl]") {
  using namespace smartpixels::brgbl::mva;
  CHECK(log2Mitchell(8.) == 3.);
  CHECK(log2Mitchell(12.) == 3.5);
  CHECK(log2Mitchell(0.75) == -0.5);
  const auto e = encoders(nlohmann::json::parse(
      R"([{"name":"a","kind":"lin","eps":1,"c":0.5,"k":1,"I":3,"frac":5},
          {"name":"b","kind":"log1p","eps":2,"c":0,"k":0,"I":4,"frac":4},
          {"name":"c","kind":"slog1p","eps":1,"c":0,"k":0,"I":4,"frac":4}])"));
  CHECK(e[0].encode(1.5) == 2.);
  CHECK(e[0].encode(100.) == 4.);
  CHECK(e[0].encode(-1e9) == 0.);
  CHECK(e[1].encode(6.) == 2.);
  CHECK(e[2].encode(-3.) == -2.);
}

TEST_CASE("brgbl track MVAs: the fixed-point layer rounds half to even and saturates", "[brgbl]") {
  using namespace smartpixels::brgbl::mva;
  const Network net(nlohmann::json::parse(
      R"({"q":8,"rounding":"half_to_even","inputs":[{"name":"x","kind":"lin","eps":1,"c":0,"k":0,"I":8,"frac":1},
                          {"name":"y","kind":"lin","eps":1,"c":0,"k":0,"I":8,"frac":1}],
          "layers":{"h":{"W_int":[[1,0],[64,64]],"w_frac":[0,0],"b":[0.0,0.0],"act_frac":0},
                    "o":{"W_int":[[1,1]],"w_frac":[0,0],"b":[0.25],"act_frac":null}}})"));
  const Fixed x = net.quantizeInputs({0.25, 0.75});
  CHECK(x.code == std::vector<int64_t>{0, 2});
  const Fixed h = net.activate(net.layer("h"), net.quantizeInputs({2.5, 1.5}));
  CHECK(h.code[0] == 2);
  CHECK(h.code[1] == 255);
  const auto o = net.linear(net.layer("o"), net.quantizeInputs({1.0, 0.5}));
  CHECK_THROWS(net.layer("p"));
  CHECK_THROWS(Network(nlohmann::json::parse(R"({"q":8,"inputs":[],"layers":{}})")));
  CHECK_THROWS(Network(nlohmann::json::parse(R"({"q":8,"rounding":"half_up","inputs":[],"layers":{}})")));
  for (const auto& [v, r] : std::vector<std::pair<double, int64_t>>{
           {0.5, 0}, {1.5, 2}, {2.5, 2}, {2.4999, 2}, {2.5001, 3}, {-0.5, 0}, {-1.5, -2}, {-2.5, -2}, {-2.6, -3}})
    CHECK(roundHalfEven(v) == r);
  CHECK(o[0] == 1.5);
}

TEST_CASE("brgbl output word: pack and decode at the field ends", "[brgbl]") {
  using namespace smartpixels::brgbl::mva;
  const auto layout = nlohmann::json::parse(
      R"({"fields":[{"name":"valid","bits":1,"kind":"flag"},
                    {"name":"z0","bits":16,"kind":"signed","range":20.47},
                    {"name":"clean","bits":6,"kind":"range","range_from":"clean"},
                    {"name":"chi2","bits":4,"kind":"bins","edges":[0,1,2,4]},
                    {"name":"setNumber","bits":15,"kind":"set"},
                    {"name":"reserved","bits":3,"kind":"zero"}]})");
  const std::map<std::string, std::array<double, 2>> ranges{{"clean", {{-4.0, 8.0}}}};
  const Word w(layout, ranges, 16);
  const int fValid = w.field("valid"), fZ0 = w.field("z0"), fClean = w.field("clean"), fChi2 = w.field("chi2"),
            fSet = w.field("setNumber"), fReserved = w.field("reserved");
  auto roundTrip = [&](double valid, double z0, double clean, double chi2, int64_t set) {
    std::vector<int64_t> c(w.fields().size(), 0);
    c[fValid] = w.encode(fValid, valid);
    c[fZ0] = w.encode(fZ0, z0);
    c[fClean] = w.encode(fClean, clean);
    c[fChi2] = w.encode(fChi2, chi2);
    c[fSet] = set;
    return w.unpack(w.pack(c));
  };
  CHECK(w.fields().back().bits == 192 - 1 - 16 - 6 - 4 - 16);
  const double lsb = 2 * 20.47 / 65536;
  for (double z0 : {-20.47, -1.0, 0.0, 20.47 - lsb, 30.0}) {
    const auto codes = roundTrip(1, z0, 7.99, 3, w.noSetCode());
    CHECK(codes[fValid] == 1);
    CHECK(w.decode(fZ0, codes[fZ0]) == Catch::Approx(std::clamp(z0, -20.47, 20.47 - lsb)).margin(lsb / 2 + 1e-12));
    CHECK(codes[fClean] == 63);
    CHECK(codes[fChi2] == 2);
    CHECK(codes[fSet] == 65535);
    CHECK(codes[fReserved] == 0);
  }
  CHECK(roundTrip(0, 0, -10, -1, w.setNumberCode(0))[fClean] == 0);
  CHECK(w.noSetCode() == 65535);
  CHECK(w.outOfRangeCode() == 65534);
  CHECK(w.setNumberCode(0) == 0);
  CHECK(w.setNumberCode(65533) == 65533);
  CHECK(w.setNumberCode(65534) == 65534);
  CHECK(w.setNumberCode(70000) == 65534);
  CHECK(w.setNumberCode(-1) == 65534);
  CHECK(roundTrip(1, 0, 0, 0, w.setNumberCode(70000))[fSet] == 65534);
  CHECK_THROWS(Word(layout, ranges, 0));
  const Word layoutOnly(layout, 16);
  CHECK(layoutOnly.unpack(w.pack(std::vector<int64_t>(w.fields().size(), 1))) ==
        w.unpack(w.pack(std::vector<int64_t>(w.fields().size(), 1))));
}

namespace {
  void addDiscClusters(ClusterStore& store, int surface, double z, const Params& p, int first) {
    const double r = rAtZ(z, p), phi = phiAtR(r, p);
    for (int k = 0; k < 4; ++k)
      store.add(surface, z, Cluster{r, phi + (k + 1) * 1e-4 / r, z, phi, p[kTanL], first + k});
  }
}  // namespace

TEST_CASE("brgbl chain: the disc pair ranker's rows, member codes and order", "[brgbl]") {
  const Payload& pl = payload();
  const Chain chain(pl, true);
  OTTrack t;
  t.p = {0., 0., 1e-4, 0.4, 4.};
  t.pt = 0.0114257 / 1e-4;
  t.eta = std::asinh(4.);
  ClusterStore store;
  addDiscClusters(store, 6, 41.57, t.p, 0);
  addDiscClusters(store, 7, 52.97, t.p, 10);
  store.finalize();
  const Windows w = chain.otWindows(t, store);
  const OuterStage outer = chain.rankOuter(t, w);
  CHECK(outer.pairType == 1);
  CHECK(slotClusters(w[6]) == std::vector<int>{0, 1, 2, 3});
  CHECK(slotClusters(w[7]) == std::vector<int>{10, 11, 12, 13});
  REQUIRE(outer.pairs.size() == 24);
  CHECK(outer.pairs[0].members == std::array<int, 2>{{kPairNone, 0}});
  CHECK(outer.pairs[3].members == std::array<int, 2>{{kPairNone, 3}});
  CHECK(outer.pairs[4].members == std::array<int, 2>{{0, kPairNone}});
  CHECK(outer.pairs[5].members == std::array<int, 2>{{0, 0}});
  CHECK(outer.pairs[23].members == std::array<int, 2>{{3, 3}});

  t.p[kTanL] = 3.;
  t.eta = std::asinh(3.);
  ClusterStore one;
  addDiscClusters(one, 6, 41.57, t.p, 0);
  one.finalize();
  const OuterStage single = chain.rankOuter(t, chain.otWindows(t, one));
  REQUIRE(single.pairs.size() == 4);
  for (int k = 0; k < 4; ++k)
    CHECK(single.pairs[k].members == std::array<int, 2>{{k, kPairNotCrossed}});
}

TEST_CASE("brgbl chain: a track without clusters keeps the OT parameters", "[brgbl]") {
  const Payload& pl = payload();
  const Chain chain(pl, true);
  OTTrack t;
  t.p = {0.01, 2., 3e-3, -2.5, 0.7};
  t.pt = 0.0114257 / 3e-3;
  t.eta = std::asinh(0.7);
  ClusterStore store;
  store.finalize();
  MadeSets made;
  const Windows w1 = chain.otWindows(t, store);
  const OuterStage outer = chain.rankOuter(t, w1);
  const Projection p = chain.project(t, outer, made);
  const Windows w5 = chain.innerWindows(t, p, store);
  const Rankings inner = chain.rankInner(t, p, w5);
  const Combinations cb = chain.combine(t, outer, inner, made);
  const TrackResult res = chain.result(t, w1, outer, p, w5, inner, cb, made);
  CHECK(!res.fitPerformed);
  CHECK(res.fit == t.p);
  CHECK(res.info.keptCombination == 0);
  CHECK(res.info.chi2 == -999.f);
  CHECK(res.info.chi2Step1 == -1.f);
  CHECK(res.info.setNumber == -1);
  for (int k = 0; k < kNCombinations; ++k)
    CHECK(cb.cost[k] == 0.);
  CHECK(chain.run(t, store).fit == t.p);
}

TEST_CASE("brgbl coefficient sets: an invalid set is found and avoided", "[brgbl]") {
  const Payload& pl = payload();
  const SetKey bad = SetKey::fromCode(10, 128, 0, 64);
  MadeSets made;
  CHECK(!made.get(*pl.finalTable, bad)->valid);
  CHECK(made.get(*pl.step1Table, bad)->valid);
  if (pl.finalTable->find(bad))
    CHECK(std::any_of(pl.finalTable->invalidKeys().begin(), pl.finalTable->invalidKeys().end(), [&](const SetKey& k) {
      return k.packed() == bad.packed();
    }));

  const Chain chain(pl, true);
  OTTrack t;
  t.p = {0., 6., 0.0114257 / 2.5, 0.3, std::sinh(1.05)};
  t.pt = 2.5;
  t.eta = 1.05;
  const Cluster cluster{20., 0.3, 41.57, 0.3, t.p[kTanL], 7};
  Windows w1{};
  w1[kID3].crossed = true;
  w1[kID3].count = 1;
  w1[kID3].slots.push_back(Candidate{&cluster, 0., 0., 0., 0., 0., 1e-3, 1e-3, 0});
  OuterStage outer;
  outer.kept[kID3] = {&w1[kID3].slots[0], 1., -999};
  MadeSets trackSets;
  const Projection p = chain.project(t, outer, trackSets);
  CHECK(p.nOuter == 1);
  const Windows w5{};
  const Rankings inner{};
  Combinations cb;
  REQUIRE_NOTHROW(cb = chain.combine(t, outer, inner, trackSets));
  CHECK(cb.best == -1);
  CHECK(cb.invalidSetAvoided);
  const TrackResult res = chain.result(t, w1, outer, p, w5, inner, cb, trackSets);
  CHECK(!res.fitPerformed);
  CHECK(res.fit == t.p);
  CHECK(res.info.keptCombination == -1);
  CHECK(res.info.status & smartpixels::brgblstatus::kInvalidSetAvoided);
  CHECK(res.surfaces[kID3].clusterIndex == -1);
}
