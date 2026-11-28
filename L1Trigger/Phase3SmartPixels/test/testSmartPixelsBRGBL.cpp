#include "catch2/catch_all.hpp"
#include "FWCore/ParameterSet/interface/FileInPath.h"
#include "FWCore/Utilities/interface/Digest.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBL.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLTrackMVA.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLWord.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <numeric>
#include <optional>
#include <set>
#include <string>
#include <unistd.h>
#include <utility>

using namespace smartpixels::brgbl;

namespace {
  const std::string kManifest = "L1Trigger/Phase3SmartPixels/data/brgbl_v1_complete/manifest.json";

  bool havePayload() {
    try {
      return !edm::FileInPath(kManifest).fullPath().empty();
    } catch (const cms::Exception&) {
      return false;
    }
  }

  const Payload& payload() {
    if (!havePayload())
      SKIP("the BR-GBL payload is not installed in this area");
    static const Payload p(kManifest);
    return p;
  }

  std::filesystem::path freshDirectory(const std::string& name) {
    const auto dir = std::filesystem::temp_directory_path() / (name + "_" + std::to_string(::getpid()));
    std::filesystem::remove_all(dir);
    std::filesystem::create_directories(dir);
    return dir;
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
  CHECK(phiAtR(2.85, p) == Catch::Approx(2.892227065440718).epsilon(1e-9));
  CHECK(zAtR(10.33, p) == Catch::Approx(16.261488035314095).epsilon(1e-9));
  CHECK(dirPhiAtR(10.33, p) == Catch::Approx(2.874174282301009).epsilon(1e-9));
  CHECK(rAtZ(25.65, p) == Catch::Approx(15.85190367243873).epsilon(1e-9));
  CHECK(rAtZ(41.57, p) == Catch::Approx(25.21347105502164).epsilon(1e-9));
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

  // a forced skip: the removed coordinates' values do not matter
  Eigen::VectorXd x0 = x;
  x0(2) = x0(3) = 0.;
  double dchi0;
  Vec5 dd0;
  removeCoordinates(K, P, P * x0, {2, 3}, dchi0, dd0);
  CHECK(x0.dot(P * x0) - dchi0 == Catch::Approx(xr.dot(Pr * xr)).epsilon(1e-10));
  for (int i = 0; i < kNPar; ++i)
    CHECK((K * x0 - dd0)(i) == Catch::Approx(dr(i)).margin(1e-12));
}

TEST_CASE("brgbl coefficient model against the Python sets", "[brgbl]") {
  const Payload& pl = payload();
  const PayloadFiles files(kManifest);
  CHECK(pl.finalTable->numbered() == files.manifest().at("sets").at("final").get<size_t>());
  CHECK(pl.step1Table->numbered() == files.manifest().at("sets").at("step1").get<size_t>());
  const std::string refPath =
      edm::FileInPath(
          "L1Trigger/Phase3SmartPixels/data/brgbl_v1_complete/AAAA_notruncfloat_both-angles_coef_model_reference.json")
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

TEST_CASE("brgbl coefficient table: a key outside the payload's list is made once per track", "[brgbl]") {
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
  const SetKey known{0, 0, std::nullopt, 0, 0x0f};
  REQUIRE(pl.finalTable->find(known));
  CHECK(pl.finalTable->find(known)->number.has_value());
  CHECK(made.get(*pl.finalTable, known) == pl.finalTable->find(known));
}

TEST_CASE("brgbl coefficient table: a training set outside the numbered list is not made on the fly", "[brgbl]") {
  const Payload& pl = payload();
  const PayloadFiles files(kManifest);
  const auto keys = files.json(files.prefix() + "coef_final_keys.json");
  const auto training = files.json(files.prefix() + "coef_final_training.json");
  std::set<std::array<int, 4>> numbered;
  for (const auto& k : keys.at("keys"))
    numbered.insert({k.at(0).get<int>(), k.at(1).get<int>(), k.at(2).get<int>(), k.at(3).get<int>()});
  std::optional<SetKey> key;
  for (const auto& t : training.at("sets")) {
    const std::array<int, 4> k{
        {t.at("eta_bin").get<int>(), t.at("code").get<int>(), t.at("pt_bin").get<int>(), t.at("pattern").get<int>()}};
    const bool barrelOnly = (k[3] & 0xf0) == 0 && k[1] < 16;
    if (barrelOnly && !numbered.count(k)) {
      key = SetKey::fromCode(k[0], k[1], k[2], k[3]);
      break;
    }
  }
  if (!key)
    SKIP("no barrel-only training set outside the numbered list in this payload");
  const auto set = pl.finalTable->find(*key);
  REQUIRE(set);
  CHECK(set->fromTraining);
  CHECK(!set->number);

  // a track whose complete pattern is that key, with its clusters on the key's ladders
  const Chain chain(pl, true);
  OTTrack t;
  t.eta = (key->etaBin + 0.5) * 0.1;
  t.pt = pl.model->setPt(key->ptBin);
  t.p = {0., 0., pl.model->kBend() / t.pt, 0.3, std::sinh(t.eta)};
  std::array<Cluster, kNSurf> clusters{};
  std::array<Candidate, kNSurf> cands{};
  OuterStage outer;
  Rankings inner;
  Windows w1, w5;
  for (int s = kIL1; s <= kIL4; ++s) {
    if (!(key->pattern >> s & 1))
      continue;
    const double r = pl.model->ladderMedianRadius(s, key->ladder >> s & 1);
    clusters[s] = Cluster{r, 0.3, zAtR(r, t.p), 0.3, t.p[kTanL], s};
    cands[s] = Candidate{&clusters[s], 0., 0., 0., 0., 0., 1e-4, 1e-4, 0};
    if (isOuter(s)) {
      outer.kept[s] = {&cands[s], 1., -999};
      w1[s].crossed = true;
    } else {
      inner[s].best = &cands[s];
      inner[s].bestScore = 1.;
      w5[s].crossed = true;
    }
  }
  MadeSets made;
  const Combinations cb = chain.combine(t, Chain::crossedPattern(w1, w5), outer, inner, made);
  REQUIRE(cb.bases[0].set == set);
  const TrackResult res = chain.result(t, w1, outer, Projection{}, w5, inner, cb);
  CHECK(res.fitPerformed);
  CHECK(res.info.setNumber == -1);
  CHECK(!(res.info.status & smartpixels::brgblstatus::kSetMadeOnTheFly));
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
  payload();
  const std::filesystem::path src = std::filesystem::path(edm::FileInPath(kManifest).fullPath()).parent_path();
  const std::filesystem::path tmp = freshDirectory("brgbl_manifest_test");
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

  std::ifstream constantsIn(src / "common_constants.json");
  auto constants = nlohmann::json::parse(constantsIn);
  constants.erase("set_pattern");
  const std::string text = constants.dump();
  std::ofstream(tmp / "common_constants.json") << text;
  auto withoutPattern = man;
  withoutPattern["files"]["common_constants.json"]["md5"] = cms::Digest(text).digest().toString();
  write(withoutPattern);
  try {
    Payload((tmp / "manifest.json").string());
    FAIL("a payload without the complete-pattern sets was accepted");
  } catch (const cms::Exception& e) {
    CHECK(e.category() == "Configuration");
    CHECK(std::string(e.what()).find("set_pattern") != std::string::npos);
  }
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
  const Combinations cb = chain.combine(t, Chain::crossedPattern(w1, w5), outer, inner, made);
  const TrackResult res = chain.result(t, w1, outer, p, w5, inner, cb);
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
  REQUIRE_NOTHROW(cb = chain.combine(t, Chain::crossedPattern(w1, w5), outer, inner, trackSets));
  CHECK(cb.best == -1);
  const TrackResult res = chain.result(t, w1, outer, p, w5, inner, cb);
  CHECK(!res.fitPerformed);
  CHECK(res.fit == t.p);
  CHECK(res.info.keptCombination == -1);
  CHECK(res.info.status & smartpixels::brgblstatus::kInvalidSetAvoided);
  CHECK(res.surfaces[kID3].clusterIndex == -1);
}

TEST_CASE("brgbl forest: the splitting convention and a split value", "[brgbl]") {
  const auto dir = freshDirectory("brgbl_forest_test");
  auto model = [](const std::string& convention) {
    return R"({"n_classes":2,"n_features":1,"n_trees":2,"max_depth":1,"init_predict":[0.25],"norm":1,)" +
           convention +
           R"("trees":[[{"feature":[0,-2,-2],"threshold":[0.5,-2,-2],"value":[0,-1,1],"children_left":[1,-1,-1],)"
           R"("children_right":[2,-1,-1]}],[{"feature":[0,-2,-2],"threshold":[1.5,-2,-2],"value":[0,-2,2],)"
           R"("children_left":[1,-1,-1],"children_right":[2,-1,-1]}]]})";
  };
  auto file = [&](const std::string& name, const std::string& text) {
    std::ofstream((dir / name).string()) << text;
    return (dir / name).string();
  };
  const std::string text = model(R"("splitting_convention":"<",)");
  const Forest forest(file("lt.json", text), text);
  CHECK(forest.margin({0.4999f}) == -2.75);
  CHECK(forest.margin({0.5f}) == -0.75);
  CHECK(forest.margin({1.5f}) == 3.25);
  CHECK_THROWS(forest.margin({0.f, 1.f}));
  CHECK_THROWS(forest.margin({std::nanf("")}));
  for (const std::string& convention : {std::string(R"("splitting_convention":"<=",)"), std::string()}) {
    const std::string other = model(convention);
    CHECK_THROWS(Forest(file("other.json", other), other));
  }
  std::filesystem::remove_all(dir);
}

TEST_CASE("brgbl chain: the read width and keep-nearest ties", "[brgbl]") {
  const Payload& pl = payload();
  const int width = pl.constants.readWidth[kIL3];
  const size_t keep = pl.constants.keepNearest[kIL3];
  OTTrack t;
  t.p = {0., 0., 0., 0.5, 0.};
  t.pt = 50.;
  t.eta = 0.;
  ClusterStore store;
  const int first = -(width + 3);
  for (int k = first; k <= 5; ++k)
    store.add(kIL3, 0., Cluster{10.33, 0.5 + std::ldexp(k, -14), 0., 0.5, 0., k - first});
  store.finalize();
  std::vector<int> nearest{-first}, nearestRead;
  for (int d = 1; nearest.size() < keep; ++d)
    for (int k : {-d, d})
      if (nearest.size() < keep)
        nearest.push_back(k - first);
  for (int k = -4; nearestRead.size() < keep; --k)
    nearestRead.push_back(k - first);

  const Window all = Chain(pl, false).otWindows(t, store)[kIL3];
  CHECK(all.count == 5 - first + 1);
  CHECK(!all.readExceeded);
  CHECK(slotClusters(all) == nearest);
  const Window read = Chain(pl, true).otWindows(t, store)[kIL3];
  CHECK(read.count == 5 - first + 1);
  CHECK(read.readExceeded);
  CHECK(slotClusters(read) == nearestRead);
}

TEST_CASE("brgbl chain: the chord's dr clamp", "[brgbl]") {
  CHECK(chordDr(0.2) == 0.2);
  CHECK(chordDr(-0.2) == -0.2);
  CHECK(chordDr(0.051) == 0.051);
  CHECK(chordDr(0.03) == 0.05);
  CHECK(chordDr(-0.03) == -0.05);
  CHECK(chordDr(-0.05) == -0.05);
  CHECK(chordDr(0.) == 0.05);
  CHECK(chordDr(-1e-13) == -0.05);
}

TEST_CASE("brgbl fit: the mirror for eta < 0", "[brgbl]") {
  const Payload& pl = payload();
  const Chain chain(pl, true);
  OTTrack up;
  up.p = {0.002, 1.5, 2e-3, 0.7, 0.6};
  up.pt = pl.model->kBend() / 2e-3;
  up.eta = std::asinh(0.6);
  OTTrack down = up;
  down.p[kZ0] = -1.5;
  down.p[kTanL] = -0.6;
  down.eta = -up.eta;
  const std::vector<Point> pts{{kIL1, 1e-3, 2e-3, 2.8, 3.0}, {kIL3, -2e-3, 1e-3, 10.3, 8.0}, {kID1, 5e-4, 3e-3, 9.0, 25.6}};
  std::vector<Point> mirrored = pts;
  for (auto& q : mirrored) {
    q.dz = -q.dz;
    q.z = -q.z;
  }
  MadeSets made;
  const Fit a = chain.fit(up, pts, *pl.finalTable, made);
  const Fit b = chain.fit(down, mirrored, *pl.finalTable, made);
  CHECK(a.key.packed() == b.key.packed());
  CHECK(b.chi2 == a.chi2);
  const std::array<double, kNPar> signs{{1., -1., 1., 1., -1.}};
  for (int i = 0; i < kNPar; ++i)
    CHECK(b.d(i) == signs[i] * a.d(i));
}

namespace {
  struct Reduced {
    double chi2;
    Vec5 d;
    Mat5 addedCovariance;
  };

  // The fit of the coordinates outside `drop`, with the set's precision reduced over `drop` (the Schur complement).
  Reduced reducedFit(const CoefSet& e, const Eigen::VectorXd& x, const std::vector<int>& drop) {
    std::vector<int> keep, all(kNPar);
    std::iota(all.begin(), all.end(), 0);
    for (int i = 0; i < x.size(); ++i)
      if (std::find(drop.begin(), drop.end(), i) == drop.end())
        keep.push_back(i);
    auto block = [](const Eigen::MatrixXd& m, const std::vector<int>& r, const std::vector<int>& c) {
      Eigen::MatrixXd out(r.size(), c.size());
      for (size_t a = 0; a < r.size(); ++a)
        for (size_t b = 0; b < c.size(); ++b)
          out(a, b) = m(r[a], c[b]);
      return out;
    };
    Eigen::VectorXd xa(keep.size());
    for (size_t a = 0; a < keep.size(); ++a)
      xa(a) = x(keep[a]);
    const Eigen::MatrixXd prrInv = block(e.P, drop, drop).inverse(), pra = block(e.P, drop, keep);
    const Eigen::MatrixXd kr = block(e.K, all, drop);
    const Eigen::MatrixXd p = block(e.P, keep, keep) - pra.transpose() * prrInv * pra;
    const Eigen::MatrixXd k = block(e.K, all, keep) - kr * prrInv * pra;
    return {xa.dot(p * xa), k * xa, kr * prrInv * kr.transpose()};
  }

  Eigen::VectorXd differences(const std::vector<Point>& pts, double sg) {
    Eigen::VectorXd x(2 * pts.size());
    for (size_t i = 0; i < pts.size(); ++i) {
      x(2 * i) = pts[i].u;
      x(2 * i + 1) = sg * pts[i].dz;
    }
    return x;
  }
}  // namespace

TEST_CASE("brgbl chain: the complete pattern's set, forced skips, the pair shift and the uncovered flag", "[brgbl]") {
  const Payload& pl = payload();
  const Chain chain(pl, true);
  auto makeTrack = [&](double sg) {
    OTTrack t;
    t.p = {0., sg * 0.5, pl.model->kBend() / 3.5, 0.3, sg * std::sinh(1.25)};
    t.pt = 3.5;
    t.eta = sg * 1.25;
    return t;
  };
  const OTTrack up = makeTrack(1.), down = makeTrack(-1.);
  const std::array<std::array<double, 2>, 5> rz{{{2.9, 4.1}, {6.6, 8.7}, {10.6, 13.6}, {15.3, 19.8}, {15.7, 25.4}}};
  auto track = [&](const OTTrack& t, std::vector<int> innerTops, int crossed) {
    const double sg = t.eta < 0 ? -1. : 1.;
    std::array<Cluster, kNSurf> clusters{};
    std::array<Candidate, kNSurf> cands{};
    for (int s = 0; s < 5; ++s) {
      clusters[s] = Cluster{rz[s][0], 0.3, sg * rz[s][1], 0.3, t.p[kTanL], s};
      cands[s] = Candidate{&clusters[s], 0., 0., 0., 0., 0., 1e-4 * (s + 1), -sg * 2e-4 * (s + 1), 0};
    }
    OuterStage outer;
    outer.kept[kIL3] = {&cands[kIL3], 1., -999};
    outer.kept[kIL4] = {&cands[kIL4], 1., -999};
    Rankings inner;
    for (int s : innerTops) {
      inner[s].best = &cands[s];
      inner[s].bestScore = 1.;
    }
    Windows w1, w5;
    for (int s = 0; s < kNSurf; ++s)
      if (crossed >> s & 1)
        (isOuter(s) ? w1 : w5)[s].crossed = true;
    MadeSets made;
    const Combinations cb = chain.combine(t, Chain::crossedPattern(w1, w5), outer, inner, made);
    return std::make_pair(cb, chain.result(t, w1, outer, Projection{}, w5, inner, cb));
  };
  const int crossed = 1 << kIL1 | 1 << kIL2 | 1 << kIL3 | 1 << kIL4 | 1 << kID1;

  // IL1 crossed without a cluster: a forced skip inside the inner pair (IL1, IL2); the present inner surfaces are IL2
  // and ID1, so a skip of ID1 would move ID1 into the pair and is unavailable
  const auto [cb, res] = track(up, {kIL2, kID1}, crossed);
  CHECK(cb.completeInnerPair == std::vector<int>{kIL1, kIL2});
  CHECK(cb.innerPair == std::vector<int>{kIL2, kID1});
  REQUIRE(cb.bases[0].set);
  CHECK(cb.bases[0].key.pattern == crossed);
  CHECK((cb.bases[0].key.ladder & 1 << kIL1) == 0);
  CHECK(cb.bases[0].key.z0Class.has_value());
  CHECK(cb.basePoints[0].front().missing);
  CHECK(!cb.uncovered);
  CHECK(cb.pairShiftUnavailable);
  for (int k = 0; k < kNCombinations; ++k) {
    INFO("combination " << k);
    CHECK(std::isinf(cb.cost[k]) == (k % 3 == 2));
  }
  CHECK(res.info.status & smartpixels::brgblstatus::kPairShiftUnavailable);
  CHECK(!(res.info.status & smartpixels::brgblstatus::kUncoveredSurface));

  // the points are IL1 (missing), IL2, IL3, IL4, ID1: rows 0-1 are IL1, 6-7 IL4
  const CoefSet& e = *cb.bases[0].set;
  const Eigen::VectorXd x = differences(cb.basePoints[0], 1.);
  const Reduced r0 = reducedFit(e, x, {0, 1});
  REQUIRE(cb.best == 0);
  CHECK(cb.chi2[0] == Catch::Approx(r0.chi2).epsilon(1e-9));
  for (int i = 0; i < kNPar; ++i)
    CHECK(cb.correction(i) == Catch::Approx(r0.d(i)).margin(1e-12));
  // combination 9 leaves IL4 out by choice: one removal with the forced skip
  CHECK(cb.chi2[9] == Catch::Approx(reducedFit(e, x, {0, 1, 6, 7}).chi2).epsilon(1e-9));
  CHECK(cb.cost[9] == Catch::Approx(cb.chi2[9] + pl.constants.price).epsilon(1e-12));
  CHECK(res.info.attachedPattern == (crossed & ~(1 << kIL1)));
  CHECK(res.info.crossedPattern == crossed);
  CHECK(res.info.setCode == cb.bases[0].key.code());
  CHECK(res.surfaces[kIL2].cxxU == Catch::Approx(e.cxxDiagonal(2)).epsilon(1e-6));
  for (int i = 0; i < kNPar; ++i) {
    const double v = e.cov(i, i) + r0.addedCovariance(i, i);
    CHECK(res.info.setCovDiagonal[i] == Catch::Approx(v).epsilon(1e-6));
    CHECK(res.info.setCovDiagonal[i] >= e.cov(i, i) * (1 - 1e-6));
    for (int j = 0; j < kNPar; ++j)
      CHECK(res.covariance(i, j) == Catch::Approx(res.covariance(j, i)).margin(1e-15));
  }

  // the same track at eta < 0: the mirror flips the z0 and tanL rows of the covariance, not the chi2
  const auto [cbDown, resDown] = track(down, {kIL2, kID1}, crossed);
  REQUIRE(cbDown.best == 0);
  CHECK(cbDown.bases[0].key.packed() == cb.bases[0].key.packed());
  CHECK(cbDown.chi2[0] == Catch::Approx(cb.chi2[0]).epsilon(1e-12));
  const std::array<double, kNPar> signs{{1., -1., 1., 1., -1.}};
  for (int i = 0; i < kNPar; ++i)
    for (int j = 0; j < kNPar; ++j)
      CHECK(resDown.covariance(i, j) == Catch::Approx(signs[i] * signs[j] * res.covariance(i, j)).margin(1e-15));

  // ID1 crossed without a cluster beyond the inner pair (IL1, IL2): removed exactly and flagged
  const auto [cb2, res2] = track(up, {kIL1, kIL2}, crossed);
  CHECK(cb2.uncovered);
  CHECK(!cb2.pairShiftUnavailable);
  REQUIRE(cb2.best == 0);
  CHECK(cb2.chi2[0] == Catch::Approx(reducedFit(*cb2.bases[0].set, differences(cb2.basePoints[0], 1.), {8, 9}).chi2)
                           .epsilon(1e-9));
  CHECK(res2.info.status & smartpixels::brgblstatus::kUncoveredSurface);
  CHECK(res2.info.attachedPattern == (crossed & ~(1 << kID1)));
}

TEST_CASE("brgbl chain: availability follows the complete pattern's set, and an empty pattern has none", "[brgbl]") {
  const Payload& pl = payload();
  const Chain chain(pl, true);
  OTTrack t;
  t.p = {0., 6., pl.model->kBend() / 2.5, 0.3, std::sinh(1.05)};
  t.pt = 2.5;
  t.eta = 1.05;
  MadeSets made;
  const SetKey kept = SetKey::fromCode(10, 128, 0, 1 << kID1);
  const SetKey complete = SetKey::fromCode(10, 128, 0, 1 << kID1 | 1 << kID3);
  REQUIRE(made.get(*pl.finalTable, kept)->valid);
  REQUIRE(!made.get(*pl.finalTable, complete)->valid);
  // ID1 has the only cluster and ID3 is crossed: the complete set is invalid, though the kept cluster's own set is not
  const Cluster cluster{15.7, 0.3, 25.4, 0.3, t.p[kTanL], 0};
  const Candidate cand{&cluster, 0., 0., 0., 0., 0., 1e-4, 1e-4, 0};
  Rankings inner;
  inner[kID1].best = &cand;
  inner[kID1].bestScore = 1.;
  Windows w1, w5;
  w1[kID3].crossed = true;
  w5[kID1].crossed = true;
  const OuterStage outer;
  const Combinations cb = chain.combine(t, Chain::crossedPattern(w1, w5), outer, inner, made);
  CHECK(cb.best == -1);
  const TrackResult res = chain.result(t, w1, outer, Projection{}, w5, inner, cb);
  CHECK(!res.fitPerformed);
  CHECK(res.fit == t.p);
  CHECK(res.info.status & smartpixels::brgblstatus::kInvalidSetAvoided);

  // no surface crossed and no cluster
  const Windows none{};
  const Combinations cbNone = chain.combine(t, 0, outer, Rankings{}, made);
  CHECK(cbNone.best == -1);
  CHECK(std::isinf(cbNone.cost[0]));
  const TrackResult resNone = chain.result(t, none, outer, Projection{}, none, Rankings{}, cbNone);
  CHECK(resNone.fit == t.p);
  CHECK(resNone.info.keptCombination == -1);
  CHECK(resNone.info.status & smartpixels::brgblstatus::kInvalidSetAvoided);
}
