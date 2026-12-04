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
#include <deque>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <tuple>
#include <unistd.h>
#include <utility>

using namespace smartpixels::brgbl;

namespace {
  const std::string kManifest =
      "L1Trigger/Phase3SmartPixels/data/brgbl_v1_four_surface_integer_elements_mva/manifest.json";
  constexpr ArcLength kFree = ArcLength::kD0Free, kExact = ArcLength::kExact;
  constexpr double kD0Step = 1e-4;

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

  // the payload's files linked into dir; returns its manifest, which the caller writes there
  nlohmann::json manifestIn(const std::filesystem::path& dir) {
    payload();
    const std::filesystem::path src = std::filesystem::path(edm::FileInPath(kManifest).fullPath()).parent_path();
    for (const auto& e : std::filesystem::directory_iterator(src))
      if (e.path().filename() != "manifest.json")
        std::filesystem::create_symlink(e.path(), dir / e.path().filename());
    std::ifstream in(src / "manifest.json");
    return nlohmann::json::parse(in);
  }

  nlohmann::json pre4Rules(const std::string& arc, const std::string& reference) {
    return {{"chain version", "pre4"},
            {"arc_length", arc},
            {"final_fit_reference", reference},
            {"narrowed_window_fit", "drop_undefined_dense"}};
  }

  const Payload& rulesPayload(const std::string& name, const std::string& arc, const std::string& reference) {
    const std::filesystem::path dir = freshDirectory(name);
    auto man = manifestIn(dir);
    man["chain_version"] = pre4Rules(arc, reference);
    std::ofstream(dir / "manifest.json") << man.dump();
    static std::deque<Payload> read;
    read.emplace_back((dir / "manifest.json").string());
    std::filesystem::remove_all(dir);
    return read.back();
  }

  // the payload with the step-1 d0 as the final fit's reference and the d0-free arc length
  const Payload& step1Payload() {
    static const Payload& p = rulesPayload("brgbl_step1_payload", "d0_free", "step1_d0");
    return p;
  }

  // the payload with the exact arc length and the OT helix as the final fit's reference
  const Payload& exactPayload() {
    static const Payload p = [] {
      const std::filesystem::path dir = freshDirectory("brgbl_exact_payload");
      auto man = manifestIn(dir);
      man["chain_version"] = pre4Rules("exact", "ot");
      std::ofstream(dir / "manifest.json") << man.dump();
      Payload read((dir / "manifest.json").string());
      std::filesystem::remove_all(dir);
      return read;
    }();
    return p;
  }

  std::vector<int> slotClusters(const Window& w) {
    std::vector<int> out;
    for (const auto& c : w.slots)
      out.push_back(c.c->index);
    return out;
  }
}  // namespace

TEST_CASE("brgbl helix", "[brgbl]") {
  const Params p{0.012, -1.3, 0.0025, 2.9, 1.7};
  CHECK(phiAtR(2.85, p) == Catch::Approx(2.892227065440718).epsilon(1e-9));
  CHECK(zAtR(10.33, p, kFree) == Catch::Approx(16.261488035314095).epsilon(1e-9));
  CHECK(dirPhiAtR(10.33, p, kFree) == Catch::Approx(2.874174282301009).epsilon(1e-9));
  CHECK(rAtZ(25.65, p, kFree) == Catch::Approx(15.85190367243873).epsilon(1e-9));
  CHECK(rAtZ(41.57, p, kFree) == Catch::Approx(25.21347105502164).epsilon(1e-9));
  CHECK(std::isnan(rAtZ(-25.65, p, kFree)));
  CHECK(wrapPhi(3.5) == Catch::Approx(-2.7831853071795862).epsilon(1e-14));
  CHECK(wrapPhi(M_PI) == Catch::Approx(-M_PI).epsilon(1e-14));
}

TEST_CASE("brgbl helix: the exact arc length", "[brgbl]") {
  // the point at transverse arc length s: closest approach at d0 (sin phi0, -cos phi0), direction phi0 - rho s
  auto point = [](const Params& p, double s) {
    const double rho = p[kRInv], dir = p[kPhi0] - rho * s;
    const double x = p[kD0] * std::sin(p[kPhi0]) + (std::sin(p[kPhi0]) - std::sin(dir)) / rho;
    const double y = -p[kD0] * std::cos(p[kPhi0]) + (std::cos(dir) - std::cos(p[kPhi0])) / rho;
    return std::array<double, 4>{{std::hypot(x, y), std::atan2(y, x), p[kZ0] + p[kTanL] * s, dir}};
  };
  for (const Params& p : {Params{0.3, -1.3, 0.003, 0.7, 1.7},
                          Params{-0.5, 2.1, -0.002, 2.5, -0.8},
                          Params{1.5, 0.4, 0.004, -1.2, 0.3},
                          Params{-2.4, -3.0, 0.0015, -2.9, 2.6}})
    for (double s : {3., 8., 15., 30.}) {
      const auto [r, phi, z, dir] = point(p, s);
      CHECK(sAtR(r, p, kExact) == Catch::Approx(s).epsilon(0).margin(1e-9));
      CHECK(zAtR(r, p, kExact) == Catch::Approx(z).epsilon(0).margin(1e-9));
      CHECK(rAtZ(z, p, kExact) == Catch::Approx(r).epsilon(0).margin(1e-9));
      CHECK(wrapPhi(dirPhiAtR(r, p, kExact) - dir) == Catch::Approx(0.).margin(1e-12));
      CHECK(wrapPhi(phiAtR(r, p) - phi) == Catch::Approx(0.).margin(1e-12));
      CHECK(reaches(kIL1, r, z, p, kExact, kD0Step));
    }

  // d0 = 0: the d0-free functions, bit for bit
  const Params q{0., -1.3, 0.0025, 2.9, 1.7};
  for (double r : {2.85, 10.33, 15.9}) {
    CHECK(sAtR(r, q, kExact) == sAtR(r, q, kFree));
    CHECK(zAtR(r, q, kExact) == zAtR(r, q, kFree));
    CHECK(dirPhiAtR(r, q, kExact) == dirPhiAtR(r, q, kFree));
  }
  for (double z : {25.65, 41.57})
    CHECK(rAtZ(z, q, kExact) == rAtZ(z, q, kFree));

  // a straight track: the chord itself, and back from z
  const Params straight{0.4, 0., 0., 1., 0.5};
  CHECK(sAtR(5., straight, kExact) == Catch::Approx(std::sqrt(25. - 0.16)).epsilon(1e-14));
  CHECK(rAtZ(2.5, straight, kExact) == Catch::Approx(std::sqrt(0.16 + 25.)).epsilon(1e-14));

  // the reach needs |d0| plus the derivatives' d0 step; a disc point on the helix is reached
  const Params near{0.5, 0., 0.003, 0.2, 1.};
  CHECK(!reaches(kIL1, 0.5 + kD0Step / 2, 0., near, kExact, kD0Step));
  CHECK(reaches(kIL1, 0.5 + 3 * kD0Step, 0., near, kExact, kD0Step));
  const Params forward{0.3, -1.3, 0.003, 0.7, 1.7};
  const auto [rDisc, phiDisc, zDisc, dirDisc] = point(forward, 20.);
  CHECK(reaches(kID1, rDisc, zDisc, forward, kExact, kD0Step));
  CHECK(!reaches(kID1, rDisc, -zDisc, forward, kExact, kD0Step));

  // beyond 2R but within 2R + d0: reached only with the exact arc length
  const Params wide{1., 0., 0.1, 0., 1.};
  CHECK(reaches(kIL1, 20.5, 0., wide, kExact, kD0Step));
  CHECK(!reaches(kIL1, 20.5, 0., wide, kFree, kD0Step));
  CHECK(std::isfinite(sAtR(20.5, wide, kExact)));

  // not reached: NaN, never clamped
  const Params inside{0.5, 0., 0.003, 0.2, 1.};
  CHECK(std::isnan(sAtR(0.4, inside, kExact)));
  CHECK(!reaches(kIL1, 0.4, 0., inside, kExact, kD0Step));
  const Params curler{0., 0., 1., 0.2, 0.5};
  CHECK(std::isnan(sAtR(2.8, curler, kExact)));
  CHECK(!reaches(kIL1, 2.8, 0., curler, kExact, kD0Step));
  const Params degenerate{-2., 0., 0.5, 0., 1.};
  CHECK(std::isnan(sAtR(3., degenerate, kExact)));
  CHECK(std::isnan(rAtZ(3., degenerate, kExact)));
  CHECK(std::isnan(rAtZ(25.65, Params{0.1, 0., 0.003, 0.2, 1e-7}, kExact)));
  CHECK(std::isnan(rAtZ(-25.65, Params{0.1, 0., 0.003, 0.2, 1.}, kExact)));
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

TEST_CASE("brgbl z0 class edges and crossings", "[brgbl]") {
  const Payload& pl = payload();
  CHECK(pl.model->z0Class(-1e3) == 0);
  CHECK(pl.model->z0Class(-0.0732421875) == 4);
  CHECK(pl.model->z0Class(-0.0732421875 - 1e-9) == 3);
  CHECK(pl.model->z0Class(1e3) == 7);
  const Chain chain(pl, true);
  Params p{0., 0., 0., 0., 0.};
  const double s1 = sAtR(3.3035, Params{}, kFree);
  p[kZ0] = 19.93 - 0.1 * s1;
  p[kTanL] = 0.1;
  CHECK(chain.crossing(0, p).has_value());
  p[kZ0] = 19.95 - 0.1 * sAtR(2.7778, Params{}, kFree);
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
  const double r = rAtZ(25.65, t.p, kFree), phi = phiAtR(r, t.p);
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
    FAIL("a payload without the four-surface table was accepted");
  } catch (const cms::Exception& e) {
    CHECK(e.category() == "Configuration");
    CHECK(std::string(e.what()).find("set_pattern") != std::string::npos);
  }
  std::filesystem::remove_all(tmp);
}

TEST_CASE("brgbl manifest: the pre4 chain rules", "[brgbl]") {
  CHECK(payload().arcLength == kFree);
  CHECK(payload().finalFitReference == FinalFitReference::kOT);
  CHECK(exactPayload().arcLength == kExact);
  CHECK(exactPayload().finalFitReference == FinalFitReference::kOT);
  const std::filesystem::path tmp = freshDirectory("brgbl_chain_rules_test");
  auto man = manifestIn(tmp);
  auto read = [&](const nlohmann::json& rules) {
    man["chain_version"] = rules;
    std::ofstream(tmp / "manifest.json") << man.dump();
    return Payload((tmp / "manifest.json").string());
  };
  {
    const Payload p = read(pre4Rules("exact", "step1_d0"));
    CHECK(p.arcLength == kExact);
    CHECK(p.finalFitReference == FinalFitReference::kStep1D0);
  }
  CHECK(read(pre4Rules("d0_free", "ot")).arcLength == kFree);
  auto refused = [&](nlohmann::json rules, const std::string& key) {
    try {
      read(rules);
      FAIL("the chain rules " + rules.dump() + " were accepted");
    } catch (const cms::Exception& e) {
      CHECK(e.category() == "Configuration");
      CHECK(std::string(e.what()).find("\"" + key + "\"") != std::string::npos);
    }
  };
  auto with = [](nlohmann::json j, const std::string& key, const nlohmann::json& value) {
    j[key] = value;
    return j;
  };
  const auto rules = pre4Rules("exact", "step1_d0");
  refused(with(rules, "chain version", "pre5"), "chain version");
  refused(with(rules, "arc_length", "approximate"), "arc_length");
  refused(with(rules, "arc_length", true), "arc_length");
  refused(with(rules, "final_fit_reference", nullptr), "final_fit_reference");
  refused(with(rules, "narrowed_window_fit", "dense"), "narrowed_window_fit");
  auto missing = rules;
  missing.erase("narrowed_window_fit");
  refused(missing, "narrowed_window_fit");
  refused("pre4", "chain version");
  refused({{"made", "2026-12-04"}}, "chain version");
  for (bool withRules : {false, true}) {
    man["arc_length"] = "exact";
    if (withRules)
      man["chain_version"] = rules;
    else
      man.erase("chain_version");
    std::ofstream(tmp / "manifest.json") << man.dump();
    try {
      Payload((tmp / "manifest.json").string());
      FAIL("a top-level arc_length was accepted");
    } catch (const cms::Exception& e) {
      CHECK(std::string(e.what()).find("read from chain_version") != std::string::npos);
    }
  }
  std::filesystem::remove_all(tmp);
}

TEST_CASE("brgbl chain: the exact arc length in the windows and the fit derivatives", "[brgbl]") {
  const Payload& legacy = payload();
  const Payload& exact = exactPayload();
  OTTrack t;
  t.p = {0.8, 0.4, 0.003, 0.3, 0.3};
  t.pt = 0.0114257 / 0.003;
  t.eta = std::asinh(0.3);
  const double r = 10.33, s = sAtR(r, t.p, kExact);
  ClusterStore store;
  store.add(2, 0.4 + 0.3 * s, Cluster{r, phiAtR(r, t.p), 0.4 + 0.3 * s, dirPhiAtR(r, t.p, kExact), 0.3, 0});
  store.finalize();
  const Window wExact = Chain(exact, true).otWindows(t, store)[2];
  const Window wFree = Chain(legacy, true).otWindows(t, store)[2];
  REQUIRE(wExact.slots.size() == 1);
  REQUIRE(wFree.slots.size() == 1);
  CHECK(wExact.slots[0].otDz == Catch::Approx(0.).margin(1e-12));
  CHECK(wFree.slots[0].otDz ==
        Catch::Approx(0.3 * (sAtR(r, t.p, kExact) - sAtR(r, t.p, kFree))).epsilon(0).margin(1e-12));
  CHECK(std::abs(wFree.slots[0].otDz) > 1e-3);

  // dz/dd0 = tan(lambda) ds/dc dc/dd0, c^2 = (r^2 - d0^2) / (1 + rho d0)
  const double d0 = t.p[kD0], rho = t.p[kRInv], c = std::sqrt((r * r - d0 * d0) / (1 + rho * d0));
  const double dc2 = (-2 * d0 * (1 + rho * d0) - rho * (r * r - d0 * d0)) / std::pow(1 + rho * d0, 2);
  const double dsdd0 = dc2 / (2 * c) / std::sqrt(1 - std::pow(rho * c / 2, 2));
  CHECK(exact.model->jacobian(t.p, r, kExact)(1, kD0) == Catch::Approx(-0.3 * dsdd0).epsilon(1e-6));
  CHECK(legacy.model->jacobian(t.p, r, kFree)(1, kD0) == 0.);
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

TEST_CASE("brgbl track MVAs: the fixed-point layer rounds half up and saturates", "[brgbl]") {
  using namespace smartpixels::brgbl::mva;
  const Network net(nlohmann::json::parse(
      R"({"q":8,"rounding":"half_up","inputs":[{"name":"x","kind":"lin","eps":1,"c":0,"k":0,"I":8,"frac":1},
                          {"name":"y","kind":"lin","eps":1,"c":0,"k":0,"I":8,"frac":1}],
          "layers":{"h":{"W_int":[[1,0],[64,64]],"w_frac":[0,0],"b":[0.0,0.0],"act_frac":0},
                    "o":{"W_int":[[1,1]],"w_frac":[0,0],"b":[0.25],"act_frac":null}}})"));
  const Fixed x = net.quantizeInputs({0.25, 0.75});
  CHECK(x.code == std::vector<int64_t>{1, 2});
  CHECK(net.quantizeInputs({-0.25, -0.75}).code == std::vector<int64_t>{0, -1});
  const Fixed h = net.activate(net.layer("h"), net.quantizeInputs({2.5, 1.5}));
  CHECK(h.code[0] == 3);
  CHECK(h.code[1] == 255);
  const auto o = net.linear(net.layer("o"), net.quantizeInputs({1.0, 0.5}));
  CHECK_THROWS(net.layer("p"));
  CHECK_THROWS(Network(nlohmann::json::parse(R"({"q":8,"inputs":[],"layers":{}})")));
  CHECK_THROWS(Network(nlohmann::json::parse(R"({"q":8,"rounding":"half_to_even","inputs":[],"layers":{}})")));
  CHECK(o[0] == 2.0);
}

TEST_CASE("brgbl output word: the range clips and their flag", "[brgbl]") {
  const double inf = std::numeric_limits<double>::infinity(), nan = std::numeric_limits<double>::quiet_NaN();
  const std::array<double, kNPar> range{{16., 20.47, 0.0072, 3.2, 8.}};
  CHECK(rangeClipped(Params{1., -3., 0.003, 3., 2.}, range) == 0);
  CHECK(rangeClipped(Params{16., 0., 0., 1e9, 0.}, range) == 0x1);
  CHECK(rangeClipped(Params{0., -20.47, 0., 0., 0.}, range) == 0x2);
  CHECK(rangeClipped(Params{0., 0., -0.0072, 0., 0.}, range) == 0x4);
  CHECK(rangeClipped(Params{0., 0., 0., 0., 8.}, range) == 0x8);
  CHECK(rangeClipped(Params{-16., 20.47, 0.0072, 0., -8.}, range) == 0xf);
  CHECK(rangeClipped(Params{nan, 0., 0., 0., 0.}, range) == 0);
  CHECK(rangeClipped(Params{-inf, 0., 0., 0., 0.}, range) == 0x1);

  using namespace smartpixels::brgbl::mva;
  const auto layout = nlohmann::json::parse(
      R"({"rounding":"half_up","fields":[{"name":"valid","bits":1,"kind":"flag"},
                    {"name":"setNumber","bits":12,"kind":"set"},
                    {"name":"rangeClipped","bits":1,"kind":"flag"},
                    {"name":"reserved","bits":1,"kind":"zero"}]})");
  const std::map<std::string, std::array<double, 2>> noRanges;
  const Word w(layout, noRanges, 12);
  const int f = w.field("rangeClipped");
  std::vector<int64_t> c(w.fields().size(), 0);
  c[f] = w.encode(f, 1.);
  CHECK(w.pack(c)[0] == uint64_t(1) << 13);
  CHECK(w.unpack(w.pack(c))[f] == 1);
  c[f] = w.encode(f, 0.);
  CHECK(w.pack(c)[0] == 0);
  CHECK(w.fields().back().bits == 192 - 1 - 12 - 1);
}

TEST_CASE("brgbl output word: pack and decode at the field ends", "[brgbl]") {
  using namespace smartpixels::brgbl::mva;
  for (const auto& [v, r] : std::vector<std::pair<double, int64_t>>{
           {0.5, 1}, {1.5, 2}, {2.5, 3}, {2.4999, 2}, {2.5001, 3}, {-0.5, 0}, {-1.5, -1}, {-2.5, -2}, {-2.6, -3}})
    CHECK(roundHalfUp(v) == r);
  const auto layout = nlohmann::json::parse(
      R"({"rounding":"half_up","fields":[{"name":"valid","bits":1,"kind":"flag"},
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
  // a signed field rounds half up: half a step above zero is code 1, two and a half steps code 3
  CHECK(roundTrip(1, lsb / 2, 0, 0, 0)[fZ0] == 1);
  CHECK(roundTrip(1, 2.5 * lsb, 0, 0, 0)[fZ0] == 3);
  CHECK(roundTrip(1, -lsb / 2, 0, 0, 0)[fZ0] == 0);
  CHECK_THROWS(Word(layout, ranges, 0));
  CHECK_THROWS_WITH(Word(layout, ranges, 14), Catch::Matchers::ContainsSubstring("below the layout's 15-bit"));
  auto halfEven = layout;
  halfEven["rounding"] = "half_to_even";
  CHECK_THROWS(Word(halfEven, ranges, 16));
  const Word layoutOnly(layout, 16);
  CHECK(layoutOnly.unpack(w.pack(std::vector<int64_t>(w.fields().size(), 1))) ==
        w.unpack(w.pack(std::vector<int64_t>(w.fields().size(), 1))));
}

namespace {
  void addDiscClusters(ClusterStore& store, int surface, double z, const Params& p, int first) {
    const double r = rAtZ(z, p, kFree), phi = phiAtR(r, p);
    for (int k = 0; k < 4; ++k)
      store.add(surface, z, Cluster{r, phi + (k + 1) * 1e-4 / r, z, phi, p[kTanL], first + k});
  }

  // The payload's files in dir under a detector scenario's prefix; returns its manifest, naming that scenario, which
  // the caller writes there.
  nlohmann::json scenarioManifestIn(const std::filesystem::path& dir, const std::string& detector) {
    payload();
    const std::filesystem::path src = std::filesystem::path(edm::FileInPath(kManifest).fullPath()).parent_path();
    std::ifstream in(src / "manifest.json");
    auto man = nlohmann::json::parse(in);
    const std::string from = man.at("file_prefix").get<std::string>(), to = detector + from.substr(4);
    nlohmann::json files;
    for (const auto& [name, entry] : man.at("files").items()) {
      const std::string renamed = name.rfind(from, 0) == 0 ? to + name.substr(from.size()) : name;
      files[renamed] = entry;
      std::filesystem::create_symlink(src / name, dir / renamed);
    }
    man["files"] = files;
    man["file_prefix"] = to;
    man["detector_scenario"] = detector;
    return man;
  }

  nlohmann::json scenarioRules() {
    auto rules = pre4Rules("d0_free", "ot");
    rules["switched_off_window"] = "zero";
    rules["round_lists"] = "aaaa";
    return rules;
  }

  // The payload as a detector scenario's, with the chain rules such a payload names.
  const Payload& scenarioPayload(const std::string& detector) {
    static std::map<std::string, std::unique_ptr<const Payload>> read;
    auto& p = read[detector];
    if (!p) {
      const std::filesystem::path dir = freshDirectory("brgbl_" + detector + "_payload");
      auto man = scenarioManifestIn(dir, detector);
      man["chain_version"] = scenarioRules();
      std::ofstream(dir / "manifest.json") << man.dump();
      p = std::make_unique<const Payload>((dir / "manifest.json").string());
      std::filesystem::remove_all(dir);
    }
    return *p;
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
  const Windows w1 = chain.otWindows(t, store);
  const OuterStage outer = chain.rankOuter(t, w1);
  const Projection p = chain.project(t, outer);
  const Windows w5 = chain.innerWindows(t, p, store);
  const Rankings inner = chain.rankInner(t, p, w5);
  const FinalFit f = chain.finalFit(t, outer, p, inner);
  const TrackResult res = chain.result(t, w1, outer, p, w5, inner, f);
  CHECK(res.info.fitPattern == 0);
  CHECK(!(res.info.status & smartpixels::brgblstatus::kFitPerformed));
  CHECK(res.fit == t.p);
  CHECK(f.chosenPattern == 0);
  CHECK(res.info.keptCombination == -1);
  CHECK(res.info.status & smartpixels::brgblstatus::kInvalidSetAvoided);
  CHECK(res.info.chi2 == -999.f);
  CHECK(res.info.chi2Step1 == -1.f);
  CHECK(res.info.entryNumber == -1);
  const Mat5 prior = pl.model->prior(std::abs(t.eta), t.pt);
  for (int i = 0; i < kNPar; ++i) {
    const double unit = pl.constants.varianceUnit[i];
    CHECK(res.info.variance[i] == float(std::nearbyint(prior(i, i) / unit) * unit));
  }
  CHECK(chain.run(t, store).fit == t.p);
  CHECK(!(chain.run(t, store).info.status & smartpixels::brgblstatus::kOutputSaturated));

  // the output ranges apply to every track: z0 beyond 20.47 cm saturates
  OTTrack far = t;
  far.p[kZ0] = 21.;
  const TrackResult sat = chain.run(far, store);
  CHECK(sat.fit[kZ0] == pl.constants.outputRange[kZ0]);
  CHECK(sat.info.status & smartpixels::brgblstatus::kOutputSaturated);
}

TEST_CASE("brgbl forest: the splitting convention and a split value", "[brgbl]") {
  const auto dir = freshDirectory("brgbl_forest_test");
  auto model = [](const std::string& convention) {
    return R"({"n_classes":2,"n_features":1,"n_trees":2,"max_depth":1,"init_predict":[0.25],"norm":1,)" + convention +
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

namespace {
  // A one-surface entry with hand-set mantissas: positions u, v at units 2^-8 and 2^-6 cm.
  Entry oneSurfaceEntry(int64_t p00, int64_t p01, int64_t p11, int eP) {
    Entry e;
    e.pattern = 1 << kIL1;
    e.surfaces = {kIL1};
    e.valid = true;
    e.unitExponent = {-8, -6};
    e.cxx = {1., 1.};
    StoredFit f;
    f.positions = {0, 1};
    f.eK = {{-20, -20, -30, -24, -22}};
    f.eP = eP;
    f.K = {3, -1, 5, 2, 7, -4, 1, 1, -2, 6};
    f.P = {p00, p01, p01, p11};
    f.variance = {{1, 2, 3, 4, 5}};
    e.fits.push_back(f);
    return e;
  }
}  // namespace

TEST_CASE("brgbl final fit: the integer arithmetic of one combination", "[brgbl]") {
  const IntegerFormat fmt;
  const int64_t top = fmt.chi2Max();
  // the scaled difference: the difference in units of 2^(u - 8), rounded half to even (P = 2^16, chi2 word = s^2)
  const Entry diag = oneSurfaceEntry(1 << 16, 0, 1 << 16, -10);
  auto s = [&](double u, double v) { return integerFit(diag, 0, {u, v}, false, fmt); };
  CHECK(s(std::ldexp(2.5, -16), 0.).chi2 == 4);
  CHECK(s(std::ldexp(3.5, -16), 0.).chi2 == 16);
  CHECK(s(std::ldexp(-2.5, -16), 0.).chi2 == 4);
  // chi2 word = floor(sum s z x 2^(eP + 16 - 16 + 10)): here floor(sum s^2 / 2^6)
  const Entry coarse = oneSurfaceEntry(1 << 16, 0, 1 << 16, -16);
  auto f = [&](double u, double v) { return integerFit(coarse, 0, {u, v}, false, fmt).chi2; };
  CHECK(f(std::ldexp(9., -16), 0.) == 1);
  CHECK(f(std::ldexp(7., -16), 0.) == 0);
  CHECK(f(std::ldexp(10., -16), std::ldexp(3., -14)) == 1);
  // z = (P s + 2^15) >> 16: a tie upwards (P = 2^15)
  const Entry half = oneSurfaceEntry(1 << 15, 0, 1 << 15, -10);
  auto z = [&](double u) { return integerFit(half, 0, {u, 0.}, false, fmt); };
  CHECK(z(std::ldexp(1., -16)).chi2 == 1);
  CHECK(z(std::ldexp(-1., -16)).chi2 == 0);
  CHECK(z(std::ldexp(3., -16)).chi2 == 6);
  CHECK(z(std::ldexp(-3., -16)).chi2 == 3);
  // the correction: (K s) 2^(eK - 8), mirrored for eta < 0 in the z0 and tanL rows
  const IntegerFit c = s(std::ldexp(2., -16), std::ldexp(3., -14));
  for (int p = 0; p < kNPar; ++p)
    CHECK(c.d(p) ==
          std::ldexp(double(diag.fits[0].K[2 * p] * 2 + diag.fits[0].K[2 * p + 1] * 3), diag.fits[0].eK[p] - 8));
  // the maximum cost: a clipped difference, a saturated z, an undefined difference
  const IntegerFit clipped = s(std::ldexp(1., 12 - 8), 0.);
  CHECK(clipped.clipped);
  CHECK(clipped.chi2 == top);
  CHECK(!s(std::ldexp(double((1 << 20) - 1), -16), 0.).clipped);
  const Entry big = oneSurfaceEntry((1 << 23) - 1, 0, 1, -20);
  const IntegerFit saturated = integerFit(big, 0, {std::ldexp(double((1 << 20) - 1), -16), 0.}, false, fmt);
  CHECK(saturated.saturated);
  CHECK(!saturated.clipped);
  CHECK(saturated.chi2 == top);
  const IntegerFit undefined = s(0., std::nan(""));
  CHECK(undefined.undefined);
  CHECK(undefined.chi2 == top);
  CHECK(s(std::ldexp(1., 3), 0.).chi2 == top);
  CHECK(!s(std::ldexp(1., 3), 0.).atMaximumCost());

  // eta < 0: the stored numbers with the v coordinate and the z0 and tanL rows sign-flipped, rounded as stored
  const Entry e = oneSurfaceEntry(40000, -30001, 50000, -18);
  Entry m = e;
  m.fits[0].P = {40000, 30001, 30001, 50000};
  for (int p = 0; p < kNPar; ++p) {
    m.fits[0].K[2 * p + 1] = -m.fits[0].K[2 * p + 1];
    if (p == kZ0 || p == kTanL) {
      m.fits[0].K[2 * p] = -m.fits[0].K[2 * p];
      m.fits[0].K[2 * p + 1] = -m.fits[0].K[2 * p + 1];
    }
  }
  for (const auto& x : std::vector<std::vector<double>>{{std::ldexp(3., -16), std::ldexp(5., -14)},
                                                        {std::ldexp(-7., -16), std::ldexp(2., -14)},
                                                        {std::ldexp(1., -16), std::ldexp(1., -14)}}) {
    const IntegerFit a = integerFit(e, 0, x, true, fmt), b = integerFit(m, 0, x, false, fmt);
    CHECK(a.chi2 == b.chi2);
    for (int p = 0; p < kNPar; ++p)
      CHECK(a.d(p) == b.d(p));
  }
}

TEST_CASE("brgbl final fit: the other-ladder move", "[brgbl]") {
  MoveFormat f;
  f.words = {{{-10, 12}, {-6, 10}, {-18, 18}, {-24, 18}, {-14, 18}, {-14, 18}}};
  Vec5 d = Vec5::Zero();
  d(kPhi0) = 1e-3;
  d(kRInv) = 1e-5;
  d(kTanL) = 2e-3;
  bool saturated = false;
  // dr -538, r_mid 195, dphi0 262, d(1/R) 168, dtanL 33: direction 262 - ((195 x 168 + 2^11) >> 12) = 254,
  // u (-538 x 254 + 2^13) >> 14 = -8, v (-538 x 33 + 2^9) >> 10 = -17
  const auto [du, dv] = moveDifferences(3.303, 2.778, d, f, saturated);
  CHECK(du == std::ldexp(-8., -14));
  CHECK(dv == std::ldexp(-17., -14));
  CHECK(!saturated);
  // a product at half a last place rounds upwards
  Vec5 t = Vec5::Zero();
  t(kTanL) = std::ldexp(512., -14);
  CHECK(moveDifferences(1., 1. + std::ldexp(1., -10), t, f, saturated).second == std::ldexp(1., -14));
  CHECK(moveDifferences(1. + std::ldexp(1., -10), 1., t, f, saturated).second == 0.);
  CHECK(!saturated);
  CHECK(moveDifferences(3.3, 3.3, d, f, saturated) == std::make_pair(0., 0.));
  moveDifferences(5.3, 2.8, d, f, saturated);
  CHECK(saturated);
}

TEST_CASE("brgbl payload: the final-fit table and the step-1 table are total", "[brgbl]") {
  const Payload& pl = payload();
  const FinalTable& table = *pl.finalTable;
  CHECK(table.size() == 3776);
  int own = 0;
  for (int pattern : {0x0F, 0x0C, 0x03, 0xC3, 0x34, 0x40, 0x01}) {
    const auto a = table.address(3, 1, 4, pattern);
    CHECK((a.pattern & pattern) != 0);
    CHECK(a.rule >= 0);
    CHECK(a.rule <= 3);
    own += a.rule == 0;
    const Entry& e = table.entry(table.entryNumber(a, 0));
    CHECK(e.pattern == a.pattern);
    CHECK(e.etaBin == a.etaBin);
    CHECK(e.ptBin == a.ptBin);
    CHECK(e.ladder == 0);
    CHECK(e.fits.size() == (size_t(1) << e.surfaces.size()) - 1);
  }
  CHECK(own > 0);
  const auto a = table.address(3, 1, 4, 0x0F);
  for (int ladder = 0; ladder < 16; ++ladder) {
    const int n = table.entryNumber(a, ladder);
    CHECK(table.entry(n).ladder == (ladder & a.pattern & 0x0F));
  }
  CHECK(pl.step1Table->size() == 26 * 4 * 96);
  CHECK(pl.step1Table->invalid() > 0);
}

TEST_CASE("brgbl reach rule", "[brgbl]") {
  const Params p{0., 0., 0.003, 0.2, 0.5};
  CHECK(reaches(kIL1, 2.8, 0., p, kFree, kD0Step));
  CHECK(reaches(kIL1, 2.8, -25., p, kFree, kD0Step));
  CHECK(!reaches(kIL1, 2.8, 0., Params{0., 0., 1.0, 0.2, 0.5}, kFree, kD0Step));
  CHECK(reaches(kID1, 10., 25.65, p, kFree, kD0Step));
  CHECK(!reaches(kID1, 10., -25.65, p, kFree, kD0Step));
  CHECK(!reaches(kID1, 10., 25.65, Params{0., 0., 0.003, 0.2, 1e-7}, kFree, kD0Step));
  CHECK(!reaches(kID1, 10., 25.65, Params{0., 0., 0.3, 0.2, 0.01}, kFree, kD0Step));

  // an inner candidate in the projection's window that the OT helix does not reach leaves the slots, not the count
  const Payload& pl = payload();
  const Chain chain(pl, true);
  OTTrack t;
  t.p = {0., 0., 0.4, 0.2, std::sinh(0.3)};
  t.pt = pl.model->kBend() / 0.4;
  t.eta = 0.3;
  Projection proj;
  proj.track = t.p;
  proj.track[kRInv] = 0.003;
  const double r = 5.9;
  ClusterStore store;
  store.add(kIL2,
            zAtR(r, proj.track, kFree),
            Cluster{r, phiAtR(r, proj.track), zAtR(r, proj.track, kFree), 0.2, t.p[kTanL], 0});
  store.finalize();
  const Windows w5 = chain.innerWindows(t, proj, store);
  REQUIRE(w5[kIL2].crossed);
  CHECK(w5[kIL2].count == 1);
  CHECK(w5[kIL2].slots.empty());
  CHECK(w5[kIL2].notReached);
}

TEST_CASE("brgbl chain: step 1 takes its first surface alone when the pair's entry is invalid", "[brgbl]") {
  const Payload& pl = payload();
  const Chain chain(pl, true);
  const std::array<double, 4> pts{{2.5, 4., 7., 15.}};
  for (int disc : {kID3, kID4})
    for (int e = 0; e < 26; ++e)
      for (int pb = 0; pb < 4; ++pb)
        for (int cls = 0; cls < 8; ++cls) {
          const int pattern = 1 << kIL3 | 1 << disc;
          if (pl.step1Table->find(e, pb, 16 * (cls + 1), pattern) || !pl.step1Table->find(e, pb, 0, 1 << kIL3))
            continue;
          double z0 = -20;
          while (z0 < 20 && pl.model->z0Class(z0) != cls)
            z0 += 0.05;
          REQUIRE(pl.model->z0Class(z0) == cls);
          OTTrack t;
          t.eta = (e + 0.5) * 0.1;
          t.pt = pts[pb];
          t.p = {0., z0, pl.model->kBend() / t.pt, 0.1, std::sinh(t.eta)};
          const Cluster outer3{10.23, 0.1, 5., 0.1, t.p[kTanL], 3}, outerDisc{12., 0.1, 41.25, 0.1, t.p[kTanL], 6};
          Windows w1{};
          w1[kIL3].slots.push_back(Candidate{&outer3, 0., 0., 0., 0., 0., 1e-3, -2e-3, 0});
          w1[disc].slots.push_back(Candidate{&outerDisc, 0., 0., 0., 0., 0., -1e-3, 3e-3, 0});
          OuterStage outer;
          outer.kept[kIL3] = {&w1[kIL3].slots[0], 0.9, -999};
          outer.kept[disc] = {&w1[disc].slots[0], 1., -999};
          const Projection p = chain.project(t, outer);
          CHECK(p.firstSurfaceOnly);
          CHECK(!p.invalidSetAvoided);
          CHECK(p.nOuter == 1);
          CHECK(p.step1.set == pl.step1Table->find(e, pb, 0, 1 << kIL3));
          CHECK(p.chi2Step1 >= 0.);
          return;
        }
  FAIL("no invalid two-surface step-1 entry with a valid first surface in the payload");
}

TEST_CASE("brgbl chain: stage 7 on a constructed track", "[brgbl]") {
  const Payload& pl = payload();
  const Constants& k = pl.constants;
  const FinalTable& table = *pl.finalTable;
  const Chain chain(pl, true);
  OTTrack t;
  t.eta = 0.35;
  t.pt = 4.;
  t.p = {0., 0.5, pl.model->kBend() / t.pt, 0.3, std::sinh(t.eta)};
  const double tl = t.p[kTanL];
  // IL1: top on the inner ladder, second on the outer one; IL2: top and second on the inner ladder
  const std::array<Cluster, 6> cl{{{2.78, 0.3, 1.1, 0.3, tl, 100},
                                   {3.30, 0.3, 1.3, 0.3, tl, 101},
                                   {5.91, 0.3, 2.6, 0.3, tl, 102},
                                   {5.95, 0.3, 2.6, 0.3, tl, 103},
                                   {10.23, 0.3, 4.2, 0.3, tl, 104},
                                   {14.42, 0.3, 5.8, 0.3, tl, 105}}};
  Windows w1{}, w5{};
  auto candidate = [](const Cluster& c, double u, double v, int rank) {
    return Candidate{&c, u, v, 0., 0., 0., u, v, rank};
  };
  for (auto [s, i, u, v] : {std::make_tuple(kIL3, 4, 2e-4, -3e-4), std::make_tuple(kIL4, 5, -1e-4, 2e-4)}) {
    w1[s].crossed = true;
    w1[s].count = 1;
    w1[s].slots.push_back(candidate(cl[i], u, v, 0));
  }
  w5[kIL1].crossed = w5[kIL2].crossed = true;
  w5[kIL1].count = w5[kIL2].count = 2;
  w5[kIL1].slots = {candidate(cl[0], 3e-4, 1e-3, 0), candidate(cl[1], -2e-3, 4e-3, 1)};
  w5[kIL2].slots = {candidate(cl[2], -2e-4, 5e-4, 0), candidate(cl[3], 8e-4, -2e-3, 1)};
  OuterStage outer;
  outer.kept[kIL3] = {&w1[kIL3].slots[0], 0.9, -999};
  outer.kept[kIL4] = {&w1[kIL4].slots[0], 0.8, -999};
  Rankings inner;
  for (int s : {kIL1, kIL2})
    inner[s] = Ranking{{0.9, 0.4}, &w5[s].slots[0], &w5[s].slots[1], 0.9, 0.4};
  const Projection p = chain.project(t, outer);

  const FinalFit f = chain.finalFit(t, outer, p, inner);
  CHECK(f.chosenPattern == 0x0F);
  const auto a = table.address(3, 1, pl.model->z0Class(0.5), 0x0F);
  CHECK(f.address.pattern == a.pattern);
  CHECK(f.fitSurfaces == (0x0F & a.pattern));
  REQUIRE(f.entry == table.entryNumber(a, 0));
  const Entry& e = table.entry(f.entry);
  REQUIRE(e.valid);
  auto expected = [&](const std::array<int, 4>& options, const std::pair<double, double>& move) {
    std::vector<double> x(2 * e.surfaces.size(), 0.);
    int group = 0, skips = 0;
    for (size_t j = 0; j < e.surfaces.size(); ++j) {
      const int s = e.surfaces[j];
      const int option = (f.fitSurfaces >> s & 1) ? options[s] : 2;
      if (option == 2) {
        group |= 1 << j;
        skips += (f.fitSurfaces >> s & 1);
        continue;
      }
      const Candidate& c = isOuter(s) ? *outer.kept[s].cluster : w5[s].slots[option];
      x[2 * j] = c.otU + (s == kIL1 && option == 1 ? move.first : 0.);
      x[2 * j + 1] = c.otDz + (s == kIL1 && option == 1 ? move.second : 0.);
    }
    const IntegerFit r =
        group == (1 << e.surfaces.size()) - 1 ? IntegerFit() : integerFit(e, group, x, false, k.integer);
    return std::make_pair(r, r.chi2 + k.priceWord * skips);
  };
  const auto [first, cost0] = expected({{0, 0, 0, 0}}, {0., 0.});
  CHECK(f.chi2[0] == first.chi2);
  CHECK(f.cost[0] == cost0);
  bool saturated = false;
  const auto move = moveDifferences(3.30, pl.model->ladderMedianRadius(kIL1, 0), first.d, k.move, saturated);
  CHECK(move.first != 0.);
  // combination 3: the second on IL1 (moved to the entry's ladder radius), the top on IL2
  CHECK(f.chi2[3] == expected({{1, 0, 0, 0}}, move).first.chi2);
  // combination 1: the second on IL2 (the same ladder, not moved)
  CHECK(f.chi2[1] == expected({{0, 1, 0, 0}}, {0., 0.}).first.chi2);
  // combination 2: IL2 left out by choice; combination 9: IL4 left out by choice
  CHECK(f.skips[2] == 1);
  CHECK(f.cost[2] == expected({{0, 2, 0, 0}}, {0., 0.}).second);
  CHECK(f.skips[9] == 1);
  CHECK(f.cost[9] == expected({{0, 0, 0, 2}}, {0., 0.}).second);
  CHECK(f.skips[26] == 3);
  int best = 0;
  for (int c = 1; c < kNCombinations; ++c)
    if (f.cost[c] < f.cost[best])
      best = c;
  CHECK(f.best == best);

  const TrackResult res = chain.result(t, w1, outer, p, w5, inner, f);
  CHECK(res.info.keptCombination == best);
  CHECK(res.info.entryNumber == f.entry);
  CHECK(res.info.entryPattern == e.pattern);
  CHECK(res.info.addressRule == a.rule);
  CHECK(bool(res.info.status & smartpixels::brgblstatus::kFitPerformed) == (res.info.fitPattern != 0));
  int group = 0;
  for (size_t j = 0; j < e.surfaces.size(); ++j)
    if (!(res.info.fitPattern >> e.surfaces[j] & 1))
      group |= 1 << j;
  if (res.info.fitPattern)
    for (int i = 0; i < kNPar; ++i)
      CHECK(res.info.variance[i] == float(double(e.fits[group].variance[i]) * k.varianceUnit[i]));
  for (int i = 0; i < kNPar; ++i)
    CHECK(res.fit[i] == std::clamp(t.p[i] + f.correction(i), -k.outputRange[i], k.outputRange[i]));
  CHECK(bool(res.surfaces[kIL1].flags & smartpixels::brgblflag::kMoved) == (f.option[kIL1] == 1));
  for (int s = kIL1; s <= kIL4; ++s)
    CHECK(bool(res.surfaces[s].flags & smartpixels::brgblflag::kInFit) == bool(res.info.fitPattern >> s & 1));
}

TEST_CASE("brgbl non-finite inputs: the track passes through, the bins are total", "[brgbl]") {
  CHECK(binIndex(std::nan(""), 0.1, 26) == 0);
  CHECK(binIndex(-1., 0.1, 26) == 0);
  CHECK(binIndex(0.35, 0.1, 26) == 3);
  CHECK(binIndex(2.55, 0.1, 26) == 25);
  CHECK(binIndex(std::numeric_limits<double>::infinity(), 0.1, 26) == 25);
  const Payload& pl = payload();
  const Chain chain(pl, true);
  CHECK(pl.model->sigma(kIL1, std::nan(""), 0) == pl.model->sigma(kIL1, 0., 0));
  CHECK(pl.model->prior(std::nan(""), 3.).allFinite());

  const Params p{0., 1., 3e-3, 0.3, 0.6};
  const double pt = 0.0114257 / 3e-3, nan = std::nan(""), inf = std::numeric_limits<double>::infinity();
  auto make = [&](Params q, double ptq, double var, double chi2, double mva) {
    Params v{};
    v.fill(var);
    return makeOTTrack(q, ptq, v, chi2, 0.5, 0.5, 5, mva, 0x3f);
  };
  // the store: a cluster on IL3 and one on IL1 near the track, one with an undefined direction, one at NaN radius and
  // one at NaN azimuth (both dropped)
  ClusterStore store;
  for (int s : {kIL1, kIL3}) {
    const double r = s == kIL1 ? 2.9 : 10.3;
    store.add(s, zAtR(r, p, kFree), Cluster{r, phiAtR(r, p), zAtR(r, p, kFree), dirPhiAtR(r, p, kFree), p[kTanL], s});
  }
  store.add(kIL2, zAtR(5.9, p, kFree), Cluster{5.9, phiAtR(5.9, p), zAtR(5.9, p, kFree), nan, inf, 7});
  store.add(kIL4, 5., Cluster{nan, phiAtR(14.5, p), 5., 0., 0., 8});
  store.add(kIL4, 5., Cluster{14.5, nan, 5., 0., 0., 9});
  store.finalize();
  CHECK(store.clusters(kIL4, 1).empty());
  REQUIRE(store.clusters(kIL2, 1).size() == 1);
  CHECK(store.clusters(kIL2, 1).front().dirPhi == kNoDirection);
  CHECK(store.clusters(kIL2, 1).front().dirCotTheta == kNoDirection);
  const OTTrack good = make(p, pt, 1e-6, 0.5, 0.5);
  REQUIRE(good.finite);
  REQUIRE_NOTHROW(chain.run(good, store));
  const TrackResult goodResult = chain.run(good, store);
  CHECK(!(goodResult.info.status & smartpixels::brgblstatus::kNonFiniteInput));
  CHECK(goodResult.surfaces[kIL2].windowCount == 1);

  std::vector<OTTrack> bad;
  for (int i = 0; i < kNPar; ++i)
    for (double x : {nan, inf}) {
      Params q = p;
      q[i] = x;
      bad.push_back(make(q, pt, 1e-6, 0.5, 0.5));
    }
  for (double x : {nan, inf, 0., -1.})
    bad.push_back(make(p, x, 1e-6, 0.5, 0.5));
  for (double x : {nan, inf}) {
    bad.push_back(make(p, pt, x, 0.5, 0.5));
    bad.push_back(make(p, pt, 1e-6, x, 0.5));
    bad.push_back(make(p, pt, 1e-6, 0.5, x));
  }
  Mat5 prior = pl.model->prior(0., 2.);
  for (const auto& t : bad) {
    CHECK(!t.finite);
    TrackResult res;
    REQUIRE_NOTHROW(res = chain.run(t, store));
    CHECK(res.info.status == smartpixels::brgblstatus::kNonFiniteInput);
    CHECK(res.info.keptCombination == -1);
    CHECK(res.info.attachedPattern == 0);
    for (int i = 0; i < kNPar; ++i) {
      const double unit = pl.constants.varianceUnit[i];
      CHECK(res.info.variance[i] == float(std::nearbyint(prior(i, i) / unit) * unit));
      CHECK((std::isnan(t.p[i]) ? std::isnan(res.fit[i]) : res.fit[i] == t.p[i]));
    }
  }
}

namespace {
  // A track at a given place of the address table with clusters placed by hand: the first cluster added to a surface
  // is its top (outer: kept), the second the inner surface's second candidate.
  struct Constructed {
    OTTrack t;
    std::deque<Cluster> clusters;
    Windows w1{}, w5{};
    OuterStage outer;
    Rankings inner;

    Constructed(const Model& m, int etaBin, int ptBin, int z0Class) {
      const std::array<double, 4> pts{{2.5, 4., 7., 15.}};
      t.eta = (etaBin + 0.5) * 0.1;
      t.pt = pts[ptBin];
      double z0 = -20;
      while (z0 < 20 && m.z0Class(z0) != z0Class)
        z0 += 0.05;
      t.p = {0., z0, m.kBend() / t.pt, 0.3, std::sinh(t.eta)};
    }
    Constructed(const Constructed&) = delete;
    void add(int s, double r, double u, double v) {
      clusters.push_back(Cluster{r, 0.3, 1., 0.3, t.p[kTanL], int(clusters.size())});
      Window& w = isOuter(s) ? w1[s] : w5[s];
      w.crossed = true;
      ++w.count;
      w.slots.push_back(Candidate{&clusters.back(), u, v, 0., 0., 0., u, v, int(w.slots.size())});
    }
    void finish() {
      for (int s = 0; s < kNSurf; ++s) {
        if (isOuter(s) && !w1[s].slots.empty())
          outer.kept[s] = {&w1[s].slots[0], 0.9, -999};
        if (!isOuter(s) && !w5[s].slots.empty()) {
          const bool second = w5[s].slots.size() > 1;
          inner[s] = Ranking{second ? std::vector<double>{0.9, 0.4} : std::vector<double>{0.9},
                             &w5[s].slots[0],
                             second ? &w5[s].slots[1] : nullptr,
                             0.9,
                             second ? 0.4 : -999.};
        }
      }
    }
  };

  constexpr std::array<double, 8> kSurfaceRadius{{2.78, 5.91, 10.23, 14.42, 8., 8., 8., 8.}};

  // The first place where the address table sends `pattern` to a stored pattern accepted by `want`.
  std::optional<std::array<int, 3>> findPlace(const FinalTable& table,
                                              int pattern,
                                              const std::function<bool(int)>& want) {
    for (int e = 0; e < 26; ++e)
      for (int p = 0; p < 4; ++p)
        for (int c = 0; c < 8; ++c)
          if (want(table.address(e, p, c, pattern).pattern))
            return std::array<int, 3>{{e, p, c}};
    return std::nullopt;
  }

  // The integer fit a combination should give: options per surface (0 top, 1 second, 2 left out), the second's move.
  IntegerFit expectedFit(const Payload& pl,
                         const Constructed& k,
                         const FinalFit& f,
                         const std::array<int, kNSurf>& options,
                         const std::pair<double, double>& move = {0., 0.}) {
    const Entry& e = pl.finalTable->entry(f.entry);
    std::vector<double> x(2 * e.surfaces.size(), 0.);
    int group = 0;
    for (size_t j = 0; j < e.surfaces.size(); ++j) {
      const int s = e.surfaces[j];
      const int o = (f.fitSurfaces >> s & 1) ? options[s] : 2;
      if (o == 2) {
        group |= 1 << j;
        continue;
      }
      const Candidate& c = isOuter(s) ? *k.outer.kept[s].cluster : k.w5[s].slots[o];
      x[2 * j] = c.otU + (o == 1 ? move.first : 0.);
      x[2 * j + 1] = c.otDz + (o == 1 ? move.second : 0.);
    }
    return group == (1 << e.surfaces.size()) - 1 ? IntegerFit() : integerFit(e, group, x, false, pl.constants.integer);
  }
}  // namespace

TEST_CASE("brgbl chain: a pair with one cluster, ties, the maximum cost, the move at the maximum cost", "[brgbl]") {
  const Payload& pl = payload();
  const Chain chain(pl, true);
  const int top = pl.constants.integer.chi2Max();
  const int pattern = 1 << kIL4 | 1 << kIL1 | 1 << kIL2;
  const auto place = findPlace(*pl.finalTable, pattern, [](int stored) { return stored >> kIL3 & 1; });
  REQUIRE(place);
  const auto [e, pb, cls] = *place;
  {
    // the outer pair has one cluster (IL4): "(top, left out)" keeps it, "(left out, top)" leaves it out; the inner
    // surfaces have no second, so every "second" option equals "top" and the earlier combination wins
    Constructed k(*pl.model, e, pb, cls);
    k.add(kIL4, 14.42, 2e-4, -3e-4);
    k.add(kIL1, 2.78, 3e-4, 1e-3);
    k.add(kIL2, 5.91, -2e-4, 5e-4);
    k.finish();
    const FinalFit f = chain.finalFit(k.t, k.outer, Projection(), k.inner);
    REQUIRE(f.best >= 0);
    CHECK(f.skips[9] == 0);
    CHECK(f.cost[9] == f.cost[0]);
    CHECK(f.skips[18] == 1);
    CHECK(f.cost[18] == expectedFit(pl, k, f, {{0, 0, 0, 2}}).chi2 + pl.constants.priceWord);
    CHECK(f.cost[1] == f.cost[0]);
    CHECK(f.cost[3] == f.cost[0]);
    int first = 0;
    for (int c = 1; c < kNCombinations; ++c)
      if (f.cost[c] < f.cost[first])
        first = c;
    CHECK(f.best == first);
    CHECK(f.best != 1);
    CHECK(f.best != 9);
  }
  {
    // every cluster far off: every combination keeps an outer cluster at the maximum cost, the first is kept
    Constructed k(*pl.model, 3, 1, 4);
    for (auto [s, r] : {std::make_pair(kIL3, 10.23),
                        std::make_pair(kIL4, 14.42),
                        std::make_pair(kIL1, 2.78),
                        std::make_pair(kIL2, 5.91)})
      k.add(s, r, 50., 50.);
    k.finish();
    const FinalFit f = chain.finalFit(k.t, k.outer, Projection(), k.inner);
    for (int c = 0; c < kNCombinations; ++c)
      CHECK(f.atMaximumCost[c]);
    CHECK(f.best == 0);
    const TrackResult res = chain.result(k.t, k.w1, k.outer, Projection(), k.w5, k.inner, f);
    CHECK(res.info.status & smartpixels::brgblstatus::kMaximumCost);
    CHECK(res.info.chi2 == float(std::ldexp(double(top), -pl.constants.integer.chi2FracBits)));
  }
  {
    // the top candidate on IL1 far off puts combination 0 at the maximum cost: the second on the other ladder is not
    // moved
    Constructed k(*pl.model, 3, 1, 4);
    k.add(kIL3, 10.23, 2e-4, -3e-4);
    k.add(kIL4, 14.42, -1e-4, 2e-4);
    k.add(kIL1, 2.78, 50., 50.);
    k.add(kIL1, 3.30, -2e-3, 4e-3);
    k.add(kIL2, 5.91, -2e-4, 5e-4);
    k.finish();
    const FinalFit f = chain.finalFit(k.t, k.outer, Projection(), k.inner);
    REQUIRE(f.chi2[0] == top);
    const IntegerFit unmoved = expectedFit(pl, k, f, {{1, 0, 0, 0}});
    CHECK(!unmoved.atMaximumCost());
    CHECK(f.chi2[3] == unmoved.chi2);
  }
}

TEST_CASE("brgbl final fit: the z differences moved to the step-1 d0", "[brgbl]") {
  const Payload& legacy = payload();
  const Payload& moved = step1Payload();
  Constructed k(*legacy.model, 3, 1, 4);
  k.add(kIL3, 10.23, 2e-4, -3e-4);
  k.add(kIL4, 14.42, -1e-4, 2e-4);
  k.add(kIL1, 2.78, 3e-4, 1e-3);
  k.add(kIL1, 3.30, -2e-3, 4e-3);
  k.add(kIL2, 5.91, -2e-4, 5e-4);
  k.finish();
  Projection p;
  p.track = k.t.p;
  p.track[kD0] = 0.4;
  const FinalFit fMoved = Chain(moved, true).finalFit(k.t, k.outer, p, k.inner);
  REQUIRE(fMoved.best >= 0);
  const TrackResult rMoved = Chain(moved, true).result(k.t, k.w1, k.outer, p, k.w5, k.inner, fMoved);
  const double arcTerm = k.t.p[kTanL] * (k.t.p[kD0] * k.t.p[kD0] - 0.4 * 0.4) / 2.;
  CHECK(fMoved.arcTerm == arcTerm);
  REQUIRE(arcTerm != 0.);
  CHECK(Chain(legacy, true).finalFit(k.t, k.outer, p, k.inner).arcTerm == 0.);
  CHECK(!fMoved.atMaximumCost[fMoved.best]);

  const FinalFit fLegacy = Chain(legacy, true).finalFit(k.t, k.outer, p, k.inner);
  CHECK(fMoved.correction != fLegacy.correction);
  const TrackResult rLegacy = Chain(legacy, true).result(k.t, k.w1, k.outer, p, k.w5, k.inner, fLegacy);

  // the same fit through the OT reference, with every candidate's z difference moved by hand
  for (Windows* w : {&k.w1, &k.w5})
    for (auto& win : *w)
      for (auto& c : win.slots)
        c.otDz = c.otDz - arcTerm / c.c->r;
  const FinalFit fHand = Chain(legacy, true).finalFit(k.t, k.outer, p, k.inner);
  CHECK(fMoved.best == fHand.best);
  CHECK(fMoved.chi2 == fHand.chi2);
  CHECK(fMoved.correction == fHand.correction);
  CHECK(fMoved.moved == fHand.moved);
  const TrackResult rHand = Chain(legacy, true).result(k.t, k.w1, k.outer, p, k.w5, k.inner, fHand);
  int fitted = 0;
  for (int s = 0; s < kNSurf; ++s)
    if (rMoved.surfaces[s].flags & smartpixels::brgblflag::kInFit) {
      ++fitted;
      CHECK(rMoved.surfaces[s].v == rHand.surfaces[s].v);
      CHECK(rMoved.surfaces[s].postV == rHand.surfaces[s].postV);
      if (rLegacy.surfaces[s].flags & smartpixels::brgblflag::kInFit &&
          rLegacy.surfaces[s].choice == rMoved.surfaces[s].choice)
        CHECK(rMoved.surfaces[s].v != rLegacy.surfaces[s].v);
    }
  CHECK(fitted >= 3);
}

TEST_CASE("brgbl chain: a cluster outside the stored pattern, and a third kept outer cluster, are attached unfitted",
          "[brgbl]") {
  const Payload& pl = payload();
  const Chain chain(pl, true);
  std::optional<std::array<int, 3>> place;
  int pattern = 0;
  for (int q = 1; q < 256 && !place; ++q) {
    const int outer = (q >> kIL3 & 1) + (q >> kIL4 & 1) + (q >> kID3 & 1) + (q >> kID4 & 1);
    const int inner = (q >> kIL1 & 1) + (q >> kIL2 & 1) + (q >> kID1 & 1) + (q >> kID2 & 1);
    if (outer > 2 || inner > 2)
      continue;
    place = findPlace(*pl.finalTable, q, [q](int stored) { return (stored & q) != q; });
    pattern = q;
  }
  REQUIRE(place);
  {
    Constructed k(*pl.model, (*place)[0], (*place)[1], (*place)[2]);
    for (int s = 0; s < kNSurf; ++s)
      if (pattern >> s & 1)
        k.add(s, kSurfaceRadius[s], 1e-4, 1e-4);
    k.finish();
    const FinalFit f = chain.finalFit(k.t, k.outer, Projection(), k.inner);
    CHECK(f.chosenPattern == pattern);
    CHECK(f.fitSurfaces == (pattern & f.address.pattern));
    const TrackResult res = chain.result(k.t, k.w1, k.outer, Projection(), k.w5, k.inner, f);
    for (int s = 0; s < kNSurf; ++s)
      if (pattern >> s & 1 && !(f.address.pattern >> s & 1)) {
        const auto& si = res.surfaces[s];
        CHECK(si.flags & smartpixels::brgblflag::kUsed);
        CHECK(!(si.flags & smartpixels::brgblflag::kInFit));
        CHECK(si.cxxU == float(std::pow(pl.model->sigma(s, std::abs(k.t.eta), 0), 2)));
        CHECK(!(res.info.fitPattern >> s & 1));
        CHECK(res.info.attachedPattern >> s & 1);
      }
  }
  {
    Constructed k(*pl.model, 3, 1, 4);
    k.add(kIL3, 10.23, 2e-4, -3e-4);
    k.add(kIL4, 14.42, -1e-4, 2e-4);
    k.add(kID3, 8., 1e-4, 1e-4);
    k.add(kIL1, 2.78, 3e-4, 1e-3);
    k.finish();
    const Projection p = chain.project(k.t, k.outer);
    CHECK(p.nOuter == 2);
    const FinalFit f = chain.finalFit(k.t, k.outer, p, k.inner);
    CHECK(!(f.chosenPattern >> kID3 & 1));
    const TrackResult res = chain.result(k.t, k.w1, k.outer, p, k.w5, k.inner, f);
    CHECK(res.surfaces[kID3].flags & smartpixels::brgblflag::kUsed);
    CHECK(!(res.surfaces[kID3].flags & smartpixels::brgblflag::kInFit));
  }
}

TEST_CASE("brgbl track MVAs: the passthrough tree for a track without a fitted cluster", "[brgbl]") {
  const Payload& pl = payload();
  const PayloadFiles files(kManifest);
  const mva::TrackMVAs mvas(files, *pl.model, true);
  const Chain chain(pl, true);
  ClusterStore empty;
  empty.finalize();
  const OTTrack t = makeOTTrack(
      {0.01, 2., 3e-3, -2.5, 0.7}, 0.0114257 / 3e-3, {1e-6, 1e-5, 1e-9, 1e-7, 1e-6}, 0.5, 0.5, 0.5, 5, 0.6, 0x3f);
  const TrackResult res = chain.run(t, empty);
  mva::TrackView v;
  v.ot = t;
  v.fit = res.fit;
  v.info = &res.info;
  v.surfaces = res.surfaces.data();
  const mva::Outputs out = mvas.evaluate(v);
  CHECK(out.passthrough);
  const auto x = mvas.sixInputs(mvas.quantities(v));
  CHECK(out.clean == mvas.clean(x, out.window, true));
  CHECK(mvas.clean(x, out.window, true) != mvas.clean(x, out.window, false));
  smartpixels::BRGBLTrackInfo fitted = res.info;
  fitted.fitPattern = 1 << kIL3;
  v.info = &fitted;
  CHECK(!mvas.evaluate(v).passthrough);
}

namespace {
  // A complete final-fit table of single-surface entries at (eta bin 0, pT bin 0), every address sent to the
  // lowest surface of its pattern; `defect` plants one fault.
  std::pair<nlohmann::json, nlohmann::json> tinyFinalTable(const std::string& defect) {
    nlohmann::json entries = nlohmann::json::array();
    auto entry = [&](int cf, int pattern, int ladder) {
      nlohmann::json fit{{"eK", {0, 0, 0, 0, 0}},
                         {"eP", 0},
                         {"K", std::vector<int64_t>(10, 1)},
                         {"P", {2, 0, 2}},
                         {"var", {1, 1, 1, 1, 1}}};
      entries.push_back({{"key", {0, 0, cf, pattern, ladder}},
                         {"valid", true},
                         {"u", {-8, -8}},
                         {"cxx", {1., 1.}},
                         {"fits", nlohmann::json::array({fit})}});
    };
    for (int s = kIL1; s <= kIL4; ++s) {
      entry(0, 1 << s, 0);
      entry(0, 1 << s, 1 << s);
    }
    for (int cf = 1; cf <= 8; ++cf)
      for (int s = kID1; s <= kID4; ++s)
        entry(cf, 1 << s, 0);
    const int n = 26 * 4 * 8 * 256;
    std::vector<int> pat(n, 0), e(n, 0), c(n, -1), p(n, 0), rule(n, 0);
    for (int i = 0; i < n; ++i) {
      const int q = i % 256, cls = i / 256 % 8;
      for (int s = 0; s < kNSurf && !pat[i]; ++s)
        if (q >> s & 1) {
          pat[i] = 1 << s;
          c[i] = isDisc(s) ? cls : -1;
        }
    }
    if (defect == "missing ladder")
      entries.erase(1);
    if (defect == "out of order")
      std::swap(entries[0], entries[1]);
    if (defect == "not stored")
      pat[3] = 0x03;
    if (defect == "loses every cluster")
      pat[1] = 0x02;
    if (defect == "stored number beyond its word")
      entries[0]["fits"][0]["K"][0] = int64_t(1) << 23;
    if (defect == "variance beyond its word")
      entries[0]["fits"][0]["var"][0] = 0;
    if (defect == "invalid entry")
      entries[0]["valid"] = false;
    return {nlohmann::json{{"schema", "brgbl-final-entries-1"}, {"entries", entries}},
            nlohmann::json{{"schema", "brgbl-final-address-1"},
                           {"shape", {26, 4, 8, 256}},
                           {"pat", pat},
                           {"e", e},
                           {"c", c},
                           {"p", p},
                           {"rule", rule}}};
  }
}  // namespace

TEST_CASE("brgbl tables: planted defects are refused when the payload is read", "[brgbl]") {
  const IntegerFormat format;
  {
    const auto [entries, address] = tinyFinalTable("");
    REQUIRE_NOTHROW(FinalTable(entries, address, format));
    const FinalTable table(entries, address, format);
    const auto a = table.address(5, 2, 3, 0x24);
    CHECK(a.pattern == 1 << kIL3);
    CHECK(table.entry(table.entryNumber(a, 1 << kIL3)).ladder == 1 << kIL3);
  }
  for (const auto& [defect, reason] : std::vector<std::pair<std::string, std::string>>{
           {"missing ladder", "an entry that is missing"},
           {"out of order", "not in bank order"},
           {"not stored", "not stored"},
           {"loses every cluster", "loses every cluster"},
           {"stored number beyond its word", "stored number beyond its word"},
           {"variance beyond its word", "variance beyond its word"},
           {"invalid entry", "an entry that is missing"}}) {
    INFO(defect);
    const auto [entries, address] = tinyFinalTable(defect);
    CHECK_THROWS_WITH(FinalTable(entries, address, format), Catch::Matchers::ContainsSubstring(reason));
  }

  nlohmann::json keys = nlohmann::json::array();
  const std::array<int, 4> outer{{kIL3, kIL4, kID3, kID4}};
  for (int a = 0; a < 4; ++a)
    for (int b = a; b < 4; ++b) {
      const int pattern = 1 << outer[a] | 1 << outer[b];
      const bool disc = pattern & 0xF0;
      for (int e = 0; e < 26; ++e)
        for (int p = 0; p < 4; ++p)
          for (int ladder = 0; ladder < 16; ++ladder)
            if ((ladder & ~pattern & 0x0F) == 0)
              for (int cls = disc ? 1 : 0; cls <= (disc ? 8 : 0); ++cls)
                keys.push_back({{"key", {e, p, ladder + 16 * cls, pattern}}, {"valid", false}});
    }
  const nlohmann::json step1{{"schema", "brgbl-step1-table-1"}, {"keys", keys}};
  REQUIRE_NOTHROW(Step1Table(step1));
  CHECK(Step1Table(step1).size() == 26 * 4 * 96);
  nlohmann::json missing = step1;
  missing["keys"].erase(17);
  CHECK_THROWS(Step1Table(missing));
}

TEST_CASE("brgbl output word: the in-fit mask and the payload's layout", "[brgbl]") {
  using namespace smartpixels::brgbl::mva;
  // the mask follows the entry's surfaces in surface order, whatever their indices
  CHECK(inFitMask(0x0F, 0x0F) == 0xF);
  CHECK(inFitMask(0x0F, 0x05) == 0x5);
  CHECK(inFitMask(0xC3, 1 << kIL2 | 1 << kID4) == 0xA);
  CHECK(inFitMask(0x34, 1 << kID1) == 0x2);
  CHECK(inFitMask(0x34, 1 << kIL1) == 0x0);
  CHECK(inFitMask(0, 0) == 0);
  CHECK(inFitMask(0xC3, 0) == 0);

  const Payload& pl = payload();
  const PayloadFiles files(kManifest);
  const mva::TrackMVAs mvas(files, *pl.model, true);
  const Word w(files.json("common_word192.json"), mvas.outputRanges(), 12);
  CHECK_THROWS_WITH(Word(files.json("common_word192.json"), mvas.outputRanges(), 11),
                    Catch::Matchers::ContainsSubstring("below the layout's 12-bit"));
  int used = 0;
  for (const auto& f : w.fields())
    used += f.bits;
  CHECK(used == 192);
  CHECK(w.fields()[w.field("setNumber")].bits == 12);
  CHECK(w.fields()[w.field("inFit")].bits == 4);
  CHECK(w.fields()[w.field("reserved")].bits == 2);
  CHECK(w.fields()[w.field("pattern")].bits == 8);
  CHECK(w.noSetCode() == 4095);
  CHECK(w.setNumberCode(int(pl.finalTable->size()) - 1) == int(pl.finalTable->size()) - 1);
  const int fChi2 = w.field("fitChi2");
  const auto& edges = w.fields()[fChi2].edges;
  REQUIRE(edges.size() == 16);
  CHECK(edges.front() == 0.);
  for (size_t k = 0; k < edges.size(); ++k) {
    CHECK(w.encode(fChi2, edges[k]) == int64_t(k));
    if (k > 0)
      CHECK(w.encode(fChi2, std::nextafter(edges[k], 0.)) == int64_t(k - 1));
  }
  // the top bin holds the maximum cost of a fit of two coordinates
  CHECK(w.encode(fChi2, std::ldexp(double(pl.constants.integer.chi2Max()), -pl.constants.integer.chi2FracBits) / 2) ==
        15);
  const int fMask = w.field("inFit");
  std::vector<int64_t> codes(w.fields().size(), 0);
  codes[fMask] = w.encode(fMask, inFitMask(0xC3, 0xC3));
  CHECK(w.unpack(w.pack(codes))[fMask] == 0xF);
}

TEST_CASE("brgbl forest: an input no split reads may be missing", "[brgbl]") {
  const auto dir = freshDirectory("brgbl_forest_unused");
  const std::string text =
      R"({"n_classes":2,"n_features":2,"n_trees":1,"max_depth":1,"init_predict":[0.25],"norm":1,)"
      R"("splitting_convention":"<","trees":[[{"feature":[0,-2,-2],"threshold":[0.5,-2,-2],"value":[0,-1,1],)"
      R"("children_left":[1,-1,-1],"children_right":[2,-1,-1]}]]})";
  const std::string path = (dir / "f.json").string();
  std::ofstream(path) << text;
  const Forest forest(path, text);
  CHECK(forest.splitsOn(0));
  CHECK(!forest.splitsOn(1));
  CHECK(forest.margin({0.4999f, std::nanf("")}) == forest.margin({0.4999f, 7.f}));
  CHECK_THROWS(forest.margin({std::nanf(""), 0.f}));
  std::filesystem::remove_all(dir);
}

TEST_CASE("brgbl sensor frame: the predicted local slopes", "[brgbl]") {
  // a barrel module at azimuth phi: local x along the azimuth, local y along z, the normal outwards
  const double phi = 0.7;
  Cluster c{10.33, phi, 0., 0., 0., 0};
  c.ex = {{-std::sin(phi), std::cos(phi), 0.}};
  c.ey = {{0., 0., 1.}};
  c.ez = {{std::cos(phi), std::sin(phi), 0.}};
  // a straight track along the module's normal: no bending slope, cot beta = tan lambda
  const Params straight{0., 0., 0., phi, 0.5};
  auto [pa, pb] = predictedSlopes(c, straight, kFree);
  CHECK(pa == Catch::Approx(0.).margin(1e-15));
  CHECK(pb == Catch::Approx(0.5).epsilon(1e-15));
  // a curved track: its direction at r has turned by -(1/R) s(r); the bending slope is tan of that turn
  const Params curved{0., 0., 2e-3, phi, -1.2};
  std::tie(pa, pb) = predictedSlopes(c, curved, kFree);
  const double turn = dirPhiAtR(c.r, curved, kFree) - phi;
  CHECK(pa == Catch::Approx(std::tan(turn)).epsilon(1e-12));
  CHECK(pb == Catch::Approx(-1.2 / std::cos(turn)).epsilon(1e-12));
  // a direction in the module plane has no slope
  c.ez = {{0., 0., 1.}};
  std::tie(pa, pb) = predictedSlopes(c, Params{0., 0., 0., phi, 0.}, kFree);
  CHECK((std::isnan(pa) && std::isnan(pb)));
}

TEST_CASE("brgbl model: the kept angle widths, and no width that is not finite", "[brgbl]") {
  if (!havePayload())
    SKIP("the BR-GBL payload is not installed in this area");
  const PayloadFiles files(edm::FileInPath(kManifest).fullPath());
  const auto j = files.json(files.prefix() + "model.json");
  const std::string oldKey = "sigma_noise_cm (surface index, |eta| bin of 0.4, coordinate u/v/dcot/dphi)",
                    newKey = "sigma_noise_cm (surface index, |eta| bin of 0.4, coordinate)";
  const Model both(j);
  for (int c = 0; c < Model::kNCoordinates; ++c)
    CHECK(both.hasWidth(c));
  // the bending slope only: u, v and the cot alpha residual's width (the dphi slot)
  auto kept = [&](const std::vector<std::string>& names, const std::vector<int>& from) {
    nlohmann::json k = j;
    k.erase(oldKey);
    k["sigma_noise_coordinates"] = names;
    nlohmann::json sig = nlohmann::json::array();
    for (const auto& s : j.at(oldKey)) {
      nlohmann::json bins = nlohmann::json::array();
      for (const auto& b : s) {
        nlohmann::json w = nlohmann::json::array();
        for (int i : from)
          w.push_back(b.at(i));
        bins.push_back(w);
      }
      sig.push_back(bins);
    }
    k[newKey] = sig;
    return k;
  };
  const Model alpha(kept({"u", "v", "dphi (the cot alpha residual)"}, {0, 1, 3}));
  CHECK((alpha.hasWidth(Model::kU) && alpha.hasWidth(Model::kV) && !alpha.hasWidth(Model::kDCot) &&
         alpha.hasWidth(Model::kDPhi)));
  for (int s = 0; s < kNSurf; ++s) {
    CHECK(alpha.sigma(s, 1.0, Model::kDPhi) == both.sigma(s, 1.0, Model::kDPhi));
    CHECK(alpha.sigma(s, 1.0, Model::kU) == both.sigma(s, 1.0, Model::kU));
    CHECK(std::isnan(alpha.sigma(s, 1.0, Model::kDCot)));
  }
  const Model none(kept({"u", "v"}, {0, 1}));
  CHECK((!none.hasWidth(Model::kDCot) && !none.hasWidth(Model::kDPhi)));
  CHECK_THROWS(Model(kept({"v", "u"}, {1, 0})));
  CHECK_THROWS(Model(kept({"u", "v", "u"}, {0, 1, 0})));
  CHECK_THROWS(Model(kept({"u", "v", "dphi"}, {0, 1})));
  nlohmann::json bad = j;
  bad[oldKey][3][2][2] = std::numeric_limits<double>::quiet_NaN();
  CHECK_THROWS_WITH(Model(bad), Catch::Matchers::ContainsSubstring("not finite"));
  bad = j;
  bad[oldKey][0][0][0] = 0.;
  CHECK_THROWS(Model(bad));
}

TEST_CASE("brgbl sensor frame: the angle payloads and their windows", "[brgbl]") {
  const std::string base = "L1Trigger/Phase3SmartPixels/data/brgbl_v1_four_surface_integer_elements_angle_";
  for (const auto& [name, alpha, beta] : {std::make_tuple("both_angles_local", true, true),
                                          std::make_tuple("bending_only", true, false),
                                          std::make_tuple("nonbending_only", false, true),
                                          std::make_tuple("no_angles", false, false)}) {
    INFO(name);
    std::string manifest;
    try {
      manifest = edm::FileInPath(base + name + "/manifest.json").fullPath();
    } catch (const cms::Exception&) {
      SKIP("the angle-scenario payloads are not installed in this area");
    }
    const Payload pl(manifest);
    CHECK(pl.angleForm == AngleForm::kLocal);
    CHECK((pl.keepAlpha == alpha && pl.keepBeta == beta));
    CHECK((pl.model->hasWidth(Model::kDPhi) == alpha && pl.model->hasWidth(Model::kDCot) == beta));
    const PayloadFiles files(manifest);
    REQUIRE_NOTHROW(mva::TrackMVAs(files, *pl.model, true));
    // no forest splits on a removed angle's candidate input (the dct slot 2, the dph slot 3)
    for (int s : {kIL3, kIL4, kIL1, kIL2, kID1, kID2}) {
      CHECK((beta || !pl.rankers[s]->splitsOn(2)));
      CHECK((alpha || !pl.rankers[s]->splitsOn(3)));
    }
    for (int k : {2, 9})
      CHECK((beta || !pl.pairRanker->splitsOn(k)));
    for (int k : {3, 10})
      CHECK((alpha || !pl.pairRanker->splitsOn(k)));

    // one cluster on IL3 where a straight track crosses it: each kept slope against the predicted one
    const Chain chain(pl, true);
    OTTrack t;
    t.p = {0., 0., 1e-4, 0.3, 0.4};
    t.pt = 0.0114257 / 1e-4;
    t.eta = std::asinh(0.4);
    const double r = 10.33, phiRef = phiAtR(r, t.p);
    Cluster c{r, phiRef, zAtR(r, t.p, kFree), 0., 0., 0};
    c.ex = {{-std::sin(phiRef), std::cos(phiRef), 0.}};
    c.ey = {{0., 0., 1.}};
    c.ez = {{std::cos(phiRef), std::sin(phiRef), 0.}};
    c.cotAlpha = alpha ? 0.05 : std::numeric_limits<double>::quiet_NaN();
    c.cotBeta = beta ? 0.3 : std::numeric_limits<double>::quiet_NaN();
    ClusterStore store;
    store.add(kIL3, c.z, c);
    store.finalize();
    const Windows w = chain.otWindows(t, store);
    REQUIRE(w[kIL3].slots.size() == 1);
    const auto [pa, pb] = predictedSlopes(c, t.p, kFree);
    const Candidate& k = w[kIL3].slots[0];
    CHECK((beta ? k.dct == std::clamp(0.3 - pb, -50., 50.) : std::isnan(k.dct)));
    CHECK((alpha ? k.dph == 0.05 - pa : std::isnan(k.dph)));
  }
}

TEST_CASE("brgbl detector scenarios: the surfaces a scenario switches off", "[brgbl]") {
  CHECK(switchedOffSurfaces("AAAA") == 0);
  CHECK(switchedOffSurfaces("IAAA") == (1 << kIL1 | 1 << kID1));
  CHECK(switchedOffSurfaces("AIAA") == (1 << kIL2 | 1 << kID2));
  CHECK(switchedOffSurfaces("AAIA") == (1 << kIL3 | 1 << kID3));
  CHECK(switchedOffSurfaces("AAAI") == (1 << kIL4 | 1 << kID4));
  CHECK(switchedOffSurfaces("IIAA") == (1 << kIL1 | 1 << kIL2 | 1 << kID1 | 1 << kID2));
  for (const char* bad : {"IIII", "AAA", "AAAAA", "AAAX", "aaaa", ""})
    CHECK(!switchedOffSurfaces(bad));
}

TEST_CASE("brgbl manifest: the detector and quantization scenarios", "[brgbl]") {
  CHECK(payload().files.detectorScenario() == "AAAA");
  CHECK(payload().files.quantizationScenario() == "notruncfloat");
  CHECK(payload().files.offSurfaces() == 0);
  const Payload& aaai = scenarioPayload("AAAI");
  CHECK(aaai.files.detectorScenario() == "AAAI");
  CHECK(aaai.files.offSurfaces() == (1 << kIL4 | 1 << kID4));
  CHECK_NOTHROW(aaai.files.requireScenarios("AAAI", "notruncfloat"));
  CHECK_THROWS_WITH(aaai.files.requireScenarios("AAAA", "notruncfloat"),
                    Catch::Matchers::ContainsSubstring("is the payload of AAAI notruncfloat, the set is AAAA"));
  CHECK_THROWS(aaai.files.requireScenarios("AAAI", "trunc4744"));

  const std::filesystem::path tmp = freshDirectory("brgbl_scenario_manifest_test");
  const auto man = manifestIn(tmp);
  auto read = [&](const nlohmann::json& m) {
    std::ofstream(tmp / "manifest.json") << m.dump();
    return Payload((tmp / "manifest.json").string());
  };
  auto refused = [&](const nlohmann::json& m, const std::string& reason) {
    try {
      read(m);
      FAIL("a manifest refused for " + reason + " was accepted");
    } catch (const cms::Exception& e) {
      CHECK(e.category() == "Configuration");
      CHECK(std::string(e.what()).find(reason) != std::string::npos);
    }
  };
  auto with = [&](const std::string& key, const nlohmann::json& value) {
    auto m = man;
    m[key] = value;
    return m;
  };
  auto without = [&](const std::string& key) {
    auto m = man;
    m.erase(key);
    return m;
  };
  CHECK(read(without("detector_scenario")).files.detectorScenario() == "AAAA");
  // the AAAA files named as another scenario's
  refused(with("detector_scenario", "AAAI"), "file_prefix");
  refused(with("quantization_scenario", "trunc4744"), "file_prefix");
  for (const nlohmann::json& bad : {nlohmann::json("IIII"), nlohmann::json("AAAX"), nlohmann::json(4)})
    refused(with("detector_scenario", bad), "detector_scenario");
  refused(without("quantization_scenario"), "quantization_scenario");

  // optional for AAAA, required of a detector scenario's payload
  const auto rules = scenarioRules();
  CHECK_NOTHROW(read(with("chain_version", rules)));
  for (const auto& [key, value] :
       {std::make_pair("round_lists", "reassigned"), std::make_pair("switched_off_window", "open")}) {
    auto r = rules;
    r[key] = value;
    refused(with("chain_version", r), "\"" + std::string(key) + "\"");
  }
  std::filesystem::remove_all(tmp);
  const std::filesystem::path dir = freshDirectory("brgbl_scenario_rules_test");
  const auto aaaiMan = scenarioManifestIn(dir, "AAAI");
  auto readAAAI = [&](const nlohmann::json& m) {
    std::ofstream(dir / "manifest.json") << m.dump();
    return Payload((dir / "manifest.json").string());
  };
  CHECK_THROWS_WITH(readAAAI(aaaiMan), Catch::Matchers::ContainsSubstring("names no chain_version"));
  for (const char* key : {"switched_off_window", "round_lists"}) {
    auto m = aaaiMan;
    m["chain_version"] = rules;
    m["chain_version"].erase(key);
    CHECK_THROWS_WITH(readAAAI(m), Catch::Matchers::ContainsSubstring("\"" + std::string(key) + "\""));
  }
  auto m = aaaiMan;
  m["chain_version"] = rules;
  CHECK(readAAAI(m).files.offSurfaces() == (1 << kIL4 | 1 << kID4));
  std::filesystem::remove_all(dir);
}

TEST_CASE("brgbl detector scenarios: a switched-off surface is never fetched or crossed", "[brgbl]") {
  const Payload& aaaa = payload();
  const Payload& aaai = scenarioPayload("AAAI");
  OTTrack t;
  t.p = {0., 0., 1e-4, 0.4, 4.};
  t.pt = 0.0114257 / 1e-4;
  t.eta = std::asinh(4.);
  ClusterStore store;
  addDiscClusters(store, kID3, 41.57, t.p, 0);
  addDiscClusters(store, kID4, 52.97, t.p, 10);
  store.finalize();

  // AAAI: ID4 off, so the disc pair ranker scores ID3 alone
  {
    const Chain chain(aaai, true);
    const Windows w = chain.otWindows(t, store);
    CHECK(w[kID3].crossed);
    CHECK(!w[kID4].crossed);
    CHECK(w[kID4].count == 0);
    CHECK(w[kID4].slots.empty());
    const OuterStage outer = chain.rankOuter(t, w);
    CHECK(outer.pairType == 1);
    REQUIRE(outer.pairs.size() == 4);
    for (int k = 0; k < 4; ++k)
      CHECK(outer.pairs[k].members == std::array<int, 2>{{k, kPairNotCrossed}});
    const TrackResult res = chain.run(t, store);
    CHECK(!(res.surfaces[kID4].flags & smartpixels::brgblflag::kCrossed));
    CHECK((res.info.crossedPattern >> kID4 & 1) == 0);
    CHECK(res.surfaces[kID4].clusterIndex == -1);
    if (outer.pairScore >= aaai.constants.pairThreshold) {
      CHECK(res.info.nOuterStep1 == 1);
      CHECK((res.surfaces[kID3].clusterIndex >= 0 && res.surfaces[kID3].clusterIndex < 4));
    } else
      CHECK(res.info.nOuterStep1 == 0);
  }
  CHECK((Chain(aaaa, true).run(t, store).info.crossedPattern >> kID4 & 1) == 1);

  // AAIA: ID3 off, so the disc pair ranker scores ID4 alone
  {
    const Chain chain(scenarioPayload("AAIA"), true);
    const OuterStage outer = chain.rankOuter(t, chain.otWindows(t, store));
    CHECK(outer.pairType == 1);
    REQUIRE(outer.pairs.size() == 4);
    for (int k = 0; k < 4; ++k)
      CHECK(outer.pairs[k].members == std::array<int, 2>{{kPairNotCrossed, k}});
  }

  // the pair type comes from the first crossed outer surface that is on: IL4 here, which AAAI switches off
  OTTrack b;
  b.p = {0., -31., 1e-4, 0.4, 1.};
  b.pt = 0.0114257 / 1e-4;
  b.eta = std::asinh(1.);
  ClusterStore none;
  none.finalize();
  for (const auto& [pl, type] : {std::make_pair(&aaaa, 0), std::make_pair(&aaai, -1)}) {
    const Chain chain(*pl, true);
    CHECK(chain.rankOuter(b, chain.otWindows(b, none)).pairType == type);
  }

  // IAAA: IL1 off, no window there even for a cluster on the track
  OTTrack c;
  c.p = {0., 0., 1e-4, 0.4, 0.3};
  c.pt = 0.0114257 / 1e-4;
  c.eta = std::asinh(0.3);
  const double r = 2.85, z = zAtR(r, c.p, kFree), phi = phiAtR(r, c.p);
  ClusterStore inner;
  inner.add(kIL1, z, Cluster{r, phi, z, dirPhiAtR(r, c.p, kFree), 0.3, 7});
  inner.finalize();
  for (const auto& [pl, on] : {std::make_pair(&aaaa, true), std::make_pair(&scenarioPayload("IAAA"), false)}) {
    const Chain chain(*pl, true);
    const Windows w1 = chain.otWindows(c, inner);
    const Projection p = chain.project(c, chain.rankOuter(c, w1));
    REQUIRE(p.nProjection == 0);
    const Windows w5 = chain.innerWindows(c, p, inner);
    CHECK(w1[kIL1].crossed == on);
    CHECK(w5[kIL1].crossed == on);
    CHECK(w5[kIL1].slots.size() == (on ? 1u : 0u));
  }
}

TEST_CASE("brgbl detector scenarios: a track with clusters on every layer", "[brgbl]") {
  OTTrack t;
  t.p = {0., 0., 1e-4, 0.4, 0.3};
  t.pt = 0.0114257 / 1e-4;
  t.eta = std::asinh(0.3);
  ClusterStore store;
  for (int s = kIL1; s <= kIL4; ++s) {
    const double r = payload().constants.barrelR[s], z = zAtR(r, t.p, kFree);
    store.add(s, z, Cluster{r, phiAtR(r, t.p), z, dirPhiAtR(r, t.p, kFree), t.p[kTanL], s});
  }
  store.finalize();
  const int barrel = 1 << kIL1 | 1 << kIL2 | 1 << kIL3 | 1 << kIL4;
  const TrackResult all = Chain(payload(), true).run(t, store);
  CHECK((all.info.crossedPattern & barrel) == barrel);
  CHECK((all.info.attachedPattern & barrel) != 0);
  // an empty inner round (IIAA), an empty outer round (AAII), and a switched-off surface between two that are on
  for (const char* detector : {"AIAA", "IIAA", "AAII"}) {
    INFO(detector);
    const Payload& pl = scenarioPayload(detector);
    const int off = pl.files.offSurfaces();
    const TrackResult res = Chain(pl, true).run(t, store);
    CHECK((res.info.crossedPattern & barrel) == (barrel & ~off));
    CHECK((res.info.attachedPattern & barrel & ~off) != 0);
    CHECK((res.info.attachedPattern & off) == 0);
    CHECK((res.info.fitPattern & off) == 0);
    for (int s = 0; s < kNSurf; ++s)
      if (off >> s & 1)
        CHECK(res.surfaces[s].clusterIndex == -1);
  }
}
