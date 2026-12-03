// SmartPixels output emulation on inputs built in the test: the quantizers, pT from the bending angle, the cap,
// the range groups and truncfloat's link-edge saturation. The payload cases need the output payload on the CMSSW
// search path and are skipped without it.
#include "catch2/catch_all.hpp"
#include "FWCore/ParameterSet/interface/FileInPath.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsOutputEmulator.h"

#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <map>
#include <set>
#include <string>
#include <vector>

using namespace smartpixels::outputs;

namespace {
  constexpr const char* kManifest = "L1Trigger/Phase3SmartPixels/data/smartpixels_outputs/v2/manifest.json";
  std::string payloadManifest() {
    try {
      return edm::FileInPath(kManifest).fullPath();
    } catch (...) {
      SKIP("the output payload " << kManifest << " is not on the CMSSW search path (an external data area)");
    }
    return "";
  }
  const Payload& payload() {
    static const Payload p = [] {
      Payload q;
      q.load(payloadManifest());
      return q;
    }();
    return p;
  }
  bool closeRel(double a, double b, double rel) {
    if (a == b)
      return true;
    return std::abs(a - b) <= rel * std::max(std::abs(a), std::abs(b));
  }
}  // namespace

TEST_CASE("position and angle quantizers at their boundaries", "[outputs]") {
  // cell edges at x0 + (k + phase) step; exact binary fractions, so the edge itself is representable
  const double x0 = -0.5, step = 0.0625, phase = 0.25, edge = x0 + phase * step;
  auto q = quantizePosition(edge, x0, step, phase);
  REQUIRE((q.index == 0 && q.q == x0 + 0.75 * step));
  q = quantizePosition(std::nextafter(edge, -1.), x0, step, phase);
  REQUIRE((q.index == -1 && q.q == x0 - 0.25 * step));
  for (int i = 0; i < 1000; ++i) {
    const double x = -0.6 + 0.24 * i / 1000.;
    const auto c = quantizePosition(x, x0, step, phase);
    REQUIRE(std::abs(c.q - x) <= 0.5 * step * (1. + 1e-12));
    REQUIRE(c.index == static_cast<int64_t>(std::floor((x - x0) / step - phase)));
  }

  // 4 bits: 14 value codes of 0.0625 on [0, 0.875), code -1 below, code 14 at and above the top
  const double lo = 0., hi = 0.875;
  REQUIRE((quantizeAngle(std::nextafter(lo, -1.), lo, hi, 4).flag == -1 &&
           quantizeAngle(std::nextafter(lo, -1.), lo, hi, 4).code == -1 &&
           quantizeAngle(std::nextafter(lo, -1.), lo, hi, 4).q == lo));
  REQUIRE((quantizeAngle(hi, lo, hi, 4).flag == 1 && quantizeAngle(hi, lo, hi, 4).code == 14 &&
           quantizeAngle(hi, lo, hi, 4).q == hi));
  REQUIRE((quantizeAngle(lo, lo, hi, 4).flag == 0 && quantizeAngle(lo, lo, hi, 4).code == 0 &&
           quantizeAngle(lo, lo, hi, 4).q == 0.03125));
  REQUIRE((quantizeAngle(0.1875, lo, hi, 4).code == 3 && quantizeAngle(0.1875, lo, hi, 4).q == 0.21875));
  REQUIRE((quantizeAngle(std::nextafter(0.1875, 0.), lo, hi, 4).code == 2 &&
           quantizeAngle(std::nextafter(0.1875, 0.), lo, hi, 4).q == 0.15625));
  REQUIRE(quantizeAngle(std::nextafter(hi, 0.), lo, hi, 4).code == 13);
  for (int i = 0; i < 1000; ++i) {
    const double v = -1. + 2. * i / 1000.;
    const auto a = quantizeAngle(v, -1., 1., 3);
    REQUIRE((a.flag != 0 || (a.code >= 0 && a.code <= 5 && std::abs(a.q - v) <= (1. / 6.) * (1. + 1e-12))));
  }
}

TEST_CASE("2^N + 1 position values per sub-area with the grid offset", "[outputs]") {
  for (const double stepUm : {150.0, 18.75}) {
    const double s = stepUm * 1e-4, x0 = -0.84;
    std::set<int64_t> idx;
    for (int i = 0; i < 20000; ++i) {
      const double phase = (i % 97) / 97.0, x = x0 + 0.24 * (i / 20000.0);
      idx.insert(quantizePosition(x, x0, s, phase).index);
    }
    REQUIRE(static_cast<double>(idx.size()) == std::round(0.24 / s) + 1);
  }
}

TEST_CASE("pT from the bending angle of a barrel module", "[outputs]") {
  // a track from the origin crosses radius r at the angle psi to the radial direction, sin psi = r / (2 R),
  // and the bending angle is cot = tan psi: r = 10 cm, cot = 0.75 gives sin psi = 0.6 and pT = kpt r / 1.2
  const double kpt = 0.012, r = 10.;
  for (double phi : {0., 0.7, -2.5}) {
    const std::array<double, 3> ex{{-std::sin(phi), std::cos(phi), 0.}}, ez{{std::cos(phi), std::sin(phi), 0.}};
    INFO("phi " << phi);
    REQUIRE(closeRel(ptFromBendingAngle(0.75, phi, r, 0., ex, ez, kpt), 0.1, 1e-12));
    REQUIRE(closeRel(ptFromBendingAngle(-0.75, phi, r, 0., ex, ez, kpt), 0.1, 1e-12));
    REQUIRE(closeRel(ptFromBendingAngle(0.75, phi, r, 5., ex, ez, kpt), 0.1, 1e-12));
    REQUIRE(ptFromBendingAngle(std::nan(""), phi, r, 0., ex, ez, kpt) == 0.);
  }
}

TEST_CASE("emulator settings equal the shipped arms.json", "[outputs]") {
  const auto& p = payload();
  std::ifstream in(std::filesystem::path(payloadManifest()).parent_path() / "arms.json");
  REQUIRE(in.good());
  const auto reg = nlohmann::json::parse(in);
  std::map<std::string, nlohmann::json> specs;
  for (const auto& a : reg.at("arms"))
    specs[a.at("name").get<std::string>()] = a.at("spec");
  REQUIRE(p.scenarios.size() == 3);
  for (const auto& [name, key] : {std::pair{"truncfloat", "network_float"},
                                  std::pair{"trunc4744", "up_y_7b"},
                                  std::pair{"trunc4444", "alloc_4444"}}) {
    const auto& s = p.scenarios.at(name);
    const auto& sp = specs.at(key);
    REQUIRE(s.registryKey == key);
    auto num = [&](const char* k) { return sp.contains(k) && !sp.at(k).is_null() ? sp.at(k).get<double>() : 0.; };
    REQUIRE(s.stepXum == num("step_x_um"));
    REQUIRE(s.stepYum == num("step_y_um"));
    REQUIRE(s.bitsA == static_cast<int>(num("bits_alpha")));
    REQUIRE(s.bitsB == static_cast<int>(num("bits_beta")));
    REQUIRE(sp.at("cap").get<std::string>() == "pt");
    REQUIRE(sp.at("angles").get<std::string>() == "network");
    REQUIRE(sp.at("send").get<std::vector<std::string>>() == std::vector<std::string>{"alpha", "beta"});
  }
  REQUIRE(p.scenarios.at("truncfloat").stepXum == 0.);
  REQUIRE(p.scenarios.at("trunc4744").stepYum == 18.75);
  REQUIRE(p.scenarios.at("trunc4444").stepYum == 150.);
}

namespace {
  std::pair<const ModuleInfo*, const ModuleInfo*> twoModules() {
    const ModuleInfo *b = nullptr, *d = nullptr;
    for (const auto& [id, m] : payload().modules()) {
      if (!m.disc && m.surface == 1 && (!b || id < b->detId))
        b = &m;
      if (m.disc && m.surface == 11 && (!d || id < d->detId))
        d = &m;
    }
    REQUIRE(b != nullptr);
    REQUIRE(d != nullptr);
    return {b, d};
  }
  ClusterIn cluster(const ModuleInfo& m, float x, float y, float cotAlpha) {
    ClusterIn c;
    c.detId = m.detId;
    c.localX = x;
    c.localY = y;
    c.cotAlpha = cotAlpha;
    c.cotBeta = 0.1f;
    c.hasAlpha = std::isfinite(cotAlpha);
    c.hasBeta = true;
    c.globalR = 3.0f;
    c.globalPhi = 0.2f;
    c.globalZ = 1.0f;
    c.ex = {-std::sin(0.2), std::cos(0.2), 0.};
    c.ez = {std::cos(0.2), std::sin(0.2), 0.};
    return c;
  }
}  // namespace

TEST_CASE("the cap: by pT per sub-area, ties by the hash, no bending angle last; lower caps nested", "[outputs]") {
  const auto [b, d] = twoModules();
  const Emulator emu(payload());
  std::vector<ClusterIn> in;
  // six clusters in one sub-area with one hash (the same module and index): two without a bending angle, and two
  // of equal pT on the rank boundary, where the earlier one is sent
  in.push_back(cluster(*b, 0.01f, 0.01f, 0.05f));
  in.push_back(cluster(*b, 0.02f, 0.02f, 0.07f));
  in.push_back(cluster(*b, 0.03f, 0.03f, std::nanf("")));
  in.push_back(cluster(*b, 0.04f, 0.04f, std::nanf("")));
  in.push_back(cluster(*b, 0.05f, 0.05f, 0.10f));
  in.push_back(cluster(*b, 0.05f, 0.05f, 0.10f));
  std::vector<ClusterBase> base;
  emu.base(1, 1, 1, in, base);
  for (const auto& x : base)
    REQUIRE((x.tx == base[0].tx && x.ty == base[0].ty));
  REQUIRE(base[4].hash == base[5].hash);
  REQUIRE(base[2].ptBend == 0.);
  REQUIRE(base[3].ptBend == 0.);
  REQUIRE(base[0].ptBend > base[1].ptBend);
  REQUIRE(base[1].ptBend > base[4].ptBend);
  REQUIRE(base[4].ptBend == base[5].ptBend);
  REQUIRE(base[0].capRank == 0);
  REQUIRE(base[1].capRank == 1);
  REQUIRE(base[4].capRank == 2);
  REQUIRE(base[5].capRank == 3);
  REQUIRE(std::min(base[2].capRank, base[3].capRank) == 4);
  const auto& tf = payload().scenarios.at("truncfloat");
  REQUIRE(tf.capPerSubarea == 3);
  for (int cap = 1; cap <= 3; ++cap) {
    Scenario s = tf;
    s.capPerSubarea = cap;
    for (size_t i = 0; i < in.size(); ++i)
      REQUIRE(emu.emulate(s, in[i], base[i]).sent == (base[i].capRank < cap));
  }
  in.push_back(cluster(*b, 0.30f, 0.01f, 0.5f));
  emu.base(1, 1, 1, in, base);
  REQUIRE(base[6].capRank == 0);
  REQUIRE(base[6].tx != base[0].tx);
}

TEST_CASE("the range group comes from the cluster's own z side", "[outputs]") {
  const auto [b, d] = twoModules();
  const Emulator emu(payload());
  std::vector<ClusterIn> in{cluster(*b, 0.01f, 0.0002f, 0.1f), cluster(*b, 0.01f, -0.0002f, 0.1f)};
  in[0].globalZ = 0.0075f;
  in[1].globalZ = -0.0075f;
  std::vector<ClusterBase> base;
  emu.base(1, 1, 1, in, base);
  REQUIRE(base[0].link == payload().linkCode(*b, 0.0075));
  REQUIRE(base[1].link == payload().linkCode(*b, -0.0075));
  REQUIRE(base[0].link - base[1].link == 10);
  const auto& s = payload().scenarios.at("trunc4444");
  // the quantized local y (150 um steps) may land on either side; the range group stays the one of the original z
  for (size_t i = 0; i < 2; ++i) {
    const auto o = emu.emulate(s, in[i], base[i]);
    int pool;
    double sA, sB;
    Emulator::unpackRangeGroup(Emulator::packRangeGroup(base[i]), pool, sA, sB);
    REQUIRE(pool == payload().link(base[i].link).pool);
    (void)o;
  }
}

TEST_CASE("truncfloat saturates a slope outside its link range to the edge, flagged", "[outputs]") {
  const auto [b, d] = twoModules();
  const Emulator emu(payload());
  std::vector<ClusterIn> in{cluster(*b, 0.01f, 0.01f, 0.1f)};
  std::vector<ClusterBase> base;
  emu.base(1, 1, 1, in, base);
  ClusterBase x = base[0];
  x.netHasA = x.netHasB = true;
  const auto rA = payload().linkRange(x.pool, 0, x.sA), rB = payload().linkRange(x.pool, 1, x.sB);
  REQUIRE((rA[0] < rA[1] && rB[0] < rB[1]));

  // only truncfloat saturates; the no-truncation set never passes through the emulator
  REQUIRE(payload().scenarios.count("notruncfloat") == 0);
  for (const auto& [name, s] : payload().scenarios)
    REQUIRE(s.saturateToLinkEdge == (name == "truncfloat"));
  const auto& tf = payload().scenarios.at("truncfloat");
  Scenario unsaturated = tf;
  unsaturated.saturateToLinkEdge = false;

  const double midA = 0.5 * (rA[0] + rA[1]), midB = 0.5 * (rB[0] + rB[1]);
  const std::array<std::array<double, 2>, 4> cases{{{midA, midB},                               // in range
                                                    {std::nextafter(rA[0], -10.), rB[1]},       // below, at top
                                                    {rA[1] + 3., std::nextafter(rB[0], -10.)},  // above, below
                                                    {rA[0], std::nextafter(rB[1], -10.)}}};     // the edges' own
  const std::array<std::array<double, 2>, 4> want{
      {{midA, midB}, {rA[0], rB[1]}, {rA[1], rB[0]}, {rA[0], std::nextafter(rB[1], -10.)}}};
  const std::array<std::array<int, 2>, 4> flags{{{0, 0}, {-1, 1}, {1, -1}, {0, 0}}};
  for (size_t i = 0; i < cases.size(); ++i) {
    x.netA = cases[i][0];
    x.netB = cases[i][1];
    const auto o = emu.emulate(tf, in[0], x);
    // CMS beta = SmartPixels A, CMS alpha = SmartPixels B
    REQUIRE(o.cotBeta == want[i][0]);
    REQUIRE(o.cotAlpha == want[i][1]);
    REQUIRE(o.flagBeta == flags[i][0]);
    REQUIRE(o.flagAlpha == flags[i][1]);
    REQUIRE((o.codeBeta == 0 && o.codeAlpha == 0));
    const auto u = emu.emulate(unsaturated, in[0], x);
    REQUIRE((u.cotBeta == cases[i][0] && u.cotAlpha == cases[i][1] && u.flagBeta == 0 && u.flagAlpha == 0));
    // the 4-bit path decodes the same edges for an under- or overflow
    const auto q = emu.emulate(payload().scenarios.at("trunc4744"), in[0], x);
    if (flags[i][0] != 0)
      REQUIRE((q.cotBeta == o.cotBeta && q.flagBeta == o.flagBeta));
    if (flags[i][1] != 0)
      REQUIRE((q.cotAlpha == o.cotAlpha && q.flagAlpha == o.flagAlpha));
  }

  // a slope the network does not have is left alone
  x.netHasA = false;
  x.netA = rA[1] + 3.;
  const auto o = emu.emulate(tf, in[0], x);
  REQUIRE((o.cotBeta == rA[1] + 3. && o.flagBeta == 0 && !o.hasBeta));
}
