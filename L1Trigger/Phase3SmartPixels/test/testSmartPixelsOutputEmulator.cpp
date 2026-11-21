// The SmartPixels output emulation (SmartPixelsOutputEmulator) against the Python's own numbers: the unit references
// written by ngtagger-train-spixbits eval_refitq/spixbits/export_cmssw_q.py with the payload it exported
// (doc-archive/four-variant-embedding/PLAN.md, section 4). Neither the references nor the payload are in the
// repository: the payload is found through the CMSSW search path (an external data area), the references in the folder
// SMARTPIXELS_Q_UNITREF names; without either, every test case is skipped with a message.
#include "catch2/catch_all.hpp"
#include "FWCore/ParameterSet/interface/FileInPath.h"
#include "DataFormats/Math/interface/libminifloat.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsOutputEmulator.h"

#include <nlohmann/json.hpp>

#include "TBranch.h"
#include "TFile.h"
#include "TLeaf.h"
#include "TTree.h"

#include <bit>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <tuple>
#include <vector>

using namespace smartpixels::outputs;

namespace {
  constexpr const char* kManifest = "L1Trigger/Phase3SmartPixels/data/smartpixels_outputs/v1/manifest.json";
  std::string payloadManifest() {
    try {
      return edm::FileInPath(kManifest).fullPath();
    } catch (...) {
      SKIP("the output payload " << kManifest << " is not on the CMSSW search path (an external data area)");
    }
    return "";
  }
  std::string refDir() {
    const char* d = std::getenv("SMARTPIXELS_Q_UNITREF");
    if (d == nullptr || !std::filesystem::exists(std::string(d) + "/unit_reference_q.json"))
      SKIP(
          "SMARTPIXELS_Q_UNITREF does not name the unit references (export_cmssw_q.py); they are kept outside the "
          "repository");
    return d;
  }
  const nlohmann::json& small() {
    static const nlohmann::json j = [] {
      std::ifstream in(refDir() + "/unit_reference_q.json");
      REQUIRE(in.good());
      return nlohmann::json::parse(in);
    }();
    return j;
  }
  const Payload& payload() {
    static const Payload p = [] {
      Payload q;
      q.load(payloadManifest());
      return q;
    }();
    return p;
  }
  // one tree of the large reference as named double / int64 columns
  struct Columns {
    std::map<std::string, std::vector<double>> d;
    std::map<std::string, std::vector<long long>> i;
    size_t n = 0;
  };
  Columns readTree(const std::string& name) {
    std::unique_ptr<TFile> f(TFile::Open((refDir() + "/unit_reference_q.root").c_str(), "READ"));
    REQUIRE(f);
    auto* t = dynamic_cast<TTree*>(f->Get(name.c_str()));
    REQUIRE(t != nullptr);
    Columns c;
    c.n = t->GetEntries();
    std::map<std::string, double> vd;
    std::map<std::string, long long> vl;
    std::map<std::string, int> vi;
    std::map<std::string, char> vb;
    std::map<std::string, float> vf;
    for (auto* o : *t->GetListOfBranches()) {
      const std::string b = o->GetName();
      const std::string type = static_cast<TBranch*>(o)->GetLeaf(b.c_str())->GetTypeName();
      if (type == "Double_t")
        t->SetBranchAddress(b.c_str(), &vd[b]);
      else if (type == "Float_t")
        t->SetBranchAddress(b.c_str(), &vf[b]);
      else if (type == "Long64_t")
        t->SetBranchAddress(b.c_str(), &vl[b]);
      else if (type == "Int_t")
        t->SetBranchAddress(b.c_str(), &vi[b]);
      else if (type == "Char_t")
        t->SetBranchAddress(b.c_str(), &vb[b]);
      else
        FAIL("unexpected branch type " << type << " of " << b);
    }
    for (Long64_t k = 0; k < t->GetEntries(); ++k) {
      t->GetEntry(k);
      for (auto& [b, v] : vd)
        c.d[b].push_back(v);
      for (auto& [b, v] : vf)
        c.d[b].push_back(v);
      for (auto& [b, v] : vl)
        c.i[b].push_back(v);
      for (auto& [b, v] : vi)
        c.i[b].push_back(v);
      for (auto& [b, v] : vb)
        c.i[b].push_back(v);
    }
    return c;
  }
  bool closeRel(double a, double b, double rel) {
    if (a == b)
      return true;
    return std::abs(a - b) <= rel * std::max(std::abs(a), std::abs(b));
  }
}  // namespace

TEST_CASE("hash and uniforms bit-identical to emulate.py", "[outputs]") {
  const auto& p = payload();
  const std::map<std::string, uint64_t> salts = {
      {"phase_localX", p.saltPhaseX}, {"phase_localY", p.saltPhaseY}, {"draw", p.saltDraw}, {"cap", p.saltCap}};
  for (const auto& c : small().at("hash")) {
    const float lx = std::bit_cast<float>(c.at("localX_bits").get<uint32_t>());
    const float ly = std::bit_cast<float>(c.at("localY_bits").get<uint32_t>());
    const uint64_t h = clusterHash(c.at("run").get<uint64_t>(),
                                   c.at("lumi").get<uint64_t>(),
                                   c.at("event").get<uint64_t>(),
                                   c.at("detId").get<uint64_t>(),
                                   lx,
                                   ly);
    REQUIRE(h == std::stoull(c.at("hash").get<std::string>()));
    for (const auto& [name, salt] : salts)
      REQUIRE(uniform(h, salt) == c.at("uniform").at(name).get<double>());
  }
}

TEST_CASE("position and angle quantizers at their boundaries", "[outputs]") {
  for (const auto& c : small().at("quantizer").at("position")) {
    const double step = c.at("step_um").get<double>() * 1e-4;
    const auto q =
        quantizePosition(c.at("x").get<double>(), c.at("x0").get<double>(), step, c.at("phase").get<double>());
    const double want = c.at("q").get<double>();
    INFO("x " << c.at("x").get<double>() << " x0 " << c.at("x0").get<double>() << " step " << step << " phase "
              << c.at("phase").get<double>() << " q " << q.q << " want " << want);
    REQUIRE(std::abs(q.q - want) <= 1e-12 * std::max(1.0, std::abs(want)));
    // the code index the Python's decoded value implies
    const double k =
        std::floor((c.at("x").get<double>() - c.at("x0").get<double>()) / step - c.at("phase").get<double>());
    REQUIRE(q.index == static_cast<int64_t>(k));
  }
  for (const auto& c : small().at("quantizer").at("angle")) {
    const auto q = quantizeAngle(
        c.at("v").get<double>(), c.at("lo").get<double>(), c.at("hi").get<double>(), c.at("bits").get<int>());
    REQUIRE(q.flag == c.at("flag").get<int>());
    REQUIRE(q.code == c.at("code").get<int>());
    REQUIRE(closeRel(q.q, c.at("q").get<double>(), 1e-12));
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

TEST_CASE("the Python's 12-bit rounding is NanoAOD's (heads.round_mantissa)", "[outputs]") {
  for (const auto& c : small().at("round_mantissa_12")) {
    const float x = std::bit_cast<float>(c.at("in_bits").get<uint32_t>());
    REQUIRE(static_cast<double>(MiniFloatConverter::reduceMantissaToNbitsRounding(x, 12)) == c.at("out").get<double>());
  }
}

TEST_CASE("head inputs 25-27 (hitsum) on replay tracks", "[outputs]") {
  // heads.replay_columns: the per-hit increments rounded as the nano stores them, summed left to right in visit order
  for (const char* q : {"notruncfloat", "truncfloat", "trunc4744", "trunc4444"}) {
    const auto c = readTree(std::string("sum_") + q);
    for (size_t t = 0; t < c.n; ++t) {
      const int k = static_cast<int>(c.i.at("nslot")[t]);
      for (const auto& [comp, tot] : {std::pair{'x', "totX"}, std::pair{'y', "totY"}, std::pair{'a', "totAlpha"}}) {
        float sum = 0.f;
        for (int j = 0; j < k; ++j)
          if (c.i.at("acc" + std::to_string(j))[t])
            sum += MiniFloatConverter::reduceMantissaToNbitsRounding(
                static_cast<float>(c.d.at(std::string("chi2") + comp + std::to_string(j))[t]), 12);
        REQUIRE(static_cast<double>(c.i.at("refit")[t] ? sum : 0.f) == c.d.at(tot)[t]);
      }
    }
  }
}

TEST_CASE("network draws: 10^5 triples, 100 %", "[outputs]") {
  const auto& p = payload();
  const auto c = readTree("draw");
  REQUIRE(c.n == 100000);
  for (size_t t = 0; t < c.n; ++t) {
    bool exact = false;
    const int64_t pos = p.draw(c.d.at("cotA_true")[t], c.d.at("cotB_true")[t], c.d.at("u")[t], &exact);
    REQUIRE(pos == c.i.at("position")[t]);
    REQUIRE(static_cast<int>(exact) == c.i.at("exact")[t]);
  }
}

TEST_CASE("pT from the bending angle within 1e-12 relative", "[outputs]") {
  const auto& p = payload();
  REQUIRE(p.kpt == 0.299792458 * 3.8112 / 100.0);
  const auto c = readTree("pt");
  for (size_t t = 0; t < c.n; ++t) {
    const std::array<double, 3> ex{c.d.at("ex0")[t], c.d.at("ex1")[t], c.d.at("ex2")[t]};
    const std::array<double, 3> ez{c.d.at("ez0")[t], c.d.at("ez1")[t], c.d.at("ez2")[t]};
    const double pt =
        ptFromBendingAngle(c.d.at("cot_bend")[t], c.d.at("phi")[t], c.d.at("r")[t], c.d.at("z")[t], ex, ez, p.kpt);
    INFO("index " << t << " cot " << c.d.at("cot_bend")[t]);
    REQUIRE(closeRel(pt, c.d.at("pt")[t], 1e-12));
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
  // two modules of the payload, one barrel, one disc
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

TEST_CASE("the cap: three per sub-area by pT, ties by the hash, no bending angle last", "[outputs]") {
  const auto [b, d] = twoModules();
  const Emulator emu(payload());
  std::vector<ClusterIn> in;
  // one sub-area: six clusters; two without a bending angle; two at the same stored position (equal hashes) on the
  // rank boundary, where the earlier one is sent (np.lexsort is stable)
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
  REQUIRE(base[0].sent);
  REQUIRE(base[1].sent);
  REQUIRE(base[4].sent);
  REQUIRE(!base[5].sent);
  REQUIRE(!base[2].sent);
  REQUIRE(!base[3].sent);
  // a fourth cluster in another sub-area is sent
  in.push_back(cluster(*b, 0.30f, 0.01f, 0.5f));
  emu.base(1, 1, 1, in, base);
  REQUIRE(base[6].sent);
  REQUIRE(base[6].tx != base[0].tx);
}

TEST_CASE("the range group comes from the cluster's own z side", "[outputs]") {
  const auto [b, d] = twoModules();
  const Emulator emu(payload());
  std::vector<ClusterIn> in{cluster(*b, 0.01f, 0.0002f, 0.1f), cluster(*b, 0.01f, -0.0002f, 0.1f)};
  in[0].globalZ = 0.0075f;  // 75 um on the +z side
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

TEST_CASE("link lookups and the quantization variance", "[outputs]") {
  const auto& p = payload();
  for (const auto& [q, bitsA, bitsB] :
       {std::tuple{"truncfloat", 0, 0}, std::tuple{"trunc4744", 4, 4}, std::tuple{"trunc4444", 4, 4}}) {
    const auto c = readTree(std::string("lookup_") + q);
    for (size_t t = 0; t < c.n; ++t) {
      const int pool = static_cast<int>(c.i.at("pool")[t]);
      // the replay's order: column 0 = SmartPixels beta (table "B") at cot_a_pred, column 1 = alpha ("A") at cot_b_pred
      double mB, wB, mA, wA;
      p.tableAt(pool, 1, c.d.at("cot_a_pred")[t], mB, wB);
      p.tableAt(pool, 0, c.d.at("cot_b_pred")[t], mA, wA);
      REQUIRE(mB == c.d.at("mean0")[t]);
      REQUIRE(mA == c.d.at("mean1")[t]);
      REQUIRE(wB == c.d.at("sig0_noq")[t]);
      REQUIRE(wA == c.d.at("sig1_noq")[t]);
      REQUIRE(closeRel(std::sqrt(wB * wB + p.qvar(pool, 1, bitsB)), c.d.at("sig0")[t], 1e-15));
      REQUIRE(closeRel(std::sqrt(wA * wA + p.qvar(pool, 0, bitsA)), c.d.at("sig1")[t], 1e-15));
    }
  }
}

TEST_CASE("the one-sided cost of a range code (arms.flag_cost)", "[outputs]") {
  // the engine's formula (SmartPixelsRefitV3.cc, Engine::flagCost) on the payload pieces, against the replay's
  // flag_cost for the rank and update consumers (every angle used on barrel and discs in these scenarios)
  const auto& p = payload();
  for (const char* q : {"trunc4744", "trunc4444"}) {
    const auto c = readTree(std::string("lookup_") + q);
    for (size_t t = 0; t < c.n; ++t) {
      const int pool = static_cast<int>(c.i.at("pool")[t]);
      double mB, wB, mA, wA;
      p.tableAt(pool, 1, c.d.at("cot_a_pred")[t], mB, wB);
      p.tableAt(pool, 0, c.d.at("cot_b_pred")[t], mA, wA);
      const double pred[2] = {c.d.at("cot_a_pred")[t] + mB, c.d.at("cot_b_pred")[t] + mA};
      const double sg[2] = {wB, wA};
      const double lo[2] = {c.d.at("loAlpha")[t], c.d.at("loBeta")[t]},
                   hi[2] = {c.d.at("hiAlpha")[t], c.d.at("hiBeta")[t]};
      const long long fl[2] = {c.i.at("flagAlpha")[t], c.i.at("flagBeta")[t]};
      double cost = 0.;
      int n = 0;
      for (int i = 0; i < 2; ++i) {
        if (fl[i] == 0)
          continue;
        const double inside = fl[i] < 0 ? pred[i] - lo[i] : hi[i] - pred[i];
        double v = inside > 0. ? (inside / sg[i]) * (inside / sg[i]) : 0.;
        if (std::isnan(v))
          v = 0.;
        cost += v;
        ++n;
      }
      INFO(q << " index " << t);
      REQUIRE(closeRel(cost, c.d.at("cost_rank")[t], 1e-12));
      REQUIRE(n == c.i.at("nflag_rank")[t]);
      REQUIRE(closeRel(cost, c.d.at("cost_update")[t], 1e-12));
    }
  }
}
