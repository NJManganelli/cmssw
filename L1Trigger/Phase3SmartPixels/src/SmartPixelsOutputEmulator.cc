#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsOutputEmulator.h"

#include "FWCore/Utilities/interface/Digest.h"
#include "FWCore/Utilities/interface/Exception.h"

#include <nlohmann/json.hpp>

#include "TFile.h"
#include "TTree.h"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <memory>
#include <numeric>
#include <sstream>
#include <tuple>

namespace smartpixels::outputs {

  namespace {
    constexpr uint64_t kGolden = 0x9E3779B97F4A7C15ULL;
    constexpr uint64_t kSaltMul = 0xD6E8FEB86659FD93ULL;

    std::string readFile(const std::string& path) {
      std::ifstream in(path, std::ios::binary);
      if (!in)
        throw cms::Exception("SmartPixelsOutputPayload") << "cannot open payload " << path;
      std::ostringstream ss;
      ss << in.rdbuf();
      return ss.str();
    }

    uint64_t hexValue(const nlohmann::json& j) { return std::stoull(j.get<std::string>(), nullptr, 16); }
  }  // namespace

  uint64_t mix(uint64_t x) {
    x ^= x >> 30;
    x *= 0xBF58476D1CE4E5B9ULL;
    x ^= x >> 27;
    x *= 0x94D049BB133111EBULL;
    x ^= x >> 31;
    return x;
  }

  uint64_t clusterHash(uint64_t run, uint64_t lumi, uint64_t event, uint64_t detId, uint64_t idxInDet) {
    const uint64_t parts[5] = {run, lumi, event, detId, idxInDet};
    uint64_t h = kGolden;
    for (uint64_t i = 0; i < 5; ++i)
      h = mix(h ^ (parts[i] + kGolden * (i + 1)));
    return h;
  }

  double uniform(uint64_t h, uint64_t salt) { return static_cast<double>(mix(h ^ (salt * kSaltMul)) >> 11) * 0x1p-53; }

  PositionCode quantizePosition(double x, double x0, double step, double phase) {
    const double k = std::floor((x - x0) / step - phase);
    return {x0 + (k + phase + 0.5) * step, static_cast<int64_t>(k)};
  }

  AngleCode quantizeAngle(double v, double lo, double hi, int bits) {
    const int n = (1 << bits) - 2;
    const double step = (hi - lo) / n;
    if (v < lo)
      return {lo, -1, -1};
    if (v >= hi)
      return {hi, 1, n};
    const double k = std::floor((v - lo) / step);
    return {lo + (k + 0.5) * step, 0, static_cast<int>(k)};
  }

  double ptFromBendingAngle(double cotBend,
                            double phi,
                            double r,
                            double z,
                            const std::array<double, 3>& ex,
                            const std::array<double, 3>& ez,
                            double kpt) {
    if (!std::isfinite(cotBend))
      return 0.;
    const double w0 = ex[0] - cotBend * ez[0], w1 = ex[1] - cotBend * ez[1], w2 = ex[2] - cotBend * ez[2];
    const double cosPhi = std::cos(phi), sinPhi = std::sin(phi);
    const double a = cosPhi * w0 + sinPhi * w1;
    const double b = -sinPhi * w0 + cosPhi * w1;
    const double c = -(z / std::max(r, 1e-9)) * w2;
    const double amp = std::hypot(a, b);
    if (!(amp > 0.))
      return 0.;
    const double s = std::asin(std::clamp(c / amp, -1.0, 1.0));
    const double psi0 = std::atan2(a, b);
    const double sp = std::min(std::abs(std::sin(s - psi0)), std::abs(std::sin(M_PI - s - psi0)));
    const double pt = kpt * r / (2.0 * std::max(sp, 1e-12));
    return std::isfinite(pt) ? pt : 0.;
  }

  void Payload::load(const std::string& manifestPath) {
    const auto man = nlohmann::json::parse(readFile(manifestPath));
    if (man.at("schema").get<std::string>() != "spix-outputs-payload/1")
      throw cms::Exception("SmartPixelsOutputPayload") << manifestPath << ": unknown payload manifest schema";
    setId_ = man.at("version").get<std::string>();
    const std::filesystem::path dir = std::filesystem::path(manifestPath).parent_path();
    auto file = [&](const std::string& name) {
      const auto& e = man.at("files").at(name);
      const std::string path = (dir / name).string();
      const std::string want = e.at("md5").get<std::string>();
      const std::string got = cms::Digest(readFile(path)).digest().toString();
      if (got != want)
        throw cms::Exception("SmartPixelsOutputPayload")
            << path << ": md5 " << got << " differs from the manifest's " << want;
      return path;
    };
    const auto emu = nlohmann::json::parse(readFile(file("emulator.json")));
    subareaCm = emu.at("subarea_cm").get<double>();
    capPerSubarea = emu.at("cap_per_subarea").get<int>();
    maxSubareas = emu.at("max_subareas_per_axis").get<int>();
    measAngleMax = emu.at("meas_angle_max").get<double>();
    minCell = emu.at("min_cell").get<int>();
    aEdges = emu.at("a_edges").get<std::vector<double>>();
    bEdges = emu.at("b_edges").get<std::vector<double>>();
    kpt = emu.at("kpt_gev_cm").get<double>();
    classTMaxAbsCot = emu.at("class_t_max_abs_cot").get<double>();
    const auto& salts = emu.at("salts");
    saltPhaseX = salts.at("phase_localX").get<uint64_t>();
    saltPhaseY = salts.at("phase_localY").get<uint64_t>();
    saltDraw = salts.at("draw").get<uint64_t>();
    saltCap = salts.at("cap").get<uint64_t>();
    if (hexValue(emu.at("hash_golden")) != kGolden || hexValue(emu.at("uniform_salt_multiplier")) != kSaltMul)
      throw cms::Exception("SmartPixelsOutputPayload") << "hash constants differ from the code's";
    for (const auto& [name, e] : emu.at("scenarios").items()) {
      const auto& sp = e.at("spec");
      Scenario s;
      s.name = name;
      s.registryKey = e.at("registry_key").get<std::string>();
      auto num = [&](const char* k) { return sp.contains(k) && !sp.at(k).is_null() ? sp.at(k).get<double>() : 0.; };
      s.stepXum = num("step_x_um");
      s.stepYum = num("step_y_um");
      s.bitsA = static_cast<int>(num("bits_alpha"));
      s.bitsB = static_cast<int>(num("bits_beta"));
      const std::string capMode = sp.contains("cap") && sp.at("cap").is_string() ? sp.at("cap").get<std::string>() : "";
      if (sp.value("angles", std::string("today")) != "network" || capMode != "pt" ||
          sp.value("range", std::string("link")) != "link" || sp.value("pos_err", std::string()) != "sizeblind" ||
          sp.value("ang_err", std::string()) != "linktable" || sp.contains("noise") || sp.contains("direct_positions"))
        throw cms::Exception("SmartPixelsOutputPayload")
            << "scenario " << name << ": registry entry outside what this emulator implements";
      s.cap = true;
      s.capPerSubarea = capPerSubarea;
      s.flagOneSided = sp.value("flag", std::string("onesided")) == "onesided";
      s.windowAdd = sp.value("window_add", true);
      const std::string saturation = sp.value("angle_saturation", std::string());
      if (!saturation.empty() && (saturation != "link_edge" || s.quantized()))
        throw cms::Exception("SmartPixelsOutputPayload") << "scenario " << name << ": angle_saturation '" << saturation
                                                         << "' is not 'link_edge' on a scenario without angle bits";
      s.saturateToLinkEdge = !saturation.empty();
      scenarios[name] = s;
    }
    {
      const std::string path = file("network_library.root");
      std::unique_ptr<TFile> f(TFile::Open(path.c_str(), "READ"));
      if (!f || f->IsZombie())
        throw cms::Exception("SmartPixelsOutputPayload") << "cannot open " << path;
      auto* lib = dynamic_cast<TTree*>(f->Get("library"));
      auto* cells = dynamic_cast<TTree*>(f->Get("cells"));
      if (!lib || !cells)
        throw cms::Exception("SmartPixelsOutputPayload") << path << ": trees library / cells missing";
      float a = 0.f, b = 0.f;
      lib->SetBranchAddress("rcotA", &a);
      lib->SetBranchAddress("rcotB", &b);
      const Long64_t n = lib->GetEntries();
      rcotA.resize(n);
      rcotB.resize(n);
      for (Long64_t i = 0; i < n; ++i) {
        lib->GetEntry(i);
        rcotA[i] = a;
        rcotB[i] = b;
      }
      Long64_t st = 0, ct = 0;
      Int_t rm = 0;
      cells->SetBranchAddress("start", &st);
      cells->SetBranchAddress("count", &ct);
      cells->SetBranchAddress("remap", &rm);
      const Long64_t nc = cells->GetEntries();
      if (nc != static_cast<Long64_t>((aEdges.size() - 1) * (bEdges.size() - 1)))
        throw cms::Exception("SmartPixelsOutputPayload") << path << ": " << nc << " cells for the edges given";
      cellStart.resize(nc);
      cellCount.resize(nc);
      cellRemap.resize(nc);
      for (Long64_t i = 0; i < nc; ++i) {
        cells->GetEntry(i);
        cellStart[i] = st;
        cellCount[i] = ct;
        cellRemap[i] = rm;
      }
    }
    const auto ml = nlohmann::json::parse(readFile(file("module_links.json")));
    modules_.clear();
    for (const auto& m : ml.at("modules")) {
      ModuleInfo mi;
      mi.detId = m.at("detId").get<uint32_t>();
      mi.surface = m.at("surface").get<int>();
      mi.ring = m.at("ring").get<int>();
      mi.facing = m.at("facing").get<int>();
      mi.disc = m.at("disc").get<bool>();
      mi.hw = m.at("hw").get<double>();
      mi.hl = m.at("hl").get<double>();
      modules_[mi.detId] = mi;
    }
    const auto lt = nlohmann::json::parse(readFile(file("link_tables.json")));
    links_.clear();
    for (const auto& [code, e] : lt.at("links").items())
      links_[std::stoi(code)] = {e.at("pool").get<int>(), e.at("sA").get<double>(), e.at("sB").get<double>()};
    groups_.clear();
    for (const auto& p : lt.at("pools")) {
      RangeGroup g;
      for (int a = 0; a < 2; ++a) {
        const char* key = a == 0 ? "A" : "B";
        const auto r = p.at("range").at(key).get<std::vector<double>>();
        g.range[a] = {r.at(0), r.at(1)};
        const auto& t = p.at("table").at("net").at(key);
        const auto edges = t.at("edges").get<std::vector<double>>();
        g.edges[a].assign(edges.begin() + 1, edges.end() - 1);
        g.mean[a] = t.at("mean").get<std::vector<double>>();
        g.width[a] = t.at("width").get<std::vector<double>>();
        if (g.mean[a].size() != g.edges[a].size() + 1 || g.width[a].size() != g.mean[a].size())
          throw cms::Exception("SmartPixelsOutputPayload") << "link table: inconsistent table sizes";
        if (!(std::isfinite(g.range[a][0]) && std::isfinite(g.range[a][1]) && g.range[a][0] < g.range[a][1]) ||
            std::any_of(g.mean[a].begin(), g.mean[a].end(), [](double m) { return !std::isfinite(m); }) ||
            std::any_of(g.width[a].begin(), g.width[a].end(), [](double w) { return !(std::isfinite(w) && w > 0.); }))
          throw cms::Exception("SmartPixelsOutputPayload")
              << "link table: a range, mean or width is not finite, or a width is not positive";
        for (const auto& [bits, v] : p.at("qvar").at("link").at(key).items())
          g.qvarLink[a][std::stoi(bits)] = v.get<double>();
      }
      groups_.push_back(std::move(g));
    }
    const auto sb = nlohmann::json::parse(readFile(file("sizeblind_R_v3.json")));
    for (int c = 0; c < 2; ++c) {
      const auto& e = sb.at(c == 0 ? "u" : "v");
      sbEdges[c] = e.at("cot_edges").get<std::vector<double>>();
      sbWidth[c] = e.at("width_cm").get<std::vector<double>>();
    }
    file("arms.json");
    loaded_ = true;
  }

  int64_t Payload::draw(double cotATrue, double cotBTrue, double u, bool* exact) const {
    const int na = static_cast<int>(aEdges.size()) - 1, nb = nbB();
    const int a = std::clamp(
        static_cast<int>(std::upper_bound(aEdges.begin(), aEdges.end(), cotATrue) - aEdges.begin()) - 1, 0, na - 1);
    const int b = std::clamp(
        static_cast<int>(std::upper_bound(bEdges.begin(), bEdges.end(), cotBTrue) - bEdges.begin()) - 1, 0, nb - 1);
    const int c0 = a * nb + b;
    if (exact)
      *exact = cellCount[c0] >= minCell;
    const int c = cellRemap[c0];
    return cellStart[c] + static_cast<int64_t>(u * static_cast<double>(cellCount[c]));
  }

  const ModuleInfo* Payload::module(uint32_t detId) const {
    const auto it = modules_.find(detId);
    return it == modules_.end() ? nullptr : &it->second;
  }

  int Payload::linkCode(const ModuleInfo& m, double globalZ) const {
    return m.surface * 10000 + m.ring * 100 + (globalZ > 0. ? 10 : 0) + m.facing;
  }

  LinkEntry Payload::link(int code) const {
    const auto it = links_.find(code);
    return it == links_.end() ? LinkEntry{} : it->second;
  }

  std::array<double, 2> Payload::linkRange(int pool, int angle, double s) const {
    const auto& r = groups_.at(pool).range[angle];
    return s > 0. ? std::array<double, 2>{r[0], r[1]} : std::array<double, 2>{-r[1], -r[0]};
  }

  void Payload::tableAt(int pool, int angle, double cotPred, double& mean, double& width) const {
    if (!std::isfinite(cotPred))
      throw cms::Exception("LogicError") << "link table looked up with a non-finite predicted cot";
    const auto& g = groups_.at(pool);
    const auto& e = g.edges[angle];
    const size_t k = std::count_if(e.begin(), e.end(), [cotPred](double edge) { return cotPred >= edge; });
    mean = g.mean[angle][k];
    width = g.width[angle][k];
  }

  double Payload::qvar(int pool, int angle, int bits) const {
    if (bits <= 0)
      return 0.;
    return groups_.at(pool).qvarLink[angle].at(bits);
  }

  double Payload::sizeblind(int coord, double absCotPred) const {
    const auto& e = sbEdges[coord];
    const int k = std::clamp(static_cast<int>(std::upper_bound(e.begin(), e.end(), absCotPred) - e.begin()) - 1,
                             0,
                             static_cast<int>(e.size()) - 2);
    return sbWidth[coord][k];
  }

  void Emulator::base(uint64_t run,
                      uint64_t lumi,
                      uint64_t event,
                      const std::vector<ClusterIn>& in,
                      std::vector<ClusterBase>& out) const {
    const size_t n = in.size();
    out.assign(n, ClusterBase{});
    std::vector<double> capkey(n);
    for (size_t i = 0; i < n; ++i) {
      const auto& c = in[i];
      auto& b = out[i];
      const ModuleInfo* m = p_.module(c.detId);
      if (!m)
        throw cms::Exception("SmartPixelsOutputEmulator")
            << "cluster on module " << c.detId << ", outside the refit geometry of the output payload";
      b.hash = clusterHash(run, lumi, event, c.detId, static_cast<uint64_t>(c.idxInDet));
      const double x = c.localX, y = c.localY;
      const double tx = std::clamp(std::floor((x + m->hw) / p_.subareaCm), 0., static_cast<double>(p_.maxSubareas - 1));
      const double ty = std::clamp(std::floor((y + m->hl) / p_.subareaCm), 0., static_cast<double>(p_.maxSubareas - 1));
      b.tx = static_cast<int>(tx);
      b.ty = static_cast<int>(ty);
      b.x0 = -m->hw + tx * p_.subareaCm;
      b.y0 = -m->hl + ty * p_.subareaCm;
      b.phaseX = uniform(b.hash, p_.saltPhaseX);
      b.phaseY = uniform(b.hash, p_.saltPhaseY);
      capkey[i] = uniform(b.hash, p_.saltCap);
      const double tA = c.trueCotBeta, tB = c.trueCotAlpha;
      b.classT = c.emuClass == 1 && std::abs(tA) < p_.classTMaxAbsCot && std::abs(tB) < p_.classTMaxAbsCot;
      const double todayA = c.cotBeta, todayB = c.cotAlpha;
      b.netA = todayA;
      b.netB = todayB;
      b.netHasA = c.hasBeta || b.classT;
      b.netHasB = c.hasAlpha || b.classT;
      if (b.classT) {
        bool exact = false;
        b.drawPos = p_.draw(tA, tB, uniform(b.hash, p_.saltDraw), &exact);
        b.exactCell = exact;
        b.netA = tA + static_cast<double>(p_.rcotA[b.drawPos]);
        b.netB = tB + static_cast<double>(p_.rcotB[b.drawPos]);
      }
      b.ptBend = b.netHasB ? ptFromBendingAngle(b.netB, c.globalPhi, c.globalR, c.globalZ, c.ex, c.ez, p_.kpt) : 0.;
      b.link = p_.linkCode(*m, c.globalZ);
      const LinkEntry le = p_.link(b.link);
      b.pool = le.pool;
      b.sA = le.sA;
      b.sB = le.sB;
    }
    // the cap's ranking: per module and sub-area by pT, ties by the hash's cap uniform, then by order
    std::vector<size_t> order(n);
    std::iota(order.begin(), order.end(), 0);
    auto tileOf = [&](size_t i) { return std::make_tuple(in[i].detId, out[i].tx, out[i].ty); };
    std::stable_sort(order.begin(), order.end(), [&](size_t i, size_t j) {
      const auto ti = tileOf(i), tj = tileOf(j);
      if (ti != tj)
        return ti < tj;
      const double ki = -out[i].ptBend, kj = -out[j].ptBend;
      if (ki != kj)
        return ki < kj;
      return capkey[i] < capkey[j];
    });
    int rank = 0;
    for (size_t r = 0; r < n; ++r) {
      if (r > 0 && tileOf(order[r]) != tileOf(order[r - 1]))
        rank = 0;
      out[order[r]].capRank = rank;
      ++rank;
    }
  }

  ClusterOut Emulator::emulate(const Scenario& s, const ClusterIn& in, const ClusterBase& b) const {
    ClusterOut o;
    o.sent = !s.cap || b.capRank < s.capPerSubarea;
    o.localX = in.localX;
    o.localY = in.localY;
    if (s.stepYum > 0.) {  // SmartPixels y = CMS local x
      const auto q = quantizePosition(static_cast<double>(in.localX), b.x0, s.stepYum * 1e-4, b.phaseX);
      o.localX = q.q;
      o.ixLocalX = q.index;
    }
    if (s.stepXum > 0.) {  // SmartPixels x = CMS local y
      const auto q = quantizePosition(static_cast<double>(in.localY), b.y0, s.stepXum * 1e-4, b.phaseY);
      o.localY = q.q;
      o.iyLocalY = q.index;
    }
    double vA = b.netA, vB = b.netB;
    int flagA = 0, flagB = 0, codeA = 0, codeB = 0;
    if (s.bitsA > 0 && b.netHasA) {
      const auto r = p_.linkRange(b.pool, 0, b.sA);
      const auto q = quantizeAngle(vA, r[0], r[1], s.bitsA);
      vA = q.q;
      flagA = q.flag;
      codeA = q.code;
    }
    if (s.bitsB > 0 && b.netHasB) {
      const auto r = p_.linkRange(b.pool, 1, b.sB);
      const auto q = quantizeAngle(vB, r[0], r[1], s.bitsB);
      vB = q.q;
      flagB = q.flag;
      codeB = q.code;
    }
    if (s.saturateToLinkEdge) {
      // quantizeAngle's under- and overflow values, without the codes of a value range
      auto saturate = [&](double& v, int& flag, int angle, double sign) {
        const auto r = p_.linkRange(b.pool, angle, sign);
        if (v < r[0]) {
          v = r[0];
          flag = -1;
        } else if (v >= r[1]) {
          v = r[1];
          flag = 1;
        }
      };
      if (b.netHasA)
        saturate(vA, flagA, 0, b.sA);
      if (b.netHasB)
        saturate(vB, flagB, 1, b.sB);
    }
    o.cotBeta = vA;
    o.cotAlpha = vB;
    o.hasBeta = b.netHasA;
    o.hasAlpha = b.netHasB;
    o.flagBeta = flagA;
    o.flagAlpha = flagB;
    o.codeBeta = codeA;
    o.codeAlpha = codeB;
    return o;
  }

  uint16_t Emulator::packRangeGroup(const ClusterBase& b) {
    return static_cast<uint16_t>((b.pool & 0x7F) | (b.sA < 0. ? 0x80 : 0) | (b.sB < 0. ? 0x100 : 0));
  }

  void Emulator::unpackRangeGroup(uint16_t v, int& pool, double& sA, double& sB) {
    pool = v & 0x7F;
    sA = (v & 0x80) ? -1. : 1.;
    sB = (v & 0x100) ? -1. : 1.;
  }

}  // namespace smartpixels::outputs
