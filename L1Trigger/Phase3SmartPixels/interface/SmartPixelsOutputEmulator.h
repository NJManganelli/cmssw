#ifndef L1Trigger_Phase3SmartPixels_SmartPixelsOutputEmulator_h
#define L1Trigger_Phase3SmartPixels_SmartPixelsOutputEmulator_h

// What a SmartPixels sensor sends per cluster in the trunc quantization scenarios: the port of the Python
// emulation eval_refitq/spixbits/emulate.py (base, emulate) of ngtagger-train-spixbits, which is the reference.
// Framework-free; the plugin SmartPixelsOutputEmulator and the strict closure binary call it.
//
// Frames are the Python's: SmartPixels x = CMS local y, SmartPixels y = CMS local x; SmartPixels alpha ("A") = CMS
// cotBeta, SmartPixels beta ("B", the bending angle) = CMS cotAlpha. Every input is taken at the nano's stored
// precision (the physicist's decision of 2026-11-21), so the Python reproduces every output from the nano.

#include <array>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace smartpixels::outputs {

  // ---------------------------------------------------------------- hashes (emulate.py)
  uint64_t mix(uint64_t x);  // splitmix64's finalizer
  uint64_t clusterHash(uint64_t run, uint64_t lumi, uint64_t event, uint64_t detId, float localX, float localY);
  double uniform(uint64_t h, uint64_t salt);

  // ---------------------------------------------------------------- quantizers
  struct PositionCode {
    double q;
    int64_t index;  // floor((x - x0) / step - phase)
  };
  PositionCode quantizePosition(double x, double x0, double step, double phase);
  struct AngleCode {
    double q;  // the code's centre, or the range edge for a flag code
    int flag;  // -1 underflow, +1 overflow, 0 a value code
    int code;  // 0 .. 2^bits - 3 value codes; -1 underflow, 2^bits - 2 overflow
  };
  AngleCode quantizeAngle(double v, double lo, double hi, int bits);

  // pT [GeV] from the bending angle under d0 = 0 (and z0 = 0 on discs); 0 where it is not finite
  double ptFromBendingAngle(double cotBend,
                            double phi,
                            double r,
                            double z,
                            const std::array<double, 3>& ex,
                            const std::array<double, 3>& ez,
                            double kpt);

  // ---------------------------------------------------------------- payloads (data/smartpixels_outputs/<set>)
  struct ModuleInfo {
    uint32_t detId = 0;
    int surface = 0, ring = 0, facing = 0;
    bool disc = false;
    double hw = 0., hl = 0.;  // the geometry dump's doubles (the Python's sub-area origin)
  };

  // per range group (a "pool" of links): ranges in the pool frame, the angle-error tables in the link frame, the
  // measured quantization variance per bit count (emulate.LinkTables)
  struct RangeGroup {
    std::array<std::array<double, 2>, 2> range{};             // [A|B][lo|hi]
    std::array<std::vector<double>, 2> edges, mean, width;    // "net" tables, inner edges
    std::array<std::unordered_map<int, double>, 2> qvarLink;  // bits -> variance ("link" range kind)
  };
  struct LinkEntry {
    int pool = 0;
    double sA = 1., sB = 1.;
  };

  struct Scenario {
    std::string name, registryKey;
    double stepXum = 0., stepYum = 0.;  // SmartPixels x (CMS localY), y (CMS localX); 0 = float
    int bitsA = 0, bitsB = 0;           // SmartPixels alpha, beta; 0 = float
    bool cap = true;                    // three per sub-area by pT
    bool flagOneSided = false;          // the registry's flag mode for a quantized scenario
    bool windowAdd = true;
    bool quantized() const { return bitsA > 0 || bitsB > 0; }
  };

  class Payload {
  public:
    // manifestPath: data/smartpixels_outputs/<set>/manifest.json; every listed file is checked (md5) and loaded
    void load(const std::string& manifestPath);
    bool loaded() const { return loaded_; }
    const std::string& setId() const { return setId_; }

    // constants
    double subareaCm = 0.24, measAngleMax = 12., classTMaxAbsCot = 50., kpt = 0.;
    int capPerSubarea = 3, maxSubareas = 64, minCell = 20;
    uint64_t saltPhaseX = 11, saltPhaseY = 12, saltDraw = 13, saltCap = 14;
    std::vector<double> aEdges, bEdges;
    std::unordered_map<std::string, Scenario> scenarios;

    // the network residual library in draw order
    std::vector<float> rcotA, rcotB;
    std::vector<int64_t> cellStart, cellCount;
    std::vector<int32_t> cellRemap;
    int nbB() const { return static_cast<int>(bEdges.size()) - 1; }
    // the draw-order position of the residual for a class-T cluster; exact: its own cell has >= minCell entries
    int64_t draw(double cotATrue, double cotBTrue, double u, bool* exact = nullptr) const;

    const ModuleInfo* module(uint32_t detId) const;
    const std::unordered_map<uint32_t, ModuleInfo>& modules() const { return modules_; }
    int linkCode(const ModuleInfo& m, double globalZ) const;
    LinkEntry link(int code) const;  // unknown links: pool 0, signs +1
    const std::vector<RangeGroup>& groups() const { return groups_; }
    // the link-frame range of an angle (0 = A, 1 = B) of a cluster in group `pool` with sign s
    std::array<double, 2> linkRange(int pool, int angle, double s) const;
    // the angle-error table at the predicted cot (emulate.LinkLookup.lookup): mean of (reported - true), width
    void tableAt(int pool, int angle, double cotPred, double& mean, double& width) const;
    double qvar(int pool, int angle, int bits) const;  // 0 for bits 0

    // the size-blind position errors [cm] per |predicted cot| interval (arms.sizeblind_R): u (CMS x), v (CMS y)
    std::array<std::vector<double>, 2> sbEdges, sbWidth;
    double sizeblind(int coord, double absCotPred) const;

  private:
    std::unordered_map<uint32_t, ModuleInfo> modules_;
    std::unordered_map<int, LinkEntry> links_;
    std::vector<RangeGroup> groups_;
    std::string setId_;
    bool loaded_ = false;
  };

  // ---------------------------------------------------------------- one event's clusters
  // A cluster's inputs at the nano's stored precision (the cluster table's values).
  struct ClusterIn {
    uint32_t detId = 0;
    int idxInDet = 0;
    float localX = 0.f, localY = 0.f;                   // 16 bits
    float cotAlpha = -999.f, cotBeta = -999.f;          // CMS, 12 bits (today's angle: CNN stand-in or emulated)
    bool hasAlpha = false, hasBeta = false;             // uncapped
    int emuClass = -1;                                  // SmartPixelsRecHitTruth::emuClass
    float trueCotAlpha = -999.f, trueCotBeta = -999.f;  // 12 bits
    float globalR = 0.f, globalPhi = 0.f;               // full float, as stored
    float globalZ = 0.f;                                // 16 bits
    std::array<double, 3> ex{}, ez{};                   // the module frame (float GeomDet values)
  };

  // Everything no quantization scenario changes (emulate.base)
  struct ClusterBase {
    uint64_t hash = 0;
    int tx = 0, ty = 0;       // sub-area indices along CMS x, y
    double x0 = 0., y0 = 0.;  // sub-area origins
    double phaseX = 0., phaseY = 0.;
    bool classT = false;
    int64_t drawPos = -1;  // -1: not class T
    bool exactCell = false;
    double netA = 0., netB = 0.;  // the network-float angles (SmartPixels A, B)
    bool netHasA = false, netHasB = false;
    double ptBend = 0.;
    bool sent = true;  // the pT-ranked cap
    int link = -1, pool = 0;
    double sA = 1., sB = 1.;
  };

  // What the sensor sends in one quantization scenario (emulate.emulate), CMS naming for the rec hit
  struct ClusterOut {
    double localX = 0., localY = 0.;
    double cotAlpha = 0., cotBeta = 0.;  // CMS
    bool hasAlpha = false, hasBeta = false;
    int flagAlpha = 0, flagBeta = 0;     // CMS: alpha = SmartPixels B, beta = SmartPixels A
    int64_t ixLocalX = 0, iyLocalY = 0;  // position code indices (0 when not quantized)
    int codeAlpha = 0, codeBeta = 0;     // angle codes (0 when not quantized or not has)
    bool sent = true;
  };

  class Emulator {
  public:
    explicit Emulator(const Payload& p) : p_(p) {}
    // one event: clusters in DetSet order (all modules); base is resized
    void base(uint64_t run,
              uint64_t lumi,
              uint64_t event,
              const std::vector<ClusterIn>& in,
              std::vector<ClusterBase>& base) const;
    ClusterOut emulate(const Scenario& s, const ClusterIn& in, const ClusterBase& b) const;
    // the range group packed for the refit producers: pool | (sA < 0) << 7 | (sB < 0) << 8
    static uint16_t packRangeGroup(const ClusterBase& b);
    static void unpackRangeGroup(uint16_t v, int& pool, double& sA, double& sB);

  private:
    const Payload& p_;
  };

}  // namespace smartpixels::outputs

#endif
