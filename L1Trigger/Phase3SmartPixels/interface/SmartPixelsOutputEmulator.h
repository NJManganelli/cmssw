#ifndef L1Trigger_Phase3SmartPixels_SmartPixelsOutputEmulator_h
#define L1Trigger_Phase3SmartPixels_SmartPixelsOutputEmulator_h

// What a SmartPixels sensor sends per cluster in a quantization scenario, free of the framework.
// Frames: SmartPixels x = CMS local y, SmartPixels y = CMS local x; SmartPixels alpha (A) = CMS cotBeta,
// SmartPixels beta (B, the bending angle) = CMS cotAlpha.

#include <array>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace smartpixels::outputs {

  uint64_t mix(uint64_t x);
  uint64_t clusterHash(uint64_t run, uint64_t lumi, uint64_t event, uint64_t detId, float localX, float localY);
  double uniform(uint64_t h, uint64_t salt);

  struct PositionCode {
    double q;
    int64_t index;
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

  struct ModuleInfo {
    uint32_t detId = 0;
    int surface = 0, ring = 0, facing = 0;
    bool disc = false;
    double hw = 0., hl = 0.;
  };

  struct RangeGroup {
    std::array<std::array<double, 2>, 2> range{};
    std::array<std::vector<double>, 2> edges, mean, width;
    std::array<std::unordered_map<int, double>, 2> qvarLink;
  };
  struct LinkEntry {
    int pool = 0;
    double sA = 1., sB = 1.;
  };

  struct Scenario {
    std::string name, registryKey;
    double stepXum = 0., stepYum = 0.;  // SmartPixels x (CMS localY), y (CMS localX); 0 = float
    int bitsA = 0, bitsB = 0;           // SmartPixels alpha, beta; 0 = float
    bool cap = true;                    // at most three clusters per sub-area, ranked by pT
    bool flagOneSided = false;
    bool windowAdd = true;
    bool quantized() const { return bitsA > 0 || bitsB > 0; }
  };

  class Payload {
  public:
    void load(const std::string& manifestPath);
    bool loaded() const { return loaded_; }
    const std::string& setId() const { return setId_; }

    double subareaCm = 0.24, measAngleMax = 12., classTMaxAbsCot = 50., kpt = 0.;
    int capPerSubarea = 3, maxSubareas = 64, minCell = 20;
    uint64_t saltPhaseX = 11, saltPhaseY = 12, saltDraw = 13, saltCap = 14;
    std::vector<double> aEdges, bEdges;
    std::unordered_map<std::string, Scenario> scenarios;

    std::vector<float> rcotA, rcotB;
    std::vector<int64_t> cellStart, cellCount;
    std::vector<int32_t> cellRemap;
    int nbB() const { return static_cast<int>(bEdges.size()) - 1; }
    // position in the library of the residual drawn for a truth-emulated cluster; exact: its own cell has >= minCell entries
    int64_t draw(double cotATrue, double cotBTrue, double u, bool* exact = nullptr) const;

    const ModuleInfo* module(uint32_t detId) const;
    const std::unordered_map<uint32_t, ModuleInfo>& modules() const { return modules_; }
    int linkCode(const ModuleInfo& m, double globalZ) const;
    LinkEntry link(int code) const;
    const std::vector<RangeGroup>& groups() const { return groups_; }
    std::array<double, 2> linkRange(int pool, int angle, double s) const;
    // the angle-error table at the predicted cot: mean of (reported - true), width
    void tableAt(int pool, int angle, double cotPred, double& mean, double& width) const;
    double qvar(int pool, int angle, int bits) const;

    // size-blind position errors [cm] per |predicted cot| interval: coordinate 0 = CMS x, 1 = CMS y
    std::array<std::vector<double>, 2> sbEdges, sbWidth;
    double sizeblind(int coord, double absCotPred) const;

  private:
    std::unordered_map<uint32_t, ModuleInfo> modules_;
    std::unordered_map<int, LinkEntry> links_;
    std::vector<RangeGroup> groups_;
    std::string setId_;
    bool loaded_ = false;
  };

  struct ClusterIn {
    uint32_t detId = 0;
    int idxInDet = 0;
    float localX = 0.f, localY = 0.f;
    float cotAlpha = -999.f, cotBeta = -999.f;
    bool hasAlpha = false, hasBeta = false;
    int emuClass = -1;
    float trueCotAlpha = -999.f, trueCotBeta = -999.f;
    float globalR = 0.f, globalPhi = 0.f;
    float globalZ = 0.f;
    std::array<double, 3> ex{}, ez{};
  };

  struct ClusterBase {
    uint64_t hash = 0;
    int tx = 0, ty = 0;
    double x0 = 0., y0 = 0.;
    double phaseX = 0., phaseY = 0.;
    bool classT = false;
    int64_t drawPos = -1;
    bool exactCell = false;
    double netA = 0., netB = 0.;
    bool netHasA = false, netHasB = false;
    double ptBend = 0.;
    bool sent = true;
    int link = -1, pool = 0;
    double sA = 1., sB = 1.;
  };

  struct ClusterOut {
    double localX = 0., localY = 0.;
    double cotAlpha = 0., cotBeta = 0.;
    bool hasAlpha = false, hasBeta = false;
    int flagAlpha = 0, flagBeta = 0;     // CMS: alpha = SmartPixels B, beta = SmartPixels A
    int64_t ixLocalX = 0, iyLocalY = 0;
    int codeAlpha = 0, codeBeta = 0;
    bool sent = true;
  };

  class Emulator {
  public:
    explicit Emulator(const Payload& p) : p_(p) {}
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
