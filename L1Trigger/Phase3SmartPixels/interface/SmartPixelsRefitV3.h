#ifndef L1Trigger_Phase3SmartPixels_SmartPixelsRefitV3_h
#define L1Trigger_Phase3SmartPixels_SmartPixelsRefitV3_h

// Seedless refit of an outer-tracker track through the inner-tracker SmartPixels clusters, free of the framework.
// Helix a = (rInv [1/cm], phi0, tanL, z0 [cm], d0 [cm]) in the TTTrack convention: phi(s) = phi0 - rInv s,
// point of closest approach (d0 sin phi0, -d0 cos phi0), pT = kpt / |rInv|.
// Measurements are local (x, y, cotAlpha, cotBeta) on the module.

#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <memory>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace smartpixels::outputs {
  class Payload;
}  // namespace smartpixels::outputs
namespace correction {
  class CorrectionSet;
  class Correction;
}  // namespace correction
class TrackerGeometry;
class TrackerTopology;

namespace smartpixels::v3 {

  using Vec4 = std::array<double, 4>;
  using Vec5 = std::array<double, 5>;
  using Mat4 = std::array<std::array<double, 4>, 4>;
  using Mat5 = std::array<std::array<double, 5>, 5>;
  using Jac = std::array<std::array<double, 5>, 4>;  // d(u, v, cotA, cotB) / d(a)

  constexpr double kNaN = std::numeric_limits<double>::quiet_NaN();
  constexpr double kInf = std::numeric_limits<double>::infinity();
  constexpr int kOTSurface = 5;  // surface index standing for the outer tracker before the first visit

  inline bool isDisc(int surface) { return surface > 10; }

  struct Module {
    uint32_t detId = 0;
    int surface = 0;  // 1-4 barrel layers, 11-14 discs
    std::array<double, 3> o{}, ex{}, ey{}, ez{};
    double hw = 0., hl = 0.;
  };

  class Geometry {
  public:
    void add(const Module& m) { modules_.push_back(m); }
    void finalize();
    bool ready() const { return ready_; }

    const std::vector<Module>& modules() const { return modules_; }
    int index(uint32_t detId) const;
    bool has(int S) const { return bySurface_.count(S) && !bySurface_.at(S).empty(); }
    const std::vector<int>& bySurface(int S) const { return bySurface_.at(S); }
    const std::vector<int>& bySide(int S, int side) const { return bySide_.at(S * 2 + side); }
    double R(int S) const { return R_.at(S); }  // S = 0 gives 0 (the inner-material bound)
    double halfZ(int S) const { return halfZ_.at(S); }
    double Z(int S) const { return Z_.at(S); }
    std::pair<double, double> rext(int S) const { return rext_.at(S); }
    const std::vector<int>& surfaces() const { return surfaces_; }

  private:
    std::vector<Module> modules_;
    std::unordered_map<uint32_t, int> byId_;
    std::unordered_map<int, std::vector<int>> bySurface_, bySide_;
    std::unordered_map<int, double> R_, halfZ_, Z_;
    std::unordered_map<int, std::pair<double, double>> rext_;
    std::vector<int> surfaces_;
    bool ready_ = false;
  };

  void buildGeometry(Geometry& g, const TrackerGeometry& geom, const TrackerTopology& topo);

  struct HelixPoint {
    std::array<double, 3> p, d;
  };
  HelixPoint helixAt(const Vec5& a, double s);
  double cylinderS(const Vec5& a, double R);  // NaN if never reached or s <= 0
  double discS(const Vec5& a, double Z);      // the plane on the side the helix heads to
  double surfaceS(const Vec5& a, const Geometry& g, int S);

  struct Projection {
    double u = kNaN, v = kNaN, cotA = kNaN, cotB = kNaN, s = kNaN;
    bool ok = false;
  };
  Projection projectToModule(const Vec5& a, double s0, const Module& m, bool refine);
  struct ProjectionCov {
    Projection p;
    Jac J{};
    Mat4 S{};
  };
  ProjectionCov projectWithCov(const Vec5& a, const Mat5& C, double s0, const Module& m, bool oneSided = false);

  struct VisitPlan {
    std::vector<int> seq;
    bool discGoing = false;
  };
  VisitPlan visitPlan(const Vec5& aOT, const Geometry& g, const std::array<bool, 23>& active, bool outsideIn,
                      double discMarginCm = 1.0);

  struct Cluster {
    double x = 0., y = 0., cotA = 0., cotB = 0.;
    double sigX = 0., sigY = 0., sigA = 0., sigB = 0.;
    bool hasA = false, hasB = false;
    int sizeX = 0, sizeY = 0;
    int index = -1;
    int flagA = 0, flagB = 0;
    int pool = 0;
    double signSPAlpha = 1., signSPBeta = 1.;
  };
  using EventClusters = std::vector<std::vector<Cluster>>;

  class SeedModel {
  public:
    void load(const std::string& path);
    Mat5 dC(double absEta, double p, bool* clipped = nullptr) const;

  private:
    std::vector<double> edges_;
    std::vector<std::array<double, 36>> theta_;
    std::array<double, 5> scale_{};
    double etaCell_ = 0., etaLast_ = 0.;
    std::vector<double> pLo_, pHi_;
  };

  struct MaterialPlane {
    bool disc = false;
    double r = 0.;
    int layer = 0;
    double halfZ = kInf;
    double z = 0., rmin = 0., rmax = 0.;
    double xx0 = 0.;
  };
  struct Material {
    std::vector<MaterialPlane> barrel;
    std::vector<MaterialPlane> discGoing;
    MaterialPlane il1Module, beamPipe;
    double materialScale = 1., discScale = 1., cylScale = 1., otInnerR = 22.;
    double c0 = 0.0136, c1 = 0.038;
    void load(const std::string& path);
  };

  class Payloads {
  public:
    void load(const std::string& manifestPath);
    bool loaded() const { return loaded_; }
    const std::string& setId() const { return setId_; }

    double rU(int sizeX, double absCotAPred) const;
    double rV(int sizeY, double absCotBPred) const;
    int orientation(uint32_t detId) const;
    // the angle-table entry: mode 0 none, 1 (m - c sigma, w sigma), 2 the angle is unusable
    struct AngleEntry {
      int mode = 0;
      double c = 0., w = 1.;
    };
    AngleEntry barrelAngle(int surface, int sign, double key, bool beta) const;
    AngleEntry discAngle(int surface, double key, bool beta) const;
    double skipPrice(const std::string& dims, int code, bool first) const;
    int skipPriceLevel(const std::string& dims, int code, bool first) const;

    SeedModel seed;
    Material material;

  private:
    std::shared_ptr<const correction::Correction> rU_, rV_, orient_, angBarrel_, angDisc_, skip_, skipLevel_;
    std::vector<std::shared_ptr<const correction::CorrectionSet>> sets_;
    std::string setId_;
    bool loaded_ = false;
  };

  inline double barrelKey(int sign, double cotA, double cotB) { return sign * cotB / std::sqrt(1.0 + cotA * cotA); }
  inline double discKey(double cotA, double cotB) {
    return cotB == 0. ? 0. : std::copysign(std::sqrt(cotA * cotA + cotB * cotB), cotB);
  }
  inline void applyAngleEntry(const Payloads::AngleEntry& e, double& m, double& sig) {
    if (e.mode == 1) {
      m = m - e.c * sig;
      sig = e.w * sig;
    } else if (e.mode == 2) {
      m = kNaN;
      sig = kNaN;
    }
  }

  struct Config {
    double nsig = 4.0;
    bool tree2 = true;
    bool seedSmooth = true;
    bool highland = true;
    bool innerMaterial = true;
    bool rtables = true;
    bool angleTable = true;
    bool innovationMetric = true;
    // angle use: [consumer rank|update][angle alpha|beta][region barrel|disc]
    std::array<std::array<std::array<bool, 2>, 2>, 2> use{};
    int angleSteps = 0;             // 0 all, 1 first visit step only, 2 every step but the first
    int maxKFUpdates = 8;
    int minHits = 1;
    int otNPar = 5;
    double chi2UpdateGate = 2.0e6;
    double jacobianMaxAbs = 1.0e4;
    double predAngleMaxAbs = 12.0;
    bool outsideIn = true;
    double discMarginCm = 1.0;
    std::string knownBad;           // test-only planted defects; empty in every configuration
    bool posErrSizeBlind = false;
    bool angErrLinkTable = false;
    int qbitsSPAlpha = 0, qbitsSPBeta = 0;
    std::array<double, 2> posVarAdd{{0., 0.}};  // [cm^2] added to the (x, y) position variance
    bool windowVarAdd = true;
    bool flagOneSided = false;
  };

  struct StepRecord {
    int surface = -1;
    bool visited = false, accepted = false;
    uint32_t detId = 0;
    int cluster = -1;
    int ncand = 0;
    int kchoice = -1;
    std::array<double, 4> chi2{};
    std::array<double, 4> pull{{kNaN, kNaN, kNaN, kNaN}};
    std::array<bool, 4> applied{};
    double rankChi2 = kNaN;
    double skipPrice = kNaN;
    std::array<double, 3> scores{{kNaN, kNaN, kNaN}};
    Vec4 h0{{kNaN, kNaN, kNaN, kNaN}};
    std::array<double, 2> projSig{{kNaN, kNaN}};
    double selMargin = kNaN;
    bool fallback = false;
    bool predGuard = false;
    int jacZeroed = 0;
    std::array<int, 2> angleMode{{-1, -1}};
    int skipLevel = -1;
    std::array<bool, 2> has{};
    double flagCost = 0.;
    int nFlagged = 0;
    Vec4 meas{{kNaN, kNaN, kNaN, kNaN}}, sig{{kNaN, kNaN, kNaN, kNaN}};
    Vec5 aPre{};
    Mat5 CPred{};
    Vec5 aPost{};
    Mat5 CPost{};
  };

  struct TrackResult {
    bool covOK = false, refit = false, discGoing = false;
    bool seedClipped = false;
    bool endCommit = false;
    int nacc = 0;
    Vec5 a{};
    Mat5 C{};
    Mat5 seedC{};
    std::vector<StepRecord> steps;
  };

  class Engine {
  public:
    Engine(const Config& cfg, const Payloads& pay, const Geometry& geo, const outputs::Payload* qpay = nullptr);
    // aOT, COT: helix and covariance of the outer-tracker track (TTTrack convention); pT = kpt / |rInv|
    TrackResult run(const Vec5& aOT, const Mat5& COT, double kpt, const std::array<bool, 23>& active,
                    const EventClusters& clusters) const;

    static double highlandTheta2(double xx0, double p, double tanl, double c0, double c1);
    static double innovationChi2(const Vec4& r, const Mat4& S, const Vec4& sig, const std::array<bool, 4>& dims);
    static std::array<double, 3> tree2Scores(const std::array<double, 2>& x1,
                                             const std::array<std::array<double, 2>, 3>* x2, double P);

  private:
    struct Copy;
    struct Cand;
    void qStep(Copy& c, int S, bool discGoing, double kpt) const;
    void addMaterialBarrel(Vec5& a, Mat5& C, int S, int Lv, double kpt, bool inner) const;
    void chargePath(Vec5& a, Mat5& C, double sCur, double sPrev, const std::vector<MaterialPlane>& planes,
                    double kpt) const;
    void innerMaterial(Copy& c, bool discGoing, double kpt) const;
    std::vector<Cand> candidates(const Copy& c, int S, int step, const EventClusters& clusters, bool& fallback) const;
    void measurements(const Cand& k, const Cluster& cl, Vec4& meas, Vec4& sig, std::array<bool, 2>& has,
                      std::array<int, 2>* modes = nullptr) const;
    bool uses(int consumer, int angle, int surface, int step) const;
    double gateStat(const Cand& k, const Cluster& cl, int step, int consumer) const;
    std::pair<double, int> flagCost(const Cand& k, const Cluster& cl, int step, int consumer) const;
    void apply(Copy& c, int step, const Cand& k, const Cluster& cl) const;
    std::string dimsKey(int step) const;

    const Config& cfg_;
    const Payloads& pay_;
    const Geometry& geo_;
    const outputs::Payload* qpay_;
  };

}  // namespace smartpixels::v3

#endif
