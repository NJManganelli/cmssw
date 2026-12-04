#ifndef L1Trigger_Phase3SmartPixels_SmartPixelsBRGBL_h
#define L1Trigger_Phase3SmartPixels_SmartPixelsBRGBL_h

#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLModel.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLPayloadFiles.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLSidecar.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace conifer {
  template <class T, class U, bool useAddTree>
  class BDT;
}

namespace smartpixels::brgbl {

  constexpr std::array<int, 4> kOuter{{kIL3, kIL4, kID3, kID4}};
  constexpr std::array<int, 4> kInner{{kIL1, kIL2, kID1, kID2}};
  constexpr int kNCombinations = 27;
  constexpr float kMissing = -1e9f;
  // The direction of a cluster without a valid one.
  constexpr double kNoDirection = -999.;
  constexpr bool isOuter(int s) { return std::find(kOuter.begin(), kOuter.end(), s) != kOuter.end(); }
  inline int zSide(const Params& p) { return p[kTanL] >= 0 ? 1 : -1; }
  inline double chordDr(double dr) { return std::abs(dr) > 0.05 ? dr : (dr >= 0 ? 0.05 : -0.05); }

  enum OTInput {
    kOTRInv = 0,
    kOTPhi,
    kOTTanL,
    kOTZ0,
    kOTD0,
    kOTVarRInv,
    kOTVarPhi,
    kOTVarTanL,
    kOTVarZ0,
    kOTVarD0,
    kOTChi2XYRed,
    kOTChi2ZRed,
    kOTChi2BendRed,
    kOTNStubs,
    kOTMVA1,
    kOTHitBit0,
    kNOTInputs = kOTHitBit0 + 7
  };

  class OTWindowTable {
  public:
    OTWindowTable(const nlohmann::json& j, const std::string& target);
    std::optional<std::pair<double, double>> window(int surface, double pt, double absEta) const;
    std::pair<double, double> width68(int surface, double pt, double absEta) const;

  private:
    struct Widths {
      double aU = 0, bU = 0, aV = 0, bV = 0;
      std::pair<double, double> at(double pt) const { return {std::hypot(aU, bU / pt), std::hypot(aV, bV / pt)}; }
    };
    struct Cell {
      bool valid = false;
      Widths w68, shape;
      std::array<std::optional<std::pair<double, double>>, 3> f;
    };
    std::array<std::array<Cell, 26>, kNSurf> cells_;
  };

  class NarrowedWindowTable {
  public:
    explicit NarrowedWindowTable(const nlohmann::json& j);
    std::pair<double, double> window(int surface, int nOuter, double pt, double absEta) const;

  private:
    static constexpr int kNOuter = 3, kNEtaBins = 13, kNPtClasses = 3;
    using PtClasses = std::array<std::pair<double, double>, kNPtClasses>;
    std::array<std::array<std::array<PtClasses, kNEtaBins>, kNOuter>, kNSurf> tab_;
  };

  class Forest {
  public:
    Forest(const std::string& path, const std::string& text);
    ~Forest();
    // Every input a split reads must be finite; an input no split reads (a removed angle's) is never looked at.
    double margin(const std::vector<float>& x) const;
    double probability(const std::vector<float>& x) const { return 1. / (1. + std::exp(-margin(x))); }
    int nFeatures() const { return nFeatures_; }
    bool splitsOn(int feature) const { return used_[feature]; }

  private:
    std::unique_ptr<const conifer::BDT<float, float, false>> bdt_;
    int nFeatures_ = 0;
    std::vector<bool> used_;
    std::string path_;
  };

  struct Constants {
    std::array<double, 4> halfZ{}, barrelR{}, discZ{}, ladderSplit{};
    std::array<std::array<double, 2>, 4> crossingR{};
    double discRMin = 3.0, discRMax = 16.5;
    std::array<int, kNSurf> keepNearest{}, readWidth{}, innerSlots{};
    double scoreThreshold = 0.1, pairThreshold = 0.3, outerCheck = 100, dctClip = 50;
    int64_t priceWord = 0;
    IntegerFormat integer;
    MoveFormat move;
    std::array<double, kNPar> outputRange{}, varianceUnit{};
  };

  // The angle inputs: the global form (cot theta and phi direction residuals) or, for the angle scenarios, the sensor
  // frame (each kept local slope minus the track's predicted slope in the module frame).
  enum class AngleForm { kGlobal, kLocal };

  // The z differences of the final fit: against the OT helix, or moved to the step-1 d0, whose second-order arc-length
  // term tan(lambda) (d0_OT^2 - d0_step1^2) / 2r the d0-linear tables do not model.
  enum class FinalFitReference { kOT, kStep1D0 };

  class Payload {
  public:
    explicit Payload(const std::string& manifest);

    // The manifest, with the detector scenario: no window is opened on its switched-off surfaces, so they are never
    // crossed, and their window cells, rankers and table entries are never read.
    PayloadFiles files;

    AngleForm angleForm = AngleForm::kGlobal;
    ArcLength arcLength = ArcLength::kD0Free;
    FinalFitReference finalFitReference = FinalFitReference::kOT;
    // The sensor frame: the slopes kept (CMS cot alpha, the bending slope; CMS cot beta, the non-bending one).
    bool keepAlpha = true, keepBeta = true;
    Constants constants;
    std::unique_ptr<OTWindowTable> outerWindows, innerWindows;
    std::unique_ptr<NarrowedWindowTable> narrowedWindows;
    std::array<std::unique_ptr<Forest>, kNSurf> rankers;
    std::unique_ptr<Forest> pairRanker;
    std::unique_ptr<Model> model;
    std::unique_ptr<FinalTable> finalTable;
    std::unique_ptr<Step1Table> step1Table;
  };

  struct OTTrack {
    Params p{};
    double pt = 0, eta = 0;
    unsigned hitPattern = 0;
    std::array<float, kNOTInputs> inputs{};
    // Every parameter, pT and ranking input finite (and pT positive); otherwise the track passes through.
    bool finite = true;
  };

  OTTrack makeOTTrack(const Params& p,
                      double pt,
                      const Params& variance,
                      double chi2XYRed,
                      double chi2ZRed,
                      double chi2BendRed,
                      int nStubs,
                      double trkMVA1,
                      unsigned hitPattern);

  struct Cluster {
    double r, phi, z, dirPhi, dirCotTheta;
    int index;
    // The sensor frame: the sent slopes (NaN when not sent or removed) and the module's local axes in global
    // coordinates.
    double cotAlpha = std::numeric_limits<double>::quiet_NaN(), cotBeta = std::numeric_limits<double>::quiet_NaN();
    std::array<double, 3> ex{}, ey{}, ez{};
  };

  // The track's predicted local slopes (cot alpha, cot beta) at radius r in a module frame: its direction there
  // t = (cos phi_d, sin phi_d, tan lambda), cot alpha = t.ex / t.ez, cot beta = t.ey / t.ez; NaN when t.ez vanishes.
  std::pair<double, double> predictedSlopes(const Cluster& c, const Params& p, ArcLength arc);

  class ClusterStore {
  public:
    // A cluster with a non-finite position is dropped; a non-finite direction becomes kNoDirection, as a cluster
    // without a valid direction.
    void add(int surface, double z, Cluster c);
    void finalize();
    const std::vector<Cluster>& clusters(int surface, int zSide) const { return lists_[slot(surface, zSide)]; }

  private:
    static int slot(int surface, int zSide) {
      return isDisc(surface) ? kID1 + 2 * (surface - kID1) + (zSide > 0) : surface;
    }
    std::array<std::vector<Cluster>, 12> lists_;
  };

  struct Candidate {
    const Cluster* c;
    double u, v, dct, dph, dist;
    double otU = 0, otDz = 0;
    int rank = 0;
  };

  struct Window {
    bool crossed = false;
    int count = 0;
    bool readExceeded = false, notReached = false;
    std::vector<Candidate> slots;
  };
  using Windows = std::array<Window, kNSurf>;

  struct Ranking {
    std::vector<double> scores;
    const Candidate* best = nullptr;
    const Candidate* second = nullptr;
    double bestScore = -999, secondScore = -999;
  };
  using Rankings = std::array<Ranking, kNSurf>;

  enum PairMember { kPairNotCrossed = -2, kPairNone = -1 };

  struct PairRow {
    std::array<int, 2> members;
    double score;
  };

  struct Kept {
    const Candidate* cluster = nullptr;
    double score = -999, second = -999;
  };

  struct OuterStage {
    Rankings rankings;
    std::vector<PairRow> pairs;
    int pairType = -1;
    float pairScore = -999.f;
    std::array<Kept, kNSurf> kept;
    std::array<bool, kNSurf> notReached{};
  };

  struct Point {
    int surface;
    double u, dz, r, z;
  };

  struct Fit {
    const Step1Set* set = nullptr;
    Vec5 mirror = Vec5::Ones();
    Eigen::VectorXd z;
    Vec5 d = Vec5::Zero();
    double chi2 = 0;
    void remove(const std::vector<int>& rows, double& dchi2, Vec5& dd) const;
  };

  struct Projection {
    Fit step1;
    int nOuter = 0, nProjection = 0;
    double chi2Step1 = -1, chi2 = -1;
    std::array<double, 2> removalChi2{{-1, -1}};
    bool checkFired = false, invalidSetAvoided = false, firstSurfaceOnly = false;
    int checkedSurface = -1;
    Vec5 correction = Vec5::Zero();
    Params track{};
  };

  // Stage 7: the four surfaces, the entry the address table sends them to, and the 27 combinations in integers.
  struct FinalFit {
    int chosenPattern = 0, fitSurfaces = 0;
    FinalTable::Address address;
    int entry = -1;
    std::array<int64_t, kNCombinations> chi2{}, cost{};
    std::array<int, kNCombinations> skips{};
    std::array<bool, kNCombinations> atMaximumCost{};
    int best = -1, skipsByChoice = 0, group = -1;
    Vec5 correction = Vec5::Zero();
    // The kept combination's choice per surface of the fit: 0 top, 1 second, 2 left out; -1 elsewhere.
    std::array<int, kNSurf> option{};
    std::array<bool, kNSurf> moved{};
    bool moveSaturated = false;
    // with the step-1 d0 as the reference: tan(lambda) (d0_OT^2 - d0_step1^2) / 2, each candidate's z difference less
    // this over its radius
    double arcTerm = 0;
  };

  struct TrackResult {
    Params fit{};
    Params projection{};
    BRGBLTrackInfo info;
    std::array<BRGBLSurfaceInfo, kNSurf> surfaces;
  };

  // The chi2 decrease and the parameter change when the coordinates `rows` leave a fit with correction K x,
  // precision P and z = P x.
  void removeCoordinates(const Eigen::MatrixXd& K,
                         const Eigen::MatrixXd& P,
                         const Eigen::VectorXd& z,
                         const std::vector<int>& rows,
                         double& dchi2,
                         Vec5& dd);

  // Bits 0-3: the fitted d0, z0, 1/R, tan lambda at their output range (a NaN one is not flagged).
  uint8_t rangeClipped(const Params& fit, const std::array<double, kNPar>& range);

  // The OT helix reaches a cluster at (r, z) on the surface: the differences of the fit are defined there. With the
  // exact arc length the radius must exceed |d0| by the fit derivatives' d0 step, so that they are defined too.
  bool reaches(int surface, double r, double z, const Params& ot, ArcLength arc, double d0Step);

  class Chain {
  public:
    Chain(const Payload& payload, bool readWidths);

    TrackResult run(const OTTrack& t, const ClusterStore& store) const;

    Windows otWindows(const OTTrack& t, const ClusterStore& store) const;
    OuterStage rankOuter(const OTTrack& t, const Windows& w) const;
    Projection project(const OTTrack& t, const OuterStage& outer) const;
    Windows innerWindows(const OTTrack& t, const Projection& p, const ClusterStore& store) const;
    Rankings rankInner(const OTTrack& t, const Projection& p, const Windows& w) const;
    FinalFit finalFit(const OTTrack& t, const OuterStage& outer, const Projection& p, const Rankings& inner) const;
    TrackResult result(const OTTrack& t,
                       const Windows& w1,
                       const OuterStage& outer,
                       const Projection& p,
                       const Windows& w5,
                       const Rankings& inner,
                       const FinalFit& f) const;

    std::optional<double> crossing(int surface, const Params& p) const;
    static int crossedPattern(const Windows& w1, const Windows& w5);
    Fit step1Fit(const OTTrack& t, const std::vector<Point>& pts) const;

  private:
    Window fetch(int surface,
                 const Params& ref,
                 double rRef,
                 const Params& ot,
                 double wu,
                 double wv,
                 double su,
                 double sv,
                 const ClusterStore& store,
                 int readWidth,
                 size_t keep) const;
    void rankPairs(const OTTrack& t, const Windows& w, OuterStage& out) const;
    const Candidate* innerTop(const Ranking& r) const;
    const Candidate* top(int s, const OuterStage& outer, const Rankings& inner) const;
    TrackResult passThrough(const OTTrack& t) const;
    void priorVariances(double absEta, double pt, BRGBLTrackInfo& info) const;
    int ladderBit(int s, double r) const { return r > pl_.constants.ladderSplit[s] ? 1 << s : 0; }
    static void appendNext(std::vector<float>& x, const Candidate& c, const Windows& w, int next);

    const Payload& pl_;
    bool readWidths_;
  };

}  // namespace smartpixels::brgbl

#endif
