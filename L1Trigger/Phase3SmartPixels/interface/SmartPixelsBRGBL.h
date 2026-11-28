#ifndef L1Trigger_Phase3SmartPixels_SmartPixelsBRGBL_h
#define L1Trigger_Phase3SmartPixels_SmartPixelsBRGBL_h

#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLModel.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLPayloadFiles.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLSidecar.h"

#include <algorithm>
#include <array>
#include <cmath>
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
  constexpr std::array<int, kNPar> kOTVariance{{kOTVarD0, kOTVarZ0, kOTVarRInv, kOTVarPhi, kOTVarTanL}};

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
    double margin(const std::vector<float>& x) const;
    double probability(const std::vector<float>& x) const { return 1. / (1. + std::exp(-margin(x))); }
    int nFeatures() const { return nFeatures_; }

  private:
    std::unique_ptr<const conifer::BDT<float, float, false>> bdt_;
    int nFeatures_ = 0;
    std::string path_;
  };

  struct Constants {
    std::array<double, 4> halfZ{}, barrelR{}, discZ{}, ladderSplit{};
    std::array<std::array<double, 2>, 4> crossingR{};
    double discRMin = 3.0, discRMax = 16.5;
    std::array<int, kNSurf> keepNearest{}, readWidth{}, innerSlots{};
    double scoreThreshold = 0.1, pairThreshold = 0.3, price = 50, outerCheck = 100, dctClip = 50;
  };

  class Payload {
  public:
    explicit Payload(const std::string& manifest);

    Constants constants;
    std::unique_ptr<OTWindowTable> outerWindows, innerWindows;
    std::unique_ptr<NarrowedWindowTable> narrowedWindows;
    std::array<std::unique_ptr<Forest>, kNSurf> rankers;
    std::unique_ptr<Forest> pairRanker;
    std::unique_ptr<Model> model;
    std::unique_ptr<CoefTable> finalTable, step1Table;
    std::string manifestPath, manifestMd5;
  };

  struct OTTrack {
    Params p{};
    double pt = 0, eta = 0;
    unsigned hitPattern = 0;
    std::array<float, kNOTInputs> inputs{};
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
  };

  class ClusterStore {
  public:
    void add(int surface, double z, const Cluster& c) { lists_[slot(surface, z >= 0 ? 1 : -1)].push_back(c); }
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
    bool readExceeded = false;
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
  };

  // A crossed surface without a cluster enters the complete pattern's set with zero differences (a forced skip).
  struct Point {
    int surface;
    double u, dz, r, z;
    bool missing = false;
  };

  struct Fit {
    std::shared_ptr<const CoefSet> set;
    SetKey key;
    int m = 0;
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
    bool checkFired = false, invalidSetAvoided = false;
    int checkedSurface = -1;
    Vec5 correction = Vec5::Zero();
    Params track{};
  };

  struct Combinations {
    std::vector<int> outerPair, innerPair, crossedInnerPair, bestRemoved;
    std::array<Fit, 4> bases;
    std::array<std::vector<Point>, 4> basePoints;
    std::array<double, kNCombinations> chi2{}, cost{};
    std::array<int, kNCombinations> skips{};
    int best = -1, bestBase = -1, skipsByChoice = 0;
    bool invalidSetAvoided = false, uncovered = false, pairShiftUnavailable = false;
    double bestChi2 = 0;
    Vec5 correction = Vec5::Zero();
    std::array<int, 2> outerOption{}, innerOption{};
  };

  struct TrackResult {
    Params fit{};
    Params projection{};
    bool fitPerformed = false;
    BRGBLTrackInfo info;
    std::array<BRGBLSurfaceInfo, kNSurf> surfaces;
    Mat5 covariance = Mat5::Zero();
  };

  // The chi2 decrease and the parameter change when the coordinates `rows` leave a fit with correction K x,
  // precision P and z = P x.
  void removeCoordinates(const Eigen::MatrixXd& K,
                         const Eigen::MatrixXd& P,
                         const Eigen::VectorXd& z,
                         const std::vector<int>& rows,
                         double& dchi2,
                         Vec5& dd);
  // What the removal of the coordinates `rows` adds to the set's covariance: K_R (P_RR)^-1 K_R^T.
  Mat5 removedCovariance(const Eigen::MatrixXd& K, const Eigen::MatrixXd& P, const std::vector<int>& rows);

  class Chain {
  public:
    Chain(const Payload& payload, bool readWidths);

    TrackResult run(const OTTrack& t, const ClusterStore& store) const;

    Windows otWindows(const OTTrack& t, const ClusterStore& store) const;
    OuterStage rankOuter(const OTTrack& t, const Windows& w) const;
    Projection project(const OTTrack& t, const OuterStage& outer, MadeSets& made) const;
    Windows innerWindows(const OTTrack& t, const Projection& p, const ClusterStore& store) const;
    Rankings rankInner(const OTTrack& t, const Projection& p, const Windows& w) const;
    Combinations combine(
        const OTTrack& t, int crossed, const OuterStage& outer, const Rankings& inner, MadeSets& made) const;
    TrackResult result(const OTTrack& t,
                       const Windows& w1,
                       const OuterStage& outer,
                       const Projection& p,
                       const Windows& w5,
                       const Rankings& inner,
                       const Combinations& c) const;

    std::optional<double> crossing(int surface, const Params& p) const;
    static int crossedPattern(const Windows& w1, const Windows& w5);
    Fit fit(const OTTrack& t, const std::vector<Point>& pts, const CoefTable& table, MadeSets& made) const;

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
    const Candidate* clusterOf(int s, int option, const OuterStage& outer, const Rankings& inner) const;
    static int innerOption(int s, const std::vector<int>& innerPair, const std::array<int, 2>& options);
    SetKey key(const OTTrack& t, const std::vector<Point>& pts) const;
    static void appendNext(std::vector<float>& x, const Candidate& c, const Windows& w, int next);

    const Payload& pl_;
    bool readWidths_;
  };

}  // namespace smartpixels::brgbl

#endif
