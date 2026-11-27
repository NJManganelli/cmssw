#ifndef L1Trigger_Phase3SmartPixels_SmartPixelsBRGBL_h
#define L1Trigger_Phase3SmartPixels_SmartPixelsBRGBL_h

#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLModel.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLSidecar.h"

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

  constexpr std::array<int, 4> kOuter{{2, 3, 6, 7}};
  constexpr std::array<int, 4> kInner{{0, 1, 4, 5}};
  constexpr int kNRadii = 6;
  constexpr int kNCombinations = 27;
  constexpr float kMissing = -1e9f;
  inline bool isOuter(int s) { return s == 2 || s == 3 || s == 6 || s == 7; }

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

  // The OT-only window of one file, W = f sqrt(a^2 + (b/pT)^2) per direction, and its 68 % widths.
  class OTWindowTable {
  public:
    OTWindowTable(const nlohmann::json& j, const std::string& target);
    std::optional<std::pair<double, double>> window(int surface, double pt, double absEta) const;
    std::pair<double, double> width68(int surface, double pt, double absEta) const;

  private:
    struct Row {
      bool valid = false;
      std::array<double, 4> w68{}, shape{};  // a_u, b_u, a_v, b_v
      std::array<std::optional<std::pair<double, double>>, 3> f;
    };
    std::array<std::array<Row, 26>, kNSurf> rows_;
  };

  class NarrowedWindowTable {
  public:
    explicit NarrowedWindowTable(const nlohmann::json& j);
    std::pair<double, double> window(int surface, int nOuter, double pt, double absEta) const;

  private:
    std::array<std::vector<double>, kNSurf> tab_;  // [n 0-2][|eta| bin of 0.2][pT class][u, v]
  };

  class Forest {
  public:
    explicit Forest(const std::string& path);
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

  // The payload files of a manifest; every file is checked against the manifest's md5 when it is read.
  class PayloadFiles {
  public:
    explicit PayloadFiles(const std::string& manifest);
    std::string text(const std::string& name) const;
    nlohmann::json json(const std::string& name) const { return nlohmann::json::parse(text(name)); }
    std::string path(const std::string& name) const;
    const std::string& prefix() const { return prefix_; }
    const std::string& manifestPath() const { return manifestPath_; }
    const std::string& manifestMd5() const { return manifestMd5_; }
    const nlohmann::json& manifest() const { return manifest_; }

  private:
    std::string manifestPath_, manifestMd5_, prefix_, dir_;
    nlohmann::json manifest_;
  };

  class Payload {
  public:
    explicit Payload(const std::string& manifest);

    Constants constants;
    std::unique_ptr<OTWindowTable> outerWindows, innerWindows;
    std::unique_ptr<NarrowedWindowTable> narrowedWindows;
    std::array<std::unique_ptr<Forest>, kNSurf> rankers;  // IL3, IL4 and the four inner surfaces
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

  // Clusters per surface (discs per side), stably sorted by azimuth.
  class ClusterStore {
  public:
    void add(int surface, double z, const Cluster& c) { lists_[slot(surface, z >= 0 ? 1 : -1)].push_back(c); }
    void finalize();
    const std::vector<Cluster>& clusters(int surface, int zSide) const { return lists_[slot(surface, zSide)]; }

  private:
    static int slot(int surface, int zSide) { return isDisc(surface) ? 4 + 2 * (surface - 4) + (zSide > 0) : surface; }
    std::array<std::vector<Cluster>, 12> lists_;
  };

  struct Candidate {
    const Cluster* c;
    double u, v, dct, dph, dist;
    double uOT = 0, vOT = 0;  // against the OT helix, v as a z difference on every surface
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

  struct Point {
    int surface;
    double u, v, r, z;
  };

  struct Fit {
    Vec5 d = Vec5::Zero();
    double chi2 = 0;
    int m = 0;
    Eigen::VectorXd z;
    Eigen::MatrixXd K, P;
    Vec5 fout = Vec5::Ones();
    std::shared_ptr<const CoefSet> set;
    SetKey key;
  };

  struct Projection {
    Fit step1;
    int nOuter = 0, nProjection = 0;
    double chi2Step1 = -1, chi2 = -1;
    std::array<double, 2> removalChi2{{-1, -1}};
    bool checkFired = false;
    int checkedSurface = -1;
    Vec5 correction = Vec5::Zero();
    Params track{};
  };

  struct Combinations {
    std::vector<int> outerPair, innerPair;
    std::array<Fit, 4> bases;
    std::array<std::vector<Point>, 4> basePoints;
    std::array<double, kNCombinations> chi2{}, cost{};
    std::array<int, kNCombinations> skips{};
    int best = 0, skipsByChoice = 0;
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
    std::shared_ptr<const CoefSet> keptSet;
    Vec5 mirror = Vec5::Ones();  // the kept set's parameter signs in the detector frame
  };

  // The chi2 decrease and the parameter change when the coordinates `rows` leave a fit with correction K x,
  // precision P and z = P x.
  void removeCoordinates(const Eigen::MatrixXd& K,
                         const Eigen::MatrixXd& P,
                         const Eigen::VectorXd& z,
                         const std::vector<int>& rows,
                         double& dchi2,
                         Vec5& dd);

  class Chain {
  public:
    Chain(const Payload& payload, bool readWidths);

    TrackResult run(const OTTrack& t, const ClusterStore& store) const;

    Windows otWindows(const OTTrack& t, const ClusterStore& store) const;
    OuterStage rankOuter(const OTTrack& t, const Windows& w) const;
    Projection project(const OTTrack& t, const OuterStage& outer, bool& madeOnTheFly) const;
    Windows innerWindows(const OTTrack& t, const Projection& p, const ClusterStore& store) const;
    Rankings rankInner(const OTTrack& t, const Projection& p, const Windows& w) const;
    Combinations combine(const OTTrack& t, const OuterStage& outer, const Rankings& inner, bool& madeOnTheFly) const;
    TrackResult result(const OTTrack& t,
                       const Windows& w1,
                       const OuterStage& outer,
                       const Projection& p,
                       const Windows& w5,
                       const Rankings& inner,
                       const Combinations& c,
                       bool madeOnTheFly) const;

    std::optional<double> crossing(int surface, const Params& p) const;
    Fit fit(const OTTrack& t, const std::vector<Point>& pts, const CoefTable& table, bool& madeOnTheFly) const;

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
    static void appendNext(std::vector<float>& x, const Candidate& c, const Windows& w, int next);

    const Payload& pl_;
    bool readWidths_;
  };

}  // namespace smartpixels::brgbl

#endif
