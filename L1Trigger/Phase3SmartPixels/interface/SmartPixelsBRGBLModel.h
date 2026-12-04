#ifndef L1Trigger_Phase3SmartPixels_SmartPixelsBRGBLModel_h
#define L1Trigger_Phase3SmartPixels_SmartPixelsBRGBLModel_h

#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLHelix.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLSidecar.h"

#include <Eigen/Dense>
#include <nlohmann/json_fwd.hpp>

#include <algorithm>
#include <array>
#include <cstdint>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace smartpixels::brgbl {

  inline const std::array<std::string, kNSurf> kSurfaceName{{"IL1", "IL2", "IL3", "IL4", "ID1", "ID2", "ID3", "ID4"}};

  using Mat5 = Eigen::Matrix<double, kNPar, kNPar>;
  using Vec5 = Eigen::Matrix<double, kNPar, 1>;

  // The bin of x among n bins of the given width from 0, total: a negative or non-finite x below the first bin gives
  // bin 0, x beyond the last bin (or +inf) the last.
  inline int binIndex(double x, double width, int n) {
    if (!(x >= 0))
      return 0;
    return x < width * n ? std::min(static_cast<int>(x / width), n - 1) : n - 1;
  }

  class Model {
  public:
    explicit Model(const nlohmann::json& j);

    Mat5 prior(double absEta, double pt) const;
    // d(u, v)/dp at radius r for the helix p; v is the z difference at the cluster's radius on every surface.
    Eigen::Matrix<double, 2, kNPar> jacobian(const Params& p, double r, ArcLength arc) const;
    // Coordinates u, v, dcot (the cot theta or cot beta residual), dphi (the phi or cot alpha residual); a payload
    // without an angle's width (a removed angle) gives NaN for it.
    enum Coordinate { kU = 0, kV, kDCot, kDPhi, kNCoordinates };
    double sigma(int surface, double absEta, int coordinate) const;
    bool hasWidth(int coordinate) const { return hasWidth_[coordinate]; }

    int z0Class(double w) const;
    int nZ0Classes() const { return z0Edges_.size() + 1; }
    double ladderMedianRadius(int surface, int ladder) const { return ladderR_[surface][ladder]; }
    double kBend() const { return kBend_; }
    double jacobianStep(int par) const { return step_[par]; }

  private:
    std::array<Mat5, 26> priorA_, priorB_;
    std::array<double, 26> level_{};
    double levelPtMin_ = 10;
    std::array<std::array<std::array<double, kNCoordinates>, 7>, kNSurf> sigma_{};
    std::array<bool, kNCoordinates> hasWidth_{{true, true, true, true}};
    std::array<double, kNPar> step_{};
    std::array<std::array<double, 2>, 4> ladderR_{};
    std::vector<double> z0Edges_;
    double kBend_ = 0;
  };

  // The step-1 fit of one key in the eta > 0 frame: correction = K x, chi2 = x^T P x.
  struct Step1Set {
    Eigen::MatrixXd K, P;
  };

  class Step1Table {
  public:
    explicit Step1Table(const nlohmann::json& j);
    // nullptr for an invalid key; the table holds every key a track can form.
    const Step1Set* find(int etaBin, int ptBin, int code, int pattern) const;
    size_t size() const { return sets_.size(); }
    size_t invalid() const { return invalid_; }

  private:
    std::unordered_map<uint32_t, std::optional<Step1Set>> sets_;
    size_t invalid_ = 0;
  };

  constexpr int kMaxFitSurfaces = 4;

  struct IntegerFormat {
    int storedBits = 24, intBits = 12, fracBits = 8, zShift = 16, zBits = 27, chi2Bits = 30, chi2FracBits = 10,
        varianceBits = 24;
    int64_t chi2Max() const { return (int64_t(1) << chi2Bits) - 1; }
  };

  // Last-place exponent and width of each word of the other-ladder move.
  struct MoveFormat {
    enum Word { kRadiusDifference = 0, kMiddleRadius, kPhi0, kRInv, kTanL, kMoved, kNWords };
    std::array<std::pair<int, int>, kNWords> words{};
  };

  // One stored fit of the remaining surfaces: K_a and P_a mantissas with their power-of-two exponents.
  struct StoredFit {
    std::vector<int> positions;
    std::array<int, kNPar> eK{};
    int eP = 0;
    std::vector<int64_t> K, P;
    std::array<int64_t, kNPar> variance{};
  };

  struct Entry {
    int etaBin = 0, ptBin = 0, z0ClassPlusOne = 0, pattern = 0, ladder = 0;
    bool valid = false;
    std::vector<int> surfaces;
    std::vector<int> unitExponent;
    std::vector<double> cxx;
    // Indexed by the group of the entry's surfaces left out (bit j: the j-th surface), 0 .. 2^k - 2.
    std::vector<StoredFit> fits;
  };

  struct IntegerFit {
    int64_t chi2 = 0;
    Vec5 d = Vec5::Zero();
    bool clipped = false, saturated = false, undefined = false;
    bool atMaximumCost() const { return clipped || saturated || undefined; }
  };

  // The board's arithmetic of one combination: x holds the entry's coordinates in the track's frame (u, v per
  // surface), mirror is true for eta < 0.
  IntegerFit integerFit(const Entry& e, int group, const std::vector<double>& x, bool mirror, const IntegerFormat& f);

  // What a cluster's (u, v) differences at radius rOwn become at radius rEntry along the track with the corrections d;
  // saturated is set when a word saturates.
  std::pair<double, double> moveDifferences(
      double rOwn, double rEntry, const Vec5& d, const MoveFormat& f, bool& saturated);

  class FinalTable {
  public:
    FinalTable(const nlohmann::json& entries, const nlohmann::json& addressTable, const IntegerFormat& format);

    struct Address {
      int pattern = 0, etaBin = 0, ptBin = 0, z0Class = -1, rule = 0;
    };
    Address address(int etaBin, int ptBin, int z0Class, int pattern) const;
    // The stored entry of an address and the ladder bits (bit s: barrel surface s on its outer ladder).
    int entryNumber(const Address& a, int ladder) const;
    const Entry& entry(int n) const { return entries_.at(n); }
    size_t size() const { return entries_.size(); }

  private:
    std::vector<Entry> entries_;
    std::vector<int> pattern_, etaBin_, z0Class_, ptBin_, rule_;
    std::unordered_map<uint32_t, int> first_;
  };

}  // namespace smartpixels::brgbl

#endif
