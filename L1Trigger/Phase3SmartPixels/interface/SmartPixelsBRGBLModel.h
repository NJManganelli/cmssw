#ifndef L1Trigger_Phase3SmartPixels_SmartPixelsBRGBLModel_h
#define L1Trigger_Phase3SmartPixels_SmartPixelsBRGBLModel_h

#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLHelix.h"
#include "L1Trigger/Phase3SmartPixels/interface/SmartPixelsBRGBLSidecar.h"

#include <Eigen/Dense>
#include <nlohmann/json_fwd.hpp>

#include <array>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <tuple>
#include <unordered_map>
#include <vector>

namespace smartpixels::brgbl {

  inline const std::array<std::string, kNSurf> kSurfaceName{{"IL1", "IL2", "IL3", "IL4", "ID1", "ID2", "ID3", "ID4"}};

  using Mat5 = Eigen::Matrix<double, kNPar, kNPar>;
  using Vec5 = Eigen::Matrix<double, kNPar, 1>;

  struct SetKey {
    int etaBin = 0;
    int ladder = 0;
    std::optional<int> z0Class;
    int ptBin = 0;
    int pattern = 0;

    static SetKey fromCode(int etaBin, int code, int ptBin, int pattern) {
      return {etaBin, code % 16, code >= 16 ? std::optional<int>(code / 16 - 1) : std::nullopt, ptBin, pattern};
    }
    int code() const { return ladder + 16 * (z0Class ? *z0Class + 1 : 0); }
    uint64_t packed() const {
      return (uint64_t(etaBin) << 40) | (uint64_t(code()) << 24) | (uint64_t(ptBin) << 16) | uint64_t(pattern);
    }
  };

  // Coefficients of one set in the eta > 0 frame: correction = K x, chi2 = x^T P x; cov is the set's model covariance.
  struct CoefSet {
    Eigen::MatrixXd K;
    Eigen::MatrixXd P;
    Mat5 cov = Mat5::Zero();
    Eigen::VectorXd cxxDiagonal;
    bool fromTraining = false;
    bool valid = true;
    std::optional<int> number;
  };

  class Model {
  public:
    explicit Model(const nlohmann::json& j);

    CoefSet make(const SetKey& key, bool withCov) const;

    Mat5 prior(double absEta, double pt) const;
    // d(u, v)/dp at radius r for the helix p; v is the z difference at the cluster's radius on every surface.
    Eigen::Matrix<double, 2, kNPar> jacobian(const Params& p, double r) const;
    double sigma(int surface, double absEta, int coordinate) const;

    int z0Class(double w) const;
    double ladderMedianRadius(int surface, int ladder) const { return ladderR_[surface][ladder]; }
    double discMeanZ(int disc) const { return discZ_[disc]; }
    double setPt(int ptBin) const { return setPt_[ptBin]; }
    double kBend() const { return kBend_; }

  private:
    struct Plane {
      bool disc;
      double r, halfZ, z, rMin, rMax, xx0;
      int surface;
    };
    struct Kinks {
      std::vector<bool> on;
      std::vector<double> rad, th2;
      std::vector<Vec5> gT, gL;
    };
    Kinks kinks(const Params& p, double pt) const;
    void coefficients(const Params& p, double absEta, double pt, const std::vector<int>& surfaces,
                      const std::vector<double>& radii, Eigen::MatrixXd& K, Eigen::MatrixXd& Pinv) const;

    std::array<Mat5, 26> priorA_, priorB_;
    std::array<double, 26> level_{};
    double levelPtMin_ = 10;
    std::array<std::array<std::array<double, 4>, 7>, kNSurf> sigma_{};
    double c0_ = 0, c1_ = 0, scatterScale_ = 1;
    std::vector<Plane> planes_;
    std::array<double, kNPar> step_{};
    std::array<std::array<double, 2>, 4> ladderR_{};
    std::array<double, 4> discZ_{};
    std::vector<double> z0Edges_, z0Set_;
    double z0SetNoClass_ = 0;
    std::array<double, 4> setPt_{};
    double kBend_ = 0;
  };

  class CoefTable {
  public:
    CoefTable(const Model& model, const nlohmann::json& training, const nlohmann::json& keys, bool withCov);

    std::shared_ptr<const CoefSet> find(const SetKey& key) const;
    CoefSet make(const SetKey& key) const { return model_.make(key, withCov_); }
    size_t size() const { return sets_.size(); }
    size_t numbered() const { return numbered_; }
    const std::vector<SetKey>& invalidKeys() const { return invalid_; }

  private:
    const Model& model_;
    bool withCov_;
    std::unordered_map<uint64_t, std::shared_ptr<const CoefSet>> sets_;
    size_t numbered_ = 0;
    std::vector<SetKey> invalid_;
  };

  class MadeSets {
  public:
    std::shared_ptr<const CoefSet> get(const CoefTable& table, const SetKey& key);

  private:
    std::vector<std::tuple<const CoefTable*, uint64_t, std::shared_ptr<const CoefSet>>> sets_;
  };

}  // namespace smartpixels::brgbl

#endif
