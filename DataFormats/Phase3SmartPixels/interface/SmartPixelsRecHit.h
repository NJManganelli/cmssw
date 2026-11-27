#ifndef DataFormats_Phase3SmartPixels_SmartPixelsRecHit_h
#define DataFormats_Phase3SmartPixels_SmartPixelsRecHit_h

// One SmartPixels measurement per inner-tracker pixel cluster: local position and error, cluster shape and the
// sensor's incidence-angle estimate. Truth is kept in the parallel SmartPixelsRecHitTruth collection.

#include "DataFormats/Common/interface/Ref.h"
#include "DataFormats/Common/interface/DetSetVectorNew.h"
#include "DataFormats/GeometrySurface/interface/LocalError.h"
#include "DataFormats/GeometryVector/interface/LocalPoint.h"
#include "DataFormats/SiPixelCluster/interface/SiPixelCluster.h"

#include <cstdint>

class SmartPixelsRecHit {
public:
  using ClusterRef = edm::Ref<edmNew::DetSetVector<SiPixelCluster>, SiPixelCluster>;

  SmartPixelsRecHit() = default;

  SmartPixelsRecHit(const LocalPoint& pos,
                    const LocalError& err,
                    uint32_t detId,
                    uint16_t sizeX,
                    uint16_t sizeY,
                    uint16_t size,
                    float charge,
                    const ClusterRef& cluster)
      : position_(pos),
        error_(err),
        detId_(detId),
        sizeX_(sizeX),
        sizeY_(sizeY),
        size_(size),
        charge_(charge),
        cluster_(cluster) {}

  const LocalPoint& localPosition() const { return position_; }
  const LocalError& localPositionError() const { return error_; }
  uint32_t detId() const { return detId_; }

  uint16_t sizeX() const { return sizeX_; }
  uint16_t sizeY() const { return sizeY_; }
  uint16_t size() const { return size_; }          // number of fired pixels
  float charge() const { return charge_; }         // electrons
  ClusterRef cluster() const { return cluster_; }

  // Incidence angles in the module frame: cotAlpha = p_x / p_z, cotBeta = p_y / p_z (local momentum).
  // has* is false when the sensor reports no angle.
  float cotAlpha() const { return cotAlpha_; }
  float cotBeta() const { return cotBeta_; }
  float sigAlpha() const { return sigAlpha_; }
  float sigBeta() const { return sigBeta_; }
  bool hasAlpha() const { return hasAlpha_; }
  bool hasBeta() const { return hasBeta_; }

  // The angle is at its clamp: the value is the bound, not a measurement.
  bool satAlpha() const { return angleFlags_ & kSatAlpha; }
  bool satBeta() const { return angleFlags_ & kSatBeta; }
  void setSaturation(bool satA, bool satB) {
    angleFlags_ = static_cast<uint8_t>((angleFlags_ & ~(kSatAlpha | kSatBeta)) | (satA ? kSatAlpha : 0) |
                                       (satB ? kSatBeta : 0));
  }

  // Range flag: -1 / +1 when the angle was sent as the underflow / overflow code. notSent marks a cluster the
  // sensor does not send, kept in the collection so that indices stay aligned.
  int rangeFlagAlpha() const { return (angleFlags_ & kUnderAlpha) ? -1 : (angleFlags_ & kOverAlpha) ? 1 : 0; }
  int rangeFlagBeta() const { return (angleFlags_ & kUnderBeta) ? -1 : (angleFlags_ & kOverBeta) ? 1 : 0; }
  bool notSent() const { return angleFlags_ & kNotSent; }
  void setRangeFlags(int flagAlpha, int flagBeta) {
    angleFlags_ = static_cast<uint8_t>((angleFlags_ & ~(kUnderAlpha | kOverAlpha | kUnderBeta | kOverBeta)) |
                                       (flagAlpha < 0 ? kUnderAlpha : flagAlpha > 0 ? kOverAlpha : 0) |
                                       (flagBeta < 0 ? kUnderBeta : flagBeta > 0 ? kOverBeta : 0));
  }
  void setNotSent(bool notSent) {
    angleFlags_ = static_cast<uint8_t>((angleFlags_ & ~kNotSent) | (notSent ? kNotSent : 0));
  }

  void setAngles(float cotAlpha, float cotBeta, float sigAlpha, float sigBeta, bool hasA, bool hasB) {
    cotAlpha_ = cotAlpha;
    cotBeta_ = cotBeta;
    sigAlpha_ = sigAlpha;
    sigBeta_ = sigBeta;
    hasAlpha_ = hasA;
    hasBeta_ = hasB;
  }

private:
  LocalPoint position_;
  LocalError error_;
  uint32_t detId_ = 0;
  uint16_t sizeX_ = 0, sizeY_ = 0, size_ = 0;
  float charge_ = 0.f;
  ClusterRef cluster_;

  float cotAlpha_ = -999.f, cotBeta_ = -999.f;
  float sigAlpha_ = -999.f, sigBeta_ = -999.f;
  bool hasAlpha_ = false, hasBeta_ = false;
  static constexpr uint8_t kSatAlpha = 1, kSatBeta = 2, kUnderAlpha = 4, kOverAlpha = 8, kUnderBeta = 16,
                           kOverBeta = 32, kNotSent = 64;
  uint8_t angleFlags_ = 0;
};

using SmartPixelsRecHitCollection = edmNew::DetSetVector<SmartPixelsRecHit>;

#endif
