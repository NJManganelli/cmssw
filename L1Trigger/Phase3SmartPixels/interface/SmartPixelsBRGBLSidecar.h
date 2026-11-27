#ifndef L1Trigger_Phase3SmartPixels_SmartPixelsBRGBLSidecar_h
#define L1Trigger_Phase3SmartPixels_SmartPixelsBRGBLSidecar_h

#include <cstdint>
#include <vector>

namespace smartpixels {

  // One entry per surface (IL1-IL4, ID1-ID4) and track. Floats are -999 where not applicable.
  struct BRGBLSurfaceInfo {
    uint8_t flags = 0;
    uint8_t choice = 0;  // 0 none, 1 top, 2 second
    uint16_t windowCount = 0;
    int32_t clusterIndex = -1;  // index of the kept cluster in the cluster table
    float scoreTop = -999.f, scoreSecond = -999.f;
    float u = -999.f, v = -999.f, r = -999.f, z = -999.f;  // kept cluster against the OT helix; v is a z difference
    float dCotTheta = -999.f, dPhi = -999.f;               // kept cluster's direction against the fitted track
    float postU = -999.f, postV = -999.f;                  // linearized residuals against the fitted track
    float cxxU = -999.f, cxxV = -999.f;                    // diagonal of the kept set's Cov(x, x)
  };

  struct BRGBLTrackInfo {
    uint16_t status = 0;
    uint8_t nOuterStep1 = 0, nOuterProjection = 0;
    float chi2Step1 = -1.f, chi2Projection = -1.f;
    float chi2 = -999.f;
    uint8_t nCoordinates = 0;
    uint8_t attachedPattern = 0, crossedPattern = 0;
    int8_t z0Class = -1;
    uint8_t setEtaBin = 0, setPtBin = 0;
    uint16_t setCode = 0;
    int32_t setNumber = -1;  // position of the kept set in the payload's reachable list
    int8_t keptCombination = -1;
    uint8_t skipsByChoice = 0;
    int8_t pairType = -1;
    float pairScore = -999.f;
    float stepCorrection[5] = {0.f, 0.f, 0.f, 0.f, 0.f};  // d0, z0, 1/R, phi0, tanL
    float setCovDiagonal[5] = {0.f, 0.f, 0.f, 0.f, 0.f};
    float radii[6] = {-999.f, -999.f, -999.f, -999.f, -999.f, -999.f};  // crossed surfaces of the fit, inward first
  };

  struct BRGBLSidecar {
    std::vector<BRGBLTrackInfo> trackInfo;
    std::vector<BRGBLSurfaceInfo> surfaceInfo;  // 8 per track
  };

  struct BRGBLTrackMVA {
    uint8_t valid = 0;
    uint8_t window = 0;  // 0 prompt (|fit d0| <= 0.02 cm), 1 displaced
    float clean = -999.f;  // logit
    float logSigma[5] = {-999.f, -999.f, -999.f, -999.f, -999.f};  // d0, z0, tanL, 1/R, phi0
    float start[3] = {-999.f, -999.f, -999.f};  // logits of a production radius beyond 0.01 cm, 0.1 cm, the first crossing
    float correction[5] = {0.f, 0.f, 0.f, 0.f, 0.f};  // d0, z0, 1/R, phi0, tanL, added to the fit
    uint64_t word[3] = {0, 0, 0};
  };

  namespace brgblmva {
    inline constexpr uint8_t kSix = 0x1, kCorrections = 0x2, kWord = 0x4;
  }

  namespace brgblflag {
    inline constexpr uint8_t kCrossed = 0x1, kUsed = 0x2, kLeftEmptyByPrice = 0x4, kWindowOverSlots = 0x8,
                             kReadWidthExceeded = 0x10;
  }
  namespace brgblstatus {
    inline constexpr uint16_t kFitPerformed = 0x1, kOuterCheckFired = 0x2, kSetMadeOnTheFly = 0x4,
                              kAnyWindowOverSlots = 0x8, kAnyReadWidthExceeded = 0x10;
  }

}  // namespace smartpixels

#endif
