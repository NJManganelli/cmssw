#ifndef L1Trigger_Phase3SmartPixels_SmartPixelsBRGBLSidecar_h
#define L1Trigger_Phase3SmartPixels_SmartPixelsBRGBLSidecar_h

#include <cstdint>
#include <vector>

namespace smartpixels {

  namespace brgbl {
    enum Surface { kIL1 = 0, kIL2, kIL3, kIL4, kID1, kID2, kID3, kID4, kNSurf };
    inline bool isDisc(int s) { return s >= kID1; }
    constexpr int kNRadii = 6;
  }  // namespace brgbl

  struct BRGBLSurfaceInfo {
    uint8_t flags = 0;
    uint8_t choice = 0;
    uint16_t windowCount = 0;
    int32_t clusterIndex = -1;
    float scoreTop = -999.f, scoreSecond = -999.f;
    float u = -999.f, v = -999.f, r = -999.f, z = -999.f;
    float dCotTheta = -999.f, dPhi = -999.f;
    float postU = -999.f, postV = -999.f;
    float cxxU = -999.f, cxxV = -999.f;
  };

  struct BRGBLTrackInfo {
    uint16_t status = 0;
    uint8_t nOuterStep1 = 0, nOuterProjection = 0;
    float chi2Step1 = -1.f, chi2Projection = -1.f;
    float chi2 = -999.f;
    uint8_t nCoordinates = 0;
    uint8_t attachedPattern = 0, fitPattern = 0, fitLadder = 0, crossedPattern = 0;
    uint8_t entryPattern = 0, entryEtaBin = 0, entryPtBin = 0, entryLadder = 0;
    int8_t entryZ0Class = -1, addressRule = -1;
    int16_t entryNumber = -1;
    int8_t keptCombination = -1;
    uint8_t skipsByChoice = 0;
    int8_t pairType = -1;
    float pairScore = -999.f;
    float stepCorrection[5] = {0.f, 0.f, 0.f, 0.f, 0.f};
    float variance[5] = {0.f, 0.f, 0.f, 0.f, 0.f};
    float radii[brgbl::kNRadii] = {-999.f, -999.f, -999.f, -999.f, -999.f, -999.f};
    // bit s: a used cluster of surface s that the fitted helix does not reach keeps its residuals against the reference
    uint8_t rereferenceKept = 0;
    // bits 0-3: |fitted d0|, |z0|, |1/R|, |tan lambda| at the output range
    uint8_t rangeClipped = 0;
  };

  struct BRGBLSidecar {
    std::vector<BRGBLTrackInfo> trackInfo;
    std::vector<BRGBLSurfaceInfo> surfaceInfo;
  };

  struct BRGBLTrackMVA {
    uint8_t valid = 0;
    uint8_t window = 0;
    float clean = -999.f;
    float logSigma[5] = {-999.f, -999.f, -999.f, -999.f, -999.f};
    float start[3] = {-999.f, -999.f, -999.f};
    float correction[5] = {0.f, 0.f, 0.f, 0.f, 0.f};
    uint64_t word[3] = {0, 0, 0};
  };

  namespace brgblmva {
    inline constexpr uint8_t kSix = 0x1, kCorrections = 0x2, kWord = 0x4, kPassthroughTree = 0x8;
  }
  namespace brgblwindow {
    inline constexpr uint8_t kPrompt = 0, kDisplaced = 1;
  }
  namespace brgblchoice {
    inline constexpr uint8_t kNone = 0, kTop = 1, kSecond = 2;
  }

  namespace brgblflag {
    inline constexpr uint8_t kCrossed = 0x1, kUsed = 0x2, kLeftEmptyByPrice = 0x4, kWindowOverSlots = 0x8,
                             kReadWidthExceeded = 0x10, kInFit = 0x20, kMoved = 0x40, kNotReached = 0x80;
  }
  namespace brgblstatus {
    inline constexpr uint16_t kFitPerformed = 0x1, kOuterCheckFired = 0x2, kStep1FirstSurfaceOnly = 0x4,
                              kAnyWindowOverSlots = 0x8, kAnyReadWidthExceeded = 0x10, kInvalidSetAvoided = 0x20,
                              kMaximumCost = 0x40, kOutputSaturated = 0x80, kMoveSaturated = 0x100,
                              kClusterNotReached = 0x200, kNonFiniteInput = 0x400;
  }

}  // namespace smartpixels

#endif
