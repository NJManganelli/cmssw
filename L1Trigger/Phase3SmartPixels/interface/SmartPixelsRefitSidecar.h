#ifndef L1Trigger_Phase3SmartPixels_SmartPixelsRefitSidecar_h
#define L1Trigger_Phase3SmartPixels_SmartPixelsRefitSidecar_h

// -*- C++ -*-
// Per-track and per-crossing record of the SmartPixels refit, index-aligned with the output track collection.
// Unavailable floats are -999; integers default to 0.

#include <cstdint>
#include <vector>

namespace smartpixels {

  // One entry per layer crossing attempted, whether or not a hit was accepted.
  struct SmartPixelsRefitHitInfo {
    uint8_t layer = 0;         // surface code (SmartPixelsSurface.h)
    uint32_t detId = 0;
    uint16_t windowMult = 0;   // after truncation
    uint8_t flags = 0;         // see hitflag
    uint8_t rangeFlags = 0;    // see rangeflag

    // Selected hit; valid only when hitAccepted.
    // reco* = sensor output, proj* = track projected to this crossing, projRes* = reco - proj.
    float recoLocalX = -999.f, recoLocalY = -999.f;    // module-local [cm]
    float sigX = -999.f, sigY = -999.f;                // [cm]
    uint8_t recoSizeX = 0, recoSizeY = 0;
    float recoCharge = -999.f;                         // [ADC]
    float projResX = -999.f, projResY = -999.f;        // module-local [cm]
    float recoCotAlpha = -999.f, recoCotBeta = -999.f;
    float sigAlpha = -999.f, sigBeta = -999.f;
    float pullX = -999.f, pullY = -999.f;              // r / sqrt(S) of the scalar Kalman updates
    float pullAlpha = -999.f, pullBeta = -999.f;
    // r^2 / S per dimension; 0 when the hit was accepted but that update was not applied.
    float chi2IncX = -999.f, chi2IncY = -999.f;
    float chi2IncAlpha = -999.f, chi2IncBeta = -999.f;
    // proj*: state when this layer is visited (depends on the layer order); projOT*: unmodified OT track.
    // proj*Sig = sqrt(H C H^T), the track's uncertainty without the measurement term.
    float projLocalX = -999.f, projLocalY = -999.f;
    float projCotAlpha = -999.f, projCotBeta = -999.f;
    float projSigX = -999.f, projSigY = -999.f;
    float projOTLocalX = -999.f, projOTLocalY = -999.f;
    float projOTSigX = -999.f, projOTSigY = -999.f;
    float projOTCotAlpha = -999.f, projOTCotBeta = -999.f;

    // Index of the selected cluster in clusterTableOrder (SmartPixelsSurface.h), or -1.
    int32_t selClusterIdx = -1;

    float selChi2Margin = -999.f;                      // runner-up minus best selection chi2

    // Truth only
    int8_t selHitClass = -1;                           // 0 the track's TP, 1 other TP, 2 noise, -1 none
    float tpLocalCotAlpha = -999.f, tpLocalCotBeta = -999.f;
    float tpChargeFrac = -999.f;                    // dominant contributor's share of the cluster charge
    // Two-layer choice at the window this crossing opened: 0 best, 1 runner-up, 2 skip, -1 none.
    int8_t kchoice = -1;
    float rankChi2 = -999.f;
    float skipPrice = -999.f;
  };

  struct SmartPixelsRefitTrackInfo {
    uint8_t status = 0;         // see trackstatus
    uint8_t nCrossings = 0;
    uint8_t nAcceptedHits = 0;
    uint8_t nKFUpdates = 0;     // layers updated
    uint8_t layerHitMask = 0;   // bits 0-3 = IL1-IL4, bits 4-7 = ID1-ID4
    uint16_t maxWindowMult = 0;
    float chi2IncXTot = -999.f, chi2IncYTot = -999.f;
    float chi2IncAlphaTot = -999.f, chi2IncBetaTot = -999.f;

    // chi2 of the accepted IT hits against the unmodified OT helix and against the refit helix.
    float chi2ITAtOT = -999.f, chi2ITAtRefit = -999.f;
    // da^T (C_OT - C_refit)^-1 da with da = a_refit - a_OT; -999 if not invertible.
    float shiftChi2 = -999.f;
    // ln(det C_OT / det C_refit)
    float logDetRatio = -999.f;
    // Truth only: TrackingParticle owning more than half of the track's cluster weight
    // (OT stub cluster 1/2, accepted IT cluster 1), or -1.
    int32_t matchedTpIdx = -1;
    uint8_t nOTClustersOwnedByMatchedTp = 0;
    uint8_t nITClustersOwnedByMatchedTp = 0;
    uint8_t refitVersion = 2;  // 2: seedlessRefit, 3: SmartPixelsRefitV3
  };

  struct SmartPixelsRefitSidecar {
    std::vector<SmartPixelsRefitTrackInfo> trackInfo;
    std::vector<std::vector<SmartPixelsRefitHitInfo>> hitInfo;
  };

  namespace hitflag {
    inline constexpr uint8_t kHitAccepted = 0x1;
    inline constexpr uint8_t kWindowTruncated = 0x2;
    inline constexpr uint8_t kHasAlpha = 0x4;
    inline constexpr uint8_t kHasBeta = 0x8;
    inline constexpr uint8_t kClusterMerged = 0x10;  // a second TP exceeds clusterMergeFrac (truth only)
  }  // namespace hitflag

  namespace rangeflag {
    inline constexpr uint8_t kAlphaUnder = 0x1, kAlphaOver = 0x2, kBetaUnder = 0x4, kBetaOver = 0x8;
    inline uint8_t pack(int flagAlpha, int flagBeta) {
      return static_cast<uint8_t>((flagAlpha < 0 ? kAlphaUnder : flagAlpha > 0 ? kAlphaOver : 0) |
                                  (flagBeta < 0 ? kBetaUnder : flagBeta > 0 ? kBetaOver : 0));
    }
  }  // namespace rangeflag

  namespace trackstatus {
    inline constexpr uint8_t kRefitPerformed = 0x1;
    inline constexpr uint8_t kOTCovOK = 0x2;
    // 0x4 is retired; do not reuse it, old files may have it set.
    inline constexpr uint8_t kAnyWindowTruncated = 0x8;
    inline constexpr uint8_t kDiscGoing = 0x10;         // the OT path meets a disc
  }  // namespace trackstatus

}  // namespace smartpixels

#endif
