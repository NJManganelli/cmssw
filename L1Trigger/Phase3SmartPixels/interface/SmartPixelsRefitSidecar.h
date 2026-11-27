#ifndef L1Trigger_Phase3SmartPixels_SmartPixelsRefitSidecar_h
#define L1Trigger_Phase3SmartPixels_SmartPixelsRefitSidecar_h

// -*- C++ -*-
// Per-track and per-crossing record of the SmartPixels refit, index-aligned with the output track collection.
// Unavailable floats are -999; integers default to 0.

#include <cstdint>
#include <vector>

namespace smartpixels {

  struct SmartPixelsRefitHitInfo {
    uint8_t layer = 0;         // IT surface code (SmartPixelsSurface.h): 1-4 TBPX, 11-14 ID1-ID4
    uint32_t detId = 0;        // module rawId of the crossing (diagnostics)
    uint16_t windowMult = 0;   // digis collected in window (post readout-order truncation)
    uint8_t flags = 0;         // bit0 hitAccepted; bit1 windowTruncated (maxHitsPerWindow hit);
                               // bit2 hasAlpha; bit3 hasBeta; bit4 clusterMerged (TRUTH-ONLY); bits5-7 reserved
    uint8_t rangeFlags = 0;    // the quantization scenarios: the selected cluster's angle sent as a range code,
                               // bit0 cotAlpha underflow, bit1 cotAlpha overflow, bit2 cotBeta underflow, bit3 overflow

    // Selected hit; valid only when hitAccepted.
    // reco* = sensor output, proj* = track projected to this crossing, projRes* = reco - proj.
    float recoLocalX = -999.f, recoLocalY = -999.f;    // cluster position, module-local [cm]
    float sigX = -999.f, sigY = -999.f;                // position uncertainty from the pixel CPE [cm]
    uint8_t recoSizeX = 0, recoSizeY = 0;              // cluster extent in pixels (shape: an angle handle)
    float recoCharge = -999.f;                         // cluster charge [ADC]
    float projResX = -999.f, projResY = -999.f;        // reco - proj, module-local [cm]
    float recoCotAlpha = -999.f, recoCotBeta = -999.f; // reco incidence angles
    float sigAlpha = -999.f, sigBeta = -999.f;         // per-hit angle sigmas from the PixelAV payload
    float pullX = -999.f, pullY = -999.f;              // KF pulls r_k/sqrt(S_k) from the scalar updates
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

    float selChi2Margin = -999.f;                      // runner-up minus best selection chi2 (>=0); how unambiguous
                                                       // the hit choice was. Sentinel -999.f when no hit accepted or the
                                                       // window held fewer than 2 candidates. Hardware-plausible.

    int8_t selHitClass = -1;                           // selected-cluster class by DOMINANT charge contributor:
                                                       // 0 same TP as the OT track's TTTrackAssociator TP,
                                                       // 1 other TP, 2 noise (no simlink), -1 none
    // TRUE incidence angles of the selected cluster's dominant TrackingParticle,
    // in the MODULE frame, unsmeared (-999.f if no parent). The tp prefix matches
    // the convention used everywhere else in this nano (L1TTrack_tpPt, the cluster
    // table's tpIdx/tpPt/...); "truth" was a second word for the same thing.
    // local* because cotAlpha/cotBeta are module-frame BY DEFINITION (PixelAV).
    float tpLocalCotAlpha = -999.f, tpLocalCotBeta = -999.f;
    float tpChargeFrac = -999.f;                    // dominant contributor's share of the cluster charge. < 1 means
                                                       // the cluster is shared; see hitflag::kClusterMerged. A cluster
                                                       // can be class 0 and still carry another TP's charge, which
                                                       // biases its position and makes its angle ill-defined -- an
                                                       // effect the pre-cluster (per-digi) hit model could not express.
    // refit v3 (refitVersion 3): the two-layer choice committed at the window this crossing opened (0 best,
    // 1 runner-up, 2 skip, -1 none), the chosen candidate's ranking chi2 and the window's skip price.
    int8_t kchoice = -1;
    float rankChi2 = -999.f;
    float skipPrice = -999.f;
  };

  struct SmartPixelsRefitTrackInfo {
    uint8_t status = 0;         // bit0 refit performed (else passthrough); bit1 otCovOK;
                                // bit2 RETIRED (was otCovMode==parametrized, mode removed);
                                // bit3 anyWindowTruncated; bits4-7 reserved
    uint8_t nCrossings = 0;     // valid layer crossings attempted
    uint8_t nAcceptedHits = 0;  // hits accepted into the KF
    uint8_t nKFUpdates = 0;     // scalar-update groups applied (== layers updated)
    uint8_t layerHitMask = 0;   // accepted-hit bitmask, bits 0-3 = IL1-IL4, bits 4-7 = ID1-ID4;
                                // popcount(layerHitMask) == nAcceptedHits (exact)
    uint16_t maxWindowMult = 0; // max windowMult over this track's crossings
    // Per-dimension chi2-increment sums over crossings.
    float chi2IncXTot = -999.f, chi2IncYTot = -999.f;
    float chi2IncAlphaTot = -999.f, chi2IncBetaTot = -999.f;

    float chi2ITAtOT = -999.f, chi2ITAtRefit = -999.f;
    // da^T (C_OT - C_refit)^-1 da with da = a_refit - a_OT; -999 if not invertible.
    float shiftChi2 = -999.f;
    float logDetRatio = -999.f;
    // Truth only: TrackingParticle owning more than half of the track's cluster weight
    // (OT stub cluster 1/2, accepted IT cluster 1), or -1.
    int32_t matchedTpIdx = -1;
    uint8_t nOTClustersOwnedByMatchedTp = 0;
    uint8_t nITClustersOwnedByMatchedTp = 0;
    uint8_t refitVersion = 2;  // 2: the original seedlessRefit; 3: the replay's calibrated arm (seedlessRefitPreset v3)
  };

  struct SmartPixelsRefitSidecar {
    std::vector<SmartPixelsRefitTrackInfo> trackInfo;               // size == N tracks
    std::vector<std::vector<SmartPixelsRefitHitInfo>> hitInfo;      // outer size == N tracks
  };

  namespace hitflag {
    inline constexpr uint8_t kHitAccepted = 0x1;     // bit0
    inline constexpr uint8_t kWindowTruncated = 0x2; // bit1
    inline constexpr uint8_t kHasAlpha = 0x4;        // bit2
    inline constexpr uint8_t kHasBeta = 0x8;         // bit3
    inline constexpr uint8_t kClusterMerged = 0x10;  // bit4: a second TP contributes
                                                     // more than clusterMergeFrac of the charge (TRUTH-ONLY)
  }  // namespace hitflag

  namespace rangeflag {
    inline constexpr uint8_t kAlphaUnder = 0x1, kAlphaOver = 0x2, kBetaUnder = 0x4, kBetaOver = 0x8;
    inline uint8_t pack(int flagAlpha, int flagBeta) {
      return static_cast<uint8_t>((flagAlpha < 0 ? kAlphaUnder : flagAlpha > 0 ? kAlphaOver : 0) |
                                  (flagBeta < 0 ? kBetaUnder : flagBeta > 0 ? kBetaOver : 0));
    }
  }  // namespace rangeflag

  namespace trackstatus {
    inline constexpr uint8_t kRefitPerformed = 0x1;   // bit0
    inline constexpr uint8_t kOTCovOK = 0x2;          // bit1
    // 0x4 (bit2) is RETIRED: it flagged the removed 'parametrized' otCovMode.
    // Do not reuse it -- pre-removal files may have it set, and a new meaning
    // would silently mis-read them.
    inline constexpr uint8_t kAnyWindowTruncated = 0x8; // bit3
    inline constexpr uint8_t kDiscGoing = 0x10;         // bit4: v3, the OT path meets a disc (+-1 cm)
  }  // namespace trackstatus

}  // namespace smartpixels

#endif
