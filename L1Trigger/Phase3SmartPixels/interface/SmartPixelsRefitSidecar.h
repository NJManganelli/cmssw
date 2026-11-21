#ifndef L1Trigger_Phase3SmartPixels_SmartPixelsRefitSidecar_h
#define L1Trigger_Phase3SmartPixels_SmartPixelsRefitSidecar_h

// -*- C++ -*-
//
// Persistent SmartPixels refit sidecar data model. Authoritative contract:
// L1Trigger/Phase3SmartPixels/doc/RefitSidecarSpec.md §2. This header
// implements §2 of that spec EXACTLY (field names, types, sentinel rules). Any
// change requires a version bump in the spec + classes_def.xml first.
//
// One SmartPixelsRefitSidecar is emitted per refit track collection (same
// module/event as the tracks). It is the single persistent home for every NEW
// SmartPixels fact that does not exist in the OT-only TTTrack (per-layer hit
// residuals, synthesized angles, KF pulls, chi2 increments, window occupancy).
// The 1:1 output-sync invariant (spec §1) means row i of every vector derives
// from input track i, so downstream views are cheap index-aligned adapters.
//
// Sentinel rules (spec §2): any unavailable float is -999.f (consumers MUST test
// > -900.f); integers default to 0. Structs default-initialize accordingly so a
// freshly constructed record is already "empty / not applicable".

#include <cstdint>
#include <vector>

namespace smartpixels {

  // One entry per LAYER CROSSING attempted (a valid crossing, whether or not a
  // hit was accepted) -- NOT one entry per accepted hit.
  struct SmartPixelsRefitHitInfo {
    // --- crossing identity / window occupancy (always valid) ---
    uint8_t layer = 0;         // IT surface code (SmartPixelsSurface.h): 1-4 TBPX, 11-14 ID1-ID4
    uint32_t detId = 0;        // module rawId of the crossing (diagnostics)
    uint16_t windowMult = 0;   // digis collected in window (post readout-order truncation)
    uint8_t flags = 0;         // bit0 hitAccepted; bit1 windowTruncated (maxHitsPerWindow hit);
                               // bit2 hasAlpha; bit3 hasBeta; bit4 clusterMerged (TRUTH-ONLY); bits5-7 reserved
    uint8_t rangeFlags = 0;    // the quantization scenarios: the selected cluster's angle sent as a range code,
                               // bit0 cotAlpha underflow, bit1 cotAlpha overflow, bit2 cotBeta underflow, bit3 overflow

    // --- selected hit, valid only when hitAccepted (else sentinel -999.f) ---
    // VOCABULARY (spec §2). Four prefixes, never mixed:
    //   reco*     what the sensor produced (a reconstructed quantity; today the
    //             position comes from the Phase-2 pixel CPE and the angles from a
    //             parametrized throw on truth -- both are reco, not truth)
    //   proj*     the OT-only track projected to this layer crossing
    //   projRes*  reco - proj  (the KF innovation numerator)
    //   truth*    unsmeared generator/parent quantity, TRUTH-ONLY
    // "residual" alone is ambiguous -- it means reco-vs-truth for a hit and
    // fitted-vs-truth for a track -- so it never appears unprefixed.
    // NOTE the payload ntuple (SmartPixelsPayloadAnalyzer) keeps its own historical
    // digi_parCot* branch names; they are a different product, not this contract.
    // Reco payload: what the sensor produced for the selected cluster. This is the
    // ONLY group a real sensor could encode into its per-cluster word, since it
    // knows nothing about any track -- hence it is stored in full, not just as a
    // track-relative residual.
    float recoLocalX = -999.f, recoLocalY = -999.f;    // cluster position, module-local [cm]
    float sigX = -999.f, sigY = -999.f;                // position uncertainty from the pixel CPE [cm]
    uint8_t recoSizeX = 0, recoSizeY = 0;              // cluster extent in pixels (shape: an angle handle)
    float recoCharge = -999.f;                         // cluster charge [ADC]
    float projResX = -999.f, projResY = -999.f;        // reco - proj, module-local [cm]
    float recoCotAlpha = -999.f, recoCotBeta = -999.f; // reco incidence angles
    float sigAlpha = -999.f, sigBeta = -999.f;         // per-hit angle sigmas from the PixelAV payload
    float pullX = -999.f, pullY = -999.f;              // KF pulls r_k/sqrt(S_k) from the scalar updates
    float pullAlpha = -999.f, pullBeta = -999.f;
    // Per-dimension scalar-update chi2 increments r^2/S. 0 when the hit was
    // accepted but that update was not applied (angle absent or numerics-gated);
    // -999.f when no hit was accepted.
    float chi2IncX = -999.f, chi2IncY = -999.f;
    float chi2IncAlpha = -999.f, chi2IncBeta = -999.f;
    // --- PROJECTION, stored for EVERY valid crossing (not only where a hit was
    // accepted). Crossings with no accepted hit are exactly where combinatorics
    // matter most, so making these conditional would hide the interesting cases.
    //   proj*      : the state as it stands when this layer is visited, i.e. the
    //                OT track updated by whichever layers were visited BEFORE it under
    //                seedlessRefitLayerOrder. Order-dependent by construction.
    //   projOT*    : the UNMODIFIED OT track helix projected to this layer, with
    //                no Kalman updates at all. Order-independent, and the honest
    //                "cold start" a system matching all layers in parallel faces.
    // projOTSig{X,Y} = sqrt(H C_OT H^T) in the module-local frame: the
    // single-shot projection cone from the OT fit's own covariance. It excludes the
    // measurement term, so it is the TRACK's uncertainty, not an innovation sigma.
    float projLocalX = -999.f, projLocalY = -999.f;
    float projCotAlpha = -999.f, projCotBeta = -999.f;
    // Running counterpart of projOTSig*: sqrt(H C H^T) with the CURRENT
    // covariance, recorded after Q and before this layer's update. The pair
    // brackets what the refit buys -- naive OT cone vs refit-order cone.
    float projSigX = -999.f, projSigY = -999.f;
    float projOTLocalX = -999.f, projOTLocalY = -999.f;
    float projOTSigX = -999.f, projOTSigY = -999.f;
    float projOTCotAlpha = -999.f, projOTCotBeta = -999.f;

    // Row index of the SELECTED cluster in the untruncated cluster nano table
    // (L1TSmartPixelsCluster), or -1. Both take their row order from
    // smartpixels::clusterTableOrder over the same rec hits, so the index is
    // exact -- which matters because matching on POSITION does not work:
    // both tables store coordinates at 10-bit nano mantissa precision, ~5 um on a
    // 0.5 cm coordinate, against a 25 um pitch.
    // Consumers MUST assert cluster[selClusterIdx].detId == hitInfo.detId; that is a
    // cheap check that the two orderings have not silently diverged.
    int32_t selClusterIdx = -1;

    float selChi2Margin = -999.f;                      // runner-up minus best selection chi2 (>=0); how unambiguous
                                                       // the hit choice was. Sentinel -999.f when no hit accepted or the
                                                       // window held fewer than 2 candidates. Hardware-plausible.

    // --- TRUTH-ONLY (never hardware-available; excluded from every transmitted subset) ---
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

  // One entry per track (refit or passthrough).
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

    // --- OT-vs-refit diagnostics, computable WITHOUT stubs -------------------
    // A full joint chi2 of stubs + IT hits against the refit needs the stubs, which
    // a downstream consumer may not have. These use only the IT hits the refit
    // itself accepted, so they travel with the track.
    //
    // chi2ITAtOT    : chi2 of THOSE hits against the UNMODIFIED OT track helix.
    // chi2ITAtRefit : the same hits against the final refit helix.
    // Their DIFFERENCE is how much the refit improved its own IT description.
    // Beware the obvious trap: the refit chose these hits by minimising exactly
    // this quantity, so a large improvement is not by itself evidence of a better
    // track -- it is equally the signature of having picked wrong hits that the
    // fit then chased. It discriminates only in combination with the pulls.
    float chi2ITAtOT = -999.f, chi2ITAtRefit = -999.f;
    // shiftChi2 = da^T (C_OT - C_refit)^-1 da, da = a_refit - a_OT: how far the
    // fit moved measured in units of the information that moving it required.
    // Sentinel if (C_OT - C_refit) is not invertible.
    float shiftChi2 = -999.f;
    // logDetRatio = ln(det C_OT / det C_refit) >= 0: total information gained,
    // parametrisation-independent and insensitive to WHICH direction shrank.
    float logDetRatio = -999.f;
    // TRUTH-ONLY. TrackingParticle collection KEY this track is truth-matched to, or -1: the
    // TP owning a strict majority (> 50%) of the output track's cluster weight: each of the two
    // clusters of an OT stub weighs 1/2 (a stub = 1 point), each accepted IT cluster of a
    // refitted track 1. A cluster has at most one owner, its dominant contributor (OT:
    // dominantTrackingParticle over the TTClusterAssociationMap; IT: dominant charge
    // contributor); ownerless clusters count in the denominator (nStubs + nAcceptedHits). The
    // nano publishes it as tpIdx, the L1TTP row (L1TPRowLink.h encoding).
    int32_t matchedTpIdx = -1;
    // OT stub clusters and accepted IT clusters owned by matchedTpIdx; 0 if unmatched. TRUTH-ONLY.
    uint8_t nOTClustersOwnedByMatchedTp = 0;
    uint8_t nITClustersOwnedByMatchedTp = 0;
    uint8_t refitVersion = 2;  // 2: the original seedlessRefit; 3: the replay's calibrated arm (seedlessRefitPreset v3)
  };

  struct SmartPixelsRefitSidecar {
    std::vector<SmartPixelsRefitTrackInfo> trackInfo;               // size == N tracks
    std::vector<std::vector<SmartPixelsRefitHitInfo>> hitInfo;      // outer size == N tracks
  };

  // Bit accessors for SmartPixelsRefitHitInfo::flags (spec §2).
  namespace hitflag {
    inline constexpr uint8_t kHitAccepted = 0x1;     // bit0
    inline constexpr uint8_t kWindowTruncated = 0x2; // bit1
    inline constexpr uint8_t kHasAlpha = 0x4;        // bit2
    inline constexpr uint8_t kHasBeta = 0x8;         // bit3
    inline constexpr uint8_t kClusterMerged = 0x10;  // bit4: a second TP contributes
                                                     // more than clusterMergeFrac of the charge (TRUTH-ONLY)
  }  // namespace hitflag

  // Bit accessors for SmartPixelsRefitHitInfo::rangeFlags.
  namespace rangeflag {
    inline constexpr uint8_t kAlphaUnder = 0x1, kAlphaOver = 0x2, kBetaUnder = 0x4, kBetaOver = 0x8;
    inline uint8_t pack(int flagAlpha, int flagBeta) {
      return static_cast<uint8_t>((flagAlpha < 0 ? kAlphaUnder : flagAlpha > 0 ? kAlphaOver : 0) |
                                  (flagBeta < 0 ? kBetaUnder : flagBeta > 0 ? kBetaOver : 0));
    }
  }  // namespace rangeflag

  // Bit accessors for SmartPixelsRefitTrackInfo::status (spec §2).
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
