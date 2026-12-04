# SmartPixels Refit Sidecar — data-model and adapter contract (v2.6)

Versioning — READ THIS BEFORE ADDING A VERSION LABEL ANYWHERE. The only
canonical version axis for this document is the SmartPixels **simulation**
version: v2.1 and v2.2 predate seedlessRefit entirely, and the refit sidecar first
shipped in v2.5. The `spec v0.x` labels on the 2026-07 entries below were a
parallel numbering scheme that should never have been invented — it duplicated
a version axis that already existed, and it made every code comment cite a
document revision instead of the contract section it actually meant. That
scheme is RETIRED, not continued: every `v0.x` change listed below landed
inside simulation v2.5, and code comments now cite spec SECTIONS (§2, §3, §6b,
…) with no version at all. The parenthesized old labels are kept below only so
that pre-existing references (git history, `ngtagger-train`, memories) remain
resolvable. Two version axes that are NOT this one and remain live:
`REFIT_BDT_FEATURES v0`/`v1` (the feature-vector contract, selected by the
loaded model's `n_features`) and the ROOT `ClassVersion`s in
`src/classes_def.xml`.

Changelog (the parenthesized version is the simulation version the change
shipped in).

**Status (2026-12-03): v2p6pre3.** The production tier `@L1TSPStudyNanoBRGBL` has BR-GBL as the SmartPixels track: by
default 22 BR-GBL sets (notruncfloat, truncfloat, trunc4744, trunc4444 x five angle scenarios, and the cap scenarios
onetruncfloat, twotruncfloat with both-angles) on the Elements-trained payloads, and six downstream chains, one per
quantization scenario; no extended object is written, the GT's displaced inputs are made per chain in the job. The
refit v3 is a study mode. nanoMetadata `smartPixelsVersion` = "v2p6pre3". Class versions: the refit classes as at
v2p6pre2; BRGBLSurfaceInfo 3, BRGBLTrackInfo 4, BRGBLSidecar 3, BRGBLTrackMVA 3.

**Status (2026-11-29): v2p6pre2.** The state of 2026-11-27 is the pre-release v2p6pre2, not v2p6 (the physicist,
2026-11-29, correcting the earlier record). v2p6 is minted once the downstream networks (track, PF-candidate and jet
inputs) are trained and frozen; the next schema change after that becomes v2.7. Its nanos carry nanoMetadata
`smartPixelsVersion` = "v2p6pre2"; the canon_v6 productions were written before this correction and carry "v2p6".
Class versions at v2p6pre2: SmartPixelsRefitHitInfo 8,
SmartPixelsRefitTrackInfo 6, SmartPixelsRefitSidecar 8, SmartPixelsRecHit 4, SmartPixelsRecHitTruth 4.

The pre-release v2p6pre1 (2026-10-26):
- The code is pushed on both branches: `smartpixels-phase3-tier2refit` (CMSSW_20_1_0_pre1) and
  `smartpixels-phase3-tier2refit-17_0_0_pre4` (CMSSW_17_0_0_pre4). The annotated tags
  `smartpixels-phase3-digirefit-v2p6pre1` and `smartpixels-phase3-digirefit-v2p6pre1-17_0_0_pre4` mark the pre-release.
- Every SmartPixels nano carries nanoMetadata `smartPixelsVersion` = "v2p6pre1" (`SMARTPIXELS_VERSION`).
- Productions written so far:
  - development productions with earlier v2.6 states: canon_v1 to canon_v5;
  - the first v2p6pre1-era productions: the grid slim tagger tier and the CMSSW_17 Phase2Spring24 comparison.
  These are pre-release files, not a minted schema.
- **Class versions at v2p6pre1:** SmartPixelsRefitHitInfo 7, SmartPixelsRefitTrackInfo 6, SmartPixelsRefitSidecar 7,
  SmartPixelsRecHit 4, SmartPixelsRecHitTruth 4. The rule of a single v2.6 bump (HitInfo 4->5, TrackInfo 4->5,
  Sidecar 5->6) was not kept: later v2.6 work bumped again. Every older version's checksum stays pinned, so all
  earlier files remain readable.
- **v2.6 is minted** once a jet-tagger training in CMSSW_17 with decent statistics is done (the physicist,
  2026-10-26). Then this entry freezes, the marker becomes "v2p6", and the next schema change becomes v2.7.
- The entry below remains the single consolidated record of what goes into v2.6. Program of work: `RefitStudyProgram.md`.

- 2026-11-21 (the quantization scenarios stored simultaneously, doc-archive/four-variant-embedding/PLAN.md section
  2.5): SmartPixelsRefitHitInfo gains rangeFlags (the selected cluster's angles sent as an underflow or overflow
  range code), its own field because bit 4 of flags is the TRUTH-ONLY clusterMerged; flags and its nano column are
  unchanged. HitInfo ClassVersion 7->8, Sidecar 7->8 (the sidecar is persisted in no nano). In a quantization
  scenario hasAlpha / hasBeta mean "usable": sent and not sent as a range code.
- 2026-08-12 onward (v2.6, IN PROGRESS): (a) 4-WAY CHI2 SPLIT. The per-hit chi2IncRPhi/chi2IncRZ and
  per-track chi2IncRPhiTot/chi2IncRZTot become per-measurement-dimension fields
  chi2IncX/Y/Alpha/Beta (+ *Tot). Rationale, as MEASURED 2026-09-01 on the
  post-guard PU200 sample (32799 refit tracks; see ngtagger-train
  docs/refit-chi2-bitwidth-study.md): the angle terms are the STRONGEST
  wrong-hit discriminants of the four (single-feature AUC for "every accepted
  hit came from the track's own TP": Beta 0.879, Y 0.768, X 0.753, Alpha 0.706),
  and the old (r-phi, r-z) pairing hid that by mixing each angle with a position
  term. Splitting exposes them separately so the BDT and analyses can weight
  each dimension. NOTE: the original stated reason for this change — that
  summing the near-inert angle term into the position chi2 "dilutes any
  total-chi2 discriminant" — was NOT borne out. The plain 4-way sum is in fact
  the best single scalar (AUC 0.941) and beats position-only (0.768) and
  angle-only (0.883); summing does not dilute. The split is still correct, for
  the reason above, but do not repeat the dilution argument. The r-phi and r-z totals remain available as
  X + Alpha and Y + Beta, and a non-applied update contributes exactly 0, so the
  16-bit compact word LAYOUT (§3) and the REFIT_BDT_FEATURES contract (§6a,
  features 9/10 = those combinations) are unchanged and deployed conifer models
  stay valid. The recombined values are identical to the pre-split ones whenever
  at most one term per combination is nonzero (i.e. whenever the angle update was
  not applied) and otherwise differ only by float summation order — the sum is
  now over two separately-rounded accumulators, ~1e-7 relative, far below the
  4-bit log quantizer's resolution. ClassVersions: HitInfo 4->5, TrackInfo 4->5,
  Sidecar 5->6 — v2.5 files are NOT schema-evolved onto the renamed members, so
  analyze v2.5 productions with v2.5 software.
  (b) the reco/proj/projRes/truth vocabulary below made normative and applied to
  the field names (resX/Y -> projResX/Y, cotAlphaMeas/cotBetaMeas ->
  recoCotAlpha/recoCotBeta, parCotAlpha/parCotBeta -> tpLocalCotAlpha/tpLocalCotBeta).
  PLANNED, same ClassVersion: per-hit reco position and its sigma;
  per-dimension innovation sigma sqrt(S); per-track projected chi2 of stubs + IT
  hits against the refit track (float approximation); truth-hit and
  selection-rank diagnostics; and the study knobs (layer order, hit selection
  including the TP oracle, measurement bit widths, multiple-scattering term,
  window policy). See `RefitStudyProgram.md` for the evidence and sequencing.
- 2026-07-20 (v2.5, was "spec v0.4"): RELOCATES the grazing clamp. The preceding
  root-cause attribution (non-physical PREDICTED crossing angles) was falsified
  by the pre-implementation investigation: all 77 gated updates on the reference
  PU sample have physical
  predicted angles (max |cotBeta| 5.66) and are driven by the MEASUREMENT term —
  the synthesized measured angle explodes (to |cot| ~2274) when a wrong/noise
  hit's parent momentum is near-grazing (local p_z -> the 1e-9 floor). The
  load-bearing clamp is therefore on the SYNTHESIZED MEASURED angle
  (seedlessRefitMeasAngleMaxAbs, default 12.0: catches 77/77 pathologies at any
  bound in 8-20; 12 preserves most of the ambiguous [6,12) wrong-hit tail while
  the payload domain ends at |cotBeta|=6 and >~15 is unambiguous synthesis
  breakdown). The projector predicted-angle clamp is RETAINED as secondary
  hygiene (seedlessRefitPredAngleMaxAbs, default 12.0) for the 18 genuinely
  non-physical predicted crossings observed (windowMult ~0; not gate drivers).
  chi2UpdateGate remains the numerical backstop; its activation count dropping
  77 -> ~0 under the measured-angle clamp is the acceptance check.
- 2026-07-20 (v2.5, was "spec v0.3"): REFIT_BDT_FEATURES v1 (24 features: the v0 17 plus the
  classic-7 TrackQuality hw features of the INPUT track, indices 17-23 — the
  one evidenced gain of the model-space study, +0.014-0.017 AUC in 8/8 paired
  seeds; the producer selects the assembly by the model's n_features, 17=v0 or
  24=v1, anything else throws). SmartPixelsRefitHitInfo gains selChi2Margin
  (runner-up minus best selection chi2; the top missing-feature candidate) —
  HitInfo ClassVersion bumps. Section 6b gains the projector grazing-crossing
  clamp: the chi2 pathology's root cause (non-physical predicted crossing
  angles at near-grazing incidence) is now rejected at the projector, with the
  chi2UpdateGate retained as the backstop.
- 2026-07-19 (v2.5, was "spec v0.2"): adds section 6 — the in-producer refit-quality BDT feature
  vector (REFIT_BDT_FEATURES v0, 17 ordered features) and the KF numerical-guard
  knobs (jacobianMaxAbs, chi2UpdateGate) motivated by the observed ~1% chi2
  numerical-Jacobian tail (increments up to 3.3e9 on the PU production).
- 2026-07-19 (v2.5, was "spec v0.1"): SmartPixelsRefitTrackInfo gains `layerHitMask` and
  `maxWindowMult` so the per-track record is self-contained for the compact word;
  the canonical packing signature becomes `packCompactWord(trackInfo)` (the original
  two-argument form implied a mask fabricated from a count, which was rejected in
  review — popcount(layerHitMask) == nAcceptedHits is now exact by construction).
- 2026-07-19 (v2.5, was "spec v0"): initial contract.

Status: DRAFT. Companion to `PixelAVAngleResponseSpec.md`; same contract
discipline: consumers and producers MUST match this document exactly, and any change
requires a simulation version bump recorded here first.

Scope: defines where all NEW SmartPixels information (per-layer hit residuals, angles,
pulls, chi2 increments, window occupancy — information that does not exist in the
OT-only TTTrack) lives, and how every downstream consumer (refit TkQuality BDT, NG jet
tagger, E2E vertexing, DispVertexFinder, NanoAOD/ngtagger-train) reaches it. The design
goals, in priority order:

1. NO new track class. `TTTrack<Ref_Phase2TrackerDigi_>` is the only track type any
   official module ever sees.
2. One persistent home per fact. Downstream views are adapters over the sidecar, never
   copies that can drift.
3. Zero edits to official (non-SmartPixels) files. All new code lives in
   `L1Trigger/Phase3SmartPixels` (+ our nano package).
4. FPGA fidelity from day one: full-precision fields for training/diagnostics are
   separated from a quantized "transmitted subset" that models what could actually
   cross the hardware boundary, selectable by knob.

---

## 1. The 1:1 output-sync invariant (load-bearing contract)

The seedlessRefit/refit producer emits EXACTLY one output track per input track, in input
order; entry `i` of every output product is derived from input track `i`. Passthrough
fallback entries are byte-identical copies of the input track.

- This invariant is what makes "external synced collections" free: PF/Puppi candidate
  track refs (`l1TrackIdx`), `L1DispVertex.firstIndexTrk/secondIndexTrk`, and the
  reference-collection truth table all remain valid ROW-WISE against the refit
  collection and its sidecar, in both coopt and coexist workflows.
- REQUIREMENT: the producer MUST assert `outputTracks->size() == inputTracks->size()`
  and `sidecar sizes == inputTracks->size()` before `put()`. Violation throws
  `cms::Exception("SmartPixelsSyncBroken")`.
- Truth flows through the index: truth association is looked up on the INPUT track and
  applied to output row `i`. No truth product keyed to the refit collection is created.

## 2. Persistent product: `SmartPixelsRefitSidecar`

One product per refit track collection (same module, same event), instance label equal
to the producing module's variant suffix conventions (default instance `""` on the
prompt producer, `"Extended"` semantics follow the track collections). ROOT dictionary
via `src/classes.h` + `src/classes_def.xml` in this package.

**Vocabulary (normative -- four prefixes, never mixed).**

- `reco*` -- what the sensor produced. A RECONSTRUCTED quantity: the position
  comes from the Phase-2 pixel CPE, the angles from a parametrized throw on
  truth. Both are reco, neither is truth. This is also the only thing a real
  sensor could encode into its per-cluster payload, since it knows nothing about
  any track.
- `proj*` -- the OT-only track projected to this layer crossing. Derivable
  (`proj = reco - projRes`), so not stored.
- `projRes*` -- `reco - proj`, the KF innovation numerator.
- `truth*` -- unsmeared generator/parent quantity. TRUTH-ONLY, excluded from
  every transmitted subset.

The bare word "residual" is banned in field names: for a hit it naturally reads
as reco-vs-truth, for a track as fitted-vs-truth, and the sidecar needs both
senses. `truthRes*` (reco - truth, i.e. the sensor resolution itself) is
therefore a DIFFERENT field from `projRes*`, not a synonym.

The payload ntuple written by `SmartPixelsPayloadAnalyzer` keeps its own
historical `digi_parCot*` branch names; it is a separate product feeding the
PixelAV response fit and is not governed by this contract.

```cpp
struct SmartPixelsRefitHitInfo {   // one entry per LAYER CROSSING attempted (not per accepted hit)
  uint8_t  layer;          // IT surface code: 1-4 TBPX IL1-IL4, 11-14 ID1-ID4 (SmartPixelsSurface.h)
  uint32_t detId;          // module rawId of the crossing (diagnostics)
  uint16_t windowMult;     // digis collected in window (post readout-order truncation)
  uint8_t  flags;          // bit0 hitAccepted; bit1 windowTruncated (maxHitsPerWindow hit);
                           // bit2 hasAlpha; bit3 hasBeta; bit4 clusterMerged (TRUTH-ONLY); bits5-7 reserved
  uint8_t  rangeFlags;     // a quantization scenario's selected cluster: an angle sent as a range code,
                           // bit0 cotAlpha underflow, bit1 cotAlpha overflow, bit2 cotBeta underflow, bit3 overflow
  // --- selected hit, valid only when hitAccepted (else sentinel -999.f) ---
  float projResX, projResY;          // reco - proj, module-local [cm]
  float recoCotAlpha, recoCotBeta;   // reco incidence angles
  float sigAlpha, sigBeta; // per-hit angle sigmas from the PixelAV payload
  float pullX, pullY, pullAlpha, pullBeta;  // KF pulls r_k/sqrt(S_k) from the scalar updates
  float chi2IncX;          // this crossing's scalar-update chi2 increments r^2/S, per
  float chi2IncY;          //   measurement dimension. 0 when the hit was accepted but
  float chi2IncAlpha;      //   that update was not applied (angle absent or
  float chi2IncBeta;       //   numerics-gated); -999.f when no hit was accepted.
  float selChi2Margin;     // runner-up minus best selection chi2 (>=0); how unambiguous
                           // the hit choice was. Sentinel -999.f when no hit accepted or the
                           // window held fewer than 2 candidates. Hardware-plausible (computed
                           // from in-window quantities); eligible for transmitted subsets v2+.
  // --- TRUTH-ONLY fields (never hardware-available; excluded from every transmitted subset) ---
  int8_t selHitClass;      // simlink class of the selected hit: 0 same TP as the OT track's
                           // TTTrackAssociator TP, 1 other TP, 2 noise, -1 none
  float  tpLocalCotAlpha, tpLocalCotBeta;  // selected hit's unsmeared parent local angles (-999.f if none)
  // --- refit v3 only (refitVersion 3; defaults on v2): the two-layer hit choice ---
  int8_t kchoice;          // the choice committed for the window this crossing opened: 0 best, 1 runner-up,
                           // 2 skip; -1 none (no window opened here, or v2)
  float  rankChi2;         // the chosen candidate's ranking innovation chi2 (-999.f if none)
  float  skipPrice;        // P of the window opened here (the 99 % gate cut in the step's rank dims)
};

struct SmartPixelsRefitTrackInfo { // one entry per track (refit or passthrough)
  uint8_t  status;         // bit0 refit performed (else passthrough); bit1 otCovOK;
                           // bit2 RETIRED (was the parametrized OT covariance); bit3 anyWindowTruncated;
                           // bit4 discGoing (v3); bits5-7 reserved
  uint8_t  nCrossings;     // valid layer crossings attempted
  uint8_t  nAcceptedHits;  // hits accepted into the KF
  uint8_t  nKFUpdates;     // scalar-update groups applied (== layers updated)
  uint8_t  layerHitMask;   // accepted-hit bitmask, bits 0-3 = IL1-IL4, bits 4-7 = ID1-ID4;
                           // popcount(layerHitMask) == nAcceptedHits (exact)
  uint16_t maxWindowMult;  // max windowMult over this track's crossings
  float chi2IncXTot, chi2IncYTot;        // per-dimension sums over crossings; the r-phi
  float chi2IncAlphaTot, chi2IncBetaTot; // and r-z totals are X+Alpha and Y+Beta
  int32_t matchedTpIdx;    // TRUTH-ONLY TrackingParticle key, -1 none: the TP owning a strict
                           // majority of the output track's cluster weight (1/2 per OT stub
                           // cluster, 1 per accepted IT cluster; total nStubs + nAcceptedHits);
                           // a cluster's owner is its dominant contributor (OT:
                           // TTClusterAssociationMap, dominantTrackingParticle; IT: charge);
                           // ownerless clusters count in the denominator. Nano: tpIdx
  uint8_t  nOTClustersOwnedByMatchedTp, nITClustersOwnedByMatchedTp;  // TRUTH-ONLY, 0 if unmatched
  uint8_t  refitVersion;   // 2: the original seedlessRefit; 3: refit v3 (seedlessRefitPreset v3,
                           // doc/RefitV3Design.md). status bit4 (v3): the OT path meets a disc (+-1 cm)
};

struct SmartPixelsRefitSidecar {
  std::vector<SmartPixelsRefitTrackInfo>            trackInfo;  // size == N tracks
  std::vector<std::vector<SmartPixelsRefitHitInfo>> hitInfo;    // outer size == N tracks
};
```

Rules:
- Sentinel for any unavailable float is `-999.f`; consumers MUST test `> -900.f`.
- Passthrough tracks have `status` bit0 unset, empty `hitInfo[i]`, zeros elsewhere
  (except the truth match, over their stubs' clusters).
- `hitInfo[i]` holds one entry per valid crossing, **in the order the Kalman loop
  visited the layers** — which is a config choice (`seedlessRefitLayerOrder`, default
  `outsideIn` = L4->L1), not ascending layer. The order is meaningful: it is the
  sequence in which the state was actually updated. Consumers MUST therefore key
  on `hitInfo[i][j].layer` and MUST NOT assume position `j` corresponds to layer
  `j+1` or that `layer` increases along the vector.
- Parameter/covariance deltas (Δd0, Δpt, ...) are NOT stored: they are derivable from
  (output track i, input track i) via the invariant. Adapters compute them on demand.
- Fields marked TRUTH-ONLY exist for training labels and diagnostics; no inference
  adapter may forward them (enforced by the transmitted-subset definitions below).
- Refit v3: `hitInfo[i]` holds one entry per VISITED surface (the engine's visit plan), the
  selected-hit fields describe the cluster the two-layer choice kept, `proj*` is the
  prediction from the state the update used, filled at accepted crossings only (-999.f where
  no hit was accepted), `projOT*` are filled at accepted crossings (so `chi2ITAtOT` is),
  `truthRes*` are not filled (-999.f); `shiftChi2` and `logDetRatio` compare with the floored
  OT covariance (without the seed model's correction), so `shiftChi2` is -999.f whenever the
  final covariance exceeds it in some direction (the seed model and the material).

## 3. Transmitted subsets (hardware-boundary model)

What crosses the track->correlator boundary in a real system is bits, not floats. Every
inference-side adapter MUST implement the `transmittedSubset` knob:

- `"score"` (TS0): nothing beyond the refit-quality BDT score already embedded in the
  track word MVA field / `trkMVA1`. 0 extra bits.
- `"compact"` (TS1): a 16-bit summary word (provisional layout, pending a spare-bit
  audit of `TTTrack_TrackWord`):
  - bits 0-3   : per-layer accepted-hit bitmask (IL1..IL4); popcount == nAcceptedHits
                 while only TBPX layers are refit surfaces (the ID1-ID4 bits are not packed)
  - bits 4-7   : `q(chi2IncXTot + chi2IncAlphaTot)`  (the r-phi total)
  - bits 8-11  : `q(chi2IncYTot + chi2IncBetaTot)`   (the r-z total)
  - bits 12-14 : `occ = clamp(floor(log2(1 + maxWindowMult)), 0, 7)`
  - bit  15    : reserved (0)
  with the shared quantizer `q(c) = clamp(round(2 * log2(1 + c)), 0, 15)`.
- `"full"` (TS2, studies-only upper bound): all non-truth fields at float precision.

REQUIREMENTS:
- The quantizer functions live in ONE header in this package
  (`interface/SmartPixelsTransmittedSubset.h`) and nowhere else; ngtagger-train MUST
  reproduce them bit-exactly in python when training on `"compact"`-tier features
  (same discipline as the trkquality two's-complement track-word decode).
- NanoAOD always writes FULL fidelity plus the materialized compact word, so offline
  training can use either tier and verify the quantizer round-trip.
- Physics gain curves quoted for hardware MUST state the subset tier; `"full"`-tier
  results are upper bounds by definition.

## 4. Adapters (the only consumers of the sidecar)

1. Refit TkQuality BDT (in-producer or adjacent module): features from
   `trackInfo` + `hitInfo` + (output − input) parameter deltas, gated by
   `transmittedSubset`; score written into the `trkMVA1` ctor slot + track-word MVA
   bits of OUR output collection. No new product.
2. Candidate glue producer `l1tSmartPixCandExtraProducer`: input = final Puppi
   candidate collection + refit tracks + sidecar (+ reference tracks in coexist).
   Resolution: `cand -> trackRef -> index -> sidecar row` (refs point at the refit
   collection in coopt; at the reference collection in coexist, mapped by the
   invariant). Output: one parallel per-candidate record collection, FULL fidelity,
   aligned index-wise to the candidate collection (neutral/unmatched candidates get
   sentinel rows). Subset selection + quantization happen in the consumers, via the
   shared header — one adapter serves all studies.
3. Cloned NG tagger producer (our package): consumes standard Puppi candidates + the
   glue product, applies `transmittedSubset`, packs extended constituent features,
   evaluates the retrained model, emits the STANDARD NGJet output type. Certification
   gate: with zero extra features and the stock model it MUST reproduce stock NGJets
   bitwise (clustering is untouched by construction).
4. NanoAOD (our nano package): `L1TSmartPixelsRefitHit` link-style table (one row per
   crossing, `trackIdx` column, the `L1SC4NGJetCands` pattern) + extension columns on
   the refit track table from `trackInfo` + the compact word + truth labels applied by
   index from the reference truth table.

## 5. Versioning and provenance

- This spec is versioned with the SmartPixels simulation (see the note at the top of
  this file). The structs carry no schema version field; the EDM/ROOT class version in
  `classes_def.xml` is bumped in lockstep with this doc.
- Any producer filling the sidecar MUST already record its payload provenance
  (fitSmartHitPayloads / PixelAV set descriptions); the sidecar itself adds none.
- Reserved for future versions (do NOT improvise): endcap layers (TEPX/TFPX ids),
  per-hit KF gain snapshots for `gainMode="lut"` studies, PixelAV high-res position
  fields (`spix_pos_*` era), per-candidate subset words materialized in the track word.

## 6. In-producer refit-quality BDT and KF numerical guards

### 6a. REFIT_BDT_FEATURES v0 — the feature contract

The producer-side refit-quality BDT (the reserved `bdtModel` knob) evaluates a
conifer-format GBDT on a FIXED, ORDERED feature vector computed in-flight per
track (all quantities available at the end of the layer loop; no sidecar
round-trip). ngtagger-train's `train-refitquality` MUST train/export with this
exact order; the model JSON's feature count is validated against it at load.

```
 0  nCrossings          (float-cast uint8)
 1  nAcceptedHits
 2  layerHitMask
 3  maxWindowMult
 4  anyWindowTruncated  (0/1)
 5  sumPullX2           (sum of pullX^2 over applied x updates)
 6  sumPullY2
 7  sumPullAlpha2
 8  sumPullBeta2
 9  chi2IncXTot + chi2IncAlphaTot   (the r-phi total; post-guard values, see 6b)
10  chi2IncYTot + chi2IncBetaTot    (the r-z total)
11  dRinv               (refit minus OT track, this track)
12  dPhi
13  dTanl
14  dZ0
15  dD0
16  seedTrkMVA1         (the INPUT track's classic TQ score - the refit BDT
                         complements, not replaces, the legacy quality)
```

### REFIT_BDT_FEATURES v1 extension: indices 17-23 = the classic-7 TrackQuality features

The INPUT track's deployed-TQ hw features, decoded exactly as the trkquality
training does (two's-complement for signed fields, bin indices for the binned
chi2 quantities) — already on-chip, zero boundary bits, the one evidenced gain
of the model-space study:

```
17  tanl               (twos_complement(hwTanl, 16))
18  z0_scaled          (twos_complement(hwZ0, 12))
19  bendchi2_bin       (hwBendChi2 bin index)
20  nstub              (nStubs)
21  nlaymiss_interior  (interior missed-layer count from hitPattern)
22  chi2rphi_bin       (hwChi2RPhi bin index)
23  chi2rz_bin         (hwChi2RZ bin index)
```

The producer selects the assembly by the loaded model's n_features: 17 -> v0
vector, 24 -> v1 vector, anything else throws at construction. Exported model
metadata MUST record the feature-vector version. ngtagger-train's spec-order
builder mirrors both variants bit-exactly (same decode helpers as trkquality).

Rules: features are raw (no offline log/clip transforms - the guard in 6b bounds
the chi2 features at source); passthrough tracks are NOT scored (their trkMVA1
passes through unchanged); the score is written into the refit track's trkMVA1
ctor slot + track-word MVA bits (spec section 4 adapter 1) and is the TS0
transmitted subset. The in-producer BDT itself reads full-fidelity in-flight
values by construction (it models on-chip logic ahead of the transmission
boundary). Feature-vector changes require a version bump here and in the
exported model metadata.

### 6b. KF numerical guards (new config knobs, FPGA-fidelity handles)

Motivation: on the 100-evt PU production ~1% of tracks (194/17324) carry chi2
increments up to 3.3e9 - one-sided numerical-Jacobian pathologies (near-grazing
perturbed crossings inflating H and the relinearization term in r). Guards:

- `jacobianMaxAbs` (double, default from the investigation - order 1e4..1e6):
  any |H[k][j]| above the bound invalidates that Jacobian column exactly like
  the existing same-module guard (column zeroed -> parameter locally
  unobservable for that measurement). Non-finite entries always zero the column.
- `chi2UpdateGate` (double, default HIGH, order 1e6): a scalar update with
  r^2/S above the gate is SKIPPED (no state/covariance change, no chi2
  contribution, pull sentinel). This is a numerical-pathology gate, NOT an
  outlier/quality gate: the deliberate no-selection-gate design (wrong-hit
  contamination is the BDT's signal) stands - defaults must only remove the
  non-physical tail. Both knobs are FPGA-fidelity handles (finite-precision
  hardware bounds these quantities structurally).

Both guards act at source, so sidecar/nano/compact-word chi2 values inherit
them; the offline log-clip workaround in eval_refitq becomes unnecessary for
post-guard productions.

### Grazing-angle clamps (root cause measured, fix relocated)

Two successive investigations each falsified their predecessor's mechanism:
the chi2 pathology is neither Jacobian blowup (first finding: physical |H| max
177.5) nor a non-physical PREDICTED crossing angle (second hypothesis: falsified
— all 77 gated updates have physical predictions, max |cotBeta| 5.66, and a
projector clamp catches 0/77). The measured mechanism (77/77 decomposed): the
SYNTHESIZED MEASURED angle for a wrong/noise hit explodes when the parent
momentum is near-grazing to the sensor — `cand.cotA/cotB = p_loc/p_z` with
p_z at its 1e-9 floor yields |cot| up to ~2274, while the prediction h0 stays
physical; the innovation m - h0 is then measurement-dominated (relinearization
term <= 0.05 in every gated case).

The clamps, all config knobs (FPGA-fidelity handles):

- `seedlessRefitMeasAngleMaxAbs` (double, default 12.0) — THE LOAD-BEARING CLAMP:
  a synthesized measured cotAlpha/cotBeta beyond the bound invalidates that
  ANGLE (hasAlpha/hasBeta cleared; the hit keeps its position measurement).
  Bound rationale: catches 77/77 pathologies at any bound in 8-20; the
  wrong-hit signal the BDT needs lives at O(1-6); the PixelAV payload domain
  ends at |cotBeta| = 6 (beyond it the sigma/bias are clamp-flow
  extrapolations anyway); |cot| > ~15 is unambiguous synthesis breakdown
  (track parallel to sensor cannot make a localizable hit). 12 removes the
  pathology while cutting only the far ambiguous tail (~87 of the 185+ updates
  in [6,12) survive vs a bound of 8).
- `seedlessRefitPredAngleMaxAbs` (double, default 12.0) — secondary hygiene: a
  PREDICTED crossing angle beyond the bound invalidates the crossing at the
  projector (no window, no sidecar record). Catches the 18 observed
  non-physical predicted crossings (up to |cotAlpha| 51.8); these have
  windowMult ~0 and are NOT the gate drivers. The analyzer measurement path
  must remain unclipped (analyzer defaults = no clamp) so payload fits see the
  full distribution.
- `chi2UpdateGate` (unchanged) — the numerical backstop. Acceptance check for
  the clamps: gate activations on the reference PU sample drop 77 -> ~0.

Sidecar/nano/compact-word chi2 values inherit all guards at source.

