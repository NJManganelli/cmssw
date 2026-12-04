# BR-GBL: cluster ranking and broken-line fit on the SmartPixels board

BR-GBL takes every prompt OT track (the 5-parameter Kalman-filter tracklet tracks) and the SmartPixels clusters of
IL1-IL4 and ID1-ID4, ranks the clusters in windows around the track, fits the kept ones with fixed broken-line
coefficients, and writes one track per OT track, with track MVAs and a 192-bit output word.

## Configuration

```python
from L1Trigger.Phase3SmartPixels.customizeSmartPixels_brgbl_cff import addSmartPixelsBRGBL
addSmartPixelsBRGBL(process)    # AAAA: every quantization x angle scenario, the cap scenarios both-angles (22 sets), the board's read widths, six + five MVAs
```

In the nano: the mode tag `@SPBRGBL` (in `@L1TSPStudyNanoBRGBL`), with settings through
`smartPixelsNanoParams(process, brgbl={...})`; BR-GBL is then the SmartPixels track, and the L1 emulation downstream of
the prompt tracks runs once per quantization scenario (DPGAnalysis/Phase3SmartPixelsNanoAOD/README.md, "BR-GBL mode").
`addSmartPixelsBRGBL` configures exactly the sets it is given: a set of an earlier call that this call does not name is
removed. `extendedSets` adds, per quantization scenario, a both-angles set on the extended OT tracks
(`l1tSmartPixelsBRGBLExtTrackProducer<det><Q>`, `l1tSmartPixelsBRGBLExtTrackMVAProducer<det><Q>`, the payload of the
training `<training>ext`), whose Hnpar is checked like the prompt tracks'. Its table producer has
`otTrackTableName = 'L1TExtTrack'` (the OT track table its `l1TrackIdx` indexes; `L1TTrack` by default).

| module | label | products |
|---|---|---|
| `L1SmartPixelsBRGBLTrackProducer` | `l1tSmartPixelsBRGBLTrackProducer<det><Q><A>` | `TTTrackCollection` `Level1TTTracks` (row i from OT track i), `std::vector<TTTrackRef>` `Level1TTTracks` (the OT track of each row), `smartpixels::BRGBLSidecar` |
| `L1SmartPixelsBRGBLTrackMVAProducer` | `l1tSmartPixelsBRGBLTrackMVAProducer<det><Q><A>` | `std::vector<smartpixels::BRGBLTrackMVA>`, `TTTrackCollection` `Level1TTTracksCorrected` |
| `L1SmartPixelsBRGBLTableProducer` | `l1tSmartPixelsBRGBL<det><Q><A>Table` | the nano tables below |

`<Q>` is empty for notruncfloat and `Truncfloat`, `Trunc4744`, `Trunc4444`, `Onetruncfloat` or `Twotruncfloat` otherwise
(the last two: truncfloat with an on-sensor cap of 1 or 2 clusters per 2.4 mm sub-area, the output emulator's
`truncfloatCaps`; both-angles only); `<A>` is empty for both-angles
and `BothAnglesLocal`, `BendingOnly`, `NonBendingOnly` or `Neither` otherwise. The producers read the prompt OT tracks
and the rec hits (`spixSmartPixelsRecHits`, or the output emulator's instance of a trunc scenario), never a SmartPixels
refit producer and never a truth product.

## The chain

1. **Windows.** On every crossed surface, the OT-only window (99 % on IL3, IL4, ID3, ID4; 98 % on the others), read in
   azimuth order from its lower edge; on the outer surfaces only the first 32 / 16 / 48 / 32 window clusters are read.
   The nearest by the 68 %-width distance are kept: 5 on IL3, 3 on IL4, 4 on ID3 and ID4.
2. **Outer ranking.** Single scorers on IL3 and IL4 (kept at a probability of at least 0.1); a disc pair ranker on
   ID3 x ID4 for tracks whose first crossed outer surface is a disc (the best pair kept at 0.3 or more).
3. **Step-1 fit** on the kept outer clusters (the first two in the order IL3, IL4, ID3, ID4), with the step-1 table,
   which holds every key a track can form. A key whose entry is invalid (its pattern exists nowhere) is fitted on its
   first surface alone; still invalid, there is no step-1 fit. An outer cluster that the OT helix does not reach
   counts as no cluster.
4. **Outer check.** Removing each of the first two outer clusters by subtraction; above a chi2 decrease of 100 the
   largest leaves the projection (one cluster to none: the projection is the OT track, its chi2 input -1).
5. **Inner windows** around the projection (narrowed by the number of outer clusters left; the OT-only window without
   any), looked up with the OT track's pT and |eta|; the nearest 8 / 4 / 8 / 4 by the window-normalized distance. A
   candidate that the OT helix does not reach leaves the slots (the window count keeps it).
6. **Inner ranking** on IL1, IL2, ID1, ID2: top and second by score, the top kept at 0.1 or more.
7. **Final fit, in the board's integers.** At most four surfaces: the kept outer clusters (the first two) and the first
   two inner surfaces with a top. The address table sends their pattern, the |eta| bin, the pT bin and the z0 class to
   one stored entry; a surface of the entry without a cluster is left out at no price, a cluster outside the entry is
   attached but not fitted. The entry's ladder bits are the top candidates'. Of the 27 combinations (top, second or
   left out on each inner pair surface; both outer clusters or one left out), each reads the entry's stored fit of the
   surfaces it keeps and computes its chi2 word and corrections in integers: the differences in their coordinates'
   power-of-two units rounded to 2^-8 (half to even) and clipped, z = (P s + 2^15) >> 16, the chi2 word cut at 2^-10,
   the corrections K s exact. A clipped difference, a saturated z or an undefined difference costs the maximum. The
   cost is the chi2 word plus 50 per cluster left out by choice; the earliest minimum wins. Combination 0 (the top
   candidates) is made first: a second candidate on the other ladder of IL1 or IL2 has its differences moved to the
   entry's ladder radius along that fit, in the move's integer words. The combinations are defined on the clusters
   that exist, so the board's relabelling by the no-cluster pattern is implicit.
8. **Output:** the fitted track (saturated at the output word's ranges of d0, z0, 1/R and tanL; phi0 is not wrapped
   by the core, the TTTrack and the output word wrap it); as
   the helix covariance, the five variances of the stored fit the winner used (diagonal), or the prior's at the
   track's |eta| and pT without a fitted cluster; the per-surface record with the linearized post-fit residuals, for
   the fitted clusters and for the attached ones outside the fit.

A track with a non-finite parameter, pT or ranking input passes through: the OT track unchanged, no MVAs, a status
bit, and the prior's variances at |eta| 0 and pT 2 GeV in the sidecar. A cluster with a non-finite direction is one
without a valid direction.

The entries are stored in the eta > 0 frame and mirrored for eta < 0 (the v coordinates and the z0 and tanL rows change
sign). Disc coordinates are the z difference at the cluster's radius. Every entry, its stored fits and the step-1 keys
come from the payload; nothing is computed from a fit model in the job.

## Track MVAs and the output word

- The six-output network (five log widths and the start-radius curve) and the correction network are 8-bit fixed
  point, evaluated as the hardware would: power-of-two weight exponents per input column, rounding half up, biases
  at the accumulator's finest step, unsigned activations, unrounded outputs.
- The clean-track output comes from boosted trees (conifer): the main clean trees of the track's window, or the
  passthrough tree for a track without a fitted cluster.
- The window (prompt or displaced) is |fit d0| > 0.02 cm.
- The networks read the fitted pT with the payload's `k_bend`; the MVA producer refuses an event setup whose field
  gives a k (TTTrack's convention, |1/R| pT = c B / 1e11 per cm) more than 1e-3 away from it, relatively.
- The corrected track is the fit plus the five corrections.
- The 192-bit word packs the fields of the payload's layout (`common_word192.json`) from bit 0 of `word[0]` upward;
  the MVA fields use uniform steps between their training tracks' 0.1 % and 99.9 % points. The signed track
  parameters round half up; a layout that does not say `"rounding": "half_up"` is refused.
- The set number carries the final-fit entry read; its width is a setting (`setNumberBits`, default 12), refused
  below the layout's width (12). Two codes are reserved: all ones for a track without a fit, all ones − 1 ("out of
  range"). The MVA producer warns at construction when entries would be out of range and counts the out-of-range
  tracks in its end-of-job message.
- The surface pattern is the attached clusters' pattern. The "in the fit" mask (`inFit`) has bit j set when the j-th
  surface of the entry read (surface order IL1 ... ID4) is fitted; it is zero without a fitted cluster.
- A layout's `rangeClipped` flag is set when a fitted d0, z0, 1/R or tan lambda is at the output range (the OR of the
  sidecar's `rangeClipped`).
- The fit chi2 field is the bin of the chi2 word per fitted coordinate, on the payload's 16 edges; the top bin is open.

## Nano tables (per set)

| table | content |
|---|---|
| `L1TSmartPixelsBRGBLTrack<Q><A>` | the TTTrack columns (`L1TTTrackFlatTableProducer`), extended with the sidecar's track fields, `l1TrackIdx`, the MVA outputs, the corrected parameters and the word's field codes (`hw_*`) |
| `L1TSmartPixelsBRGBLSurface<Q><A>` | 8 entries per track (IL1 ... ID4): the sidecar's surface fields and `trackIdx` |
| `L1TSmartPixelsBRGBLTrack<Q><A>Cluster` | track-cluster links of the attached clusters (`trackIdx`, `surface`, `clusterIdx`) |

The cluster indices are entries of `L1TSmartPixelsCluster`. No BR-GBL table has a truth column.

## Detector scenarios

A set's detector scenario `<det>` (in the nano the mask tag's, `@SPActiveLayers<det>`) names its switched-off surfaces:
letter k stands for layer ILk and disc IDk, `A` active, `I` switched off; `IIII`, which leaves no surface, is refused.
A switched-off surface is never fetched: the track producer does not read its clusters (their cluster-table indices
stay unused) and the chain opens no window there, before any table is read, so the track crosses none of it. The rest
follows from that:
- the disc pair ranker's type comes from the first crossed outer surface that is on and its region from the crossed
  surfaces that are on; a switched-off pair member enters as not crossed, so with ID4 off (AAAI) the ranker scores
  ID3 alone, with ID3 off (AAIA) ID4 alone;
- step 1 and the outer check have only the outer surfaces that are on (AAAI: at most one cluster, on IL3 or ID3), the
  inner windows and ranking only the inner surfaces that are on (with none, IIAA, no inner top);
- the crossed bits (the sidecar's flag, the output word's `crossed` field) and the MVAs' crossing inputs are 0 on a
  switched-off surface; the MVAs' crossing count, largest window and truncation flag count the surfaces that are on.

The rounds are AAAA's lists less the switched-off surfaces. A payload keeps AAAA's layout (every table, ranker and
window cell, read and checked as for AAAA); its switched-off surfaces' cells and entries are never addressed. Its
manifest names its `detector_scenario` (AAAA when it names none) and `quantization_scenario`, and its `file_prefix`
begins with `<det>_<quant>_`; with a switched-off surface its `chain_version` must name `switched_off_window` and
`round_lists`. The track and MVA producers refuse a payload of another scenario than their `detectorScenario` and
`quantizationScenario`, which `addSmartPixelsBRGBL` sets from the set.

The track's crossing radii (the sidecar's radii, the nano's `radius<k>` columns, the start-radius output's first
radius) stay the geometric crossings of all eight surfaces, switched off or not, as in the reference.

## Payload

One flat folder per payload set, found by `edm::FileInPath` (or a plain path). A set reads
`brgblPayloadManifest(quant, angle, training, detector)`:
`L1Trigger/Phase3SmartPixels/data/brgbl_v1_four_surface_integer_<training>_<det>_<kind>/manifest.json`, `<kind>` =
`mva` (notruncfloat, both-angles), `<quant>` (trunc, both-angles) or `angle_[<quant>_]<angle>` (`both_angles_local`,
`bending_only`, `nonbending_only`, `no_angles`); an extended set's training is `<training>ext`. The trainings whose
set names carry no detector scenario (`BRGBL_BARE_TRAININGS`: `elements`, the four-surface integer design trained on
the Elements samples, and `canon_v6`, the earlier training without cap-scenario sets) have AAAA sets only,
`..._<training>_<kind>`; an extended training is never one of them. A manifest given in `payloadManifests` must be of
the set's detector and quantization scenarios. `<training>` is `BRGBL_PAYLOAD_TRAINING` (`elements`) or
`brgbl={'payloadTraining': ...}`; a set named in
`payloadManifests` reads that manifest instead. A set whose payload set is not installed is refused when the process
description is made (`validateBRGBL`), so a later call can still change the sets or the training. The
manifest lists every file with its md5 (checked when the file is read), sha256 and role; only `payload` files are
read. The folder is not part of the repository; it is installed into the area's external data area.

A pre4 payload names its chain's rules in the manifest's `chain_version`: `"chain version": "pre4"` and three
enumerated keys, each refused when missing or unknown (the human-readable entries there are not read). A manifest
without `chain_version` is an earlier payload and keeps the earlier rules: the d0-free arc length, the OT helix as the
final fit's reference.
- `arc_length`: `exact` (the transverse arc length from the point of closest approach: chord
  c^2 = (r^2 - d0^2) / (1 + rho d0), s = 2 asin(rho c / 2) / rho; NaN where the helix does not reach r) or `d0_free`.
- `final_fit_reference`: `step1_d0` or `ot`. With `step1_d0` the final fit's z differences of every candidate,
  barrel and disc (the z difference at the cluster's radius), move from the OT d0 to the step-1 d0,
  v - tan(lambda_OT) (d0_OT^2 - d0_step1^2) / 2r: the second-order arc-length term that the d0-linear tables do not
  model. The step-1 d0 is the projection's (zero correction when the outer check leaves no outer cluster). A cluster
  of the kept combination carries the moved z difference in the surface table's v and in its post-fit v; the others
  keep the difference against the OT helix.
- `narrowed_window_fit`: `drop_undefined_dense` or `legacy`, how the narrowed windows were derived; the core reads
  them the same way (a track whose projection has no outer cluster takes the OT-only window, never a narrowed cell).
- `switched_off_window`: `zero` (the switched-off surfaces' narrowed-window cells, never read) and `round_lists`:
  `aaaa` (AAAA's round lists less the switched-off surfaces; the reassigned rounds of the AAII design are refused):
  optional for AAAA, required of a detector scenario's payload.

With the exact arc length:
- a window admits a cluster only where the arc length to its radius on the reference helix exists;
- an attached cluster is reached only at a radius above |d0| by the fit derivatives' d0 step (the model's
  `jacobian_steps`), so that the derivatives exist there; the 1/R step is not guarded, which matters only within one
  step of the far edge of reach (r near 2R + d0, a pT of about 0.1 GeV at these radii, which OT tracks never have);
- a used cluster that the fitted helix does not reach keeps, in the global angle form, its phi-direction residual
  against the reference helix (the polar residual is re-referenced to the fit, as for every cluster), and in the
  sensor frame both slopes (`rereferenceKept`).

## Tests

- `test/testSmartPixelsBRGBL.cpp` (catch2): helix functions, removal by subtraction (the outer check), the integer
  arithmetic of one combination (rounding, the shift's tie, the chi2 word, the maximum cost, the mirror), the
  other-ladder move, the totality of the final-fit and step-1 tables, the reach rule, step 1 on its first surface
  alone, stage 7 on a constructed track, crossings and the z0 class, the window across +-pi, the disc side, the read
  width and keep-nearest ties, the pair ranker's candidates, the chord clamp, a track without clusters, the manifest
  refusals, the forests' splitting convention and split values, the encoders, the fixed-point layer and its
  rounding, the output word, the exact arc length (points on a constructed helix, the d0 = 0 limit, the reach, the
  windows and the fit derivatives of an exact payload) and its manifest key, the detector scenarios (the manifest's
  scenarios and their refusals, a switched-off surface never fetched or crossed, the pair ranker with a switched-off
  member, the pair type from the surfaces that are on, an empty inner or outer round). The cases that need the
  payload skip when it is not installed.
- `test/testBRGBLConfig.py`: the configuration checks and refusals of BR-GBL mode (`scram b runtests`; without the
  default payload sets installed it says that it did not check their acceptance).
- `test/brgblNanoClosure.cpp`: runs the core on the OT tracks and clusters of a nano file and writes every stage per
  track, for a stage-by-stage comparison with the reference (not run by `scram b runtests`).
