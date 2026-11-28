# BR-GBL: cluster ranking and broken-line fit on the SmartPixels board

BR-GBL takes every prompt OT track (the 5-parameter Kalman-filter tracklet tracks) and the SmartPixels clusters of
IL1-IL4 and ID1-ID4, ranks the clusters in windows around the track, fits the kept ones with fixed broken-line
coefficients, and writes one track per OT track, with track MVAs and a 192-bit output word.

## Configuration

```python
from L1Trigger.Phase3SmartPixels.customizeSmartPixels_brgbl_cff import addSmartPixelsBRGBL
addSmartPixelsBRGBL(process)    # AAAA, notruncfloat, both angles, the board's read widths, six + five MVAs
```

In the nano: the flavour tag `@SPBRGBL`, with settings through
`smartPixelsNanoParams(process, brgbl={...})` (the keywords of `addSmartPixelsBRGBL`). With a quantization tag
(`@SPQuantTrackSetsSlim`, `@SPQuantTrackSetsFull`) each trunc scenario gets its own set; a scenario without its own
payload is refused unless `testPayloads=True` runs it on the notruncfloat payload.

| module | label | products |
|---|---|---|
| `L1SmartPixelsBRGBLTrackProducer` | `l1tSmartPixelsBRGBLTrackProducer<det><Q>` | `TTTrackCollection` `Level1TTTracks` (row i from OT track i), `std::vector<TTTrackRef>` `Level1TTTracks` (the OT track of each row), `smartpixels::BRGBLSidecar` |
| `L1SmartPixelsBRGBLTrackMVAProducer` | `l1tSmartPixelsBRGBLTrackMVAProducer<det><Q>` | `std::vector<smartpixels::BRGBLTrackMVA>`, `TTTrackCollection` `Level1TTTracksCorrected` |
| `L1SmartPixelsBRGBLTableProducer` | `l1tSmartPixelsBRGBL<det><Q>Table` | the nano tables below |

`<Q>` is empty for notruncfloat and `Truncfloat`, `Trunc4744` or `Trunc4444` otherwise. The producers read the prompt
OT tracks and the rec hits (`spixSmartPixelsRecHits`, or the output emulator's instance of a trunc scenario), never a
SmartPixels refit producer and never a truth product.

## The chain

1. **Windows.** On every crossed surface, the OT-only window (99 % on IL3, IL4, ID3, ID4; 98 % on the others), read in
   azimuth order from its lower edge; on the outer surfaces only the first 32 / 16 / 48 / 32 window clusters are read.
   The nearest by the 68 %-width distance are kept: 5 on IL3, 3 on IL4, 4 on ID3 and ID4.
2. **Outer ranking.** Single scorers on IL3 and IL4 (kept at a probability of at least 0.1); a disc pair ranker on
   ID3 x ID4 for tracks whose first crossed outer surface is a disc (the best pair kept at 0.3 or more).
3. **Step-1 fit** on the kept outer clusters.
4. **Outer check.** Removing each of the first two outer clusters by subtraction; above a chi2 decrease of 100 the
   largest leaves the projection (one cluster to none: the projection is the OT track, its chi2 input -1).
5. **Inner windows** around the projection (narrowed by the number of outer clusters left; the OT-only window without
   any), looked up with the OT track's pT and |eta|; the nearest 8 / 4 / 8 / 4 by the window-normalized distance.
6. **Inner ranking** on IL1, IL2, ID1, ID2: top and second by score, the top kept at 0.1 or more.
7. **Final fit.** Four base fits (top or second on the first two inner surfaces with a top), each with the set of the
   complete crossed pattern: a crossed surface without a cluster enters with zero differences and is removed with the
   skips, at no price. The 27 combinations by subtraction (each of the outer pair and the inner pair may be left out at
   a price of 50 per surface; a skip that would move a third crossed inner surface into the pair is unavailable), the
   first cheapest kept. A crossed inner surface without a cluster beyond the first two crossed is removed exactly and
   flagged. A track crosses at most two outer surfaces (none of 193,276 tracks of the 13 role files crosses three), so
   the outer pair is always the complete pattern's. With no surface crossed and no cluster there is no set and no
   combination.
8. **Output:** the fitted track (phi0 not wrapped); as the helix covariance, the complete pattern's set's model
   covariance plus what the kept combination's removal adds, K_R (P_RR)^-1 K_R^T; the per-surface record with the
   linearized post-fit residuals.

The fit uses one coefficient set per (|eta| bin of 0.1, pT bin, surface pattern, ladder bits, z0 class on patterns
with a disc), in the eta > 0 frame, mirrored for eta < 0; for the fit the pattern is the complete crossed one, a crossed
barrel surface without a cluster on its inner ladder. Disc coordinates are the z difference at the cluster's radius.
The sets from training tracks come from the payload; every other set of the payload's list of complete patterns is
made from the fit model (Gaussian prior, cumulative Highland scattering, measurement errors per surface and |eta| bin)
when the module is constructed. A complete pattern outside the list is made once for the track that needs it; the
track carries a status bit and is counted in the end-of-job message.

## Track MVAs and the output word

- The six-output network (five log widths and the start-radius curve) and the correction network are 8-bit fixed
  point, evaluated as the hardware would: power-of-two weight exponents per input column, rounding half to even,
  biases at the accumulator's finest step, unsigned activations, unrounded outputs.
- The clean-track output comes from boosted trees (conifer).
- The window (prompt or displaced) is |fit d0| > 0.02 cm.
- The networks read the fitted pT with the payload's `k_bend`; the MVA producer refuses an event setup whose field
  gives a k (TTTrack's convention, |1/R| pT = c B / 1e11 per cm) more than 1e-3 away from it, relatively.
- The corrected track is the fit plus the five corrections.
- The 192-bit word packs the fields of the payload's layout (`common_word192.json`) from bit 0 of `word[0]` upward;
  the MVA fields use uniform steps between their training tracks' 0.1 % and 99.9 % points.
- The set number's width is a setting (`setNumberBits`, default 16).
  Two codes are reserved: all ones for a track without a fit, all ones − 1 ("out of range") for a fitted track whose
  set has no number below that code, a set made on the fly or a training set outside the list included. The MVA
  producer warns at construction when numbered sets would be out of range and counts the out-of-range tracks in its
  end-of-job message.

## Nano tables (per set)

| table | content |
|---|---|
| `L1TSmartPixelsBRGBLTrack<Q>` | the TTTrack columns (`L1TTTrackFlatTableProducer`), extended with the sidecar's track fields, `l1TrackIdx`, the MVA outputs, the corrected parameters and the word's field codes (`hw_*`) |
| `L1TSmartPixelsBRGBLSurface<Q>` | 8 entries per track (IL1 ... ID4): the sidecar's surface fields and `trackIdx` |
| `L1TSmartPixelsBRGBLTrack<Q>Cluster` | track-cluster links of the kept clusters (`trackIdx`, `surface`, `clusterIdx`) |

The cluster indices are entries of `L1TSmartPixelsCluster`. No BR-GBL table has a truth column.

## Payload

One flat folder per payload set, found by `edm::FileInPath` (or a plain path), e.g.
`L1Trigger/Phase3SmartPixels/data/brgbl_v1_complete/manifest.json`. The manifest lists every file with its md5 (checked when
the file is read), sha256 and role; only `payload` files are read. The folder is not part of the repository; it is
installed into the area's external data area.

## Tests

- `test/testSmartPixelsBRGBL.cpp` (catch2): helix functions, removal by subtraction (with a forced skip), the complete
  pattern's set with a forced skip, the pair shift and the uncovered flag, the coefficient model against
  the reference sets, a set made once per track for an unknown key, the invalid-set rule, crossings and the z0 class,
  the window across +-pi, the disc side, the read width and keep-nearest ties, the pair ranker's rows, the chord
  clamp, the mirror for eta < 0, a track without clusters, the manifest refusals, the forests' splitting convention
  and split values, the encoders, the fixed-point layer and its rounding, and the output word. The cases that need
  the payload skip when it is not installed.
- `test/testBRGBLConfig.py`: the configuration checks and refusals (`scram b runtests`).
- `test/brgblNanoClosure.cpp`: runs the core on the OT tracks and clusters of a nano file and writes every stage per
  track, for a stage-by-stage comparison with the reference (not run by `scram b runtests`).
