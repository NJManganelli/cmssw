# Four quantization scenarios per detector scenario in the CMSSW SmartPixels nano: what it costs

Scoping only, 2026-11-20, about 21:00 CST. Nothing was implemented, committed or run in a container. Every number
is marked **(measured)** (read from existing logs or files) or **(estimated)** (derived, with the basis given).
Measured base: the streamlined job of 2026-11-20 17:03-17:26 CST (lane job `20261120T230123Z-streamlined-merged-and-refs-10ev`),
TTbar PU200 RelVal D121 file 5, 10 events, 1 thread, this Mac (aarch64 in Docker), CMSSW_20 area, branch
`smartpixels-phase3-tier2refit` at local commit 0249d274233. The angles are placeholders and the cluster CNN is a
stand-in: nothing here is a statement about the real sensor.

Names used: the four quantization scenarios by the physicist's shorthand, with the Python registry key in brackets:
`notruncfloat` (`implemented_now`), `truncfloat` (`network_float`), `trunc4744` (`up_y_7b`), `trunc4444` (`alloc_4444`).
"Track set" = the SmartPixels prompt and/or extended refitted tracks of one (detector scenario, quantization scenario)
with their refit-hit, link and head tables. Six SmartPixels detector scenarios (AAAA, AAAI, IAAA, AAII, IAAI, IIAA) x
four quantization scenarios = 24 track sets; IIII has no refit and is unchanged.

## Conclusions

1. **The four differ in more than truncation** (verified in code, section 1). `truncfloat` already changes three
   things against today's refit: other angles (true angle plus a residual drawn from the full-MLP network's residual
   library, in place of CMSSW's emulator angles), other errors (a size-blind position error and per-link angle-error
   tables), and the cap of three clusters per 2.4 mm sub-area (highest pT from the bending angle). `trunc4744` and
   `trunc4444` add the position grid (x/y steps 150/18.75 µm and 150/150 µm, with a per-cluster grid phase), 4-bit
   angles per link range with underflow/overflow codes, and their cost in the hit choice. 4/7/4/4 is 19 bits, not a
   16-bit allocation.
2. **Fork point:** everything up to and including the SmartPixels rec hits stays shared. One new, detector-scenario-
   independent module makes the network-float angles and the cap (common to the three truncated scenarios), and
   quantizes for `trunc4744` and `trunc4444`. The fork per (detector scenario, quantization scenario) starts at the two
   refit producers (prompt, extended). `notruncfloat` stays the canonical chain that feeds PF/PUPPI/jets/GT.
3. **Time (24 refits in one job, tracks + heads only, prompt + extended):** about **19.0 s/event** against 15.5 today
   (+23 %, estimated, range 18.2-19.8), built from the measured per-module times: each extra quantization scenario's
   six track sets cost about 1.17 s/event, of which 0.90 s is the refit producers (measured for `notruncfloat`). Prompt
   collection only: about 17.2 s/event (+11 %). Forking PF/PUPPI/jets/GT too: about 30 s/event (x2.0) in the same
   files, 35 s/event (x2.2) as separate files.
4. **Memory:** tracks + heads only about 7.2-8.5 GB at 1 thread and 10.5-11.8 GB at 4 threads (estimated; measured
   today 6.65 / 9.6 GB). Forking the full downstream: about 11.5 / 12.9 GB (estimated by linear scaling of the
   measured +0.27 / +0.18 GB per full scenario chain), above the 12 GB grid request proposed for production.
5. **Disk:** 305 branches per extra track set (prompt + extended, with heads); **+4.3 MB/event in each tier** for the
   seven files together (estimated from the measured table sizes): study tier 61.0 -> 65.3 MB/event (+7 %), tagger tier
   2.18 -> 6.5 MB/event (x3.0). Prompt only: tagger tier 4.1 MB/event. A slim track set (no per-hit table, no
   duplicated OT columns, seven hit aggregates instead): tagger tier 3.9 (prompt + extended) or 3.0 (prompt only).
6. **Heads:** the six track-quality heads exist for all four quantization scenarios in AAAA/AAAI/IAAA on the prompt
   collection, trained on **real refits** (the Python replay of refit v3 on canon_v5 clusters with the Python
   emulation applied), 844 training events. They can be reused without retraining if the CMSSW port closes against
   the Python and the head inputs match (section 5); they need conversion to conifer JSON. The reduced-form
   start-radius head was trained on **parametrized** tracks, as five out-of-fold models: it must be retrained (one
   model per pair) and ported to C++. AAII/IAAI/IIAA have no heads in any quantization scenario.
7. **Effort:** about 13-19 working days elapsed and 12-20 h of lane (estimated), including the C++ start-radius head
   and the CMSSW_17 port; plus 2-3 days if the two-layer detector scenarios need heads.

## 1. What distinguishes the four, from the code

Sources: `ngtagger-train-spixbits` branch `spixbits` (commit 7c2ccda): `eval_refitq/spixbits/registry.py` (the
registry, written to `arms.json`), `emulate.py` (what the chip sends), `run_scan.py::build_arm` (registry entry ->
refit settings), `eval_refitq/replay/arms.py` (the refit v3 replica: `measurements`, `sizeblind_R`, `flag_cost`,
`gate_stat`, `_cands`); payloads `cache/link_tables.json`, `cache/network_residuals.npz`,
`spixbits/sizeblind_R_v3.json`. Frames: SmartPixels x = CMS local y (`localY`, 50 µm pitch, drives z0), SmartPixels
y = CMS local x (`localX`, 12.5 µm pitch, drives d0), SmartPixels α = CMS local cot β, β (bending angle) = CMS local cot α.

| | `notruncfloat` | `truncfloat` | `trunc4744` | `trunc4444` |
|---|---|---|---|---|
| angles | today's CMSSW emulator angles (`angleSource emu`: helix truth -> Conv1D_Full-2bit response; CNN stand-in for clusters without truth) | clusters with angle truth (class T): true cot + residual drawn from the **full-MLP 4-bit network's** library (1,401,971 clusters, bins of 0.25 in true cot α (SmartPixels), 0.05 in cot β), the bin's own if it has >= 20 entries, else the nearest populated; other clusters (class C) keep today's angle | as `truncfloat`, then quantized | as `truncfloat`, then quantized |
| angle bits | float | float | α 4, β 4 per link range | α 4, β 4 per link range |
| angle code | - | - | 2^4 - 2 = 14 value codes over [lo, hi) + underflow + overflow; decoded to the code centre, a flag to the range edge | same |
| per-link ranges | - | (not used at float) | 144 links = surface x ring (module position along z on the barrel, ring on a disc) x z side (of the cluster's global z) x module facing; links with < 8,000 target clusters share a range with neighbours (102 range groups, a sign per angle); range = central 99.5 % of the network-float angles of target clusters (class T, charged, pT >= 2 GeV, charge fraction >= 0.5, prompt or displaced), canon_v5 AAAA files 1-10, in-sample | same |
| angle error | refit v3 angle tables (barrel global key, disc entries) | per range group, at the predicted cot: the measured angle is shifted by the bias, σ = the table width; one mode for barrel and discs | + the measured quantization variance of that group at 4 bits | same |
| angles in the fit | both, ranking + Kalman update, barrel + discs | same | same; a flagged angle never enters the update and gets a one-sided cost ((edge - predicted)/σ)², 0 if the prediction is beyond the edge) in the ranking, the two-layer choice and the skip-price comparison | same |
| positions | CMSSW CPE float | same | x step 150 µm (4 bits), y step 18.75 µm (7 bits), offsets in the 2.4 mm sub-area counted from the module edge | 150 / 150 µm |
| position grid | - | - | each cluster has its own grid phase (hash), so the error is uniform in ±step/2 and 2^N + 1 values occur per sub-area: a dithered quantizer, not an exact N-bit hardware code (at 4 bits 1.6 % of decoded positions lie outside the own sub-area) | same |
| position error | R tables with the cluster size | size-blind: per \|predicted cot\| interval (5 in u, 6 in v), cluster sizes pooled | size-blind ⊕ step²/12, in the fit and on the window covariance | same |
| cluster cap | none | at most 3 per 2.4 mm sub-area per event (all surfaces), the 3 of highest pT from the network-float bending angle under d0 = 0 (z0 = 0 on discs); ties by the hash; a cluster with no bending angle ranks last; the cap precedes quantization, so it is the same in all three; an unsent cluster is in no window | same | same |
| skip price, seed model, material | payload set v1 | unchanged | unchanged | unchanged |

Everything random is a splitmix64 hash of (run, lumi, event, detId, float32 bits of localX and localY) with a salt per
use: grid phases, network draws and cap ties are the same in every quantization and detector scenario.

## 2. What must be added, where the four fork

### Module graph

```
shared (unchanged): digis -> clusters -> CPE rec hits -> spixSmartPixelsRecHits (+ truth) ; OT stubs -> tracklet -> OT tracks
                                       |
          +----------------------------+------------------------------------------------+
          | notruncfloat (today)       | NEW spixSmartPixelsOutputs (detector-independent, one instance)
          |                            |   network-float angles + cap  -> "truncfloat" rec hits
          |                            |   + position grid and 4-bit angles per link -> "trunc4744", "trunc4444"
          v                            v
  per detector scenario:        per (detector scenario, quantization scenario), 18 extra:
  2 refit producers             2 refit producers (prompt, extended) reading that rec-hit product, v3 switches below
  -> canonical tables, heads    -> 2 truth associators -> suffixed track, refit-hit, link tables -> head tables
  -> PF/PUPPI/jets/taus/GT      (downstream: see "Downstream" below)
```

### Additions per module

| where | what | estimated size |
|---|---|---|
| `DataFormats/Phase3SmartPixels` `SmartPixelsRecHit` | accessors for under/overflow per angle and "not sent", in the 6 spare bits of the existing `angleFlags_` byte: no new data member, so no class-version change is expected and the two checksum pins of the CMSSW_17 line should stay (to confirm on the first build) | ~30 lines |
| NEW `L1Trigger/Phase3SmartPixels/plugins/SmartPixelsOutputEmulator.cc` | reads the rec hits and their truth; writes one rec-hit collection per truncated quantization scenario with **all** clusters in the original order (so the shared cluster-table indices stay valid), unsent ones flagged. Pieces: the hash; sub-area tiling from the module edge; network-float draw (library payload, bin remap table); pT from the bending angle and the cap; position grid with the grid phase; link code from TrackerTopology (layer/disc, ring, z side, facing); angle codes with the link-range payload; truth-required: throws when no class-T cluster has truth (as `SmartPixelsTruthMissing`) | 600-900 lines |
| `interface/SmartPixelsRefitV3.h`, `src/SmartPixelsRefitV3.cc` | `Config`: position-error mode (R tables / size-blind), angle-error mode (tables / per-link tables), position variance added (x, y), on the window too, flag mode (off / one-sided); `Cluster`: flags and range group; the one-sided cost in ranking, two-layer scores and skip-price comparison; `Payloads`: size-blind table, link tables (ranges, bias/width per group, quantization variance per bits) | 300-500 lines |
| `plugins/L1SmartPixelsTrackProducer.cc` | pass flags/"not sent" into `EventClusters` (skip unsent); `fillDescriptions` for the new knobs; `spixChi2ITAtRefit` with the applied (variant) errors; refit-hit `hasAlpha`/`hasBeta` = usable (sent and not flagged), flags into the existing `flags` column | ~100 lines |
| `data/` | the link-range/angle-error payload (690 kB JSON today), the size-blind table (< 1 kB), the network residual library (1.40 M x 2 float32 = 11 MB, plus a 2,900-entry bin index): exported from the Python with checksums and provenance | exporter ~150 lines |
| `python/customizeSmartPixels_cff.py` | a quantization-scenario vocabulary (the four, with their settings), suffix model (e.g. `...V3AAAATrunc4744`), a function adding the emulator and, for the wired detector scenario, the 3 extra producer pairs; loud errors for an unknown scenario or a missing payload | ~150 lines |
| `DPGAnalysis/Phase3SmartPixelsNanoAOD` flavours | a new tag (e.g. `@SPQuantVariants`) that defines the extra track-set tables (suffixed, labels ending in `Table`; the existing coexist helpers `addPh3L1SmartPixelsTracks(..., tableSuffix=)` and `addPh3L1SmartPixelsRefitTables(...)` do most of it); the variant associators added to `L1TTP`'s `linkedTrackAssociations` (else a variant track matched to a sub-1-GeV particle linked by no other track has no `L1TTP` entry; this can add a few TPs to the shared table) | ~100 lines |
| `addSmartPixelsTrackHeads` + `L1SmartPixelsTrackHeadsTableProducer` | heads on the prompt tables (configuration only: `L1TTrack` carries all 13 OT inputs, checked); a quantization component in the model path (section 6); one head table per track set | ~60 lines |
| NEW start-radius head (reduced form) | cumulative model evaluated at thresholds 0.01, 0.03, 0.1, 0.3, 1 cm and the track's geometric crossing radii, running minimum, read at 16/50/84 % (3 columns); XGBoost 150 trees depth 4, 51 inputs, through conifer | 200-300 lines |
| `test/makeStreamlinedNano.py` | probably no change: the variant producers are `L1SmartPixelsTrackProducer` instances (the generator's seeds), the emulator is identical in every one-scenario configuration (shared); its refusal checks will tell | 0-30 lines |

### Downstream: tracks + heads only, or the full chain per quantization scenario

- **Tracks + heads only (recommended for the stated need).** PF candidates, PUPPI, jets, vertices and GT come from
  `notruncfloat`. Every track set is 1:1 with the OT tracks (same index along axis 1, measured equal counts), so a
  jet tagger trained later can swap each constituent's track quantities for the variant's by index, exactly as the
  parametrization study does today but with real per-track refits (the jet-level correlation of cluster changes is
  then real, not emulated). Not changed: which candidates and jets exist, their pT/η/φ, PUPPI weights, the primary
  vertex; the candidates' dxy/z0 codes must be re-derived offline (`puppi_dxy_lut_prompt.json`), as in the tagger study.
- **Full downstream per quantization scenario.** 178 modules per pair (the per-scenario set of the streamlined job:
  GTT, vertexing, PF, layer-1/2, PUPPI, SC4/SC8, taggers, taus, e/γ, muons, 41 menu paths, GT) x 18 = 3,200 more
  modules, x2 the job time, ~+5 GB memory; inside one file every GT bit and jet table needs a suffix (every reader
  changes); as separate files each pair repeats the 8.7 MB/event study tier.

## 3. Time per event and peak memory

Measured base (TimeReport, real s/event, 1 thread): event loop 15.48 (CPU 13.54), of which module time 10.41
(shared 3.12, the shared rec hits alone 1.45) and 5.1 s not attributed to modules. Per detector scenario (measured):

| detector scenario | refit producers prompt / extended | SmartPixels track, refit, link tables | associators | rest of the scenario's chain (PF/PUPPI/jets/vertices/GT + tables) | its two output modules |
|---|---|---|---|---|---|
| AAAA | 0.091 / 0.104 | 0.019 | 0.002 | 0.650 | 0.251 |
| AAAI | 0.088 / 0.100 | 0.019 | 0.002 | 0.625 | 0.256 |
| IAAA | 0.059 / 0.067 | 0.018 | 0.002 | 0.628 | 0.251 |
| AAII | 0.085 / 0.095 | 0.018 | 0.002 | 0.629 | 0.242 |
| IAAI | 0.056 / 0.062 | 0.018 | 0.002 | 0.621 | 0.247 |
| IIAA | 0.045 / 0.049 | 0.018 | 0.002 | 0.638 | 0.249 |
| sum of the six | 0.425 / 0.477 | 0.110 | 0.013 | 3.79 | 1.50 |

Increment per extra quantization scenario (all six detector scenarios), tracks + heads only, prompt + extended:

| item | s/event | basis |
|---|---|---|
| refit producers | 0.90 | measured for `notruncfloat`; assumed equal ±30 % (estimated: the cap removes clusters, the wider windows of the quantized scenarios add candidates) |
| track/refit/link tables + associators | 0.12 | measured |
| head tables (six heads, both collections, start radius) | ~0.03 | estimated: 100-150 trees x ~460 tracks per event per table |
| extra output (1.43 MB/event per tier) | ~0.08 | estimated from the measured output cost, 0.027 s/MB (study) and 0.032 s/MB (tagger) |
| emulator (shared by the six detector scenarios) | ~0.03 | estimated: per-cluster arithmetic on ~26k clusters, like the measured 0.03 s of the CPE rec hits on the same clusters |
| **per quantization scenario** | **~1.17** | |

| 24-refit job (1 thread, D121 PU200) | s/event | x today | basis |
|---|---|---|---|
| today, 6 SmartPixels + IIII, `notruncfloat` only | 15.48 | 1.00 | measured |
| + 3 quantization scenarios, tracks + heads, prompt + extended | ~19.0 (18.2-19.8) | 1.23 | estimated, above |
| + 3, tracks + heads, prompt only | ~17.2 | 1.11 | estimated (prompt producers 0.43, tables 0.05) |
| + 3, full downstream, suffixed tables in the same files | ~30.3 | 1.96 | estimated: the measured per-scenario chain sums (4.82 s for six) per quantization scenario |
| + 3, full downstream, separate files per pair | ~34.5 | 2.23 | estimated: the measured per-scenario totals incl. outputs (6.32 s for six) |

At 4 threads (the grid setting; measured today 5.0 s/event) the tracks + heads job would take about 6.1 s/event if
it scales like the event loop (estimated). Per 100k Spring24 events, the streamlined README's ~450 CPU-h would become
~560 CPU-h (tracks + heads) or ~950 CPU-h (full downstream) (estimated, same ratios).

Peak RSS (measured today: one scenario 5.04 GB, seven 6.65 GB at 1 thread; 8.5 / 9.6 GB at 4 threads, i.e. +0.27 GB
and +0.18 GB per full scenario chain with its two output modules):

| | 1 thread | 4 threads | basis |
|---|---|---|---|
| today | 6.65 | 9.6 | measured |
| tracks + heads, 18 extra sets | ~7.2-8.5 | ~10.5-11.8 | estimated: per pair 0.03-0.10 GB at 1 thread, 0.05-0.12 GB at 4 threads (two refit producers, which are stream modules with their own payload copy per stream; ~300 new branches in each of two output modules), against at most 0.27 / 0.18 GB for a whole scenario chain; not attributable from the logs (SimpleMemoryCheck prints only per-event growth) |
| full downstream, 18 extra chains | ~11.5 | ~12.9 | estimated, linear in the measured per-chain increments |

The emulator adds one 11 MB library (global cache) and three rec-hit copies per event and stream (~2 MB each)
(estimated). Recommended before production: the implemented job on 10 events at 1 and 4 threads (about 10 min of
lane) to replace these memory estimates.

## 4. Size on disk

Columns per extra track set (the study and the tagger tier carry the same SmartPixels track tables; measured on the
AAAA files): prompt `L1TSmartPixelsTrack` 84 + `L1TSmartPixelsRefitHit` 53 + track-cluster links 2 + track-stub links 2,
plus 6 head columns and 3 start-radius columns = 150; extended 84 + 53 + 2 + 2 + 6 = 147; with 8 counters **305
branches per track set**, +915 per detector-scenario file for three (study tier 1,194 -> ~2,110, tagger tier 1,104 ->
~2,020).

kB/event of one track set (measured today's `notruncfloat` set, assumed equal for the variants; heads ~12.6 estimated
from the measured 0.72 / 1.01 kB per full-float column on the prompt / extended table):

| detector scenario | prompt + extended | of which refit-hit tables | prompt only | today's file, study / tagger (MB/event) |
|---|---|---|---|---|
| AAAA | 291 + 13 | 198 | 132 + 7 | 8.78 / 0.400 |
| AAAI | 257 + 13 | 165 | 116 + 7 | 8.75 / 0.366 |
| IAAA | 229 + 13 | 136 | 102 + 7 | 8.72 / 0.337 |
| AAII | 212 + 13 | 121 | 95 + 7 | 8.70 / 0.321 |
| IAAI | 194 + 13 | 103 | 86 + 7 | 8.68 / 0.303 |
| IIAA | 168 + 13 | 79 | 75 + 7 | 8.66 / 0.277 |
| six together, one quantization scenario | **1,427** | 801 | **645** | |

| per event, the seven files together (Events tree) | study tier | tagger tier |
|---|---|---|
| today (measured) | 61.0 MB | 2.18 MB |
| + 3 full track sets, prompt + extended (estimated) | 65.3 (+7 %) | 6.5 (x3.0) |
| + 3 full track sets, prompt only | 62.9 | 4.1 |
| + 3 slim track sets, prompt + extended | 62.8 | 3.9 |
| + 3 slim track sets, prompt only | 61.8 | 3.0 |
| full downstream in the same files (tracks + ~30 kB of PF/jet/GT tables per pair) | 65.8 | 7.0 |
| full downstream as separate files per pair | ~218 | ~8.4 |

Per 100k events, +0.43 TB per tier for three full track sets (estimated). The canonical `notruncfloat` set gains its
own head columns too (prompt heads + start radius, and the extended heads if the job did not already run them): +0.08
MB/event per tier for the six (estimated).

Options to share or slim (each is a definition of what a new flavour adds, not a drop from an existing tier; applying
a slim form to the study tier, the "fullest" tier, needs the physicist's ruling):
- the track-stub link tables are identical in every quantization scenario (the refit keeps the OT track's stubs): one
  copy, the canonical one, is enough (-6 kB per set);
- 16 OT-copy columns (`otGenuine` ... `otTp_z0`, `l1TrackIdx`) repeat the OT track's truth (measured 5.4 + 6.3 kB per
  set): reachable by index through the canonical set;
- the per-hit refit tables are 56 % of a set (801 of 1,427 kB): the heads need only seven per-track aggregates of the
  accepted hits (features 32-38); storing those as track columns instead is the "slim" form above. It needs the head
  producer to read the refit sidecar product instead of the hit table (~0.5 day), and gives up per-hit studies of the
  variants (pulls, windows, choice margins) and the per-surface inputs of the full start-radius head;
- prompt only: the prompt collection is the baseline (ruling of 2026-11-13) and the only one with per-quantization
  heads on the enlarged sample.

## 5. Development effort and validation

### Effort (estimated, working days elapsed, with the working rules: plan and an independent review before coding)

| step | days | lane |
|---|---|---|
| plan + review | 0.5-1 | - |
| payload export from the Python (link ranges/errors, network library, size-blind table, checksums) | 1 | - |
| emulator module + rec-hit accessors + unit tests | 2-3 | - |
| refit v3 engine switches + unit references | 2-3 | - |
| producer plumbing, quantization vocabulary, flavour tag, `L1TTP` links, config tests | 1.5-2 | short builds |
| heads: npz -> conifer conversion + manifest, prompt wiring, parity | 1 | ~1 h |
| start-radius head: C++ port, one model per pair trained on replay refits, parity | 2-3 | ~2 h |
| closure against the Python (below) | 2-3 | 8-12 h |
| streamlined identity + timing/memory, 100 events | 0.5 | 1.5-2 h |
| CMSSW_17 port (file-identical) + identity | 1 | ~1 h |
| **total** | **~13-19** | **~12-20 h** |
| heads for AAII/IAAI/IIAA (Python replay scans at the four quantization scenarios + training), if wanted | +2-3 | ~10 h |

### Validation plan and realistic tolerances

1. **Unit tests** (`scram b runtests`, catch2): the hash and its uniforms/normals bit-identical to `emulate.py` on
   ~20 reference inputs; position and angle quantizers at boundaries, under/overflow and decoding; the link code of
   every IT module equal to `emulate.Links.code` (100 %); the cap with ties; pT from the bending angle to 1e-12
   relative; the network draw's bin remap; the engine's size-blind lookup, per-link bias/width, quantization variance
   and one-sided cost against the replay's functions (extending `refit_v3_unit_reference.json`); configuration tests
   (unknown quantization scenario, missing payload, missing truth all fail loudly; table labels end in `Table`).
2. **Strict closure, identical inputs** (extend `refitV3NanoClosure`: emulator + engine fed the nano's cluster values,
   as the v3 port's closure does; Python `emulate.py` + replay on the same nano): per cluster sent flag, codes, flags
   and decoded values **identical (100 %)**; per track the v3 port's rules: forced arithmetic <= 1e-6 σ, free-running
   choices may differ only at near-ties, at most 0.1 % of crossings. Three truncated quantization scenarios x AAAA,
   AAAI, IAAA, 10 events, then 100; AAII/IAAI/IIAA as a smoke test. Planted defects that must fail: facing bit
   flipped, residual sign flipped, one draw per event, errors not following the quantization, flags off.
3. **In-job production against the Python on the production's own study-tier nano.** The nano stores localX/localY at
   16 mantissa bits and the true angles at 12 bits, while CMSSW holds full floats. If CMSSW hashed full floats, every
   grid phase, draw and tie would differ from what the Python computes on the nano. Proposed: the emulator takes its
   hash key and its true-angle bin key at the nano's stored precision (a key choice, no physics) and quantizes the
   full-precision values. Then the only differences are grid-boundary and code-boundary flips, about 1e-4 to 1e-3 of
   clusters (estimated: rounding error / step; largest for the 18.75 µm y step). Tolerances: >= 99.9 % of clusters
   identical; >= 99 % of tracks with identical accepted clusters; d0/z0 68 % widths per resolution bin within one
   bootstrap sd; on the canon_v5 scan events the README_ptcap fixed points (e.g. AAAA d0: `truncfloat` 35.5 µm,
   `trunc4444` 76.6 µm) within one bootstrap sd (0.3-1 %).
4. **Heads:** `heads_parity.py` per pair (features bit-identical in float32, outputs to float rounding) against the
   Python heads applied to the replay's columns of the same tracks.

### Can the existing heads be reused?

- **Six track-quality heads, `truncfloat`, `trunc4744`, `trunc4444` (and `notruncfloat`), AAAA/AAAI/IAAA, prompt
  collection** (`parametrization/prompt_v2/heads/per_quantization_enlarged/`): trained on **real refits**, the
  Python replay of refit v3 on canon_v5 study-tier clusters with the emulation of section 1 (`retrain_heads_q.py`,
  inputs from `heads.replay_columns`), not on parametrized tracks; enlarged sample, 844 training events (TTbar files
  1-3, 5, 7-10 and seven H->tautau files), the same events as the per-detector-scenario heads. **Reusable without
  retraining** once the strict closure passes and the head inputs agree: a flagged or unsent angle counts as missing,
  chi2 increments rounded to 12 mantissa bits as the nano stores them, `spixChi2ITAtRefit` with the applied errors.
  Needed: conversion of the npz trees to conifer JSON (the training already passes through conifer JSON; the files
  are not kept). Retraining on CMSSW output later, with more events, stays possible: the variant tables carry every
  head input.
- **Extended collection:** per-quantization heads exist only on five files (338 training events); reuse would mean
  weaker heads than the prompt ones.
- **Reduced-form start-radius head:** trained on the slim tier with the inputs shifted by the prompt parametrization
  (`start_radius_slim.py --reduced`, `quant_shift.TrackOverride`): **parametrized, not refits**, and only as five
  out-of-fold models per pair. Not deployable as is: retrain one model per pair on the replay's real-refit tracks
  of the enlarged sample (all its inputs exist there), or on the first CMSSW variant production.
- **AAII/IAAI/IIAA:** no heads in any quantization scenario. (A separate work directory for two-layer heads was
  created today, `~/smartpixels/cmssw/work/two_layer_heads/`; not inspected beyond its existence.)

## 6. Staging the heads

| | files | trained today | size |
|---|---|---|---|
| per pair: 6 heads x 2 windows (prompt \|d0\| <= 0.02 cm / displaced) + 1 start-radius model | 13 | | ~12 MB + ~3 MB (estimated; measured 1.03-1.04 MB per conifer head) |
| 24 pairs, prompt collection | 312 | 144 (AAAA/AAAI/IAAA x 4 x 12, as npz); start radius 0 deployable; two-layer scenarios 0 | ~0.36 GB unpacked, ~9 MB compressed (estimated from the measured 42 models -> 1.1 MB tgz) |
| + OT-only heads (IIII, shared) | 6 | 6 | 6 MB |
| + extended collection per pair (optional) | +288 | 36 (`notruncfloat` reference) + five-file sets | +0.29 GB, +8 MB compressed |

Selection: extend `trackHeadModelFile` with the quantization scenario,
`<modelDir>/<SmartPixels|OT>/<mask>/<quantization scenario>/<window>/<head>.json` (flat:
`<coll>_<mask>_<quant>_<window>_<head>.json`; today's layout read as `notruncfloat`), plus
`.../<quant>/start_radius.json`. `addSmartPixelsTrackHeads` loops over the job's track sets (the canonical one and the
three variants of the wired detector scenario), takes the mask from the detector scenario and the quantization
scenario from the variant, and fails loudly on a missing model (today's behaviour). A `MANIFEST.json` records sha256,
training sample and whether the inputs were real refits. A streamlined grid job ships all 318 (~9 MB compressed) in
its sandbox, as the grid how-to does for the 42 reference models today; parsing ~0.4 GB of JSON adds of the order of
10 s of start-up (estimated). The head producer is a global module: one model copy per job, not per thread.

## 7. Decisions for the physicist

1. Downstream per quantization scenario: (a) tracks + heads only (+23 % time, +4.3 MB/event per tier); (b) also
   PF/PUPPI/jets/GT (x2.0 time, ~12.9 GB at 4 threads, every reader of GT/jets changes).
2. Collections per quantization scenario: (a) prompt + extended; (b) prompt only (half the cost; the only one with
   enlarged per-quantization heads).
3. Track-set content: (a) full (tracks, per-hit refit tables, links, heads: tagger tier x3.0); (b) slim (tracks, heads,
   seven hit aggregates, cluster links: tagger tier 3.9 or 3.0 MB/event), in the tagger tier only or in both tiers.
4. Quantizer: (a) as the Python (per-cluster grid phase): closure and head reuse work; (b) a fixed hardware grid with
   2^N codes from the sub-area origin: more faithful, needs new Python scans and new heads.
5. Hash and true-angle bin keys at the nano's stored precision (Python reproduces every cluster from the nano) or at
   full float (no exact check on production files).
6. Two-layer detector scenarios: (a) variant tracks without head columns; (b) Python scans + head training first (+2-3
   days); (c) produce, train on CMSSW output, embed in a second production.
7. Start-radius head: (a) one model per pair from the replay's real refits (recommended); (b) train on a first CMSSW
   variant production.
8. Heads of `notruncfloat`: (a) the enlarged `implemented_now` set (same recipe as the other three); (b) today's
   per-detector-scenario heads.
9. The network residual library (11 MB) in `data/`: (a) as is (exact Python identity); (b) thinned (smaller, the
   Python reruns with the thinned library).

## Evidence, and what was not checked

- Probes (throwaway, mine): `~/smartpixels/cmssw/work/four_variant_scope/columns_probe.py` (columns and kB per
  table), `per_variant_cost.txt` (the timing and size splits above, from
  `~/smartpixels/cmssw/work/streamlined_production/logs/merged.log`, `streamlined_ttf05_cfg_scenarios.json`,
  `analysis/sizes.json`, and the 10-event files in `/Volumes/WDMac/smartpixels_scratch/streamlined_production/out/`).
- Not run: no CMSSW job, no lane job (the logs had per-module times). Not measured: the head producer's time (no log
  ran it), memory per module, the variants' refit time and table sizes (assumed equal to `notruncfloat`'s).
- Spring24/CMSSW_17 numbers are not checked; all numbers are D121 PU200, 10 events.
- The link key uses the cluster's own z side, so the barrel ring at z = 0 has two links within one module, as in the
  Python; whether a real link can do that is a question for the hardware definition.
