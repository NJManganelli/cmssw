# Pilot: four quantization scenarios stored simultaneously in the CMSSW nano (AAAA, prompt, slim sets)

2026-11-21, 19:55 CST, updated 20:40 CST with items 2 and 3, and on 2026-11-22 with the physicist's gate rulings
(machine clock).

**Gate: PASSED** with the deviations documented below (rulings of 2026-11-22; PLAN.md, "Rulings of 2026-11-22"). The
rollout (packages 9-14) is not started: it needs the physicist's separate word, and the track MVA inputs are changing. PLAN.md packages 1-8, section 5 (the completeness proof), with the Round 2
amendments, the decision of 2026-11-21 and the rulings of 2026-11-21. Running record: `PILOT_LOG.md`. The angles are
placeholders and the cluster network is a stand-in: nothing here is a statement about the sensor.

## Conclusions

1. **The machinery works end to end.** One CMSSW job per file stores the three trunc quantization scenarios' slim track
   sets beside the canonical `notruncfloat` set, with their track-quality heads and reduced start-radius heads, in both
   the study and the tagger tier. The pilot produced 800 events (files 1-3, 5, 7-10).
2. **Every criterion of section 4 and items 1-2 that was run passes, except the resolution-width bins below.**
   - The closures and unit checks of section 4 pass on file 5 at 100 events with the final heads, and the in-job track and
     head closure passes on all 800 events.
   - The jet-tagger path runs from the slim sets alone in all four quantization scenarios (item 2).
3. **Three criteria failed as written. The physicist accepted them on 2026-11-22 (rulings below).**
   - **Resolution widths (amendment 4):** one bin above 3.2 sd in truncfloat (|η| 1.8-2.4, pT ≥ 5 GeV, d0:
     +0.0017 ± 0.0005 µm, z = +3.20) and one in trunc4444 (|η| 1.1-1.8, pT ≥ 5 GeV, z0: −0.0024 ± 0.0007 µm, z = −3.21).
     These are differences of 3e-5 to 7e-5 relative. All four global tests pass (p 0.21-0.75).
   - **Item 3, track quantities, notruncfloat:** 97.75 % of the denominator is within 0.01 σ, against ≥ 99 %. The three
     trunc scenarios pass item 3 completely.
   - The physicist's decisions are in "Decisions needed" below.
4. **The extended strict harness of section 4's track level is dropped** (rulings of 2026-11-22). It was never built.
5. **Two gate rows trigger** (Pilot gate below):
   - the added time per quantization scenario is about 1.6 times the scoping estimate, which calls for a reissued 24-pair estimate;
   - the memory extrapolation for 18 pairs is about 11.8 GB, at the 12 GB line.
6. **The heads now follow CMSSW's arithmetic** (rulings of 2026-11-21).
   - Retraining on the regenerated inputs left every test figure unchanged.
   - On file 5 the final heads' outputs equal the stand-ins' bit for bit.

## Item 1. Closure (AAAA, file 5, 100 events, final heads)

| check | criterion (M) | result |
|---|---|---|
| cluster, in-job (16 integer outputs) | 100 % identical | **PASS**: 7,323,438 clusters per trunc scenario, 0 mismatches |
| track, in-job: accepted-cluster sets | ≥ 99 % identical | **PASS**: 100 % in truncfloat, trunc4744, trunc4444 |
| track, in-job: parameters of those tracks | ≤ 0.01 σ for ≥ 99.9 % | **PASS**: 100 %, 100 %, 99.995 % (one track at 0.014 σ) |
| head, against the Python route | tracks with any head |Δ| > 1e-3 ≤ 2 % | **PASS**: 0.21 %, 0.29 %, 0.22 % |
| head, bit-identical inputs | outputs within 1e-5 | **PASS** (every such track) |
| head implementation (same stored columns) | inputs bit-identical, outputs within 1e-5 × max(1, |v|) | **PASS** in all four quantization scenarios (largest absolute 1.03e-5 on a margin above 1) |
| start radius, C++ against Python | |Δ ln r| ≤ 1e-4 for ≥ 99.9 % | **PASS**: 100 %, largest 2.4e-7 |
| slim aggregates against `trackmva` on the full-tag run | 100 % identical in float32 | **PASS** at 10 and at 100 events |
| planted defects (nine) | every one fails the closures | **PASS** (10 events, stand-in heads; the defects act on the emulation and the refit) |
| head-input check at `closurePrecision` (amendment 5 as rewritten) | inputs the refit does not compute within 1e-6 relative | **PASS**: bit-identical for all tracks. The refit-computed inputs are reported: parameters median 2e-8 relative, largest 4e-5 |
| unit tests | all cases | **PASS**: 12 of 12 (714,297 assertions), refit 6 of 6, k-NN 1 of 1 |
| configuration test and refusals | all checks | **PASS** |
| `notruncfloat` against the stored-precision replay | reported (floor 5.2 %) | 4.3 % of tracks with a head |Δ| > 1e-3; 99.95 % identical clusters |
| extended strict harness (forced arithmetic ≤ 1e-6 σ, near-tie choices, per-path counts) | dropped (ruling of 2026-11-22) | not built |
| d0/z0 68 % widths, scan files 5, 7-10, six cells × two parameters (amendment 4) | global test p ≥ 0.01; no bin above 3.2 sd | **FAIL** truncfloat (one bin z = +3.20; p = 0.21), **PASS** trunc4744 (p = 0.52, largest |z| 1.73), **FAIL** trunc4444 (one bin z = −3.21; p = 0.32); notruncfloat reported (p = 0.75) |
| `README_ptcap` fixed points (pooled prompt d0, z0) | within 1 bootstrap sd (m); unexplained misses beyond 2 sd (M) | **PASS**: all within 1 sd (truncfloat 35.451 / 83.607, trunc4744 37.101 / 115.738, trunc4444 76.570 / 116.525 µm); bridge 0.000 µm |
| head validation information, CMSSW against the Python route, paired by event | not lower on CMSSW by more than 2 sd | **PASS** on the validation events (63 events; every difference ≤ 2e-4 nats). On the test events one entry is at −2.59 sd: trunc4444, displaced, tanL head |

## Item 2. The jet-tagger workflow from the slim sets alone

`eval_refitq/tagger_sp/pilot_cmssw.sh`: the stored track set of each quantization scenario as the track override
(`pilot_override.py`), candidates re-encoded from its tracks with the copied `puppi_dxy_lut_prompt.json` and the z0
word, input set "candidates + track MVA outputs", AAAA, 800 events, three trials each.
- **Build under the read allowlist: PASS.** Strict mode (`pilot_readguard.py`): no read outside the pilot's
  tagger-tier files, the LUT copy, the inventory and outputs, the code and the tools' configuration. Hence no read of
  the parametrization, the replay or the study tier.
- **Training: PASS.** Finite outputs. b against light AUC above 0.6 in every trial: 0.65-0.89 over the twelve trials,
  on 893 test jets. This checks the path only: the heads are in-sample on these events, and no performance number is
  quoted.

## Item 3. Like-for-like inputs (800 events, constituents of labelled jets; all jets in brackets)

The same builder was fed (a) the stored set and (b) the Python replay of the same tracks, paired by (run, lumi, event,
track). Construction checks:
- Side (a) equals the pilot's jet caches bit for bit.
- Both builds have identical jets, constituents and links.
- Every other feature is identical.

There are 18,721 [28,439] constituents with a track in every scenario.

| criterion | notruncfloat | truncfloat | trunc4744 | trunc4444 |
|---|---|---|---|---|
| excluded (different clusters), M above 1 % | 0.059 % (11), pass | 0, pass | 0 [1], pass | 0, pass |
| parameters within 0.01 σ (all four fed jointly), M ≥ 99 % | **97.75 % [98.47 %], FAIL** | 100 %, pass | 100 %, pass | 100 %, pass |
| dxy / z0 codes differing with a boundary between, M above 1 % | 0.027 % / 0.011 %, pass | 0 / 0, pass | 0.005 % / 0, pass | 0 / 0, pass |
| codes differing without a boundary | 0 | 0 | 0 | 0 |
| any of six heads and three start-radius outputs |Δ| > 1e-3, M above 2 % | 7.25 % (heads alone 6.36 %; floor 5.2 %) | 0.44 %, pass | 0.48 %, pass | 0.36 %, pass |
| bit-identical inputs: outputs within 1e-5 | 100 % (19) | 100 % (16) | 100 % (13) | 100 % (10) |

- The notruncfloat parameter failure is in rInv (98.33 %) and d0 (98.41 %); the largest Δ is 0.037 σ.
- Every output difference in the trunc scenarios traces to one refit-computed input that differs at float32 level.

## Item 4. What the slim sets cannot do

As PLAN.md section 5 lists, unchanged by the pilot:
- the per-crossing diagnostics of a quantization scenario: pulls, residuals, χ² increments per surface, window
  multiplicities, projections, choice margins, the two-layer choice, the ranking χ² and the skip price, and the selected
  cluster's quantized values and flagged angle;
- the per-hit truth of the selected clusters;
- the scenario's own cluster-majority match. It can be rebuilt in the study tier only;
- the full-form start-radius head and the displacement heads;
- the per-cluster outputs of a quantization scenario. No tier stores them; the Python recomputes them from the study tier.

## Measured cost (replaces the scoping estimates)

- **Time.** Per extra quantization scenario, one detector scenario, prompt: about 0.14 s/event of module time (refit
  0.10-0.11, heads 0.03, track table 0.008; framework summary at 4 threads). The emulator adds 0.07 s once, with its
  TEST-ONLY tables; the canonical notruncfloat heads add 0.03 s. The added modules are 9 % of module time.
- **Production jobs.** Both tiers in one job, 100 events, 4 threads: 310-412 s wall, peak RSS 8.06-8.59 GB. Without the
  tag, 10 events at 4 threads: 7.75 GB.
- **Storage.** 38.5 kB/event per slim set in either tier; the canonical heads 4.1 kB/event; the tagger tier 487.5
  kB/event in all.

## Pilot gate

| row | measured | consequence |
|---|---|---|
| a consumer needs something no slim set holds | the tagger path needed nothing more | none |
| head-level closure fails materially | passes | heads reused |
| near-boundary shares | void since 2026-11-21 | none |
| AAAA peak RSS at 4 threads, three extra pairs, extrapolated to 18 pairs | +0.12 GB per pair on the measured 9.6 GB seven-scenario job gives about 11.8 GB | at the 12 GB line: measure in package 13 before the grid request; 3 threads in reserve |
| s/event per extra pair outside ±30 % of the scoping estimate | about 0.14 s against about 0.085 s (×1.6) | the 24-pair estimate is reissued before package 13. The measurement is at 4 threads (module real time); the scoping's was at 1 thread |
| any material failure of sections 4 or 5 | three as written: the width bins of truncfloat and trunc4444; item 3's track share for notruncfloat | accepted by the rulings of 2026-11-22: the gate is passed, with the deviations documented |

## Rulings of 2026-11-22 (the gate decisions)

1. **The two width bins above 3.2 sd: accepted as-is, a documented minor deviation.** truncfloat d0, 26.490 against
   26.488 µm, z = +3.20. trunc4444 z0, 84.829 against 84.832 µm, z = −3.21.
2. **notruncfloat in item 3: reported, not gated.** 97.75 % within 0.01 σ, against 99 %. It serves only to estimate
   the difference between ideal and realistic truncation effects.
3. **Head validation information: the validation events stay the gate (PASS).**
   - On the test events, 1 of 42 entries examined is below −2 sd: trunc4444, displaced, tanL, −2.59 sd. About 1 is
     expected by chance.
   - On all events, 1 of 42 is below −2 sd: trunc4744, displaced, the regression-head sum, −2.36 sd.
4. **The extended strict harness: dropped.** It is no longer an open item.
5. **Known open difference, not gated.** CMSSW's χ² totals sum the unrounded per-cluster values. The Python replay
   rounds each to 12 bits, then sums, and matches bit for bit on only 0.2-1.0 % of tracks. The Python is to move to
   "sum, then round" when the track MVA input list is revised. `heads.py` is unchanged until then.

## Before rollout

1. **Reissue the time estimate.** Measured: about 0.14 s/event per extra quantization scenario (one detector scenario,
   prompt), module time at 4 threads. Planned: 0.085 s.
2. **Measure memory for the full number of track sets.** Extrapolated: about 11.8 GB for 18 extra pairs, against the
   12 GB line. Measured with three extra pairs: 8.1-8.6 GB at 4 threads.
3. **Wait for the track MVA input revision.** Then retrain the heads; this includes the "sum, then round" totals.
4. **Get the physicist's word to start packages 9-14.**

## Where things are

- **CMSSW** (development area `~/smartpixels/cmssw/work/quant_dev/CMSSW_20_1_0_pre1`, branch `smartpixels-phase3-quant`):
  local commit `be2559729a8`. The shared tip moved to `2641ffeb006`, which is picked up at the package 9 merge.
- **Python** (`ngtagger-train-spixbits`, branch `spixbits`): local commits:
  - mine: `4d14b42`, `46886ae`, `683bb2e`, `5cc7bd7`, `6f493d5`, `cd9360c`, `ba43b97`, `f1bdcda`;
  - the coordinator's `heads.py` commit `33fe822`;
  - the subagents' `ae9c55e`, `9a1b999`, `ae0d783`.
- **Models:** `/Volumes/WDMac/smartpixels_scratch/quant_pilot/heads_cmsswdef/` (`MANIFEST.json` md5
  `65b88ec36a84faaf98bd07fac60c0588`).
- **Unit references:** `quant_pilot/cmssw_q_export_v2/unit_reference_q`.
- **Production:** `quant_pilot/production/prod_fNN/`. Tagger runs: `quant_pilot/tagger/<scenario>/`. Checks:
  `quant_pilot/closure100_final/` and `quant_pilot/checks100_final/`.
- **Items 2 and 3:** `quant_pilot/resolution/resolution_check_AAAA.json` (spixbits `133298a`),
  `quant_pilot/like_for_like/like_for_like.json` (spixbits `aa386ab`), the Python route `quant_pilot/route_arrays/` (`3670aba`).
- **Development tools:** `~/smartpixels/cmssw/work/quant_dev/` (`quant_streamlined.py`, `production_chain.sh`,
  `move_verified.sh`, `lane_gap.sh`). Removals with checksums: `quant_dev/logs/removals.log`.
