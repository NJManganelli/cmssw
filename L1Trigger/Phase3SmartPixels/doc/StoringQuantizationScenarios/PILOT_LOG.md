# Pilot log: storing the four quantization scenarios simultaneously in the CMSSW SmartPixels nano (AAAA, prompt)

Kept per package, conclusions first. Times are CST from the machine clock. Plan: `PLAN.md` (its "Round 2 amendments"
and "Decision of 2026-11-21" sections take precedence). The angles are placeholders and the cluster network is a
stand-in: nothing here is a design conclusion about the sensor.

## Status

| step | state | material failure | lane used |
|---|---|---|---|
| precision floor (amendment 2) | done 09:45 | none | 7.2 min (3 jobs) |
| 1 payload export | done 10:05 | none | about 2 min (7 short jobs, most failing fast on my bugs) |
| 2 development area | done 10:58: baseline identical | none | setup 2.6 min, build 7 jobs about 30 min, baselines 4.9 + 3.8 min |
| 3-5 | 10-event smoke both tiers PASS; in-job cluster closure 100 % identical; in-job track and head closure PASS (trunc); unit tests 10 of 12 (2 wait for the blocked `heads.py` change) | none | builds and smokes 0.4 h |
| shared branch moves | `2641ffeb006` (refit tables with the AAII/IAAI skip-price entries as a second, non-default set; Python/data) on top of `d98c824dfbb`: picked up at the package 9 merge | | |
| 6 head-input check (amendment 5) | criterion rewritten by the physicist (16:50): PASS (the inputs the refit does not compute bit-identical for 100 % of tracks; the refit-computed ones reported) | no | 2 min |
| 6 heads conversion | AAAA prompt converted and checked 10:40 (head-input check pending, with package 8) | none (see the criterion reading below) | none (143 MB, outside the lane) |
| 7 start-radius head | Python half done (subagent, `ae9c55e`); C++ evaluator built | none | 1.9 min |
| heads regeneration (ruling of 11:15) | DONE 18:07: inputs regenerated with the CMSSW definitions, AAAA heads and start-radius heads retrained and exported (`heads_cmsswdef`); test figures unchanged | none | 22 min |
| 8 | DONE; gate PASSED by the rulings of 2026-11-22 (two width bins accepted as minor; item 3 notruncfloat reported; the strict harness dropped) | accepted | production 48 min, tagger 5 min, checks 31 min |

## Precision floor (Round 2 amendment 2), done 2026-11-21 09:45

- **Result** (`floor/README.md`): share of prompt tracks with any head |Δ| > 1e-3 under a stored-precision redraw,
  AAAA file 5, 18,884 tracks: `notruncfloat` 5.2 %, `truncfloat` 5.7 %, `trunc4744` 0.37 %, `trunc4444` 0.10 %.
- **Decision recorded in PLAN.md** (section 10 question 2, sections 2.2, 4 and 9, the pilot-gate table, and the new
  section "Decision of 2026-11-21"): every emulator input at stored precision. For the three trunc scenarios the floor
  is zero (material above 2 %); for `notruncfloat` the measured 5.2 % applies, reported only.
- **Finding:** the replay's visit-slot width is 8 on AAAA, so numpy summed the χ² totals (head inputs 25-27)
  pairwise. *Physicist's ruling (11:15):* no C++ imitation; the Python sums left to right like CMSSW, and the heads are
  retrained (PLAN.md, "Rulings of 2026-11-21").
- **Choices:** the floor was measured on file 5 (the pilot's closure file) with two draws; heads applied as margins
  (the clean probability share is also recorded, 0.3-0.4 % for the float scenarios).
- **Code:** `ngtagger-train-spixbits` commit `eb0879a` (`eval_refitq/spixbits/precision_floor.py`), local only.
- **Resources:** lane 7.2 min (jobs `…153135Z-sp-floor-dev10`, `…153410Z-sp-floor-dev10b`, `…153605Z-sp-precision-floor-f05`),
  peak 2.69 GB. Internal disk 26 GB free at 09:45.

## Package 1: payload export, done 2026-11-21 10:05

- **Result:** `ngtagger-train-spixbits/eval_refitq/spixbits/export_cmssw_q.py` (commits `9be092d` ... `b51a9e8`) writes
  `smartpixels_outputs/v1/` (network library 10.4 MB as two TTrees, `emulator.json`, `module_links.json`,
  `link_tables.json`, `sizeblind_R_v3.json`, `arms.json`, `manifest.json` with sha256 and md5) and the unit references
  (`unit_reference_q.json`, `unit_reference_q.root`). Staging: `~/smartpixels/scratch_local/spixbits/cmssw_q_export/`.
- **Verified (material: a value that differs): PASS.** A reader of the exported library reproduces all 100,000 draws of
  `emulate.Network.draw` (row and residual values, 100 %); the copied link tables give identical `LinkLookup`
  results; the per-module table reproduces `emulate.Links` on every module and the cluster table's disc ring on
  468,448 disc clusters (100 %); numpy's float32 summation rule reproduces the replay's χ² totals on replay tracks of
  every scenario (100 %).
- **Choices:** the module table also carries ring, facing and the sub-area half-sizes, so the emulator takes all of them
  from the payload (amendment 3) and checks them against the job's geometry at the first event, instead of a separate
  cmsRun test. The library is stored without the npz row index (a draw is reported by its draw-order position; the unit
  reference has both), to keep it at the planned size. md5 beside sha256 in the manifest: the CMSSW loader checks md5,
  as the refit payload's loader does.
- **Open item for the gate:** the large unit reference (8.7 MB ROOT) is not committed to CMSSW; the unit test reads it
  from `SMARTPIXELS_Q_UNITREF` and fails without it. Alternatives: commit it (+8.7 MB), or regenerate it on demand.

## Package 2: separate development area, done 2026-11-21 10:58

- **Verified (material: any difference in the baseline): PASS.** The development area reproduces the shared area's
  10-event AAAA one-scenario job exactly: every column of every table equal, paired by (run, lumi, event): study tier
  1,194 columns, tagger tier 1,104, nanoMetadata strings equal (`compare_nano.py`; results
  `~/smartpixels/cmssw/work/quant_dev/logs/baseline_compare_{study,tagger}.json`). This is the first "old build"
  reference (`/work/quant_dev/out/base_{shared,dev}/`).
- **Minor:** build about 30 min of lane in 7 jobs (fast: the compiler cache had the shared area's objects); disk 1.0 GB.

- **Branch:** `smartpixels-phase3-quant` made from the shared branch `smartpixels-phase3-tier2refit` at **`d98c824dfbb`**
  (fetched from the shared area's local repository; it includes `277170fba39` and `4be4dce9059`, both Python only).
  The shared area's libraries correspond to `f6ab136a152` for C++ (the coordinator's note). Uncommitted in the shared
  tree at the time: `doc/RefitStudyProgram.md` (another agent's), not taken.
- **Area:** `~/smartpixels/cmssw/work/quant_dev/CMSSW_20_1_0_pre1` (`/work/quant_dev/...`), entered only through
  `/work/quant_dev_env.sh`, which refuses unless `CMSSW_BASE` is the development area. Setup in one lane job
  (`git cms-init`, fetch, branch, `git cms-addpkg` of the shared area's 40 packages, the untracked data file copied).
  Source trees identical to the shared one except that uncommitted document. Built in 7 lane jobs; the libraries are the
  shared area's except the other agent's untracked `SmartPixelsStudies/TruthDump`. Size: src 144 MB, tmp 823 MB, lib
  55 MB.
- **Baseline configurations:** made with `makeStreamlinedNano.make_config` (the one-scenario recipe) for AAAA, study and
  tagger tier, TTbar file 5, 10 events, 1 thread; the two areas' configurations differ only in the file-name comment.
  Shared-area run: study 196 s, tagger 96 s, peak RSS 4.7 GB each.

## Package 6: heads conversion (AAAA prompt), conversion done 2026-11-21 10:40

- **Result:** `eval_refitq/tagger_sp/export_heads_q.py` (commit `1107822`, a new file; `export_heads.py` not edited):
  48 conifer JSON files in `~/smartpixels/cmssw/work/quant_dev/heads/SmartPixels/prompt/AAAA/<scenario>/<window>/<head>.json`
  and `MANIFEST.json` (sha256, md5, input definition "replay", training record, source npz).
- **Checks:** JSON read back equals the npz models' margins on all 18,884 tracks of scan file 5 (Δ = 0, all four
  scenarios); 38 features; no split on input 28.
- **Criterion reading (a choice to see):** "conifer against the booster |Δ margin| ≤ 1e-5" (material). The training
  record has 1.05e-5, 1.08e-5, 0.94e-5 and 1.22e-5 (absolute); my float32 emulation of conifer against the double sum
  gives 0.9-1.03e-5 absolute and at most 1.3e-6 in section 4's form 1e-5 × max(1, |margin|). The margins are about 7
  in size, and a float32 sum of 100 leaf values rounds at about 1e-5. I read the criterion in section 4's relative form
  (pass). The absolute reading fails 3 of 4 sets by up to 22 %; the conversion itself is exact.

## Packages 3-5: emulator, engine settings, producer plumbing (in progress)

- **Code (development tree, uncommitted until the gate review):** `SmartPixelsRecHit.h` (range flags and "not sent" in
  spare bits of the existing flag byte; `setSaturation` keeps the other bits; dictionary checksum unchanged, verified by
  the build), `SmartPixelsNanoPrecision.h` (the stored widths, adopted by the cluster table: same values),
  `SmartPixelsOutputEmulator.{h,cc}` (core) and `plugins/SmartPixelsOutputEmulator.cc` (one global module, three rec-hit
  collections, the range-group vector, TEST-ONLY integer tables), `SmartPixelsRefitV3.{h,cc}` (size-blind errors,
  link-table angle errors with the quantization variance, step²/12 on the measurement and the window, the one-sided cost
  in ranking, scores and skip-price comparison, flagged angles never update), `L1SmartPixelsTrackProducer.cc` (truth tag,
  range groups, unsent clusters skipped with the index kept, range flags in the sidecar), `SmartPixelsRefitSidecar.h`
  (HitInfo 7→8 re-pinned), the slim refit tables, the heads producer (input definitions "stored" / "hitsum", allowlist
  guard on truth-titled columns, model manifest md5 and definition checks, the start-radius evaluator), the flavour tags
  `@SPQuantTrackSetsSlim` / `@SPQuantTrackSetsFull` with the `smartPixelsNanoParams` keys `quantCollections`,
  `quantHeadsDir`, `quantHeadsFlat`, `headsAbsent`, `quantTestOutputs`, `quantStartRadius`, and
  `test/testQuantScenariosConfig.py`, `test/testSmartPixelsOutputEmulator.cpp`.
- **Configuration tests: PASS** (both tag orders give identical variant producers that differ from the canonical one
  only in the declared keys; a later `smartPixelsNanoParams` setting reaches them; every new table label ends in
  `Table`; the tier with the tag holds every table of the tier without it; no truth input to the slim sets; refusals
  of an unknown scenario, angleSource payload, the full-precision cluster table, two forms, a malformed `headsAbsent`,
  and a set without heads).
- **Unit tests (first run, before the reference regeneration):** 7 of 12 cases pass (hash and uniforms bit-identical;
  the cap; z-side range groups; the 2^N+1 grid values; link lookups; pT within 1e-12; emulator settings against the
  shipped `arms.json`); the failures were a test-reader type bug (int8 branches) and the near-zero position tolerance,
  both fixed, and the two cases that depend on the blocked `heads.py` change (rounding, χ² totals).
- **Choices to see:**
  - The TEST-ONLY per-cluster integer tables (`L1TSmartPixelsClusterOut<scenario>`, cluster-table order, with
    detId/idxInDet) come from the emulator itself, not from new columns of the cluster-table producer; that producer
    only adopts the stored-width constants (its separate truth tag and scope check of the plan are then not needed).
  - The engine settings per scenario are derived in C++ from the payload's copy of the registry entry; the
    configuration passes only `quantScenario`, `quantPayloadManifest`, `rangeGroupInputTag` (plus the rec-hit tag and the
    dump path): fewer declared keys than the plan's "the scenario's engine settings".
  - The output payload is not in the source tree (ruling 3): external data area under
    `$CMSSW_BASE/external/el9_aarch64_gcc13/data/...`, same FileInPath name.
  - The coexist helpers' per-collection switch (package 5's file list) is not added: the tags build their tables
    directly, so the helpers are not used by this feature.
  - The strict harness (`refitV3NanoClosure`) is not extended yet; under "every emulator input at stored precision"
    the in-job closure compares the same inputs, and is run first.

### Package 5 results (12:05 CST)

- **Conclusion:** on 10 events of AAAA file 5 every check that does not depend on the blocked `heads.py` change passes.
- **Bug found and fixed (material until fixed):** after a later `smartPixelsNanoParams(quantCollections=['prompt'])`
  the heads modules were defined but not scheduled (no `head_*` columns in either tier). Cause: deleting the extended
  set's modules, which sit in the named task `p3L1SmartPixelsQuantTask`, makes the framework replace that task inside
  the nano task by an anonymous copy, so later additions to the named task never run. Fix: take a module out of the
  named task before deleting it. The configuration test gained "every module the tag adds is scheduled"; it fails
  without the fix (checked) and passes with it.
- **Smoke (10 events, 1 thread, development area):** study 128-138 s, tagger 113-117 s wall, peak RSS 4.9 GB each.
  `check_slim_nano.py`: both tiers PASS (the three slim sets present, the OT track count per event, `l1TrackIdx`
  equal to the canonical set's, exactly the listed columns, no truth-titled column, track-to-cluster links, no
  per-hit table, the canonical set carries the `notruncfloat` heads, every canonical column identical to the package 2
  baseline).
- **In-job cluster closure (M):** 749,210 clusters per scenario, all 16 integer outputs identical for 100 % in
  `truncfloat`, `trunc4744` and `trunc4444`.
- **In-job track and head closure** (heads: the replay-definition models under a TEST-ONLY manifest, until the
  regeneration): trunc scenarios 100 % identical accepted-cluster sets, 100 % within 0.01 σ (largest 6.4e-4 σ), share
  of tracks with any head |Δ| > 1e-3: 0.10 % (`truncfloat`), 0.21 % (`trunc4744`), 0.05 % (`trunc4444`), all under the
  2 % criterion. Head inputs are bit-identical for 0.05 % of tracks only (the engine arithmetic moves inputs 14-18,
  29-31 and with them 25-27 and 33-38 in the last bits); outputs of the bit-identical tracks within 1e-5.
  `notruncfloat` against the stored-precision replay (reported): 99.9 % identical clusters, 99.6 % within 0.01 σ,
  4.1 % of tracks with a head |Δ| > 1e-3 (floor 5.2 %).
- **Unit tests:** 10 of 12 cases pass (691,455 assertions). The two failing cases are the rounding of
  `heads.round_mantissa` against NanoAOD's (carry into the exponent, e.g. 1.9071158e-6 stored as 1.9073486e-6) and the
  hitsum totals built from it: both wait for the `heads.py` change the permission system refused.
- **Choice to see:** the TEST-ONLY cluster tables are named with the scenario suffix (`L1TSmartPixelsClusterOutTrunc4744`)
  like every other table of a scenario.

### Head-level checks, 10 events (12:30 CST)

- **Implementation (M): PASS** in all four scenarios: the Python feature builder on CMSSW's stored columns gives the
  written inputs bit for bit for 100 % of tracks; outputs within 1e-5 (largest 9.0e-6, close to the line: conifer
  accumulates in float, `heads.Heads` in double).
- **Start radius, C++ against Python on the same inputs (M): PASS**, largest |Δ ln r| 2.3e-7.
- **Planted defects (M): PASS**: all nine make the closures fail with a FAIL verdict (seven cluster-level, two
  track-level).
- **Slim aggregates:** 9 of 10 columns identical; `spixHitChi2PosPerHit` differed at the last bit for 0.5-0.8 % of
  tracks because the check fed float32 hits while `trackmva.tracks_from_batch` reads float64. The check is fixed; the
  rerun is pending.
- **Package 6 head-input check (amendment 5): FAILED as written (material).** `notruncfloat` at `closurePrecision`:
  100 % identical clusters, 100 % within 0.01 σ (largest 4.6e-4 σ), heads |Δ| > 1e-3 for 0.16 % of tracks; but only
  0.16 % of tracks have every input within 1e-6 relative. Inputs 1-13 and 19-24 are identical; the refit-derived ones
  move: parameters by a median 2e-8 relative (largest 4e-5), and differences of near-equal numbers amplify it (input
  17 |ΔtanL|: median 5e-6 relative, largest 5e-2; input 29: median 6e-5). Diagnosis: the in-job replay does not read
  bit-identical inputs (float32 module frames of `study.geometry()`); the implementation check shows the CMSSW features
  are right. Options put to the physicist: (a) 1e-6 relative for the inputs not computed by the refit, the
  refit-derived ones covered by the track criterion and the head share; (b) the input check through the extended strict
  harness; (c) CMSSW's double frames in the Python. The criterion stays failed until the physicist decides.
- **Coordinator (12:36):** hold the 800-event production until the heads are regenerated; run timing and the 100-event
  file-5 closures meanwhile; the TEST-ONLY cluster tables go to the study tier of a TEST job only (done: the keep is
  added only without `@SPTaggerTier`, and the combined job's tagger output drops them; configuration test check added,
  fails without the change).
- **Lane slip:** job `quant-headinput-save` was requested 71 s after my previous job ended (rule: 3 minutes); it queued
  behind another agent already holding the lane.
- **Two tiers in one job: possible (corrected 13:55; my first reading was wrong).** `makeStreamlinedNano.py`'s merge keeps
  one `nanoMetadata` and drops, per output, the strings its configuration lacks (`smartPixelsTier` is the tagger
  tier's only own string); my `make_combined.py` cloned the metadata module instead, which NanoAODOutputModule refuses.
  The quantization tag adds no tier-dependent string. Using the merge for the pilot needs a development wrapper (the
  tool cannot take the tag, and its producer count refuses the three variant producers); see the next entry.
- **Second lane slip, withdrawn:** a timing request at 18:38:21Z came 63 s after my previous job; I withdrew it while it
  waited (another agent held the lane) and requested again after the gap. Requests now go through
  `quant_dev/lane_gap.sh`, which waits until 185 s after my last finished job.

### Timing and memory, 10 events of file 5 (12:58 CST)

Separate study and tagger jobs, production form (no TEST-ONLY outputs; test heads with the start radius), with and
without `@SPQuantTrackSetsSlim` (prompt: three slim sets, the emulator, four heads tables). Loop time: first to last
"Begin processing" stamp over nine intervals (with 4 threads, the throughput).

| job | threads | wall | loop s/event | peak RSS |
|---|---|---|---|---|
| study, without | 1 | 116 s | 8.36 | 4.64 GB |
| study, with | 1 | 110 s | 8.09 | 4.74 GB |
| tagger, without | 1 | 108 s | 7.84 | 4.60 GB |
| tagger, with | 1 | 96 s | 6.42 | 4.70 GB |
| study, without | 4 | 56 s | 3.04 | 7.75 GB |
| study, with | 4 | 56 s | 2.14 | 8.12 GB |
| tagger, without | 4 | 45 s | 1.85 | 7.69 GB |
| tagger, with | 4 | 52 s | 2.04 | 7.93 GB |

- The extra time of the three slim sets is below the event-to-event spread of 10 events (pile-up 200); the 100-event
  file-5 runs carry the framework's per-module time summary (`wantSummary`) for the per-pair figure.
- Memory: +0.10 GB at 1 thread, +0.24-0.37 GB at 4 threads. The pilot-gate row: 8.1 GB with three extra pairs at 4
  threads; 18 pairs at +0.12 GB per pair would reach about 10 GB, under the 12 GB line (to be checked on 100 events).

### File 5 at 100 events, 4 threads (13:40 CST)

- **Cluster closure (M): PASS**, 7,323,438 clusters per trunc scenario, all 16 integer outputs identical.
- **Track and head closure, trunc scenarios (M): PASS.** 18,884 tracks; identical accepted-cluster sets 100 %; within
  0.01 σ: 100 %, 100 %, 99.995 % (`trunc4444`: one track at 0.014 σ); heads |Δ| > 1e-3: 0.21 %, 0.29 %, 0.22 %.
  `notruncfloat` against the stored-precision replay (reported): 99.95 % identical clusters, 99.63 % within 0.01 σ
  (largest 1.6 σ), heads 4.3 % (floor 5.2 %).
- **Head implementation (M): PASS** in all four: inputs bit-identical 100 %, outputs within 1e-5 × max(1, |value|)
  (largest absolute 1.03e-5 on a margin above 1).
- **Start radius parity (M): PASS**, largest |Δ ln r| 2.4e-7.
- **Slim aggregates (M): PASS**, 100 % identical in float32 at 10 and at 100 events (after the check's two fixes: float64
  hit columns as `trackmva` reads them, events paired by ID since 4-thread jobs write them in different orders).
- **Per-module time** (framework summary, 4 threads, real s/event): each trunc variant refit 0.10-0.11, each heads table
  0.03, each slim track table 0.008, the emulator (with its TEST-ONLY tables) 0.068; the added modules 0.52 s of the
  5.77 s summed over modules (9 %). Peak RSS 8.5 GB (TEST job), 8.5 GB (full tag).

### Both tiers from one job (14:50 CST)

- **Conclusion: PASS.** `quant_dev/quant_streamlined.py` (development wrapper, no edit to the shared tool) builds the two
  tier configurations with the tag, dumps each through `makeStreamlinedNano.dump_one` with the producer pattern
  restricted to the two canonical producers, and merges them with `makeStreamlinedNano.merge`. The merge's own checks
  pass (every shared module identical across the tiers; the tiers differ only in output and `nanoMetadata`). On 10
  events, 4 threads, its study and tagger files equal the two separate jobs' files in every one of 1,470 and 1,380
  branches and in every file string (`compare_nano.py`, paired by event ID). Wall 72 s against 56 s + 52 s; peak RSS
  8.1 GB.
- The production uses one merged job per file. For package 13, `makeStreamlinedNano.py` itself needs two changes:
  a way to pass the tag and its settings, and a producer count that ignores the variant producers while keeping them
  dependent (cloned per detector scenario).

### Package 8: the pilot tagger driver (written 14:10 CST; development test pending)

- `eval_refitq/tagger_sp/pilot_override.py`: the track override that reads one quantization scenario's stored set
  (`L1TSmartPixelsTrack<Q>`; `notruncfloat`: the canonical table) row for row: track parameters, fit quality and
  resolution, the six heads, the reduced start-radius head (`head_start*` as the `trackstartr` inputs); candidates
  re-encoded from the scenario's tracks (the copied `puppi_dxy_lut_prompt.json`, the z0 word). It refuses a
  truth-titled column, other track counts and a different `l1TrackIdx`.
- `common.py`: `TAGGER_SP_CMSSW_SET` selects it (slim tier, prompt collection, no `TAGGER_SP_QUANT`) and restricts the
  jet caches to the fourth set's groups (`baseline`, `trackheads`, `trackstartr`). `build.py`: the override, and a cache
  fingerprint without any off-line model (none is read).
- `pilot_readguard.py`: the read allowlist (the lane guard sees imports only): an audit hook refuses any file read
  outside the pilot folder, the tagger-tier files, the frozen copy, the Python environment and system locations; every
  read outside is logged (`reads_outside.log`).
- `pilot_cmssw.sh PHASE SCENARIO`: freeze (the slim tier's inventory machinery on links to the pilot's files, AAAA only),
  build, train (`candmva`, three trials), auc (finite outputs, b against light AUC > 0.6 per trial). Own output folder per
  scenario; no earlier predictions linked; `TAGGER_SP_PARAM_DIR` points at a folder holding only the LUT copy, so a
  parametrization read cannot succeed.

### Driver development test, and the state at 14:52 CST

- **Driver path: works.** On the one 100-event file 5 (both tiers from one merged job, test heads; 322 s, 8.5 GB), for
  `notruncfloat` and `trunc4744`: freeze (1 usable file, 100 events), build (675 labelled jets of 1,530), train (one
  trial), AUC step (path only, tiny sample). Reads outside the allowlist in report mode: none of the parametrization,
  the replay or the study tier; only package metadata, `~/.keras`, `~/.matplotlib`, `~/.config/mlflow` and the
  timezone database, now allowed explicitly; production runs strict.
- **Outputs copied and verified:** `quant_dev/out` (3.8 GB) copied to
  `/Volumes/WDMac/smartpixels_scratch/quant_pilot/dev_out/`, checksum comparison 0 differences; the local copies stay until
  the physicist's word. Internal disk 16 GB free (coordinator: no new cmsRun output beyond a 10-event test on it, stop at
  13 GB).
- **Commits (local):** CMSSW `be2559729a8` on `smartpixels-phase3-quant` (25 files, 2,639 insertions; the untracked
  Tracklet data JSON of the package-2 setup, 1.3 MB, as in the shared area, is not committed; the only file above 100 kB
  is the pre-existing `L1SmartPixelsTrackProducer.cc`, 173 kB); spixbits `4d14b42`, `46886ae`, `683bb2e`, `5cc7bd7`,
  `6f493d5`, `cd9360c`.
- **Blocked on the physicist:** (1) the `heads.round_mantissa` change the permission system refused (then: regenerate,
  retrain the AAAA heads and start-radius heads, re-export, rerun the unit references); (2) the amendment-5 head-input
  criterion (stays FAILED); (3) the disk question (move outputs to WDMac and remove the local copies).
- **Resume points, in order, once answered:** rebuild the dev area once (the new files were clang-formatted after the last
  build; no code change); new heads directory into `quant_streamlined.py --extra-custom`; check `df`; one merged job per
  file (1-3, 5, 7-10; 100 events, 4 threads) with outputs moved to WDMac after each; the 100-event closures and checks on
  file 5 rerun with the final heads; `pilot_cmssw.sh all <scenario>` for the four scenarios (three trials, strict read
  guard); PILOT.md; stop at the gate.

### Removals under the physicist's disk ruling (17:00 CST)

Ruling: "it can remove anything moved to WDMac for smartpixels". `quant_dev/move_verified.sh` copies, compares sha256 of
every file on both sides and removes only the matching internal copies, in one run. Removed: 29 files, 3.92 GB, from
`~/smartpixels/cmssw/work/quant_dev/out/`; copies in `/Volumes/WDMac/smartpixels_scratch/quant_pilot/dev_out/` (same relative paths).

| file | bytes | sha256 |
|---|---|---|
| `tslim_t4_dev/tslim_t4_study_AAAA.root` | 89813929 | `9358c1011e53e9490534cff9931e43b294c03af2dec22b1899dddb598a93d90a` |
| `tslim_t4_dev/tslim_t4_tagger_AAAA.root` | 5996527 | `f61e112d30036d66df645b019413600edec468e7e11cbeaf95be17eb2adff3bf` |
| `tbase_t4_dev/tbase_t4_study_AAAA.root` | 88499752 | `616689597f69600773a2afa6f03fcb1ae32ec3775d07196c032bfab8dda2f3a9` |
| `tbase_t4_dev/tbase_t4_tagger_AAAA.root` | 4682685 | `b27074aab5205c0bb36c2844bcaea103b7e7586f25e0db0177ed22b73911dde8` |
| `full100_dev/full100_study_AAAA.root` | 901165478 | `e6fa784b8cf28e04151cbdd2cbfb8f36a88e62d6fd82495ead36e458556b8f30` |
| `tslim_t1_dev/tslim_t1_study_AAAA.root` | 89813714 | `a082adf06eb48ec28030a182cb2bae9e0d08e8e0ead31b47687f5c699f6cf8fb` |
| `tslim_t1_dev/tslim_t1_tagger_AAAA.root` | 5996826 | `b751a10222f11190f67fd92053150bc7b4793b8e3f29212256b92262f1e9e803` |
| `tbase_t1_dev/tbase_t1_study_AAAA.root` | 88498837 | `ca57f9a31efbd760a899706470fa2a16895d9581b41dce103c5fa3c52438d21b` |
| `tbase_t1_dev/tbase_t1_tagger_AAAA.root` | 4682274 | `f9e5d52172211447176a2fd3bc07336cce04e3699816858e7719134489a1d169` |
| `full10_dev/full10_study_AAAA.root` | 92641723 | `a2e953673990c4bb9b4530725c065d04624c06f395fd0667683882299d1373d7` |
| `slim10_dev/slim10_tagger_AAAA.root` | 20420284 | `e53ce108e981a2a028484f719ce90debeaebb8e958b7dbc1d78c0a74c328f86c` |
| `slim10_dev/check_slim_study.json` | 1823 | `12a3d56067f8594bce938b79370e05bfd462d66fdbbd6009c09147da838f170e` |
| `slim10_dev/check_slim_tagger.json` | 1823 | `12a3d56067f8594bce938b79370e05bfd462d66fdbbd6009c09147da838f170e` |
| `slim10_dev/slim10_study_AAAA.root` | 104236686 | `0fb33da9567d24070d3e6441650046120964aaaee2e9f1516025ec300b1ccd0a` |
| `mslim_t4_dev/compare_study.json` | 465 | `f3b0bf83495937dc340d1a60769b41797f87c26bc0d0433134afa3f3b5a1fcba` |
| `mslim_t4_dev/compare_tagger.json` | 467 | `0e91c1262eb2d1538e8373e6bd6a43bf7d13d0b41a76445b4b0999170da4ac0e` |
| `mslim_t4_dev/mslim_t4_study_AAAA.root` | 89814042 | `bcacd24468ff3c9fc38356c1542ff29c84b8c3fe7f449e4ae1a8c87c8d5f45c2` |
| `mslim_t4_dev/mslim_t4_tagger_AAAA.root` | 5997305 | `e318297877f8a7ab3e4daff12d679f550cb4bac7b894844ac02afa53e2c01d1a` |
| `pilot5dev_dev/pilot5dev_study_AAAA.root` | 873943978 | `5b0fb2ee11284e62d399801d1e53b9c658590b937be9d5e9e2c00c39db322992` |
| `pilot5dev_dev/pilot5dev_tagger_AAAA.root` | 50652966 | `82638d5938378c739b095ba5ab6b9d3a28ede0a6e32aa0ab6a57de421c8094bb` |
| `timing/base_t1_tagger.root` | 547 | `97b97b0631e6e885354cd8294273960e2119d8a61f5c282f50c53c4fb097ed55` |
| `timing/base_t1_study.root` | 543 | `bb3a0fa5821d6feedf4140ad1e5617c7f2134d5ec55302382fa0aa7af31de9a0` |
| `base_dev/base_study_AAAA.root` | 88498511 | `283f9b25e9164bbfac7aace095068e60542789121c5fe0c944dab7f1ffd66993` |
| `base_dev/base_tagger_AAAA.root` | 4682783 | `8d07b6e01c952d34fbe3451cafe973b111880b53a205befbe9bb4b73ad98fffc` |
| `headcheck10_dev/headcheck10_study_AAAA.root` | 97934596 | `1b6730a6f3b536dd42cf347b3d80ee2d155619f8b36485fbfa5930d64c0ac817` |
| `base_shared/base_study_AAAA.root` | 88498545 | `5e02a037130038f16a6c4ffb49c52f2bc4c117de4ed2b41ad3276bab7991a001` |
| `base_shared/base_tagger_AAAA.root` | 4682783 | `34563ef9b3ef5febf8bac47d540b020d63d0208bbf1f41eb45575b04942afb98` |
| `slim10sr_dev/slim10sr_study_AAAA.root` | 104236671 | `7d19c39a68ced20ceb0b715d4529c699c2530ae5d5e7421ab35c58a2c4a5b39d` |
| `test100_dev/test100_study_AAAA.root` | 1014789660 | `57ab9ce3939274793cbf686436ce181e09118375bbf2291a4ad3a9c5ea12ec60` |

### After the rulings of 16:50 CST

- **`heads.round_mantissa` (spixbits `33fe822`, committed by the coordinator) against the release's
  `libminifloat.h`:** bit for bit on 50,836 finite values at each of 10, 12 and 16 mantissa bits (random bit patterns,
  normal values, every exponent class, 82-403 saturating cases with the kept mantissa at 2^bits - 2 or above, exact
  values, 15,451 negatives); NaN stays NaN, infinities equal. `quant_dev/minifloat_check/`.
- **Unit references regenerated** (`export_cmssw_q.py export` and `verify`, to
  `/Volumes/WDMac/smartpixels_scratch/quant_pilot/cmssw_q_export_v2/`; the payload is unchanged: every file identical by
  sha256 except `network_library.root`, whose trees are identical entry for entry, only its ROOT metadata differs).
  **Unit tests: all 12 cases pass** (714,297 assertions), and the refit (6 cases) and k-NN (1 case) tests.
- **Head-input check, rewritten criterion (Rulings item 4; `cmssw_inject_closure.py --input-check`, spixbits
  `ba43b97`): PASS** on the 10-event `closurePrecision` file: the inputs the refit does not compute (1-13, 19-24, 28,
  32, 35) bit-identical for all 1,928 tracks; the refit-computed inputs reported (median relative differences 2e-8 to
  6e-5, above).

### Heads on the CMSSW definitions (subagent, 17:00-18:07 CST; spixbits `9a1b999`, `ae0d783`)

- **Conclusion:** the retrained per-quantization-scenario heads and start-radius heads give exactly the test figures of
  the previous ones (Δ test information 0.0 for all 6 heads × 2 windows × 4 quantization scenarios, the same best
  trials; start-radius figure unchanged: notruncfloat 0.771, truncfloat 0.775, trunc4744 0.759, trunc4444 0.811). The new
  trees differ only in 1-4 split thresholds on inputs 25-26 per scenario.
- **Inputs, old against new** (one replay pass per file, all four quantization scenarios; nothing else moved: every
  other array bit-identical, the old definitions reproduce the old values exactly):

  | detector scenario | sample | tracks with an input changed | increments rounded differently | tracks: totals by the rounding | tracks: totals by the summation |
  |---|---|---|---|---|---|
  | AAAA | 15 files, 210,816 tracks | 1.01-1.16 % | 1.65-1.83e-4 | 0.19-0.21 % | 0.83-0.97 % |
  | AAAI | file 5, 18,884 tracks | 0.13-0.24 % | 1.4-2.5e-4 | 0.13-0.24 % | 0 |
  | IAAA | file 5, 18,884 tracks | 0.10-0.16 % | 1.3-2.2e-4 | 0.10-0.16 % | 0 |

  Only inputs 25-27, 33 and 34 change. The summation matters only where the visit-slot width reaches 8 (AAAA); the
  rounding in every detector scenario (relevant to the two-layer agent: AAAI and IAAA change through the rounding only).
- **New model directory:** `/Volumes/WDMac/smartpixels_scratch/quant_pilot/heads_cmsswdef/` (48 heads, 4 start-radius
  models, `MANIFEST.json` md5 `65b88ec36a84faaf98bd07fac60c0588`, every entry "hitsum", conifer check PASS, the parity
  reference); the Python side's npz in
  `/Volumes/WDMac/smartpixels_scratch/spixbits/heads_retrained_per_quantization_prompt_enlarged_cmsswdef/models/`.

### File 5 at 100 events with the final heads (18:30 CST)

- **Conclusion: every criterion passes; every number equals the run with the stand-in heads.** The final heads' outputs
  in CMSSW are bit-identical to the stand-ins' on all 18,884 tracks of file 5 (the retrained trees differ only by split
  thresholds no track falls between), so the head-level numbers are unchanged.
- Cluster closure (M): 7,323,438 clusters per trunc scenario, 100 % identical. Track and head closure, trunc (M):
  identical accepted clusters 100 %; within 0.01 σ 100 / 100 / 99.995 %; heads |Δ| > 1e-3 0.21 / 0.29 / 0.22 %.
  `notruncfloat` against the stored-precision replay (reported): 4.3 % (floor 5.2 %). Head implementation (M): inputs
  bit-identical 100 % in all four, outputs within 1e-5 × max(1, |value|). Start radius parity (M): largest 2.4e-7. Slim
  aggregates (M): 100 % identical. Results: `quant_pilot/closure100_final/`, `quant_pilot/checks100_final/`.
- Wall time of the TEST job 539 s (machine shared), the full-tag job 329 s; peak 8.2 and 8.0 GB. Outputs moved to
  `quant_pilot/dev_out/` (removals logged in `quant_dev/logs/removals.log`: `test100f_study_AAAA.root` 1,014,790,987
  bytes sha256 `b9ac8bbc11423c4441f0a29228f0a1796a6f364b0c5bd5e2fad9ed67d02010a5`; `full100f_study_AAAA.root` 901,224,779
  bytes sha256 `96ff00f2c2d652a974ea75fc77e133908eeae941d9163b9a85142c134f9bee0f`; and their two job logs).

### Package 8 production (18:29-19:41 CST)

- **Conclusion: done.** Files 1, 2, 3, 5, 7, 8, 9, 10 of the canon_v5 TTbar D121 PU200 input, 100 events each, AAAA, one
  merged job per file (`quant_streamlined.py`: study and tagger tiers, `@SPQuantTrackSetsSlim` prompt, the final heads
  from `heads_cmsswdef`, start radius on, 4 threads). Every job rc 0. Outputs in
  `/Volumes/WDMac/smartpixels_scratch/quant_pilot/production/prod_fNN/` (study about 0.87 GB, tagger about 0.050 GB per
  file); each file's internal copies removed after the sha256 comparison, before the next job (57 removals logged in
  `quant_dev/logs/removals.log`, none kept back); the internal disk stayed at 19-20 GB free.
- Wall 310-412 s per file (two tiers), peak RSS 8.06-8.59 GB at 4 threads.
- Storage per slim set: 38.5 kB/event in either tier (100 events of file 5); the canonical heads 4.1 kB/event; the
  tagger tier in all 487.5 kB/event.
- `check_slim_nano.py` (without a baseline) on files 1, 5, 10, both tiers: PASS.

### Package 8 tagger path (19:43-19:52 CST) and the gate report

- **Conclusion: PASS.** `pilot_cmssw.sh all <scenario>` for the four quantization scenarios (two lane jobs: 152 s and
  141 s, peak 1.25 GB): 8 usable files, 800 events; about 660 labelled jets per file; three trials each; finite outputs;
  b against light AUC 0.65-0.89 over the twelve trials on 893 test jets (path only, no performance number). Strict read
  allowlist: no read outside it (a refused read would have stopped the job).
- `PILOT.md` written: conclusions, items 1-4, the measured cost, the gate rows. Not run, and so open at the gate: the
  extended strict harness, the resolution-width test with the `README_ptcap` points and the head validation
  information against the Python route, and item 3 (like-for-like tagger inputs).
- Lane today: my 43 jobs 2.74 h; the subagents' about 0.4 h. Disk at 19:53: internal 19 GB free, WDMac 32 GB.

### The Python route on all 800 events (20:22 CST)

- `cmssw_inject_closure.py --save` on the eight production study tiers (final heads; three lane jobs, about 10 min
  each), arrays in `/Volumes/WDMac/smartpixels_scratch/quant_pilot/route_arrays/` for the resolution-width and
  like-for-like checks. As a by-product, the in-job track and head closure holds on all 800 events (149,913 tracks):

  | quantization scenario | identical accepted clusters | within 0.01 σ | heads |Δ| > 1e-3 | largest Δ (σ) | verdict |
  |---|---|---|---|---|---|---|
  | truncfloat | 100 % | 100 % | 0.27 % | 0.0011 | PASS |
  | trunc4744 | 100 % | 100 % | 0.28 % | 0.0008 | PASS |
  | trunc4444 | 100 % | 99.999 % | 0.26 % | 0.014 | PASS |
  | notruncfloat (against the stored-precision replay; reported) | 99.94 % | 99.65 % | 4.3 % (floor 5.2 %) | 1.6 | reported |

- Items 2 (resolution widths, `README_ptcap` points, head validation information) and 3 (like-for-like inputs) are with
  two analysis subagents; item 1 (the extended strict harness) stays open while the coordinator asks the physicist.

### Items 2 and 3 (two subagents, 20:00-20:40 CST)

- **Resolution widths, scan files 5, 7-10 (amendment 4; `cmssw_resolution_check.py`, spixbits `133298a`):**
  - truncfloat **FAIL as written**: one bin above 3.2 sd (|η| 1.8-2.4, pT ≥ 5 GeV, d0: 26.490 against 26.488 µm,
    +0.0017 ± 0.0005, z = +3.20). Global p = 0.21.
  - trunc4744 **PASS**: p = 0.52, largest |z| 1.73.
  - trunc4444 **FAIL as written**: one bin above 3.2 sd (|η| 1.1-1.8, pT ≥ 5 GeV, z0: 84.829 against 84.832 µm,
    −0.0024 ± 0.0007, z = −3.21). Global p = 0.32.
  - notruncfloat reported: p = 0.75.
  - Population and cells are those of `analysis/core.py`; the cell counts are identical to `README_ptcap`. The
    measuring agent's calibration remark is recorded, not applied (PILOT.md, decisions).
- **`README_ptcap` fixed points: PASS.** All are within 1 sd, and the CMSSW values equal the README's on the same
  events. The bridge is 0.000 µm: the pilot's canonical set is bit-identical to canon_v5's.
- **Head validation information (decision item 3): PASS** on the validation events of the deployed split (63 events):
  nothing is lower on the CMSSW route by more than 2 sd, and every difference is ≤ 2e-4 nats. On the test events,
  trunc4444's displaced tanL head is at −2.59 sd. The choice of event set is put to the physicist.
- **Item 3, like-for-like** (`pilot_python_override.py`, `pilot_like_for_like.py`, spixbits `aa386ab`; 800 events):
  - The trunc scenarios **PASS**: 0 exclusions, 100 % within 0.01 σ, codes with a boundary between ≤ 0.005 %, outputs
    above 1e-3 ≤ 0.48 %.
  - notruncfloat **FAIL as written**: 97.75 % within 0.01 σ against ≥ 99 % (rInv 98.33 %, d0 98.41 %); 0.059 %
    excluded; head share 7.25 % (heads alone 6.36 %).
- **Lane:** the resolution check 1.1 min in the lane (3.0 GB); the like-for-like check ran as light work (0.62 GB).
- **Rule slip by the resolution subagent:** two development runs of about 8 s went outside the lane before it knew the
  script was heavy (2.1-2.6 GB max RSS). Every later run used the lane, and the script now says so.

### Gate rulings of 2026-11-22 (physicist, via the coordinator)

Recorded in PLAN.md ("Rulings of 2026-11-22") and PILOT.md:
1. The two width bins (truncfloat d0, z = +3.20; trunc4444 z0, z = −3.21): accepted as-is, minor.
2. Item 3, notruncfloat (97.75 % against 99 %): reported, not gated.
3. Head validation information: the validation events stay the gate. On the test events, 1 of 42 entries examined is
   below −2 sd (trunc4444, displaced, tanL, −2.59); on all events, 1 of 42 (trunc4744, displaced, regression sum,
   −2.36).
4. The extended strict harness: dropped.
5. Known open difference, not gated: the Python's χ² totals round each per-cluster value to 12 bits and then sum, so
   they match CMSSW's (the sum of the unrounded values) bit for bit on 0.2-1.0 % of tracks. The definition to move to
   is "sum, then round", when the track MVA inputs are revised.

**The gate is passed with these deviations documented.** The rollout is not started. The "before rollout" list in
PILOT.md: reissue the time estimate; measure memory for the full number of track sets.
