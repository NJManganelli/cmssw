# Four quantization scenarios in the CMSSW SmartPixels nano: independent plan review, round 2

Review of the revised `../PLAN.md` (revised 22:40 CST) and `plan_response_round1.md`, against the code, 2026-11-20,
about 23:10 CST (machine clock). Read-only: no code, commit, build or job. Git was read inside `cmssw-el9-native-1`
only (`git status`, `git log`, `git ls-files`). The scope is the coordinator's:
1. are the round-1 HIGH and MEDIUM findings resolved, correctly against the code;
2. did the revision introduce new HIGH or MEDIUM problems;
3. are the pilot's pass criteria fixed, checkable and labelled.

Evidence is marked **(verified)** (read in code or a file at the stated place) or **(inferred)**. Paths are relative
to the shared CMSSW checkout `~/smartpixels/cmssw/work/arm/CMSSW_20_1_0_pre1/src` or to
`~/smartpixels/ngtagger-train-spixbits` unless given in full.

## Verdict

**Ready after the listed changes.** All four round-1 HIGH findings and all eleven MEDIUM findings are addressed in
the text, and most resolutions are correct against the code.

Two new HIGH findings need a plan change before package 3:
1. the development area is not isolated in practice: the container's environment script and the job drivers
   hard-code the shared area;
2. the head-level material threshold of 2 %, which I proposed in round 1, has no basis. Under the decided key
   precision it is likely to fail by construction for `truncfloat`.

Five MEDIUM findings tighten pass criteria and setup steps. None of them needs a new physicist decision. HIGH 2
adds one sentence to open question 2.

## 1. The round-1 findings, checked against the revised text

| round-1 finding | resolved? | note |
|---|---|---|
| HIGH 1, like-for-like and head comparison | yes, in wording | The criteria were adopted as proposed. The 2 % head threshold I proposed is itself not grounded (new HIGH 2). Item 3 covers the three trunc scenarios only, since only they have slim sets **(verified** as plan text, section 5). |
| HIGH 2, range flags in the `flags` byte | yes | Own `rangeFlags` field, packed byte unchanged, comment corrected. |
| HIGH 3, inputs 25-27 | yes | Two exactness details remain (LOW 1). The slot width is the chunk's longest visit plan, at most 6, so numpy always takes the sequential path **(verified**, see LOW 1). |
| HIGH 4, shared build area | yes in principle; **not in practice** | The environment script and the drivers build and run the shared area (new HIGH 1). The setup steps fail or start from the wrong commit (new MEDIUM 5). The fresh reference at the merge is correct. |
| MEDIUM 1, stale or rewired variants | yes | Re-derived in `_reconcile`. `smartPixelsNanoParams` applies its settings and then reconciles (`l1tPh3SmartPixelsNanoFlavours_cff.py:449-455`) **(verified)**, so the variants see the final configuration. |
| MEDIUM 2, range group from the original position | yes | The per-event product is sound, and the `edm::Wrapper<std::vector<unsigned short>>` dictionary exists (`DataFormats/WrappedStdDictionaries/src/classes_def.xml`) **(verified)**. The planned per-module size check cannot be done on a flat vector (LOW 2). |
| MEDIUM 3, cluster test tables | yes, incompletely | The separate truth tag and the scope check are correct. The TEST-ONLY columns lack the position code indices and angle codes the in-job closure needs (new MEDIUM 1). |
| MEDIUM 4, truth in slim sets | yes | |
| MEDIUM 5, streamlined generator | partly | The list is incomplete under open question 1 option (a) (new MEDIUM 4). |
| MEDIUM 6, strict-harness geometry | yes for the strict harness | The pT constant in production is correct: pT only ranks, and a constant factor does not change a ranking (`emulate.py:344-347`) **(verified)**. The module half-widths in production are not consistent with the Python (new MEDIUM 1). |
| MEDIUM 7, tagger driver and guard | yes | |
| MEDIUM 8, independent aggregate reference | yes | |
| MEDIUM 9, material or minor labels | yes, labelled | One labelled criterion fires by chance (new MEDIUM 2). |
| MEDIUM 10, near-boundary share | estimate yes; criterion incomplete | The per-surface figures reproduce **(inferred**, my own computation from the 16-bit mantissa step: 0.25 % at IL1-IL2, 0.49 % at IL3-IL4). "Every differing cluster must be a flagged one" fails by construction as worded (new MEDIUM 1). The factor-2 gate entry is fine. |
| MEDIUM 11, per-collection switch | yes | The mechanism is unnamed (LOW 3). |

Also checked: the −999 for a missing crossing in the start-radius head is sound. The only monotone constraint in
the cumulative model is on ln R (`eval_refitq/spixbits/start_radius.py:161-164`) **(verified)**, so a −999 in
ln(r/R) conflicts with no constraint, and one split separates it. Clearing the saturation flags is safe: only the
rec-hit producer, the cluster table and the cluster ADC ntuplizer touch them; no refit code does **(verified**, grep
over the four packages).

## 2. New HIGH

### HIGH 1. The development area is not isolated: the environment script and the drivers build and run the shared area

**Evidence.**
- The container's environment wrapper is `/work/spx_arm_env.sh` (`~/smartpixels/cmssw/work/spx_arm_env.sh`). It runs
  `cd /work/arm/CMSSW_20_1_0_pre1/src` and `scramv1 runtime` there, and sets the Frontier `SITECONFIG_PATH`
  **(verified)**. Every existing driver runs `cmsRun` and `scram b` through it:
  - the two-layer runner `run_one.sh`;
  - `ngtagger-train/ops/cmssw/drive_v2_locked.sh:36, 76`, which also sets `SRC=` to the shared area;
  - the wrapper's own usage line, `spx_arm_env.sh scram b -j8`

  **(verified)**.
- A package 3-8 job started the established way would therefore have two effects:
  - it would build the shared area, which is exactly what HIGH 4 of round 1 forbids;
  - a dev-area configuration would load the shared area's libraries and plugins. For a modified existing plugin, for
    example `L1SmartPixelsTrackProducer`, this happens silently: the run succeeds with the old code **(inferred**
    from the cmsenv semantics).
- The revised plan names the area and its branch but not how jobs enter it (PLAN.md section 1, package 2).

**Change to the plan.**
- Package 2 creates `/work/quant_dev_env.sh`: the same wrapper pointed at `/work/quant_dev/CMSSW_20_1_0_pre1/src`, with
  the same `SITECONFIG_PATH`.
- Every build and `cmsRun` of packages 2-8 goes through it, and its job script asserts
  `$CMSSW_BASE = /work/quant_dev/CMSSW_20_1_0_pre1` before doing anything.
- Until package 9, any build whose `CMSSW_BASE` is the shared area is a material violation.
- The outputs of these jobs go to `/work/quant_dev/out` and are moved file by file, as `run_one.sh` does.

### HIGH 2. The 2 % head threshold has no basis; under decided option (b) it is likely to fail by construction for `truncfloat`

**Evidence.**
- Section 4 "against the Python route" and section 5 item 3 make "the share of tracks with any head |Δ| > 1e-3" material above 2 %.
  I proposed that number in round 1 without a basis. The plan's own risk entry calls the expected share "≤ 2 %, not
  measured" (section 9).
- Under option (b) the `truncfloat` positions are fitted at full precision in CMSSW and at the 16-bit stored values
  in the replay. The class-T angles likewise: full precision against 12 bits (`L1SmartPixelsClusterTableProducer.cc:280-283, 366-369`)
  **(verified)**.
- The rounding error of localX is about 0.02 µm RMS for |x| in [0.5, 1) cm **(inferred**, 16-bit mantissa step
  0.076 µm). Against a combined measurement and prediction width of 3-5 µm late in the fit, each per-hit χ² increment
  moves by about 1 % relative. The same holds for the pulls, the hit aggregates (inputs 32-38), the totals (25-27) and
  `spixChi2ITAtRefit` (29), on essentially every track with accepted hits **(inferred)**.
- The heads are boosted trees: 6 heads × 100 trees, depth 3 (`retrain_heads_q.py:11-14`) **(verified)**. A track
  passes about 1,800 split tests, about 50 per input. A 1 % change on eight or more inputs flips at least one split
  for a large share of tracks, and a flip moves a margin by a leaf value, typically 1e-2 or more **(inferred)**.
- A share well above 2 % is therefore the expected outcome for `truncfloat`. That share comes from the stored
  precision, not from an implementation fault, and the pilot gate would answer it with retraining (+1.5 days).
- The quantized scenarios are less exposed: only tracks with a near-boundary accepted cluster differ, about 1-2 %
  **(inferred)**, which is close to the threshold.
- `notruncfloat` is compared only in the strict harness. Its enlarged models, trained on 16-bit replay inputs, are
  deployed at full precision without any comparison: the same unmeasured effect.

**Change to the plan.** Measure the precision floor before package 6. It is Python-only, about 0.5 h of lane:
- Re-run the replay on one scan file with every stored position and angle value redrawn uniformly within its
  stored-precision interval, the hash and the keys untouched.
- Apply the heads, and record the share of tracks with any head |Δ| > 1e-3 against the unperturbed replay, per
  quantization scenario including `notruncfloat`.

Then restate the material rule relative to that floor, with a performance check beside it:
- Material if the CMSSW-against-Python share exceeds the floor by more than 2 percentage points.
- Material if the heads' validation information on the same test events, paired by event, is lower on the CMSSW
  route by more than 2 bootstrap sd.
- The per-track share is reported (m).

Add the measured floor to open question 2, because option (a) removes it for the trunc scenarios.

## 3. New MEDIUM

### MEDIUM 1. The in-job cluster criterion: "differing" is undefined, and the module half-widths make unflagged differences

**Evidence.**
- "Every differing cluster must be a flagged one (M)" (section 4, cluster level, in-job) does not say which outputs
  are compared.
- The TEST-ONLY columns are "sent, range group, range flags" (package 5) **(verified** as plan text). The position
  code indices and angle codes are not written. They would have to be read back from the decoded positions in the
  regular cluster-table columns, which are stored at 16 bits.
- The sub-area origin is `x0 = −hw + tx × 0.24` in the Python, with `hw` and `hl` as the 10-digit JSON doubles
  (`emulate.py:290-296`; `study.py:42-48` rounds only the origins and frames) **(verified)**.
- In production the emulator uses the GeomDet values (section 4: "In production the GeomDet values are used, and
  nothing in the ranking sees that difference"). That is true for the ranking, but the position grid does see it. The
  JSON text has 10 significant digits (`SmartPixelsModuleGeometryDumper.cc:64, 114`) **(verified)**, so the two grids
  differ by up to about 5e-11 cm in localX and 5e-10 cm in localY **(inferred)**.
- A cluster whose stored interval does not contain a Python grid boundary can still get another code in CMSSW when a
  boundary lies within that difference of the interval's end. At 2×10^7 clusters per quantized scenario over 800
  events, this gives a few such clusters per scenario **(inferred)**.
- Compared as stored decoded positions, hundreds of clusters per scenario differ through the 16-bit rounding of the
  decoded value **(inferred)**.

**Change to the plan.**
- The in-job closure compares the integer outputs only: sent flag, sub-area, link, range group, true-angle bin,
  draw index, position code indices, angle codes, range flags. Write the code indices and angle codes as TEST-ONLY
  columns too.
- The emulator takes `hw` and `hl` from the payload's per-module table, which package 1 already exports from the
  geometry JSON. This is the same one-code-path argument the plan applied to the pT constant.
- If the GeomDet values are kept instead, the Python's flag interval is widened by 1e-9 cm.

### MEDIUM 2. The resolution-width criterion fires by chance

**Evidence.**
- Section 4, track level, in-job: the paired CMSSW-against-Python difference of the d0 and z0 68 % widths in the six
  resolution bins is minor within 1 bootstrap sd and "material above 2 sd in any bin".
- That is 2 × 6 = 12 bins per trunc scenario, 36 per detector scenario, again in package 10.
- Even if the two routes are equivalent, the chance that some bin exceeds 2 sd is about 1 − 0.954^36 ≈ 0.8, and the
  chance that every bin stays within 1 sd is about 1e-6 **(inferred**, for independent normal z-values; the bins are
  correlated, which changes this little).
- The criterion would therefore send the pilot back to the physicist at random.

**Change to the plan.** Per detector scenario and quantization scenario:
- one global test of the 12 differences with their bootstrap covariance, T = dᵀ Σ⁻¹ d, material if p < 0.01
  against χ²(12);
- per bin, material only above a multiplicity-corrected threshold: 3.2 sd for 36 bins;
- the z-values reported (m).

The same applies to the fixed points if more than a few are checked.

### MEDIUM 3. Package 6's head-input check is material by wording

**Evidence.**
- Package 6 lists the expected decision-5 differences as feature 29, features 30-31 and features 32-38. Anything
  else is "an unexplained feature difference" and therefore material.
- For `notruncfloat`, CMSSW fits at full precision and the replay at 16 bits. That also changes:
  - features 14-18 (the refit parameters, `L1SmartPixelsTrackHeadsTableProducer.cc:245-249`);
  - features 21-24 (the hit counts and window maximum, on tracks whose choice flips at a near-tie);
  - features 25-27, which in the replay definition are sums of the per-hit increments

  **(verified** for the definitions; **inferred** for the effect).
- "Explained" has no test that could be run.

**Change to the plan.**
- Run the check on a study tier of the same events with the cluster table at full precision (its existing TEST-ONLY
  `closurePrecision` switch, `L1SmartPixelsClusterTableProducer.cc:400-401`). The configuration refusal does not
  apply, since `notruncfloat` has no emulator.
- The replay then sees CMSSW's inputs, and the criterion becomes checkable: every feature agrees within the engine
  arithmetic, for example 1e-6 relative, except tracks whose hit choice differs at a near-tie, each listed (M).
- Keep the stored-precision comparison as a reported distribution (m). This file also gives HIGH 2's precision floor
  for `notruncfloat` exactly.

### MEDIUM 4. Option (a) of open question 1 makes more modules differ between tiers than package 13 names

**Evidence.**
- The streamlined merge refuses dependent modules that differ between tiers (`test/makeStreamlinedNano.py:226-231`).
  It accepts only the heads producer among tier-only modules (line 51, 208-210) **(verified)**.
- With full sets in the study tier and slim sets in the tagger tier, these modules differ besides the refit-table
  producers:
  - the variant heads producers, whose inputs are the hit table in one tier and the track aggregates in the other;
  - the variant OT-link tables, which copy `otTp*` only in the full form (PLAN.md section 2.6);
  - the track-to-stub link tables, which exist only in the full form

  **(inferred** from the plan's content table and the merge rules).
- Package 13 names distinct labels and tier-only acceptance for the refit-table producers only.

**Change to the plan.** Package 13's option-(a) item lists all four module kinds:
- distinct labels per form for the refit-table, heads and OT-link producers;
- `L1SmartPixelsRefitTableProducer`, `L1SmartPixelsOTTrackLinkTableProducer` and
  `L1SmartPixelsTrackStubLinkTableProducer` accepted as tier-only types, under the generator's identity test.

Also note that no nanoMetadata string may name the form per tier: the merge requires equal values (line 251-257)
**(verified)**.

### MEDIUM 5. Package 2's setup fails as ordered and would start from an older commit

**Evidence.**
- `git cms-addpkg` adds a package to the sparse checkout and then refuses any package whose directory does not exist
  in the checked-out branch (`/cvmfs/cms.cern.ch/common/git-cms-addpkg`, `checkPkgs`, lines 114-145) **(verified)**.
- The plan runs `git-cms-addpkg` before checking out `smartpixels-phase3-quant` (package 2, setup). After
  `git cms-init` the checked-out branch is the release's, so the fork-only packages are refused:
  `DataFormats/Phase3SmartPixels`, `L1Trigger/Phase3SmartPixels`, `DPGAnalysis/Phase3SmartPixelsNanoAOD`,
  `SmartPixelsStudies/ClusterAdcNtuple`. All four are in the shared area's sparse checkout **(verified)**.
- "The fork as a remote" gives an older tip. The shared branch is 2 commits ahead of `njmanganelli-fork`
  (`0249d274233`, `f6ab136a152`, local only; `git status -sb`) **(verified)**.
- "Reproduces ... bit for bit" does not say what is compared. File bytes differ by GUIDs and provenance.

**Change to the plan.**
- Order the setup: `scram project`, `git cms-init`, then fetch `smartpixels-phase3-tier2refit` from the shared area's
  local repository (`/work/arm/CMSSW_20_1_0_pre1/src`, not GitHub).
- Then create and check out `smartpixels-phase3-quant` from it, and only then run `git cms-addpkg` with the shared
  area's package list.
- The baseline compares every column of every table, paired by (run, lumi, event).

## 4. LOW (new, or got wrong in the revision; batched, no new round)

1. **Inputs 25-27, exactness.**
   - The plan computes them "the Python way" from the stored increments, but the two roundings differ. CMSSW's
     `reduceMantissaToNbitsRounding` saturates: a mantissa at or above 2^bits − 2 is not incremented (release
     `DataFormats/Math/interface/libminifloat.h:66-70`). `heads.round_mantissa` carries into the exponent instead
     (`heads.py:37-46`) **(verified)**. About 2.4e-4 of the increments therefore differ by one 12-bit step. The
     material unit test must emulate this or list those cases.
   - The slot width is the chunk's longest visit plan (`ot_refit_projection.py:186-194`, `k = max(...)`), at most 6
     (`displacement.py:38`) **(verified)**. numpy therefore always sums sequentially in visit order. Assert k < 8 in
     the replay re-run, because k ≥ 8 in a chunk would change the summation for every track in it.
2. **The range-group product's check.** A flat `std::vector<uint16_t>` has no per-module sizes. Check its total size
   against the rec hits' data size and rely on the DetSet order, and state that.
3. **The per-collection switch and `headsAbsent`.** Flavour tags take no arguments, so both must be
   `smartPixelsNanoParams` keys. It refuses unknown keys today (`l1tPh3SmartPixelsNanoFlavours_cff.py:434-436`)
   **(verified)**. Name the keys.
4. **The slim set's three replay-definition totals** sit beside the canonical-definition `spixChi2Inc*Tot` columns in
   one table. Name them distinctly and record in the manifest which model sets read which.
5. **Package 9.**
   - Step 3 regenerates the job with the merged Python, so the Python and the C++ are tested together.
   - Before taking the reference, confirm that the shared build matches its checked-out source.
   - After the merge, re-run the pilot's 10-event variant job and require its variant columns to reproduce the
     development area's.
6. **Leftovers.** After package 9, remove the development area (about 1 GB plus outputs) and the
   `smartpixels-phase3-quant` branch, or state why they stay.

## 5. Checked in code this round

**Verified:**
- The environment wrapper and the drivers that use it: `spx_arm_env.sh`, `run_one.sh`, `drive_v2_locked.sh`.
- `git-cms-addpkg`'s existence check.
- The shared area: its sparse checkout and fork-only packages, its 2 local commits, `src` 99 MB, `tmp` 651 MB, `lib`
  55 MB, 26-28 GB free during the review.
- No local tool overrides in the shared area's toolbox. The only untracked data file is
  `spixel_smear_all_configs_barrel_CalV1_v2p1_compound.json`.
- The start-radius monotone constraint (ln R only).
- The replay's slot width.
- Both rounding implementations.
- The wrapper dictionary for `std::vector<unsigned short>`.
- Who reads the saturation flags.
- The pT ranking, which is the only use of pT in the emulation.
- `smartPixelsNanoParams`'s key check and its order of settings then reconcile.

**Inferred, not measured:** the near-boundary shares, the head flip share, the unflagged-cluster counts, and the
chance figures of MEDIUM 2.
