# Four quantization scenarios in the CMSSW SmartPixels nano: independent plan review, round 1

Review of `../PLAN.md` (written 2026-11-20, 21:30 CST) against the code, 2026-11-20, about 22:00 CST (machine clock).
Read-only: no code, commit, build or job. Git was read inside `cmssw-el9-native-1` only (`git log`, `git status`).

Every piece of evidence is marked **(verified)** (read in the code or a file at the stated place) or **(inferred)** (a
consequence of verified code, or a number not measured here). Paths are relative to
`~/smartpixels/cmssw/work/arm/CMSSW_20_1_0_pre1/src` (CMSSW) or `~/smartpixels/ngtagger-train-spixbits` (Python, at
`7c2ccda`) unless given in full.

## Verdict

**Ready after the listed changes.** The architecture holds up against the code: the fork point, the reuse of the
refit engine, the index-aligned rec-hit collections, dropping the variant truth associators and the slim content
are sound. Four HIGH findings change the plan text before any code is written:

1. the like-for-like pass criteria (proof item 3) and the head-level "against the Python route" tolerance cannot hold
   under decision 5 as written;
2. the four range flags do not fit in the refit-hit `flags` byte: bit 4 is already a truth bit;
3. three head inputs (the chi2-increment totals) are defined differently in the Python training and in CMSSW, so the
   per-quantization heads would fail their head-level closure whatever the refit does;
4. the shared CMSSW_20 build area protects the running two-layer campaign but not the next production of another task.

The MEDIUM findings are missing work items and under-specified mechanisms (11). The LOW and NIT findings can be
batched into one fix pass of the plan. The plan's main claims about the code are listed as checked at the end.

## HIGH

### HIGH 1. Proof item 3 and the head-level comparison with the Python route are not achievable as written

**Evidence.**
- Proof item 3 requires, for at least 99 % of constituents with a track, "track quantities identical at the nano's
  stored precision" and heads within 1e-3 (PLAN.md section 5, item 3). The track table stores rInv, tanL, z0, d0 as
  full float32: no mantissa bits are given in `DPGAnalysis/Phase2L1TNanoAOD/python/l1tPh2TrkNanotables_cff.py:18-33`
  **(verified)**; the default is full precision **(inferred** from the NanoAOD `Var` default).
- Under decision 5 the CMSSW emulator quantizes and fits full-precision values, while the Python reads the cluster
  table's stored values: localX and localY at 16 mantissa bits, true and CNN angles at 12
  (`DPGAnalysis/Phase3SmartPixelsNanoAOD/plugins/L1SmartPixelsClusterTableProducer.cc:280-283, 331-335, 366-369`)
  **(verified)**. The fit inputs therefore differ, slightly, for `truncfloat` (and `notruncfloat`) on every cluster,
  and for the quantized scenarios on boundary clusters. Even on identical inputs the CMSSW engine and the replay agree
  only to about 3e-7 relative (the v3 port closure; agent memory, **inferred** here). Identical float32 track
  parameters on 99 % of constituents cannot be expected.
- The heads are tree ensembles, piecewise constant in their inputs (`L1SmartPixelsTrackHeadsTableProducer.cc:299-304`,
  `eval_refitq/spixbits/heads.py:83-94`) **(verified)**. Any input difference flips a split for some share of tracks,
  and a flip moves a margin by a leaf value, typically far more than 1e-3. "Heads |Δ| ≤ 1e-3 for ≥ 99.9 %"
  (section 4, head level, against the Python route) and "≤ 1e-3 for ≥ 99 %" (item 3) then fail by wording. HIGH 3
  adds a systematic input difference on top of this.
- Item 3 does not say whether (b) is the replay re-run on the pilot's own study tier or the existing canon_v5 scans
  (`heads.replay_columns` on canon_v5). With the canon_v5 scans, the canon_v5-to-current differences enter as well.
- The denominator is ambiguous: "constituents whose tracks chose different clusters are counted and listed" does not
  say whether they are inside or outside the 99 %.

**Change to the plan.**
- Item 3, track quantities: replace "identical at the nano's stored precision" by the section-4 in-job rule
  (|Δ| ≤ 0.01 σ per parameter). Keep "candidate dxy and z0 codes identical", with boundary cases counted, as for the
  clusters.
- Heads and start radius, item 3 and section 4 "against the Python route": compare the inputs first.
  - Tracks whose 38 (51) inputs agree to float32 precision: outputs |Δ| ≤ 1e-5.
  - Other tracks: every output difference is attributed to a named input difference and reported as a distribution.
  - The share of tracks with any head |Δ| > 1e-3 is reported. It is material only above a share fixed now
    (proposal: 2 %).
- State that (b) is the replay re-run on the pilot's own study tier, and that the denominator is the constituents
  whose tracks chose the same clusters (the others are counted and listed separately).
- Tell the physicist in open question 2 that option (a), every input at stored precision, makes the cluster closure
  exact and the head comparison nearly exact. Under the decided option (b) it is distributional by construction.

### HIGH 2. The four range flags do not fit in the refit-hit `flags` byte; bit 4 is a truth bit

**Evidence.**
- PLAN.md section 2.5: "The four range flags go into the four reserved bits of the existing `flags` byte (bits 4-7)."
- The comment at `L1Trigger/Phase3SmartPixels/interface/SmartPixelsRefitSidecar.h:34-35` says "bits4-7 reserved". It
  is stale: `hitflag::kClusterMerged = 0x10` (bit 4, "TRUTH-ONLY") at line 185 **(verified)**. It is set from the
  truth collection in the v3 path (`L1SmartPixelsTrackProducer.cc:2000-2001`) **(verified)**.
- `L1SmartPixelsRefitTableProducer.cc:175, 200, 237` writes the whole byte as the packed `flags` column, whose title
  names bits 0-3 only and carries no TRUTH mark, and decodes bit 4 into the TRUTH-ONLY `clusterMerged` column (line
  298) **(verified)**.
- Only bits 5-7 are free: three bits for four flags. A range flag in bit 4 would read as "merged" (a truth label) and
  a merged cluster as a range flag. Today's packed `flags` column already exposes a truth bit under a title without
  a TRUTH mark: a pre-existing leak hazard **(verified)**. It is not a head input today
  (`src/ngtagger/train/trackmva.py:149-150`).

**Change to the plan.**
- Give the range flags their own field: a `uint8_t rangeFlags` in `SmartPixelsRefitHitInfo`, with the sidecar
  re-pinned as the `classes_def.xml` comment prescribes (the sidecar is not persisted in any nano;
  `L1Trigger/Phase3SmartPixels/src/classes_def.xml`), and separate columns in the full sets' hit tables.
- Leave the packed `flags` byte and its column unchanged, so the canonical set stays byte-identical.
- Correct the stale comment. Add `flags` to the heads producer's refused inputs (see LOW 11).

### HIGH 3. The chi2-increment totals (head inputs 25-27) differ by definition between the Python training and CMSSW

**Evidence.**
- Python, the inputs the per-quantization heads (and package 6's start-radius models) are trained on:
  `heads.replay_columns` first rounds every per-hit chi2 increment to 12 mantissa bits, then sums the rounded values
  in float32 into `r_spixChi2Inc{X,Y,Alpha}Tot` (`eval_refitq/spixbits/heads.py:169, 177-178`) **(verified)**.
- CMSSW: the totals are summed from the unrounded float increments (`L1SmartPixelsTrackProducer.cc:2004-2008`) and
  stored at full float (`L1SmartPixelsRefitTableProducer.cc:341-344`) **(verified)**. The heads producer reads those
  stored totals (`L1SmartPixelsTrackHeadsTableProducer.cc:235-251`) **(verified)**.
- So features 25-27 differ by up to about 2^-12 relative on every track with an accepted hit, in every quantization
  scenario. This holds even where the refits agree exactly: trunc4744 and trunc4444 on non-boundary clusters, and
  every track of the strict harness. By HIGH 1's argument, a share of tracks will flip splits.
- The pilot gate then reads it as "head-level closure materially failed" and triggers retraining on CMSSW output
  (+1.5 days, +2 h of lane). The same holds for the canonical `notruncfloat` heads from the enlarged set
  (decision 8), which were trained the same way. Package 5 checks only conifer against the booster and the input-28
  rule, so it would not see this.

**Change to the plan.** Decide it now, in the consumer:
- The heads producer (the only consumer) computes features 25-27 for model sets trained on replay columns as the
  float32 sum of the 12-bit-rounded per-hit increments.
  - Full sets: from the stored hit table.
  - Slim sets: from three more aggregate columns the slim refit-table producer writes with the other seven.
- `MANIFEST.json` records the feature definition per model set. The canonical stored totals and the
  CMSSW-trained reference models are not touched.
- Package 5 gains a check: the CMSSW `writeFeatures` columns against `heads.replay_columns` on the same events for
  `notruncfloat`. Expected: equal except the known decision-5 differences (feature 29 through 16-bit positions;
  features 32-38 through the per-hit increments), each one listed.
- The alternative, retraining with the CMSSW definition, changes the heads the Python study's results were
  computed with. Put it to the physicist only if the consumer-side definition is rejected.

### HIGH 4. The shared build area protects the running campaign, not the next production of another task

**Evidence.**
- PLAN.md section 8, rule 1: no build while the two-layer task's productions run, and later productions are
  "serialized" by the main agent.
- That task's runner uses the shared area's libraries (`~/smartpixels/cmssw/work/two_layer_heads/run_one.sh`, through
  `/work/spx_arm_env.sh`) **(verified)**. File tt08 started at 21:50 CST (`logs/production.log`) **(verified)**. Its
  tagger-tier production with staged heads is still to come (PLAN.md section 2.7) **(verified** as plan text).
- Between packages 2 and 7 the shared area would carry built but unreviewed code: the DataFormats accessor change,
  `setSaturation`, the producer plumbing, the slim refit-table mode, the heads producer.
- The plan's canonical-identity checks all compare runs of the new build with each other: package 2 "with and without
  the module", package 4 "with and without the tag" **(verified** as plan text). None compares the new build's
  canonical output with the old build's. A regression in canonical behaviour could enter another task's next
  production unseen, with a file set produced by two code states.

**Change to the plan.**
- Take the alternative the plan already prices: a separate CMSSW_20 development area for packages 2-7
  (`git cms-addpkg` of the touched packages and their dependents; 1-2 h, 2-5 GB; 29 GB free, stop rule 12 GB).
  Merge into the shared area only after the pilot gate.
- At the merge, run an old-build-against-new-build identity check of every canonical column. Use the streamlined
  10-event job of 2026-11-20 (lane job `20261120T230123Z-streamlined-merged-and-refs-10ev`) as the reference, at 1
  and 4 threads.
- If the shared area is kept instead, three rules apply:
  - after every build, the same old-against-new check runs before any other task's production may use the area;
  - a build first checks that no `cmsRun` runs in the container, not only the two-layer ledger;
  - only the touched packages are built (see LOW 14).

## MEDIUM

### MEDIUM 1. The variant producers' configuration can go stale or be rewired to the canonical rec hits

**Evidence.**
- The canonical posture applies `smartPixelsNanoParams(...)` in `--customise_commands`, after the flavours have run
  (`L1Trigger/Phase3SmartPixels/test/makeCrabTaggerTier.py:39-42`) **(verified)**.
- `smartPixelsNanoParams` re-applies the refit settings only to the labels `smartPixelsVariantLabels(mode, activeSP)`
  of the wired and coexist variants (`l1tPh3SmartPixelsNanoFlavours_cff.py:459-474`) **(verified)**. Labels with a
  quantization suffix are not among them.
- Clones made at tag time therefore miss every later setting.
- If the variant labels were added to that loop, `_applySeedlessRefitConfig` would reset `smartPixelsRecHitInputTag`
  to `spixSmartPixelsRecHits` (`customizeSmartPixels_cff.py:398`) **(verified)**. That silently rewires a variant to
  the canonical rec hits, which the plan declares material in package 4.
- A cloned v3 PSet also copies `closureDumpFile` (`customizeSmartPixels_cff.py:377`) **(verified)**. On the pilot's
  file-5 closure job, the canonical and the three variant producers would then write the same dump path
  (`L1SmartPixelsTrackProducer.cc:1020-1023`) **(verified)**.

**Change to the plan.**
- In package 4, derive the variant producers inside `_reconcile` from the canonical producer's final configuration,
  on every reconcile. Then override only the declared variant keys: the rec-hit tag, the truth tag, the scenario
  settings, and the dump path, made unique per label.
- Configuration test: every tag order, and a `smartPixelsNanoParams` call after the tags. Every variant parameter
  must equal the canonical one except the declared keys.
- Declare a variant parameter that differs outside the declared keys as material.

### MEDIUM 2. The producer's range group must come from the cluster's original position, not the quantized one

**Evidence.**
- The Python link key uses the cluster table's `globalZ` sign and ring, at the original position
  (`eval_refitq/spixbits/emulate.py:183-189, 348`) **(verified)**.
- The barrel ring at z = 0 has two links within one module (README.md, last bullet) **(verified** as report text).
- PLAN.md section 2.5 has every variant producer recompute the range group from "the shared link function" without
  saying from which position. If it is computed from the variant rec hit, the quantized localY (150 µm step, along
  z on the barrel) moves clusters near z = 0 across the link boundary. The engine would then use another group's
  table and edges than the emulator did **(inferred)**.

**Change to the plan.** Either the emulator puts a parallel per-cluster product with the range group (a
`std::vector<uint16_t>` in DetSet order; its dictionary already exists), which the producer reads, or the producer
recomputes the group from the canonical rec hit at the same index, at stored precision. Add a unit or cmsRun test on
clusters within 75 µm of z = 0.

### MEDIUM 3. The TEST-ONLY per-cluster output tables are not a clone of the cluster table; a file is missing

**Evidence.**
- `L1SmartPixelsClusterTableProducer` reads the truth from the same InputTag as the rec hits (line 118-119)
  **(verified)**. On an emulator instance (`spixSmartPixelsOutputs:trunc4744`) no truth product exists, so the clone
  fails with ProductNotFound.
- It also reads the rec-hit producer's `discScope` and `maxLayer` from its provenance and throws if they differ
  (lines 143-151) **(verified)**. The emulator has no such parameters, so `getParameter` throws.
- The new columns (sent flag, codes, range flags) need code in that producer. `L1SmartPixelsClusterTableProducer.cc`
  is in no package's file list.

**Change to the plan.** Add the file to package 4 (or 7), with a separate truth InputTag, the scope check read from
the truth producer, and the new TEST-ONLY columns. Alternatively give the emulator `discScope` and `maxLayer`
parameters that it validates against its input. The in-job cluster closure depends on these tables.

### MEDIUM 4. Truth in the slim sets: two truth sources the plan does not handle

**Evidence.**
- The refit-table producer writes the variant's own TRUTH-ONLY match into the track extension unconditionally:
  `tpIdx`, `tpNOTClusters`, `tpNITClusters` (`L1SmartPixelsRefitTableProducer.cc:345-363`) **(verified)**. This
  match weighs the accepted IT clusters, so it is not the OT track's truth, and it differs per quantization scenario.
- `_configureLinkedTruth` sets `otTruthTable` on every `L1SmartPixelsOTTrackLinkTableProducer` in the job
  (`l1tPh3SmartPixelsNanoFlavours_cff.py:515-525`) **(verified)**. A slim set built with the coexist helper would
  therefore carry the `otTp*` copies the slim definition leaves out.
- Section 2.1's sentence "a refitted track keeps its OT track's stubs, so its truth is the OT track's" is right for
  the stub-based association the dropped associators compute. The refits keep the stub refs
  (`L1SmartPixelsTrackProducer.cc:2573`) **(verified)**, and the associators' only consumers here are L1TTP's linked
  selection and the candidate truth of the unforked chain (`l1tPh3SmartPixelsNanoFlavours_cff.py:678-806`)
  **(verified)**. It is not right for the cluster-majority match above, nor for the per-hit truth.
- The `otTp*` copies are not TRUTH-ONLY-titled: their docs read "otlink truth: ..."
  (`L1SmartPixelsOTTrackLinkTableProducer.cc:124-125`) **(verified)**. The table in section 2.6 calls them
  TRUTH-ONLY.

**Change to the plan.**
- Package 4 lists the slim track extension's columns explicitly, without `tpIdx`, `tpNOTClusters` and
  `tpNITClusters`. The slim tag excludes its OT-link tables from `_configureLinkedTruth`.
- Add the variant's own cluster-majority match to "what slim sets cannot do": it can be rebuilt in the study tier
  only, from the cluster links, `L1TSmartPixelsCluster_tpIdx` and the stub truth.
- Reword section 2.1: dropping the associators is safe because the stub-based association is identical.
- Correct the section 2.6 entry: "otlink truth", not TRUTH-ONLY.

### MEDIUM 5. The streamlined generator will refuse the job: name the changes in package 11 now

**Evidence.**
- `dependent_modules` raises unless exactly two seed producers match `^l1tSmartPixelsTrackProducer(Extended)?W`
  (`L1Trigger/Phase3SmartPixels/test/makeStreamlinedNano.py:130-132`) **(verified)**. With three variant pairs there
  are eight.
- Under open question 1 option (a) (full sets in the study tier, slim in the tagger tier), the refit-table producers
  differ between tiers. The merge refuses dependent modules that differ between tiers (line 226-231), and tier-only
  modules of any type but the heads producer (line 51, 208-210) **(verified)**.
- nanoMetadata values must agree across every (detector scenario, tier) that carries the key (line 251-257)
  **(verified)**. A per-scenario `smartPixelsHeadsAbsent` string breaks the merge.

**Change to the plan.** Package 11 lists three generator changes, each under the generator's own identity test:
- the seed rule, which accepts the canonical pair plus the declared variant pairs;
- tier-only types extended to the refit-table producer in slim mode, if option (a) is chosen;
- one job-wide `smartPixelsHeadsAbsent` value.

Also re-estimate package 11 (see LOW 15).

### MEDIUM 6. The strict-closure tolerances of 1e-12 need the same geometry numbers on both sides

**Evidence.**
- The Python rounds the module origins and frames to float32 but keeps `hw` and `hl` as the 10-digit JSON doubles
  (`eval_refitq/spixbits/study.py:42-48`; dumper precision `L1Trigger/Phase3SmartPixels/plugins/SmartPixelsModuleGeometryDumper.cc:64, 114`)
  **(verified)**.
- The existing closure binary loads everything as JSON doubles, without the float32 rounding
  (`L1Trigger/Phase3SmartPixels/test/refitV3NanoClosure.cpp:48-57`) **(verified)**.
- So the frames differ by up to about 5e-11 relative between the two, which already exceeds the "pT from the bending
  angle |Δ| ≤ 1e-12 relative" tolerance **(inferred)**.
- The Python's pT constant is `0.299792458 × 3.8112 / 100` (`emulate.py:78`) **(verified)**. The producer uses the
  float field from the EventSetup (`L1SmartPixelsTrackProducer.cc:944, 964`) **(verified)**. This shifts pT by about
  2.5e-8 relative: harmless for the ranking, which no global scale changes, but a unit-test failure **(inferred)**.

**Change to the plan.** Section 4 states the strict harness's inputs exactly: frames rounded to float32 as
`study.geometry()` does, `hw` and `hl` as the JSON doubles, and the Python's pT constant shipped in the payload.
In-job, the GeomDet values are fine.

### MEDIUM 7. Proof item 2: the tagger driver and its read guard are not "the existing scripts"

**Evidence.**
- `run_prompt_quant.sh` links the predictions of earlier large-sample runs into its output folder
  (`eval_refitq/tagger_sp/run_prompt_quant.sh:36-62`) **(verified)**.
- `quant_shift.py` reads the dxy table from the parametrization folder (`LUT_PATH`, line 192) and checks the shipped
  modules there (line 78-91) **(verified)**.
- `common.py` reads canon_v4 and canon_v5 manifests and its own output folders (line 85-93, 263-336)
  **(verified)**.
- The reduced start-radius path expects grid file names `taggertier_NNN.root` (`quant_shift.py:355`)
  **(verified)**.
- The guard "reads from the pilot's tagger-tier folder and the head-model folder only" would therefore stop the job
  at the dxy table, or the links would bring in other samples' predictions.

**Change to the plan.**
- Package 7 writes a pilot driver: a new script with its own output folder and no prediction links.
- The guard's allowlist is explicit: the pilot tagger tier, the head models, a copy of
  `puppi_dxy_lut_prompt.json`, the tagger configuration and the event split.
- Budget +0.5 day.

### MEDIUM 8. The slim aggregates have no independent reference in a slim-only pilot

**Evidence.**
- In slim sets the seven aggregates are computed in the refit-table producer and stored as track columns (PLAN.md
  section 2.6). The Python feature builder computes them from a hit table (`trackmva.hit_aggregates`, line 259-283)
  **(verified)**. A slim-only pilot has none.
- "Features bit-identical ... against the Python feature builder" then only compares the stored columns with
  themselves.

**Change to the plan.** File 5 of the pilot also runs with `@SPQuantTrackSetsFull`, or with the hit table written
TEST ONLY. Compare the slim aggregate columns with `hit_aggregates` on that hit table: 100 % identical in float32.

### MEDIUM 9. Material or minor is not declared for every pass criterion

**Evidence.**
- Section 4 gives tolerances, but only the track-level widths say "material above 2 sd". The in-job cluster share,
  the 99 % identical-cluster share and the 0.01 σ rule carry no class.
- The fixed points carry an escape clause ("a miss explained by the canon_v5-to-current bridge is minor") with no
  test of the explanation.

**Change to the plan.** Give every criterion of sections 4 and 5 a material or minor label now. Define "explained by
the bridge": the CMSSW `notruncfloat` width differs from the canon_v5 value in the same bin by at least the same
amount, within 1 bootstrap sd.

### MEDIUM 10. The share of clusters near a boundary is estimated too low for the 18.75 µm step

**Evidence.**
- The 16-bit mantissa step of localX is 0.15 µm for |x| ≥ 1 cm. The outer modules (IL3, IL4, outer disc rings) are
  33.85 mm wide, so |x| reaches 1.69 cm (agent memory, D121 module sizes; precision at
  `L1SmartPixelsClusterTableProducer.cc:280`) **(verified** precision; sizes from memory).
- The probability that the stored interval contains a grid boundary is then 0.15 / 18.75 = 0.8 % for those
  clusters, and about 0.5 % averaged over such a module. localY adds about 0.1 % at the 150 µm step
  **(inferred)**.
- Pooled over all layers this is plausibly 0.3-0.4 %, against the 0.5 % gate trigger. The plan's estimate is
  0.1-0.3 %.

**Change to the plan.** Recompute the estimate per layer from the stored bit widths. State that the 0.5 % trigger
applies to the pooled share for trunc4744, and report the per-layer shares.

### MEDIUM 11. The coexist helpers always add both collections; the pilot is prompt only

**Evidence.**
- `addPh3L1SmartPixelsTracks` and `addPh3L1SmartPixelsRefitTables` add the prompt and the extended tables together
  (`DPGAnalysis/Phase3SmartPixelsNanoAOD/python/l1tPh3SmartPixelsNano_cff.py:33-81, 118-152`) **(verified)**.
- Reused as planned, the pilot would schedule the extended variant producers and tables. Without extended models,
  the configuration then refuses (section 2.7) **(inferred)**.

**Change to the plan.** Package 4 gives the helpers (or the tags) a per-collection switch. The pilot composes the
prompt collection only.

## LOW

1. **The normals are dead code for these four scenarios.**
   - Gaussian noise is used only where `noise` is set in the registry entry (`emulate.py:374-378`;
     `registry.py:128-130`, controls only) **(verified)**. The three keys `network_float`, `up_y_7b` and
     `alloc_4444` do not set it **(verified)**.
   - The Box-Muller normals use `log` and `cos`, whose results are not guaranteed bit-identical between numpy on macOS
     and glibc **(inferred)**.
   - Drop the normals from the core, the exporter and the unit tests.
2. **The "always sent" branch for modules outside the refit geometry.**
   - The emulator supports discScope none or sp only (`customizeSmartPixels_cff.py:268-271`), and the v3 geometry
     covers surfaces 1-4 and 11-14 **(verified)**. The branch cannot run under the production posture **(inferred)**.
   - Replace it by an exception.
   - If it stays, reproduce the Python's tile key `max(mi, 0)`, which puts such clusters into module 0's sub-areas
     (`emulate.py:289, 301`) **(verified)**.
3. **Ties in the cap.** `np.lexsort` is stable. Clusters at the same stored position on one module share a hash
   (`emulate.py:52-62, 305`) **(verified)**. Specify a stable sort whose last key is the cluster-table index.
4. **The class test is a selection.** "Class T and |true cot| < 50 in both angles" (`emulate.py:317`)
   **(verified)** is a selection, so it belongs in the list of keys taken at 12 bits.
5. **The stored bit widths need one source.** They are literals in the cluster-table code (`bits(16)`, `bits(12)`)
   **(verified)**, so a configuration check can only see `closurePrecision`. Put the widths in one constexpr
   header, used by the cluster table and the emulator.
6. **The one-sided cost's σ.** Specify it as the table width without the quantization variance, with the prediction
   shifted by the table mean, as `flag_cost` does (`eval_refitq/replay/arms.py:492-512`) **(verified)**.
7. **Input numbering.** "Input 28" is 1-based. The conifer feature index of `spixChi2ITAtOT` is 27
   (`trackmva.py:165-169` order) **(verified)**. State both. The check is also weak: the input is −999 in all training
   (`heads.py:179`) **(verified)**, so no tree can split on it.
8. **The reduced start-radius form, ported literally.**
   - Without per-surface inputs, the Python's accepted flags are zero (`displacement.py:257`) **(verified)**. "Hits
     inside R" and "hits outside R" are then always 0, and "crossed without a hit" equals "crossed inside".
   - Port it exactly, not from `spixLayerHitMask`.
   - Replacing the NaN of a missing crossing in ln(r/R) by −999 places it on the "inside R" side. Consider +999, or
     state the choice.
9. **Corrections to "what slim sets cannot do".**
   - The reduced start-radius head can be retrained in both tiers. Its label is `L1TTrack_tp_vx`, `tp_vy`, from the
     OT truth table, which the tagger tier keeps (`start_radius_slim.py:107, 131`;
     `L1TrackTruthTableProducer.cc:178`) **(verified)**. The plan says study tier only.
   - The six heads' clean label counts wrong accepted hits (`retrain_heads_q.py:153`) **(verified)**. For slim sets
     it needs the cluster links and `L1TSmartPixelsCluster_tpIdx`, which only the study tier has. The plan says
     "also works from slim sets" without that restriction.
10. **`retrain_heads_q.py` is also a shared file.** The two-layer branch changes it (commit `8c168b8`, with
    `ext_scan.py`) **(verified)**. Add it to rule 5 of section 8.
11. **The truth guard should be an allowlist.**
    - "Title contains TRUTH" misses the OT truth table's truth columns ("matched TrackingParticle pt", `genuine`,
      ...; `L1TrackTruthTableProducer.cc:141-178`) and their "otlink truth" copies. The heads producer reads that
      table for `nStubs` **(verified)**.
    - Use an allowlist of the 38 (51) named inputs per table in the heads producer. Also refuse `flags`
      (HIGH 2).
12. **The engine's payload paths.**
    - The engine needs `link_tables.json` and `sizeblind_R_v3.json` from the new `data/smartpixels_outputs/v1`. That
      means a second manifest parameter on the producer, since the refit_v3 manifest must stay unchanged. Name it.
    - The configuration test cannot read `arms.json` from the Python repository. Ship a copy, with its sha256, in the
      payload folder.
13. **Where the refusals run.**
    - "A missing payload or a checksum mismatch" and "a missing head model" refusals belong in the module
      constructors, as `Payloads::load` already does (`SmartPixelsRefitV3.h:167-168`) **(verified)**.
    - In Python they would conflict with `testConfigHygiene.py`'s no-configuration-time-access rule. They would also
      fail at CRAB submission, where the flat model files are not beside the configuration (`makeCrabTaggerTier.py:47-48`)
      **(verified)**.
14. **A full `scram b` compiles another agent's untracked package.** `SmartPixelsStudies/TruthDump/` is untracked in
    the shared area (`git status`) **(verified)**. Build only the touched packages and their dependents.
15. **Effort.** MEDIUM 1, 3, 4, 7 and 11 add to package 4 (+1-1.5 days) and package 7 (+0.5 day), and MEDIUM 5 to
    package 11 (+0.5-1 day). Expect about 27 agent-days, not 24.5 **(inferred)**.
16. **Stale saturation flags.** When the emulator replaces a class-T angle by the network angle, the copied
    saturation flags no longer describe it. Clear them, or document it.

## NIT

1. The plan is dated 21:30 CST but reports "tt07 started at 21:35 CST" (section 8).
2. Package 1: the exported ROOT library cannot be reloaded "through `emulate.Network`", which reads the npz. Say "a
   reader equivalent to `Network.draw`".
3. The OT heads do not depend on the quantization scenario. Drop the quantization level from the OT model path, or
   define it as `notruncfloat` only.
4. "Missing truth" in the list of configuration failures is a ProductNotFound at run time.
5. In the two-layer scores the one-sided cost is added (`gate_stat`). Only the ranking value replaces the neutral +1
   (`arms.py:725-733, 832-834`).
6. `SmartPixelsTruthMissing` "at its end" fails the job after the output file is closed. Grid tooling must read the
   exit code.

## The plan's claims that were checked

**Verified in code.**
- **Fork point.** The rec hits and their truth are shared. The variant producers are `L1SmartPixelsTrackProducer`
  stream modules, which the injector never rewires (`customizeSmartPixels_cff.py:871, 991`). The emulator reads no
  tracklet tracks.
- **What the producer reads.** The truth and the angle knob are read from the rec-hit tag today
  (`L1SmartPixelsTrackProducer.cc:699-705, 1016-1018`). `EventClusters` keeps the table index counter
  (991-1013). Cluster base indices come from the rec hits (976). Output tracks are 1:1 with the OT tracks, keeping
  their stubs (1395-1542, 2573).
- **`SmartPixelsRecHit`.** `setSaturation` overwrites the byte, and six bits are free (`SmartPixelsRecHit.h:87-91,
  113-114`). The checksum pins are in `DataFormats/Phase3SmartPixels/src/classes_def.xml`.
- **Heads producer.** It is a global module and reads 13 + 18 + 7 inputs, the 7 from the hit table
  (`L1SmartPixelsTrackHeadsTableProducer.cc:135-295`). FlatTable reduces the mantissa at `addColumn` (release
  `FlatTable.h:125-133`).
- **Python emulation.**
  - Hash construction and salts, sub-area tiling and clipping, cap ordering, network draw and nearest-bin remap
    (`emulate.py:28-157, 277-355`).
  - The residual library: 1,401,971 float32 entries (`network_residuals.npz`). 58 × 50 = 2,900 true-angle bins.
  - The three registry entries (`registry.py:70-71, 89`) and their translation (`run_scan.py:92-112`):
    `network_float` has the flag mode off.
  - The flagged-angle and one-sided-cost logic (`arms.py:418-475, 492-512, 725-733, 746-840`).
- **Start-radius inputs.** The reduced start-radius head has 51 inputs (`displacement.py:251-262` with no
  per-surface inputs). The current training uses XGBoost's NaN for missing crossing terms (`start_radius.py`,
  `DMatrix` defaults).
- **Git state** (inside the container).
  - CMSSW_20 at `f6ab136a152`, with `makeStreamlinedNano.py` and `doc/RefitStudyProgram.md` modified.
  - CMSSW_17 at `122234c6dc8`, with `RefitStudyProgram.md` modified.
  - Two-layer commits `3051ed6`, `06b469d`, `8c168b8` present. Its production is running (tt08).

**Inferred or not checked.** The CMSSW_17 file counts (442 of 446), the `README_ptcap` fixed points, the lane-hour
and memory estimates, the two-layer task's staged head layout, and the head-model counts were not checked. The
3e-7 engine agreement is from the v3 port closure (memory), not re-measured.
