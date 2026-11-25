# Four quantization scenarios per detector scenario in the CMSSW SmartPixels nano: implementation plan

Plan only. First written 2026-11-20, 21:30 CST. Revised 22:40 CST after review round 1
(`reviews/plan_review_round1.md`), with the coordinator's rulings on its options; the response is in
`reviews/plan_response_round1.md`. Times are from the machine clock.

Nothing has been implemented, committed or run. The plan builds on the scoping report `README.md` in this folder
(module graph, costs, the nine decisions) and on the physicist's rulings in
`~/smartpixels/.agent-work/sp-review-2026-10/report.md` (entries from 2026-11-20). Every number is marked
**(measured)** (read from logs or files) or **(estimated)** (with its basis). The SmartPixels angles are placeholders
and the cluster network is a stand-in, so nothing in this plan is a design conclusion about the sensor.

Names:
- The four quantization scenarios are `notruncfloat` (Python key `implemented_now`), `truncfloat` (`network_float`),
  `trunc4744` (`up_y_7b`) and `trunc4444` (`alloc_4444`).
- A *track set* is the SmartPixels prompt or extended refitted tracks of one (detector scenario, quantization
  scenario) pair, with their tables.
- The six SmartPixels detector scenarios are AAAA, AAAI, IAAA, AAII, IAAI and IIAA. IIII has no refit and does not
  change.

## Conclusions and sequence

1. **A slim pilot comes first and carries all the new code.**
   - It covers AAAA, the prompt collection, `notruncfloat` and the three trunc scenarios, with slim track sets in
     both tiers. CMSSW produces it on 800 canon_v5 TTbar events.
   - It is built in a **separate CMSSW_20 development area**, so no other task's production ever runs on unreviewed
     code.
   - It must pass a completeness proof whose criteria are fixed now (section 5):
     - closure against the Python at cluster, track and head level;
     - the Python jet-tagger workflow runs from the slim sets alone;
     - tagger inputs built from CMSSW agree with those built from the Python replay on the same events;
     - an explicit list of what slim sets cannot do.
   - The pilot ends with a pause for the physicist. After the gate the code is merged into the shared area, with an
     identity check of every canonical column between the old build and the new one. The rest of the plan depends
     on the pilot where the gate table (section 3) says so.
2. **Sequence.** Effort is in agent working days, including their review rounds. Lane hours are estimated.

   | # | package | effort | lane | can start |
   |---|---|---|---|---|
   | 0 | independent review of this plan (round 1 done, changes applied) | 0.5 | - | done |
   | 1 | payload export from the Python | 1 | 0.2 h | now |
   | 2 | **separate CMSSW_20 development area** (internal disk) | 0.75 | 1.8 h | after the two-layer task's CMSSW productions (section 8) |
   | 3 | rec-hit flags and the output emulator | 3 | 0.7 h | coding now; builds in the area of package 2 |
   | 4 | refit engine settings | 2.75 | 0.5 h | with 3 |
   | 5 | producer plumbing, scenario vocabulary, track-set flavours, cluster, refit and heads tables | 4 | 0.8 h | after 4 |
   | 6 | heads conversion, model layout, head-input check (AAAA, prompt) | 0.75 | 0.4 h | after 1, in parallel |
   | 7 | start-radius head: four AAAA prompt models, C++ evaluation | 2 | 1.0 h | training in parallel; C++ after 5 |
   | 8 | **pilot production and completeness proof** | 3.5 | 3.6 h | after 5-7 |
   | | **pilot subtotal (1-8)** | **17.75** (about 15 elapsed, with the Python work in parallel) | **9.0 h** | |
   | | *pilot gate: report, pause, physicist's go* | | | |
   | 9 | merge into the shared area, old build against new build | 0.5 | 1.0 h | gate; no other task's production running |
   | 10 | AAAI and IAAA, prompt | 1.5 | 2.5 h | 9 |
   | 11 | extended collection: head training and closure | 3 | 4.0 h | training may start at the gate |
   | 12 | two-layer detector scenarios (models from the two-layer task) | 1 | 1.0 h | that task's delivery |
   | 13 | tiers, the 24-pair streamlined job, timing and memory, documentation | 3.25 | 3.3 h | 10-12 |
   | 14 | CMSSW_17 port (file-identical) | 1.5 | 1.5 h | 13 |
   | | **rollout subtotal (9-14)** | **10.75** | **13.3 h** | |
   | | **total** | **about 29 agent-days (range 25-32), about 24 days elapsed (21-28)** | **about 22 h (17-27 h)** | |

   - **Against the first version** (24.5 days, 19 h), the round-1 changes add:
     - the development area and the merge check (+1.25 days, +2.8 h);
     - the producer and flavour package (+1.5 days: derived variant configuration, the cluster-table changes, the
       slim truth content, the per-collection switch, the range-flag field, the head-input definition);
     - the pilot driver (+0.5 day);
     - the generator changes (+0.75 day);
     - the head-input check (+0.25 day);
     - the strict-harness geometry (+0.25 day).
   - **Against the scoping report** (13-19 days, 12-20 h), the plan also contains the pilot proof, the
     extended-collection head training and the slim aggregate path, which the scoping did not cost.
3. **Material and minor are declared in advance** for every package (section 3) and every pass criterion
   (sections 4 and 5). Only a material failure goes back to the physicist. A minor deviation ships, documented in
   the package's output header, and gets no extra review round.
4. **Truth.** The new emulator is the only new reader of truth. Clusters without angle truth keep the CNN stand-in's
   angle in all four quantization scenarios. On samples that store TrackingParticles above 1 GeV only, that is 91 %
   of all clusters, against 29 % on D121 (measured, backport report), and such productions are not comparable with
   the Python study (section 7). Slim sets carry no truth column of their own.
5. **Order with the other running work** (section 8). Builds happen only in the separate area until the merge. The
   shared Python configuration files and `makeStreamlinedNano.py` change only after the Spring24/CMSSW_17 agent's
   last commits to them. The CMSSW_17 port is last.
6. **Open questions for the physicist** (section 10), five of them. Question 2, on the precision of the emulator's
   inputs, decides how strict the closure can be and is needed before package 3. One separate item, a truth-labelling
   hazard that already exists in today's nano, is in section 11.

## 1. Ground rules for every package

- **Code location.**
  - Packages 3-8: the development area of package 2, `~/smartpixels/cmssw/work/quant_dev/CMSSW_20_1_0_pre1/src`
    (`/work/quant_dev/...` in the container), on a new local branch `smartpixels-phase3-quant` made from
    `smartpixels-phase3-tier2refit`.
  - Packages 9-14: the shared checkout `~/smartpixels/cmssw/work/arm/CMSSW_20_1_0_pre1/src`, branch
    `smartpixels-phase3-tier2refit`.
- **Git** runs only inside `cmssw-el9-native-1`. Commits name their paths explicitly and never include another
  agent's uncommitted file. All commits are local; pushing is the physicist's call.
- **Python** goes into `~/smartpixels/ngtagger-train-spixbits` (branch `spixbits`), in new files wherever possible
  (section 8).
- **Heavy jobs** go through the lane (`ops/spheavy`), one at a time.
  - A build or cmsRun first checks that no `cmsRun` runs in the container.
  - Only the touched packages and their dependents are built (`scram b -j` in their directories), never the whole
    area. The shared area holds another agent's untracked package `SmartPixelsStudies/TruthDump`, which a full build
    would compile.
  - After a build, check that the new libraries and plugins exist under `lib/`.
  - No package takes any infrastructure action. On the first symptom it stops and reports.
- **Nano rules.**
  - Table module labels end in `Table`.
  - Nothing is dropped from an existing tier. New content comes from two named flavour tags (section 2.6), added to a
    tier.
  - The canonical set stays byte-identical apart from the head tables the new tags add.
- **Reviews.**
  - Each package gets an independent review of its diff, and pauses for the physicist after every two rounds.
  - LOW and NIT findings are batched into one fix pass without a new round.
- **Wording in documents for the physicist.**
  - Say "detector scenario", "quantization scenario", "SmartPixels cluster" and "index". No invented codes.
  - The position-error handling is implemented exactly as the Python does it, and is not discussed as a difference
    between the scenarios.

## 2. Design fixed by this plan

### 2.1 Module graph

```
shared:  digis -> clusters -> CPE rec hits -> spixSmartPixelsRecHits (+ SmartPixelsRecHitTruth, + angleKnob)
                                      |
         notruncfloat (canonical,     +--> NEW spixSmartPixelsOutputs (one instance, every detector scenario):
         unchanged chain)             |      rec hits, instances "truncfloat", "trunc4744", "trunc4444" (every cluster,
                                      |      original order); one range-group product per event (2.2)
per detector scenario: 2 refit producers (canonical)   +  per trunc scenario: 2 refit producers (prompt, extended)
                                                          reading that instance; truth and knob from spixSmartPixelsRecHits
-> canonical tables, PF/PUPPI/jets/GT (unchanged)        -> track-set tables (slim or full) -> head tables
```

The scoping report had two truth associators per pair. They are dropped (a minor deviation from the scoping,
recorded). Dropping them is safe because the stub-based association they compute is identical to the OT track's:
the refits keep the OT track's stub references (`L1SmartPixelsTrackProducer.cc:2573`), and the associators' only
consumers are the linked TrackingParticle selection and the candidate truth of the unforked chain. This holds for
the stub-based association only. The refit's own cluster-majority match and the per-hit truth do depend on the
quantization scenario; section 2.6 says where they appear.

### 2.2 The output emulator (one implementation of the Python's `emulate.base` and `emulate.emulate`)

**A framework-free core** (`interface/SmartPixelsOutputEmulator.h`, `src/SmartPixelsOutputEmulator.cc`) holds:
- the hash (splitmix64 of run, lumi, event, detId and the float32 bits of localX and localY) and its uniforms, with
  the Python's salts. The Gaussian normals are not ported: these four registry entries never use them.
- the 2.4 mm sub-areas, counted from the module edge with the Python's clipping;
- the class test: the emulator class is T, and |true cot| < 50 in both angles;
- the network draw: true-angle bin, then the nearest populated bin through an exported remap table of 2,900
  entries, then the index start + floor(u × count);
- pT from the bending angle, with the Python's constant 0.299792458 × 3.8112 / 100, shipped in the payload;
- the cap of three clusters per sub-area per event:
  - a stable sort by (sub-area, −pT, hash uniform, cluster-table index), the last key making equal hashes
    deterministic as `np.lexsort` does;
  - a cluster with no bending angle ranks last;
- the position grid with the per-cluster grid offset;
- the link code (surface, ring, the z side of the cluster's original position, facing) and its range group with a
  sign per angle;
- the 4-bit angle codes with underflow and overflow codes.

The strict closure binary uses the same core (section 4).

**An EDProducer**, `plugins/SmartPixelsOutputEmulator.cc`, a global module with one payload copy per job:
- It reads the rec hits and their truth.
- It writes one `SmartPixelsRecHitCollection` per truncated quantization scenario. Each holds all clusters in the
  original DetSet order, so the shared cluster-table indices and the truth alignment stay valid, and a cluster that
  is not sent is flagged.
- It also writes one `std::vector<uint16_t>` per event: the range group and the two signs, packed, in DetSet order.
  These are computed once from the cluster's original position, as the Python does from the cluster table's
  `globalZ` and ring. The refit producers read this product instead of recomputing the link from a quantized
  position, which near z = 0 could cross the link boundary.
- Ring and facing come from TrackerTopology and the geometry. A cmsRun test checks them against the Python's `Links`
  on the geometry dump, and a unit test checks clusters within 75 µm of z = 0.
- Where a cluster's angle value is replaced, the saturation flags are cleared, because they no longer describe the
  value. That is every class-T angle, and every quantized angle in `trunc4744` and `trunc4444`. No refit code reads
  them (checked).
- A cluster on a module outside the refit geometry throws. The emulator's angle source covers discScope none or sp
  only, so such a cluster cannot occur under the production posture.

**Keys at the nano's stored precision** (decision 5). Every input of a *selection* is first rounded with
`MiniFloatConverter::reduceMantissaToNbitsRounding`, at the bit widths of one constexpr header that the cluster-table
producer also uses (today literals: localX and localY at 16 bits, true and CNN angles at 12):
- the hash;
- the class test;
- the true-angle bin;
- the sub-area;
- the cap's pT ranking, with the angle and the global position.

The values that are quantized and fitted are full precision, as decided. Open question 2 offers "every input at
stored precision" instead; package 3 implements whichever answer the physicist gives. A configuration check refuses
a cluster table run with its TEST-ONLY full-precision switch next to the emulator, because the Python closure would
then break silently.

**Decided 2026-11-21 (physicist, open question 2 option (a)): every emulator input at the nano's stored precision.**
The list above is replaced: every value the emulator reads from a rec hit or its truth is first rounded to its stored
width (localX, localY and globalZ at 16 bits; the CNN and true angles at 12; globalR and globalPhi are stored at full
float and are read as they are). The quantized and fitted values of the three trunc scenarios are therefore the
stored-precision ones, and the Python sees exactly what CMSSW used. `notruncfloat` is unchanged (no emulator; the
canonical chain at full precision).

**Settings per quantization scenario.** The emulator settings for each scenario are copied verbatim from the Python
registry entry (`registry.py::arm`, `run_scan.py::build_arm` at spixbits `7c2ccda`). A unit test compares them with a
copy of `arms.json`, shipped with its sha256 in the payload folder, for the keys `network_float`, `up_y_7b` and
`alloc_4444`. `notruncfloat` has no emulator instance.

**Truth handling** (rule in section 7):
- A missing truth product is a ProductNotFound at run time.
- If angleSource is not `emu`, the configuration refuses.
- A job with clusters but no cluster with angle truth throws `SmartPixelsTruthMissing` at its end, as the refit's
  guard does. The output file is then already closed, so grid tooling must read the job's exit code (CRAB does).

### 2.3 Rec-hit flags (`DataFormats/Phase3SmartPixels/interface/SmartPixelsRecHit.h`)

- Accessors for underflow and overflow per angle and for "not sent" use the six spare bits of the existing
  `angleFlags_` byte.
- `setSaturation` keeps the other bits; today it overwrites the byte.
- No data member is added, so the class version and the checksum pins of both release lines should not change. The
  first build confirms this, and a change is material.

### 2.4 Refit engine settings (`interface/SmartPixelsRefitV3.h`, `src/SmartPixelsRefitV3.cc`)

- **New `Config` fields:**
  - the Python's position-error and angle-error modes for these scenarios: the table `sizeblind_R_v3.json`, and the
    per-link mean and width at the predicted cot with the quantization variance at 4 bits;
  - a position variance added to the measurement and to the window covariance (step²/12);
  - a flag mode (off or one-sided).
- **Flagged angles.** A flagged angle never enters the Kalman update. Elsewhere it gets the one-sided cost
  ((edge − predicted)/σ)², which is 0 when the prediction lies beyond the edge. Here σ is the table width without the
  quantization variance, and the prediction is shifted by the table mean, as `arms.py::flag_cost` does.
  - The cost is added in the ranking, in the two-layer scores and in the skip-price comparison (`gate_stat`).
  - In the ranking value it also replaces the neutral +1 (`arms.py::_cands`).
- **`Cluster`** gains the flags and the range group with its signs, from the emulator's product.
- **`Payloads`** loads the new tables through a second manifest parameter, `seedlessRefitV3.quantPayloadManifest`,
  pointing at `data/smartpixels_outputs/v1/manifest.json`. The refit_v3 manifest stays unchanged.
- **Unchanged:** the skip price, the seed model and the material (payload set v1). The variant producers take the
  canonical producer's `payloadManifest`, so a payload set the two-layer task might add reaches their variants
  automatically.
- **Payload refusals** run in the C++ constructors, as `Payloads::load` already does: a missing payload and a
  checksum mismatch.

### 2.5 Producer plumbing (`plugins/L1SmartPixelsTrackProducer.cc`) and the sidecar

- **Truth and knob tags.** There is a new `smartPixelsRecHitTruthInputTag`, defaulting to `spixSmartPixelsRecHits`.
  The angle knob is read from the same label. Today both come from the rec-hit tag.
- **Checks and filling.**
  - The DetSet sizes of the rec hits, the truth and the range-group product must be equal per module.
  - Unsent clusters are skipped when `EventClusters` is filled, but the cluster index counter still advances, so
    `selClusterIdx` keeps pointing into the shared cluster table.
- `spixChi2ITAtRefit` uses the errors the scenario applies.
- **Range flags get their own field.** `SmartPixelsRefitHitInfo` gains `uint8_t rangeFlags` (underflow and overflow
  per angle).
  - The sidecar class is re-pinned (version and checksum in `L1Trigger/Phase3SmartPixels/src/classes_def.xml`, and
    the spec `doc/RefitSidecarSpec.md`). The sidecar is persisted in no nano.
  - The packed `flags` byte and its `flags` column stay unchanged, so the canonical set stays byte-identical.
  - The stale comment "bits4-7 reserved" is corrected: bit 4 is `kClusterMerged` (TRUTH-ONLY) and bits 5-7 are
    reserved.
  - Refit-hit `hasAlpha` and `hasBeta` mean "usable": sent and not flagged.

### 2.6 Track-set content, the per-tier switch, configuration derivation

There are two named flavour tags, composed per tier, so either answer to open question 1 is one configuration change:

| | `@SPQuantTrackSetsSlim` | `@SPQuantTrackSetsFull` |
|---|---|---|
| refit track table `L1TSmartPixelsTrack<Q>` (refit TTTrack columns) | yes | yes |
| refit summary extension (`spix*`) without the refit's own TRUTH-ONLY cluster-majority match (`tpIdx`, `tpNOTClusters`, `tpNITClusters`) | yes | with the match |
| ten hit aggregates as track columns, full float: the seven head inputs 32-38 and the three totals of 2.7 | yes | no (computed from the hit table) |
| `l1TrackIdx` (index of the OT track) | yes | yes |
| the OT track's truth copied (`otTp*`, `otGenuine` …; titled "otlink truth") | no: identical to the canonical set at the same index | yes |
| per-hit refit table `L1TSmartPixelsRefitHit<Q>` | no | yes; range-flag columns in `trunc4744` and `trunc4444` only |
| track → accepted-cluster links `L1TSmartPixelsTrack<Q>Cluster` | yes | yes |
| track → stub links | no: identical to the canonical set's | yes |
| head table (six heads + start radius low/median/high) | yes | yes |

- **Naming.** `<Q>` is `Truncfloat`, `Trunc4744` or `Trunc4444`; the extended tables are named
  `L1TSmartPixelsExtTrack<Q>` and so on. Producer labels follow the existing suffix model, e.g.
  `l1tSmartPixelsTrackProducerWseedlessRefitV3AAAATrunc4744`.
- **Canonical heads.** Both tags also add the canonical `notruncfloat` set's head tables.
- **Per-collection switch.** The tags take a switch per collection, prompt and extended, as do the coexist helpers
  `addPh3L1SmartPixelsTracks` and `addPh3L1SmartPixelsRefitTables`, which today always add both. The pilot composes
  the prompt collection only.
- **The slim OT-link tables** are excluded from `_configureLinkedTruth`. Otherwise it would give them the `otTp*`
  copies the slim definition leaves out.
- **The aggregates** are computed by one function (a header in `DPGAnalysis/Phase3SmartPixelsNanoAOD`) from the hit
  table's stored values.
  - In a slim set, the refit-table producer builds the hit table in memory, writes the ten aggregates as track
    columns and does not put the hit table.
  - In a full set, the heads producer computes them from the stored hit table.
  - The canonical set does not change.
- **Configuration derivation.** The variant producers are re-derived inside `_reconcile` from the canonical producer's
  final configuration, on every reconcile. That includes the reconcile at the end of `smartPixelsNanoParams`, which
  the canonical posture calls in `--customise_commands` after the flavours. Only the declared keys are overridden:
  - the rec-hit tag;
  - the truth tag;
  - the scenario's engine settings and `quantPayloadManifest`;
  - `closureDumpFile`, made unique per label.

  A variant parameter differing outside these keys is material.

### 2.7 Heads: model layout, manifest, input definitions, missing models

- **Layout.**
  - SmartPixels models are at `<modelDir>/SmartPixels/<prompt|ext>/<mask>/<quantization scenario>/<window>/<head>.json`,
    and the start radius at `<modelDir>/SmartPixels/<prompt|ext>/<mask>/<quantization scenario>/start_radius.json`.
  - The OT models do not depend on the quantization scenario: `<modelDir>/OT/<prompt|ext>/IIII/<window>/<head>.json`.
  - The flat form for grid jobs joins the same levels with `_`.
- **`MANIFEST.json`** records for every model:
  - its sha256, training sample and events, recipe and source (repository, commit);
  - whether the training inputs were real refits;
  - the conifer-against-booster check;
  - **the definition of head inputs 25-27**.
- **Head inputs 25-27** (1-based; conifer indices 24-26) are the χ² increment totals in x, y and α.
  - The Python training rounds every per-hit increment to 12 mantissa bits and sums the rounded values in float32
    (`heads.py:169, 177-178`). The CMSSW stored totals sum the unrounded increments.
  - For model sets trained on replay columns (all per-quantization sets, the enlarged `notruncfloat` set and the
    start-radius models), the heads producer computes these three inputs the Python way. In a full set it uses the
    stored hit table (increments stored at 12 bits); in a slim set, the three totals among the ten aggregates. The
    summation follows numpy's float32 reduction over the replay's visit slots (sequential below 8 slots, its
    8-accumulator block otherwise), pinned by a unit test on recorded replay tracks.
  - The canonical stored totals, and the CMSSW-trained reference models (which use them), are untouched.
  - Retraining with the CMSSW definition was the alternative. Not chosen (coordinator's ruling): it would change the
    heads the Python study's results were computed with.
- **Input allowlist.** `L1SmartPixelsTrackHeadsTableProducer` reads only the 38 (start radius: 51) inputs it names,
  per table. Anything else is refused, `flags` included, and so are the truth columns of the OT truth table, which it
  reads for `nStubs`. The Python reader of variant tables uses the same allowlist, plus `refuse_truth_inputs()`.
- **Missing models.**
  - The configuration schedules a head table for every track set unless the set is on an explicit list
    (`smartPixelsNanoParams(..., headsAbsent=[...])`). That list needs the physicist's word per production (open
    question 4). Those sets get no head table, and the job-wide nanoMetadata string `smartPixelsHeadsAbsent` names
    them: one value per job, as the streamlined merge requires.
  - A missing model file or a sha256 mismatch is refused in the heads producer's constructor, naming the
    (collection, detector scenario, quantization scenario). Python cannot check it: configurations must not touch
    files (`testConfigHygiene.py`), and at CRAB submission the flat model files are not beside the configuration.
- **Interface to the two-layer heads task** (`~/smartpixels/cmssw/work/two_layer_heads/`, repository
  `ngtagger-train-twolayer`, commit `3051ed6`). That task delivers the six heads at the four quantization scenarios
  for AAII, IAAI and IIAA, prompt collection, enlarged sample. They come in the npz format and folder layout of
  `parametrization/prompt_v2/heads/per_quantization_enlarged/<quant>_<mask>.npz`; start-radius models come in the
  format package 7 defines. The converter of package 6 consumes both unchanged; their input-25-27 definition is the
  replay's.
- **Transition.** The old two-level layout (`trackHeadModelFile`, `addSmartPixelsTrackHeads`) stays until package 13,
  because the ongoing tagger-tier production preparation (the two-layer task's staged `heads_cmssw_notruncfloat_v2`)
  uses it.
  - Package 13 converts the staged sets byte for byte into the new layout and removes the old function and the old
    paths of its callers.
  - Until then the old function refuses to run when the new tags are composed and would write the same columns.
  - The temporary coexistence is deliberate, and its end is scheduled.

### 2.8 Start-radius head (reduced form) in C++

- **Where and what.** A model kind `startRadius` in `L1SmartPixelsTrackHeadsTableProducer`. It writes `head_startLo`,
  `head_startMed` and `head_startHi`: ln(start radius / cm) at the 16/50/84 % points, floor 0.01 cm.
- **A literal port of the reduced form** of `displacement.threshold_inputs`.
  - The 51 inputs are: the 38 head inputs; |d0| and |d0|/σ(d0); six ln(crossing radius / R) terms; ln R; and the
    four counts.
  - With no per-surface inputs, the Python's accepted-hit flags are zero. So "hits inside R" and "hits outside R" are
    always 0, and "crossed inside R without a hit" equals "crossed inside R". These are ported as such, not from
    `spixLayerHitMask`.
- **Evaluation.** Thresholds 0.01, 0.03, 0.1, 0.3 and 1 cm, plus the track's geometric crossing radii
  (`displacement.crossings` from tanL and z0). Then a running minimum and linear interpolation in ln R
  (`displacement.start_quantiles`).
- **Constants in the model file.** The geometry constants, thresholds, quantile levels and floor travel in the model
  file's metadata.
- **Missing values** are −999 in training and in C++, because conifer and XGBoost route NaN differently. That
  includes ln(r/R) for a surface the track does not cross. −999 places it at the "far inside" end; the trees can
  separate it with one split either way, and −999 is chosen because it is the heads' existing convention.

### 2.9 Payloads (`data/smartpixels_outputs/v1/`, manifest with sha256 and provenance)

- **The network residual library, unchanged:** 1,401,971 pairs (rcotA, rcotB).
  - The pairs are written in the Python's own draw order (a stable sort by true-angle bin), with each bin's start and
    count, the exact bin edges and the remap table of 2,900 entries.
  - About 11 MB, as a ROOT file, like `smartpixels_emu/spix_emu_library_v2.root`.
- **`link_tables.json`**, read by the emulator and the engine.
- **`sizeblind_R_v3.json`.**
- **The pT constant.**
- **A copy of `arms.json`.**
- **Provenance:** spixbits `7c2ccda`, the sha256 of `cache/link_tables.json` and `cache/network_residuals.npz`, and
  the fit sample (canon_v5 AAAA files 1-10, in-sample, files 4 and 6 included, as the bits study notes).

## 3. Work packages

Each package lists what it touches, what it adds, how it is verified, its lane time, and its material and minor
classes, declared now.

### Package 1: payload export from the Python (1 day, 0.2 h lane)

- **Files:** new `eval_refitq/spixbits/export_cmssw_q.py`. The payload folder is staged locally and committed in
  package 3.
- **Adds:**
  - the payloads of 2.9;
  - unit references:
    - the hash and uniforms for 20 inputs;
    - the quantizers at their boundaries;
    - draws on 10⁵ random (true angles, u) triples;
    - pT from the bending angle on 10⁴ inputs;
    - the per-link lookups and the one-sided cost from `arms.py`;
    - the summation of inputs 25-27 on recorded replay tracks;
  - the per-module link table from the geometry JSON.
- **Verified:** a reader equivalent to `Network.draw`, and the Python's own `LinkTables` and `LinkLookup`, reload the
  exported files and reproduce every draw and lookup bit for bit.
- **Material:** a value that differs.
- **Minor:** format and names.

### Package 2: separate CMSSW_20 development area (0.75 day, 1.8 h lane)

- **Where.** The container mounts `/Volumes`, WDMac included, read-only (`/host_volumes`, checked with
  `docker inspect`), so a build area cannot live on WDMac without a mount change. That change would be the main
  agent's call, so it is not proposed. The area goes on internal disk instead:
  `~/smartpixels/cmssw/work/quant_dev/CMSSW_20_1_0_pre1`.
  - About 1 GB, from the shared area's measured `src` 99 MB, `tmp` 651 MB and `lib` 55 MB.
  - Internal disk has 27 GB free; the 12 GB stop rule applies.
- **Setup** (inside the container):
  - `scram project`, `git cms-init`, the fork as a remote;
  - `git-cms-addpkg` of the same package list the shared area holds (Configuration, DataFormats, DPGAnalysis,
    L1Trigger, PhysicsTools, Sim* … as listed by `ls src/*/`). Never by editing the sparse-checkout file;
  - a checkout of `smartpixels-phase3-quant` from `smartpixels-phase3-tier2refit` at its tip of the day;
  - the shared area's local untracked data files copied in, for example
    `L1Trigger/TrackFindingTracklet/data/spixel_smear_all_configs_barrel_CalV1_v2p1_compound.json`, and its known
    local external-data fixes;
  - a build of the checked-out packages.
- **Verified:** before any change, the development area reproduces the shared area's output of one 10-event
  one-scenario AAAA job, both tiers, bit for bit. That run is also the first "old build" reference.
- **Material:** any difference in that baseline.
- **Minor:** build time, disk within 3 GB.

### Package 3: rec-hit flags and the output emulator (3 days, 0.7 h lane)

- **Files:**
  - `DataFormats/Phase3SmartPixels/interface/SmartPixelsRecHit.h`;
  - new `L1Trigger/Phase3SmartPixels/interface/SmartPixelsOutputEmulator.h`, `src/SmartPixelsOutputEmulator.cc`,
    `plugins/SmartPixelsOutputEmulator.cc`;
  - the stored-precision constexpr header, under `DataFormats/Phase3SmartPixels/interface/`, which the cluster table
    adopts in package 5;
  - `plugins/BuildFile.xml`;
  - new `test/testSmartPixelsOutputEmulator.cpp`, with its `test/BuildFile.xml` entry;
  - the payload folder.
- **Adds:** sections 2.2 and 2.3; about 700-900 lines.
- **Verified:**
  - the unit tests of section 4;
  - the build of DataFormats and its dependents, with the new libraries present and the checksum unchanged;
  - a 10-event AAAA smoke run: every instance has the input's cluster count per DetSet, at most three clusters are
    sent per sub-area, and the canonical outputs are bit-identical to package 2's baseline.
- **Material:** a unit test failing after one fix pass; a checksum change; canonical outputs changing.
- **Minor:** run time and memory within ±50 % of the estimate (0.03 s/event; 11 MB plus three rec-hit copies per
  event); names.

### Package 4: refit engine settings (2.75 days, 0.5 h lane)

- **Files:** `interface/SmartPixelsRefitV3.h`, `src/SmartPixelsRefitV3.cc`, `test/testSmartPixelsRefitV3.cpp`,
  `test/refit_v3_unit_reference.json`, and `test/refitV3NanoClosure.cpp`, which gains the emulator core, the new
  settings and the harness geometry of section 4.
- **Adds:** section 2.4; about 300-500 lines.
- **Verified:** the unit references; the strict closure on AAAA file 5, 10 events, for the three trunc scenarios;
  `notruncfloat` bit-identical to today's harness.
- **Material:** any `notruncfloat` change; a strict tolerance missed after one fix pass; a planted defect not
  detected.
- **Minor:** near-tie differences within the declared share.

### Package 5: producer plumbing, scenario vocabulary, track-set flavours, cluster, refit and heads tables (4 days, 0.8 h lane)

**Files:**
- `plugins/L1SmartPixelsTrackProducer.cc`, `interface/SmartPixelsRefitSidecar.h`, `src/classes_def.xml`,
  `doc/RefitSidecarSpec.md` (section 2.5);
- `python/customizeSmartPixels_cff.py`: the vocabulary of the four scenarios with their Python keys; the emulator and
  the variant producer pairs, derived in `_reconcile`; loud errors for an unknown scenario or angleSource other than
  `emu`;
- `DPGAnalysis/Phase3SmartPixelsNanoAOD/python/l1tPh3SmartPixelsNanoFlavours_cff.py`:
  - the two tags with the per-collection switch;
  - the slim OT-link tables left out of `_configureLinkedTruth`;
  - `headsAbsent`;
  - the job-wide nanoMetadata strings `smartPixelsQuantScenarios` and `smartPixelsHeadsAbsent`;
- `python/l1tPh3SmartPixelsNano_cff.py`: cfi defaults, and the per-collection switch of the coexist helpers;
- `plugins/L1SmartPixelsRefitTableProducer.cc`:
  - the slim mode: explicit column list, ten aggregates, no hit product;
  - range-flag columns, for quantized full sets only;
- `plugins/L1SmartPixelsClusterTableProducer.cc`:
  - a separate truth InputTag (default: the rec-hit tag, so the canonical table is unchanged);
  - the discScope and maxLayer check read from the truth producer's provenance;
  - the stored-precision header;
  - TEST-ONLY columns (sent, range group, range flags), written only when a test switch is on. They serve the
    in-job cluster closure's per-instance tables;
- `plugins/L1SmartPixelsTrackHeadsTableProducer.cc`:
  - prompt tables;
  - inputs 25-27 per model set, read from the manifest;
  - the aggregates from track columns;
  - the allowlist;
  - the new layout's path function;
  - model refusals in the constructor;
- the new aggregates header;
- `test/testRefitModesConfig.py`.

**Verified:**
- The configuration tests of section 4, which include every tag order and a later `smartPixelsNanoParams` call.
- A 10-event AAAA job with `@SPQuantTrackSetsSlim` in both tiers, prompt only:
  - the tables are present, and the labels end in `Table`;
  - every set has the OT track count per event, and `l1TrackIdx` is equal along axis 1;
  - the slim track extension has exactly its listed columns;
  - every canonical column is bit-identical to package 2's baseline, except the added head tables;
  - the table set of each tier with the tag contains the set without it.

**Material:**
- a canonical column changing;
- a table missing from a tier;
- a head table silently left out;
- a variant producer reading the canonical rec hits;
- a variant parameter differing outside the declared keys;
- a truth column in a slim set.

**Minor:** wording, table order, nanoMetadata text.

### Package 6: heads conversion, model layout, head-input check, AAAA prompt (0.75 day, 0.4 h lane)

- **Files:** the converter (`tagger_sp/export_heads.py models`, extended to the per-quantization npz files) and a
  staging tool for the new layout.
- **Adds:** 4 quantization scenarios × 6 heads × 2 windows = 48 conifer JSON files from
  `parametrization/prompt_v2/heads/per_quantization_enlarged/` (844 training events, real refits), and
  `MANIFEST.json` with the input-25-27 definition.
- **Verified:**
  - conifer against the booster, |Δ margin| ≤ 1e-5 on the training inputs (material);
  - 38 features (material);
  - no split on input 28 (conifer index 27, `spixChi2ITAtOT`): a cheap check only, since that input is −999 in all
    training;
  - **the head-input check** (run in the development area): CMSSW `writeFeatures` columns for `notruncfloat` against
    `heads.replay_columns` on the same events. They must be equal except the known decision-5 differences, each one
    listed: feature 29 through the 16-bit positions, features 30-31 through the refit, features 32-38 through the
    per-hit increments.
- **Material:** an unexplained feature difference; a conifer mismatch.
- **Minor:** manifest fields.

### Package 7: start-radius head, AAAA prompt (2 days, 1.0 h lane)

- **Files:**
  - Python: a new training entry point. It uses the reduced cumulative recipe of `start_radius.py` and
    `start_radius_slim.py --reduced` (XGBoost, 150 trees, depth 4, falling with ln R), on the inputs of the replay's
    real refits (`heads.replay_columns`) of the enlarged sample, with −999 for missing values and inputs 25-27 in the
    replay definition. One model per pair.
  - C++: section 2.8.
- **Adds:** four models, the C++ evaluation.
- **Verified:**
  - conifer against the booster, |Δ| ≤ 1e-5 (material);
  - C++ against Python on the same stored inputs (section 4, material);
  - the head-level figure reported beside the parametrized out-of-fold version: AAAA today 0.80, beyond the first
    surface against 0.1 cm to the first surface at 10 %. This is reported, not a gate (minor).
- **Material:** a parity failure.
- **Minor:** quality below the parametrized version (844 against 8,500 events, binding by decision 7).

### Package 8: the slim pilot production and its completeness proof (3.5 days, 3.6 h lane)

- **Configuration.**
  - Two one-scenario configurations, study and tagger tier, made with `cmsDriver` from the tier composites with
    `@SPQuantTrackSetsSlim` (prompt only), `--campaign d121` and the canonical posture. The generator
    `makeStreamlinedNano.py` is not used, because another agent is editing it.
  - The heads come from packages 6 and 7.
- **Events.** canon_v5 TTbar D121 PU200 input files 1-3, 5 and 7-10: 800 events, the canon nanos' events.
- **File 5 runs twice more:**
  - with the TEST-ONLY per-cluster output tables (package 5) and the refit closure dumps (unique per producer), for
    the cluster and strict closures;
  - with `@SPQuantTrackSetsFull`, for the independent aggregate check (section 4) and as an early exercise of the full
    tag.
- **The pilot tagger driver** is a new script (`eval_refitq/tagger_sp/pilot_cmssw.sh` and a `track_override` source
    that reads `L1TSmartPixelsTrack<Q>` columns).
  - It has its own output folder and links no earlier predictions.
  - It reads the start radius from the columns, not from `START_DIR`.
  - The lane guard allows reads from an explicit list only: the pilot's tagger-tier files, the head models, a copy of
    `puppi_dxy_lut_prompt.json`, the tagger configuration and the pilot's event split.
- **Lane time:**
  - production: 1.2 h (estimated from the two-layer task's measured 265-391 s per file for three detector scenarios
    at 4 threads);
  - the two file-5 runs: 0.3 h;
  - Python closure: 0.5 h;
  - strict harness: 0.3 h;
  - the tagger build and the small training: 0.8 h;
  - timing and memory on 10 events at 1 and 4 threads: 0.3 h;
  - reruns: 0.2 h.
- **Measured and reported:** s/event, peak RSS, and kB/event per slim set and tier. These replace the scoping
  estimates.
- **Proof:** section 5. The report goes to `PILOT.md` in this folder, followed by the pause.

### Pilot gate: what the rollout depends on

| pilot outcome | consequence for the rollout |
|---|---|
| a consumer the physicist needs reads something no slim set holds (section 5, items 2 and 4) | the slim tag gains that content (a named addition) before package 10; open question 1 is put again with the list |
| head-level closure fails materially | heads retrained on CMSSW output instead of reused: about +1.5 days and +2 h lane in packages 10 and 11 |
| measured near-boundary shares differ from the section 4 estimate by more than a factor 2 | not applicable since 2026-11-21 (option (a) of open question 2: no near-boundary clusters); replaced by the 100 % cluster identity |
| AAAA peak RSS at 4 threads, with three extra pairs, extrapolates to above 12 GB for 18 pairs | before package 13: 3 threads, or the extended variant sets in a second job (to the physicist) |
| measured s/event per extra pair outside ±30 % of the scoping estimate | the 24-pair estimate is reissued before package 13 |
| any material failure of sections 4 or 5 | no merge, no rollout |

### Package 9: merge into the shared area, old build against new build (0.5 day, 1.0 h lane)

- **When.** After the gate, and only when no other task's production uses the shared area or is queued for it.
- **Steps:**
  1. Run the reference on the shared area's current build, just before the merge: the streamlined 10-event job
     (seven detector scenarios, both tiers) at 1 and 4 threads. The job of 2026-11-20 (lane job
     `20261120T230123Z-streamlined-merged-and-refs-10ev`) is a cross-check only; the shared area has changed since.
  2. Merge `smartpixels-phase3-quant` into `smartpixels-phase3-tier2refit` and build the touched packages.
  3. Run the same job without the new tags.
- **Material:** any canonical column differing between the old build and the new one.
- **From here on, in the shared area:** after every build, the same old-against-new check runs before any other
  task's production may use the area. Before a build, confirm that no `cmsRun` is running.

### Package 10: AAAI and IAAA, prompt (1.5 days, 2.5 h lane)

- **Adds:** package 6's conversion (96 models) and package 7's training (8 models) for AAAI and IAAA. No code change.
- **Verified:** the strict closure on 10 events and then 100, the in-job closure on 100 events, and the head level,
  for both detector scenarios, with the tolerances and classes of section 4.

### Package 11: extended collection, head training and closure (3 days, 4.0 h lane): see section 6.

### Package 12: two-layer detector scenarios (1 day, 1.0 h lane)

- **Adds:** the two-layer task's prompt models, converted and staged (3 detector scenarios × 4 quantization scenarios
  × 13 files).
- **Verified:**
  - the strict closure on 10 events for AAII, IAAI and IIAA;
  - head parity;
  - the missing-model refusal tested on a pair without models.
- **Material:** a pair without models and without the physicist's explicit word.
- **Minor:** skip-price fallback shares as the two-layer task reports them.

### Package 13: tiers, the 24-pair streamlined job, timing and memory, documentation (3.25 days, 3.3 h lane)

**Files:**
- `test/makeStreamlinedNano.py`, three changes, each under the generator's own identity test:
  - the seed rule accepts the canonical producer pair plus the declared variant pairs (today it demands exactly two
    matches);
  - if open question 1 is answered "full in the study tier, slim in the tagger tier", the slim and full refit-table
    producers get distinct labels and are accepted as tier-only types;
  - one job-wide `smartPixelsHeadsAbsent` value;
- `--quant-track-sets study=full|slim tagger=full|slim` and the new head layout in `--heads`;
- `test/makeCrabTaggerTier.py`, for the model layout;
- the old head-layout function and its callers, removed, and the staged sets converted;
- the READMEs and `doc/RefitStudyProgram.md`;
- `SMARTPIXELS_VERSION` raised.

**Verified:**
- the 24-pair job (six detector scenarios + IIII, two tiers) on 10 events is bit-identical to its one-scenario jobs
  at 1 and 4 threads;
- 100 events at 1 and 4 threads give s/event and peak RSS;
- table sizes;
- the old-against-new canonical check after the build.

**Material:** an identity failure; peak RSS above 12 GB at 4 threads; a generator refusal bypassed.

**Minor:** time and size within ±30 % of the pilot extrapolation; documentation.

### Package 14: CMSSW_17 port, the last package (1.5 days, 1.5 h lane)

- **Files:** every changed file, file-identical, on `smartpixels-phase3-tier2refit-17_0_0_pre4`. Today 442 of 446
  files are identical and 4 are forced by the release.
- **Verified:**
  - the build, with the checksum pins unchanged except the sidecar's planned re-pin;
  - the unit tests;
  - the link-table test on the D110 geometry (its Inner Tracker is D121's);
  - 10 events of the local Spring24 TTbar, all seven detector scenarios × two tiers;
  - CMSSW_17 against CMSSW_20 on the same D121 file, with the variant sets bit-identical.
- **Material:** a file that must differ beyond the 4 release-forced ones; an identity failure.
- **Minor:** the known Spring24 caveats. The share of clusters without angle truth is reported.

## 4. Closure and unit tests: tolerances and classes fixed before running

Every comparison first asserts that both sides hold the same set of (run, lumi, event), and pairs by it. It also
asserts the same track count per event along axis 1. "(M)" marks a material criterion and "(m)" a minor one.

**Unit tests** (catch2, plus the configuration test; every failure after one fix pass is material):
- the hash and uniforms bit-identical to `emulate.py`;
- the stored-precision keys equal to the nano values on 1,000 clusters of a canon file;
- the sub-area tiling at the module edge and beyond it;
- the position quantizer at phases 0 and 1 − ε, at negative coordinates, with 2^N + 1 values per sub-area;
- the angle quantizer at lo, at hi (an overflow code) and outside the range, with the range group's sign mapping;
- draw and remap on 10⁵ triples: 100 %;
- pT from the bending angle within 1e-12 relative, with the payload constant;
- the cap: ties, equal hashes, a cluster with no bending angle;
- the range group of clusters within 75 µm of z = 0;
- the emulator settings against the shipped `arms.json`;
- the engine's lookups, quantization variance, one-sided cost (σ without the quantization variance), window
  variance, and "a flagged angle never updates";
- the summation of inputs 25-27 against recorded replay tracks;
- a cmsRun test: ring and facing of every IT module against the Python's `Links` (100 %).

**Configuration and constructor refusals** (material if any is missing):
- an unknown quantization scenario;
- angleSource other than `emu`;
- the full-precision cluster table next to the emulator;
- a label not ending in `Table`;
- an existing tier losing a table;
- a variant parameter differing outside the declared keys;
- in the C++ constructors: a missing payload or checksum mismatch, and a missing or mismatching head model without
  `headsAbsent`.

A missing truth product is a ProductNotFound at run time, by construction.

**Cluster level.**
- *Strict.* The emulator core is fed the nano's stored cluster values, on AAAA file 5, 10 events and then 100.
  - Sent flag, sub-area, link code, range group, true-angle bin, draw index, position code indices, angle codes and
    range flags: 100 % identical (M).
  - Decoded positions and angles, and pT from the bending angle: |Δ| ≤ 1e-12 relative (M).
  - The harness reads its inputs exactly as the Python does: module origins and frames rounded to float32 as
    `study.geometry()` does, `hw` and `hl` as the JSON doubles of the geometry dump, and the pT constant from the
    payload. In production the GeomDet values are used, and nothing in the ranking sees that difference.
- *In-job.* The production configuration plus the TEST-ONLY per-instance cluster tables are compared with the Python
  run on the same file's study tier.
  - Every cluster is flagged "near a boundary" when the stored-precision interval of one of its quantized values
    contains a grid or code boundary. The Python computes this exactly from the stored bit widths.
  - Every differing cluster must be a flagged one (M).
  - The flagged share is reported per surface and pooled (m). From the measured D121 module sizes, and assuming
    positions spread uniformly across a module (estimated), `trunc4744`'s localX at the 18.75 µm step alone gives
    about 0.25 % (IL1, IL2), 0.49 % (IL3, IL4) and 0.39 % (ID1-ID4). localY at 150 µm adds 0.04-0.08 %, the angles
    an estimated 0.05-0.15 %. Pooled, about 0.4-0.6 % for `trunc4744` and 0.15-0.3 % for `trunc4444`.
  - With open question 2 answered "every input at stored precision", no cluster is flagged and 100 % must be
    identical (M).
  - **Applies since 2026-11-21** (option (a) decided): the in-job cluster closure is 100 % identical in the integer
    outputs of amendment 3 (M). The near-boundary flag, its share and its estimate above are not used.

**Track level.**
- *Strict* (the extended `refitV3NanoClosure`), the v3 port's rules:
  - forced arithmetic (accepted clusters imposed) ≤ 1e-6 σ per parameter (M);
  - free-running choices differ only at near-ties (ranking margin < 1e-9 relative), in at most 0.1 % of crossings
    (M);
  - per-path counts equal: one-sided cost applied, skips, two-layer branches (M).
- *In-job*, per quantization scenario:
  - **≥ 99 % of refitted tracks with identical accepted-cluster sets**, from the cluster links (M);
  - for those, |Δ parameter| ≤ 0.01 σ for ≥ 99.9 % (M);
  - on the five scan files (500 events), the d0 and z0 68 % widths in the six resolution bins: the paired difference
    between CMSSW and Python ≤ 1 bootstrap sd (m), and material above 2 sd in any bin (M);
  - the `README_ptcap` fixed points (e.g. AAAA d0: `truncfloat` 35.5 µm, `trunc4444` 76.6 µm) within 1 bootstrap
    sd (m). A miss counts as "explained by the bridge" when the CMSSW `notruncfloat` width in the same bin differs
    from its canon_v5 value by at least the same amount, within 1 bootstrap sd. Unexplained misses beyond 2 sd are
    material.

**Head level.**
- *Implementation*, on the same stored columns:
  - features bit-identical in float32 (`writeFeatures` TEST ONLY against the Python feature builder, inputs 25-27 by
    their model set's definition) on 100 % of tracks (M);
  - outputs |Δ| ≤ 1e-5 × max(1, |value|) (M);
  - start radius |Δ ln r| ≤ 1e-4 for ≥ 99.9 % of tracks; the rest only where a quantile falls on a flat part of the
    curve, each one listed (M).
- *Slim aggregates.* The ten aggregate columns of the slim sets, against `trackmva.hit_aggregates` (and the
  input-25-27 sum) on the hit table of the `@SPQuantTrackSetsFull` run of file 5: 100 % identical in float32 (M).
- *Against the Python route* (heads on the replay's tracks of the same events; the replay re-run on the pilot's own
  study tier):
  - The inputs are compared first.
  - Tracks whose 38 (51) inputs are bit-identical in float32: outputs |Δ| ≤ 1e-5 (M).
  - For the other tracks, every output difference is attributed to a named input difference and reported as a
    distribution (m).
  - The share of tracks with any head |Δ| > 1e-3 is reported (m), and is material above 2 % (M).

**Planted defects that must fail the closure** (M if one passes):
- the facing bit flipped;
- the residual sign flipped;
- one draw per event;
- errors not following the quantization;
- flags off;
- the two angles swapped;
- the hash at full precision;
- the cap off;
- the range group taken from the quantized position.

## 5. Pilot completeness proof (pass criteria fixed now)

**Item 1. Closure.** At cluster, track and head level, as in section 4, on AAAA prompt for the three trunc scenarios,
and `notruncfloat` through the extended harness. Pass: every criterion of section 4 marked (M).

**Item 2. The Python jet-tagger workflow runs from the slim sets alone.**
- The pilot tagger driver of package 8 builds the jet inputs for the four quantization scenarios. Candidates are
  re-encoded from the scenario's tracks with the copied `puppi_dxy_lut_prompt.json` and the z0 word.
- It runs one small training: "candidates + track MVA outputs", AAAA, 3 trials per scenario, 800 events.
- Pass (M):
  - the build completes under the read allowlist, with no read of the parametrization, the replay or the study tier;
  - the training completes with finite outputs and a b-against-light AUC above 0.6.

  This checks the path only. The heads are in-sample on these events, and no performance number is quoted.

**Item 3. Like-for-like inputs.** The same builder is fed (a) from the CMSSW slim sets and (b) from the Python replay
re-run on the pilot's own study tier, with the Python heads and start-radius models.
- The denominator is the constituents whose tracks chose the same clusters on both sides. The others are counted and
  listed separately; more than 1 % of them is material, as at track level.
- Track quantities: |Δ| ≤ 0.01 σ per parameter for ≥ 99 % of the denominator (M).
- Candidate dxy and z0 codes are identical, except where a code boundary lies between the two values. The share of
  such codes is reported (m), and is material above 1 % (M).
- Heads and start radius: the section 4 rule "against the Python route" (M above 2 %).

**Item 4.** The list of what the slim sets cannot do, below, goes into the pilot report.

**What each tagger input reads, and where the slim set provides it** (prompt chain; `<Q>` = the scenario):

| tagger input group | columns | from |
|---|---|---|
| event identity | `run`, `luminosityBlock`, `event` | shared |
| jets and constituents | `L1puppiJetSC4_{pt,eta,phi,et}`, `L1SC4JetCands_*` | canonical chain (not forked) |
| candidates (`baseline`) | `L1PuppiCand_{pt,eta,phi,mass,charge,id,puppiWeight,hwEmID,hwTkQuality,l1TrackIdx,hgcClusterIdx}` | canonical chain |
| candidates' `z0`, `dxy` | re-encoded from `L1TSmartPixelsTrack<Q>_{z0,d0}` | slim set |
| `track` | `L1TSmartPixelsTrack<Q>_{rInv,tanL,z0,d0,chi2XYRed,chi2ZRed,chi2BendRed}` | slim set |
| `trkquality` | `L1TSmartPixelsTrack<Q>_trkMVA1` | slim set |
| `trackres` | `L1TSmartPixelsTrack<Q>_{cov_d0_d0,cov_z0_z0,spixNAcceptedHits}` | slim set |
| `vertexdxy_pv` | `L1TSmartPixelsTrack<Q>_{d0,z0}`, `L1Vertex_z0` | slim set + canonical chain |
| `trackheads` | `L1TSmartPixelsTrack<Q>_head_{clean,d0,z0,tanl,rinv,phi}` | slim set |
| `trackstartr` | `L1TSmartPixelsTrack<Q>_head_start{Lo,Med,Hi}` | slim set |
| index check | `L1TSmartPixelsTrack<Q>_l1TrackIdx` = `L1TSmartPixelsTrack_l1TrackIdx` along axis 1; equal counts | slim set |
| labels | `GenJet_*`, `GenVisTau_*`, `GenPart_*` | shared |

**Retraining the heads from CMSSW slim output.**
- The *six track-quality heads* have all their inputs in slim sets: 13 from the OT table, 18 from the track table, 7
  aggregates, plus the 3 totals in the replay definition. Their "clean" label also counts wrong accepted hits
  (`retrain_heads_q.py:153`), which needs the cluster links and `L1TSmartPixelsCluster_tpIdx`. So the retraining is
  possible in the **study tier only**.
- The *reduced start-radius head* can be retrained in **both tiers**. Its label is the production vertex
  `L1TTrack_tp_vx`, `tp_vy` of the OT truth table, which the tagger tier keeps (`start_radius_slim.py:107, 131`).

**What slim sets cannot do:**
- per-crossing diagnostics of a quantization scenario:
  - pulls, residuals and χ² increments per surface;
  - window multiplicities;
  - projections (`proj*`, `projOT*`);
  - choice margins, the two-layer choice, the ranking χ² and the skip price;
  - the selected cluster's quantized values, and which accepted angle was flagged;
- the per-hit truth of the selected clusters (`selHitClass`, `selTpIdx`), so per-surface wrong-hit rates;
- the scenario's own cluster-majority match (`tpIdx`, `tpNOTClusters`, `tpNITClusters`). It can be rebuilt in the
  study tier only, from the cluster links, `L1TSmartPixelsCluster_tpIdx` and the stub truth; a cluster-level
  wrong-hit rate is possible the same way;
- the full-form start-radius head and the displacement heads (second version), which need per-surface inputs;
- the per-cluster outputs (sent flag, codes) of a quantization scenario. No tier stores them. The Python recomputes
  them from the study tier's cluster table (decision 5); the tagger tier has no cluster table.

## 6. Extended-collection heads (package 11: 3 days, 4.0 h lane)

**Starting point.**
- The per-quantization heads of the extended collection exist only on the five scan files: 338 training events,
  `parametrization/v2/heads/per_quantization/`, including the four scenarios.
- The prompt heads use the enlarged sample: 844 training events, TTbar 1-3, 5, 7-10 plus seven H→ττ files.
- No extended start-radius model exists.

**What is trained, for AAAA, AAAI and IAAA:**
- the replay's per-track scans with head inputs, extended collection, at the four quantization scenarios, on the
  further files of the enlarged sample (TTbar 1-3 and the seven H→ττ files), with `ext_scan.py supervise` as the
  prompt `p2x` scans were run;
- 144 head models: six heads × 2 windows × 4 scenarios × 3 detector scenarios (`retrain_heads_q.py`, 20 trials, the
  best by validation information);
- 12 start-radius models (package 7's recipe);
- conversion, manifest, the head-input check and parity (packages 6 and 7);
- the section 4 closure on the extended collection (10 and 100 events, three detector scenarios).

**Cost.**
- The prompt enlarged job, with five quantization scenarios, took 23 min, and one more scenario took 15 min
  (measured, lane jobs `20261114T021309Z-spixbits-prompt-enlarged` and `…-5533`).
- With 1.4 times the tracks (267 against 189 per event, measured), the extended scans and heads take about 35-50 min
  (estimated).
- The start-radius models take 0.5-0.75 h, conversion and checks 0.4 h, the extended closure 1.5-2 h.
- In total 3-4 h of lane and 3 days. Training may start at the pilot gate, in parallel with packages 9 and 10.

**`notruncfloat` on the extended collection** gets the enlarged set by the same recipe (decision 8). Whether today's
canonical `L1TSmartPixelsExtTrack_head_*` columns switch to it is open question 3.

**The two-layer detector scenarios on the extended collection** are not in the two-layer task's commit `3051ed6`,
which is prompt only. Who trains them is open question 4 (+1-1.5 h of lane with the same recipe). Until they exist,
those 36 track sets are refused, or go on an explicit `headsAbsent` list.

## 7. Truth dependence

**Who reads truth.**
- The existing rec-hit producer (angleSource `emu`) decides the angle class.
  - A cluster has angle truth when its dominant charge contributor is a stored, charged TrackingParticle whose helix
    crosses the module plane within `emuTruthMaxHelixDist` of the cluster.
  - The dominant contributor is chosen among contributors that have a TrackingParticle. A minority contributor can
    therefore become dominant when the majority particle is not stored.
- The new emulator is the **only new reader of truth**. It reads the class, and the true cot at 12 bits as a key and
  at full precision as the value.
- The refit producers keep reading truth only for TRUTH-ONLY columns and for the existing guard. The refit engine
  never reads a cluster's class; that is an existing invariant, unit-tested.
- The heads producer reads only its allowlisted inputs.
- The Python readers of variant tables use the same allowlist and `refuse_truth_inputs()`.

**What the truth does, per quantization scenario:**

| | cluster with angle truth (and \|true cot\| < 50 in both angles) | cluster without |
|---|---|---|
| `notruncfloat` | today's emulated angle (truth + Conv1D_Full-2bit response) | today's CNN stand-in angle + its drawn residual |
| `truncfloat` | true cot + a residual from the full-MLP network's library, drawn in its true-angle bin by the hash | today's CNN stand-in angle, unchanged |
| `trunc4744`, `trunc4444` | as `truncfloat`, then quantized per link range (a flagged angle never updates) | the CNN stand-in angle, quantized the same way |
| cap (the three trunc scenarios) | ranked by pT from its network bending angle (truth-anchored) | ranked by pT from its CNN stand-in bending angle; no bending angle ranks last |
| positions | no truth | no truth |

**Samples that store TrackingParticles above 1 GeV only.** On the local Spring24 TTbar "Trk1GeV" the backport report
measured that 0.91 of all clusters have no angle truth, against 0.29 on D121, and 0.027 against 0.009 of the
clusters the refit selects. The consequences:
- In the three trunc scenarios, nine clusters in ten keep the CNN stand-in angle, and the cap decides most sub-areas
  on CNN-stand-in bending angles.
- The link ranges and angle-error tables were fitted on network-float angles of D121 clusters with angle truth, so
  the flag rates change.
- The refit itself is affected little (2.7 % of selected clusters); the cap is affected much more.
- A Trk1GeV and an all-TrackingParticle production of the same events give different trunc-scenario tracks. Neither
  the Python study's numbers nor the D121-trained heads transfer to the Trk1GeV one.
- The per-file share is measurable from the study tier's `tpEmuClass` (TRUTH-ONLY), and the nanoMetadata string
  `smartPixelsQuantScenarios` states the rule. See open question 5.

**Visibility.**
- No new production column is derived from truth.
- The test-only cluster tables carry the class only under a TRUTH-ONLY title.
- The variant track tables say in their table description that their clusters are emulated (true angle + network
  residual for clusters with angle truth).
- Slim sets carry no truth column at all: neither the scenario's own match nor the `otTp*` copies, which are titled
  "otlink truth", not TRUTH-ONLY. Both are reached by index through the canonical set.

## 8. Order relative to other running work on the branch

The state at 22:35 CST (git read inside the container):
- **The two-layer heads task.** It runs its canon productions with the shared CMSSW_20 area's libraries (`run_one.sh`,
  4 threads, 265-391 s and 8.1-8.8 GB per file, measured). H→ττ file 3 started at 22:32 CST; it is the last of the
  listed files. Replay scans and trainings follow in `ngtagger-train-twolayer`. Its commit `06b469d` adds two-layer
  skip-price bins, which may become a new refit payload set.
- **The "Spring24 tau fix and CMSSW17 port" agent.**
  - It has committed `f6ab136a152` (CMSSW_20) and `122234c6dc8` (CMSSW_17), touching `l1tPh3SmartPixelsNano_cff.py`
    and the nano README.
  - Uncommitted, it has `makeStreamlinedNano.py` and `doc/RefitStudyProgram.md` in CMSSW_20, and
    `RefitStudyProgram.md` in CMSSW_17.

**Rules:**
1. **The development area** (package 2) is built only after the two-layer productions are finished. Its setup and
   builds load the shared container's CPU and memory, so they run through the lane like any heavy job. From then
   until the merge (package 9), nothing of this plan is built in the shared area.
2. **Python configuration files.** Package 5 edits `customizeSmartPixels_cff.py`, both nano Python files and four
   plugins in the development area. It waits for the port agent's last commit to `l1tPh3SmartPixelsNano_cff.py`, so
   that the development branch starts from it. Otherwise that agent's later commits are merged in package 9.
3. **The merge** (package 9) waits until no other task's production uses or awaits the shared area, and carries the
   old-against-new check. Every later build in the shared area repeats that check before another task's production
   may run.
4. **Generator and documents.** `makeStreamlinedNano.py`, `makeCrabTaggerTier.py`, `RefitStudyProgram.md` and the
   READMEs change only in package 13, after the port agent has finished both release lines.
5. **A new payload set from the two-layer task** changes nothing in this plan's code: the variants take the canonical
   `payloadManifest`. Package 12 runs on that set.
6. **Python repositories.** New files go into `ngtagger-train-spixbits`. The shared files the two-layer branch has
   changed (`ext_scan.py` and `retrain_heads_q.py`, commit `8c168b8`) are not edited in parallel. Package 11 merges
   that branch first, or uses the unchanged scripts.
7. **The lane.** All lane jobs queue behind the two-layer driver, and nothing is pre-empted.
8. **The CMSSW_17 port** of this feature is the last package (14), after the port agent's own port.

## 9. Risks

- **The in-job closure is distributional under the decided key precision.**
  - Every `truncfloat` cluster input differs slightly between CMSSW and the Python (16-bit positions, 12-bit angles),
    and so does the quantized scenarios' value on boundary clusters. Track parameters then differ at ≤ 0.01 σ, and a
    share of tracks flips a tree split in the heads (estimated ≤ 2 %, not measured).
  - The criteria are written for this, so no failure comes from wording. Open question 2, option (a), removes it.
  - **Resolved 2026-11-21** for the three trunc scenarios (option (a) decided). It remains for `notruncfloat`, whose
    canonical chain fits at full precision: measured floor 5.2 % of tracks with a head |Δ| > 1e-3 (`floor/README.md`).
- **The input-25-27 definition** is handled in the consumer (2.7). The summation order must match numpy's; a unit
  test pins it. A mismatch is material in package 6.
- **The start-radius head trained on 844 real-refit events** is weaker than the parametrized one on 8,500. This is
  binding by decision 7, reported and not a gate.
- **NaN against −999 in conifer:** handled by training with −999.
- **Memory of the 24-pair job:** estimated at 10.5-11.8 GB at 4 threads, against a 12 GB grid request. It is measured
  in the pilot and in package 13.
- **Development-area setup.** It must reproduce the shared area exactly, including untracked local data and the
  external-data fixes. A baseline difference is material in package 2 and stops the plan before any code.
- **Trk1GeV samples:** the trunc scenarios on them are not comparable with the Python study (section 7).
- **Size.** The repository and each grid sandbox grow by about 11 MB for the library and about 9 MB of compressed
  models. Parsing about 0.4 GB of model JSON adds an estimated 10 s of start-up.
- **Payloads fitted in-sample** on canon_v5 files 1-10: documented in the manifest.
- **Python branches diverging** on `eval_refitq/spixbits`: handled by rule 6.
- **No x86 certification build is planned.** One build plus a 10-event identity check would add about 1 h of lane.

## 10. Open questions for the physicist

1. **Which tier gets which track-set form.**
   - (a) Slim in the tagger tier, full in the study tier (proposed; study tier about +7 %, tagger tier 3.9 MB/event
     for the seven files, estimated).
   - (b) Slim in both tiers (tagger 3.9, study 62.8 MB/event).

   Either is one configuration switch. The pilot uses (b), and its list of what slim sets cannot do informs the
   answer.
2. **Precision of the emulator's inputs. Needed before package 3.**
   - (a) **Every input at the nano's stored precision.** The Python then sees exactly what CMSSW used. The cluster
     closure on production files is exact (100 %), and the track and head comparisons are nearly exact: they differ
     only by the engine arithmetic, about 3e-7 relative. Positions move by at most 0.08 µm (half the 16-bit step at |x| up to 1.7 cm) before steps of 18.75 µm
     or more, and true angles by at most 1.2e-4 relative before a network residual of about 1e-2.
   - (b) **As decided: only the selection keys at stored precision**; positions and angles are quantized and fitted at
     full precision. The comparison is then distributional by construction:
     - an estimated 0.4-0.6 % of `trunc4744` clusters (0.15-0.3 % of `trunc4444`) sit near a quantization boundary
       and may get another code, each one identified;
     - every `truncfloat` cluster input differs slightly;
     - the tracks agree to ≤ 0.01 σ, and the heads disagree for an estimated ≤ 2 % of tracks.

   Recommended: (a). Its closure is stronger and the code simpler, with one version of each quantity. The
   `notruncfloat` comparison stays distributional either way, because that chain is unchanged and runs at full
   precision.

   **Decided 2026-11-21 by the physicist: (a), every emulator input at the nano's stored precision.** The measured
   stored-precision floor (Round 2 amendment 2; `floor/README.md`; AAAA file 5, 100 events, 18,884 prompt tracks, mean
   of two draws): the share of tracks with any head |Δ| > 1e-3 is 5.2 % for `notruncfloat`, 5.7 % for `truncfloat`,
   0.37 % for `trunc4744` and 0.10 % for `trunc4444`. Option (a) removes the last three from the CMSSW-against-Python
   comparison; the first stays, because the canonical chain is unchanged.
3. **The canonical extended head columns** (`L1TSmartPixelsExtTrack_head_*`).
   - (a) Switch to the enlarged `notruncfloat` models when package 11 delivers them (decision 8 applied to the
     extended collection; the version marker is raised).
   - (b) Keep today's per-detector-scenario models, and put the enlarged set into new columns.

   Recommended: (a).
4. **Gaps in heads at production time.**
   - Extended heads of AAII, IAAI and IIAA: (a) added to the two-layer task (same recipe, about +1-1.5 h of lane);
     (b) trained in package 11. Recommended: (a).
   - A pair still without models when a production starts: (a) wait; (b) produce with an explicit, recorded
     `headsAbsent` list. Recommended: (a).
5. **Samples that store TrackingParticles above 1 GeV only.**
   - (a) Quantization scenarios only on all-TrackingParticle samples.
   - (b) Also on Trk1GeV samples, labelled "not comparable to the Python study".

   Recommended: (a). It decides which Spring24 datasets get the four quantization scenarios.

## 11. Separate item for the physicist (outside this feature, found in review round 1)

Today's canonical refit-hit tables have a truth-labelling hazard: the packed `flags` column
(`L1TSmartPixels[Ext]RefitHit_flags`) carries bit 4 = `kClusterMerged`, which is TRUTH-ONLY. Its title names bits 0-3
only and has no TRUTH mark (`L1SmartPixelsRefitTableProducer.cc:175, 237`, `SmartPixelsRefitSidecar.h:185`), so the
title-based guard `refuse_truth_inputs()` cannot see it. It is not a head input today.

A related case: the `otTp*` copies and the OT truth table's columns are titled "otlink truth" or "matched
TrackingParticle …", not TRUTH-ONLY.

This plan does not change either; it uses allowlists so that its own readers are safe. Options:
- (a) mark the `flags` title TRUTH-ONLY (bit 4) and add the TRUTH-ONLY mark to the "otlink truth" and OT truth
  titles (title changes only, no value changes, recommended);
- (b) leave both as they are, documented.

## Sources read

- `README.md` (this folder); `reviews/plan_review_round1.md`.
- `report.md`, entries 2026-11-17 to 2026-11-20.
- `doc-archive/spix-bits-refit-study/RUNSHEET_tagger_prompt.md`, `results/ptcap/tagger_input_sets_prompt.md` and
  `COLLECTIONS.md`.
- `doc-archive/backport-validation/README.md` (sections 6-7) and `doc-archive/streamlined-production/README.md`.
- Python (spixbits `7c2ccda`):
  - `eval_refitq/spixbits/{emulate,registry,run_scan,start_radius,displacement,prompt_enlarged,heads,study,retrain_heads_q}.py`;
  - `eval_refitq/replay/arms.py`;
  - `eval_refitq/tagger_sp/{run_prompt_quant.sh,quant_shift.py,common.py,start_radius_slim.py,export_heads.py}`;
  - `src/ngtagger/data/{features,nano}.py`, `src/ngtagger/train/trackmva.py`.
- CMSSW at `f6ab136a152`:
  - `SmartPixelsRecHit.h`, `SmartPixelsRecHitTruth.h`, `classes_def.xml`;
  - `SmartPixelsRefitV3.h`, `SmartPixelsRefitSidecar.h`;
  - `L1SmartPixelsTrackProducer.cc`, `SmartPixelsRecHitProducer.cc`;
  - `L1SmartPixels{TrackHeads,OTTrackLink,Refit,Cluster}TableProducer.cc`;
  - `l1tPh3SmartPixelsNano{,Flavours}_cff.py`, `customizeSmartPixels_cff.py`, `l1tPh2TrkNanotables_cff.py`;
  - `makeStreamlinedNano.py`, `makeCrabTaggerTier.py`, `refitV3NanoClosure.cpp`, `testConfigHygiene.py`;
  - `FlatTable.h`.
- The container's mounts (`docker inspect`, read only).
- The D121 module sizes in `~/smartpixels/cmssw/work/otstub_arm/spix_module_geometry_D121.json`, from which the
  per-surface near-boundary estimates were computed (script in the session scratchpad).
- Two-layer task: `run_one.sh`, `heads_driver.sh`, `tools/stage_heads.py`, the logs, commits `3051ed6`, `06b469d`,
  `8c168b8`.
- Lane manifests `sp_jobs/20261114T021309Z-…` and `20261114T045715Z-…`.

## Round 2 amendments (2026-11-21, 09:25 CST; these take precedence over the text above)

Adopted from `reviews/plan_review_round2.md`. No implementation has started.

1. **Development area entry (HIGH 1).** Package 2 creates `/work/quant_dev_env.sh` (the `spx_arm_env.sh` wrapper
   pointed at `/work/quant_dev/CMSSW_20_1_0_pre1/src`, same `SITECONFIG_PATH`). Every build and `cmsRun` of packages
   2-8 goes through it and asserts `$CMSSW_BASE = /work/quant_dev/CMSSW_20_1_0_pre1` first. Until package 9, a build
   with the shared area as `CMSSW_BASE` is a material violation. Outputs go to `/work/quant_dev/out`.
2. **Head comparison threshold (HIGH 2).** The fixed 2 % threshold is withdrawn. Before package 6, measure the
   stored-precision floor in Python (about 0.5 h of lane): replay one scan file with every stored position and angle
   redrawn uniformly inside its stored-precision interval, keys and hash untouched; record the share of tracks with
   any head |Δ| > 1e-3, per quantization scenario including `notruncfloat`. Material: CMSSW-against-Python share
   above the floor by more than 2 percentage points, or head validation information lower on the CMSSW route by more
   than 2 bootstrap sd (paired by event). The per-track share is reported (minor).
3. **In-job cluster closure (MEDIUM 1).** Compares integer outputs only: sent flag, sub-area, link, range group,
   true-angle bin, draw index, position code indices, angle codes, range flags. The code indices and angle codes are
   written as TEST-ONLY columns. The emulator takes module half-width and half-length from the payload's per-module
   table (package 1), not from the GeomDet.
4. **Resolution-width criterion (MEDIUM 2).** Per detector scenario and quantization scenario: one global test of the
   12 width differences with their bootstrap covariance, material if p < 0.01; per bin material only above 3.2 sd;
   z-values reported (minor).
5. **Package 6 head-input check (MEDIUM 3; criterion rewritten by the physicist's ruling of 2026-11-21, item 4 of
   "Rulings of 2026-11-21").** Run on a study tier of the same events with the cluster table at full precision
   (`closurePrecision`). Material: every head input the refit does not compute agrees to 1e-6 relative, except tracks
   whose hit choice differs at a near-tie, each listed. These are the OT track's inputs 1-13 and the refit's counts and
   constants (19-24, 28, 32 the number of angles, 35 the mean window multiplicity). Reported, not gated: the
   float32-level differences of the inputs the refit computes (14-18, 25-27, 29-31, 33, 34, 36-38), as their measured
   distribution. The stored-precision comparison is a reported distribution (minor).
6. **Package 13 (MEDIUM 4).** If the study tier carries full sets and the tagger tier slim sets: distinct labels per
   form for the refit-table, heads and OT-link producers; the refit-table, OT-link and track-to-stub link producers
   accepted as tier-only types. No nanoMetadata string names the form per tier.
   - *Note, 2026-11-21 (shared branch commit `d98c824dfbb`):* `makeStreamlinedNano.py --heads` now adds the track
     heads to every tier, the study tier included, and the merge no longer treats the heads producer as a tier-only
     module. Under option (a) of question 1 the heads producers still differ between tiers (inputs from the hit table
     in one, from the track aggregates in the other), so package 13 must make them tier-only again under distinct
     labels, or give both forms one input definition (the three replay-definition totals as track columns in both
     forms, section 2.7, would allow that).
7. **Package 2 setup order (MEDIUM 5).** `scram project`, `git cms-init`, fetch `smartpixels-phase3-tier2refit` from
   the shared area's local repository, create and check out `smartpixels-phase3-quant` from it, then `git cms-addpkg`
   with the shared area's package list. The baseline compares every column of every table, paired by
   (run, lumi, event).
8. **LOW items 1-6** are taken as written (rounding saturation emulated in the unit test and slot width asserted
   below 8; range-group size check against the rec hits' data size; named `smartPixelsNanoParams` keys; distinct
   names for the replay-definition totals; package 9 re-run of the 10-event variant job). Removing the development
   area and its branch after package 9 needs the physicist's word and is not done automatically.

Cost change: +0.5 h lane and about +0.25 agent-day for the floor measurement; the rest is criteria wording.

## Decision of 2026-11-21: every emulator input at stored precision (open question 2)

Recorded 2026-11-21, 09:45 CST (machine clock). The physicist chose option (a) of open question 2. The criteria that
assumed option (b) change as follows; everything else stands.

1. **Section 2.2.** Every emulator input is read at its stored width (localX, localY, globalZ 16 bits; CNN and true
   angles 12 bits; globalR, globalPhi full float as stored). The quantized and fitted values of the trunc scenarios are
   the stored-precision ones.
2. **Cluster level, in-job (section 4, amendment 3).** 100 % identical integer outputs (M). The near-boundary flag and
   its estimated share are not used, and the pilot-gate row on near-boundary shares is void.
3. **Head level against the Python route (section 4, section 5 item 3, amendment 2).** The stored-precision floor is
   zero for the three trunc scenarios: their CMSSW and Python inputs agree except for the engine arithmetic. Material:
   a CMSSW-against-Python share of tracks with any head |Δ| > 1e-3 above 2 % (floor 0 + 2 percentage points), or head
   validation information lower on the CMSSW route by more than 2 bootstrap sd (paired by event). For `notruncfloat`
   the measured floor (5.2 %) applies wherever its full-precision chain is compared with the stored-precision replay;
   that comparison is reported (m), and its strict checks are the strict harness and the package-6 head-input check
   at `closurePrecision` (amendment 5).
4. **Section 9, first risk.** Resolved for the trunc scenarios; stays for `notruncfloat`.
5. **Unchanged:** the track-level in-job criteria (≥ 99 % identical accepted-cluster sets, 0.01 σ), now expected to
   hold with a wide margin; the candidate-code criterion of item 3.

## Rulings of 2026-11-21 on arithmetic details (physicist, during the pilot)

1. **χ² totals (head inputs 25-27).** CMSSW sums the per-hit increments plainly, left to right in visit order, in
   float; the Python takes the same definition (`heads.replay_columns`: an explicit left-to-right float32 loop over the
   visit slots), and the heads that read these inputs are regenerated and retrained where the inputs change. No C++
   imitates numpy's summation.
2. **The general rule.** Where the Python and CMSSW differ in an arithmetic detail, the Python takes the plain or
   CMSSW definition and the inputs are regenerated, rather than C++ imitating a Python or numpy detail. Applied:
   `heads.round_mantissa` becomes NanoAOD's rounding (`MiniFloatConverter::reduceMantissaToNbitsRounding`, which does
   not carry into the exponent), so the per-quantization-scenario models' inputs 25-27 and 32-38 are computed from the
   per-hit increments exactly as the refit-hit table stores them ("hitsum" definition). Ports of decided definitions
   (the dithered quantizer, the hash, the network draw, the cap, the refit's one-sided cost) are not imitations and
   stay.
3. **Reference files and data.** No reference file and no MB-sized data enters the CMSSW source tree: the unit
   references stay outside (the test skips without them); the output payload lives in an external data area found
   through the CMSSW search path; the head models stay in a model directory passed by path.
4. **The head-input criterion (amendment 5).** The pilot measured that the in-job Python replay at full cluster
   precision reproduces the refit-computed head inputs only to float32 level (parameters: median 2e-8 relative, at most
   4e-5; differences of nearly equal numbers and χ² quantities larger, e.g. input 17 median 5e-6, input 29 median 6e-5),
   because the replay reads float32 module frames. The physicist ruled the approximation fine: the criterion covers
   only the inputs the refit does not compute, and the refit-computed ones are reported. No stricter harness, no
   double-precision frames, no lookup table.

## Rulings of 2026-11-22 on the pilot gate (physicist)

1. **The two resolution-width bins above 3.2 sd: accepted as-is, a documented minor deviation.** truncfloat, |η|
   1.8-2.4, pT ≥ 5 GeV, d0: 26.490 against 26.488 µm (+0.0017 ± 0.0005 µm, z = +3.20). trunc4444, |η| 1.1-1.8,
   pT ≥ 5 GeV, z0: 84.829 against 84.832 µm (−0.0024 ± 0.0007 µm, z = −3.21). The global tests pass (p 0.21 and 0.32).
2. **notruncfloat in the like-for-like tagger-input check: reported, not gated.** 97.75 % of the denominator is within
   0.01 σ, against 99 %. The physicist's reason: "acceptable as a limitation, it's only for estimating the difference
   between 'ideal' and realistic 'truncation' effects so it doesn't need highest accuracy".
3. **Head validation information: the declared validation events stay the gate.** The test events are not important
   unless a model has deviated significantly.
   - On the test events, one entry is below −2 sd: trunc4444, displaced window, tanL head, −2.59 sd.
   - It is 1 of 42 entries examined on the test events: 3 gated quantization scenarios × 2 windows × (6 heads + the
     regression sum). About 1 is expected below −2 sd by chance.
   - On all events, 1 of 42 is below −2 sd: trunc4744, displaced, regression sum, −2.36.
   - On the validation events, none is.
4. **The extended strict comparison of the refit arithmetic (package 4's strict harness): dropped.**
5. **Known open difference, not gated.** CMSSW's χ² totals are sums of the unrounded per-cluster values. The Python
   replay (`heads.replay_columns` after `33fe822`) rounds each to 12 bits and then sums, and so matches CMSSW bit for
   bit on only 0.2-1.0 % of tracks (found by the track MVA retraining agent). The Python definition to move to is
   "sum, then round". `heads.py` is not changed now: the track MVA input list is being revised, and the file is
   touched then.
