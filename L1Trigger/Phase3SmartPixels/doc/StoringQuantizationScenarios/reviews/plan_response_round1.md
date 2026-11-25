# Response to plan review round 1

2026-11-20, 22:40 CST. The response to `plan_review_round1.md`, with the revised `../PLAN.md`.

- Every HIGH and MEDIUM finding's evidence was re-read in the code before it was adopted.
- The coordinator ruled on the options of HIGH 1-4, and those rulings were applied.
- LOW and NIT findings were applied in one batch.
- No finding was rejected.

Package numbers changed: a development area (new 2) and a merge (new 9) were inserted. Old → new: 1→1, 2→3, 3→4,
4→5, 5→6, 6→7, 7→8, 8→10, 9→11, 10→12, 11→13, 12→14.

| finding | outcome | PLAN.md section changed |
|---|---|---|
| HIGH 1: like-for-like and head comparison not achievable | adopted (the reviewer's criteria; (b) = the replay re-run on the pilot's own study tier; the denominator = constituents whose tracks chose the same clusters; open question 2 states the consequence for the physicist) | 4 (head level, against the Python route); 5 item 3; 9; 10 question 2 |
| HIGH 2: range flags do not fit the `flags` byte | adopted per ruling (own `rangeFlags` field, sidecar re-pinned, the packed byte and its column unchanged, stale comment corrected, `flags` refused by the heads allowlist); the existing hazard listed separately | 2.5, 2.6, 2.7; package 5; 11 |
| HIGH 3: head inputs 25-27 defined differently | adopted per ruling (the consumer computes them per model set; definition in the manifest; canonical stored totals untouched; three more slim aggregates; summation order pinned by a unit test; head-input check in package 6) | 2.6, 2.7; packages 1, 5, 6, 7; 4 (unit tests, slim aggregates) |
| HIGH 4: shared build area | adopted with change per ruling: a separate development area for the pilot, merged after the gate with an old-build-against-new-build identity check of every canonical column. The area goes on internal disk: the container mounts `/Volumes` read-only (`docker inspect`), so WDMac cannot hold a build area without a mount change, and that change is infrastructure. The old-build reference is a fresh run on the shared area just before the merge; the 2026-11-20 job is a cross-check only, because the shared area has changed since | conclusions; 1; packages 2 and 9; 8 rules 1-3; 9 |
| MEDIUM 1: variant configuration stale or rewired | adopted (derived in `_reconcile` from the canonical producer's final configuration; declared override keys; unique dump path; every tag order tested; a difference outside the keys is material) | 2.6; package 5; 4 (configuration refusals) |
| MEDIUM 2: range group from the original position | adopted (first option: the emulator writes a per-event range-group product computed from the original position; the producer reads it; z = 0 unit test; added planted defect) | 2.1, 2.2, 2.4, 2.5; 4 |
| MEDIUM 3: the per-cluster test tables are not a plain clone | adopted (first option: `L1SmartPixelsClusterTableProducer.cc` gets a separate truth tag, the scope check read from the truth producer, and TEST-ONLY columns behind a switch) | package 5; 4 (cluster level) |
| MEDIUM 4: truth in the slim sets | adopted (explicit slim column list without `tpIdx`, `tpNOTClusters`, `tpNITClusters`; slim OT-link tables left out of `_configureLinkedTruth`; associator sentence reworded; "otlink truth" titles corrected; the cluster-majority match added to the cannot-do list) | 2.1, 2.6; 5; 7 |
| MEDIUM 5: the streamlined generator will refuse | adopted (three generator changes named, each under its identity test; distinct labels for the slim and full refit-table producers; one job-wide `smartPixelsHeadsAbsent`; package re-estimated) | package 13; conclusions table |
| MEDIUM 6: strict tolerances need identical geometry numbers | adopted with change (the harness inputs are stated as the review gives them; the emulator also uses the payload's pT constant in production, so the ranking has one code path) | 2.2, 2.9; 4 (cluster level, strict) |
| MEDIUM 7: the tagger driver and its read guard | adopted (a new pilot driver with its own folder, no prediction links, the start radius from columns, an explicit allowlist; +0.5 day) | package 8; 5 item 2 |
| MEDIUM 8: slim aggregates without an independent reference | adopted (file 5 also runs with `@SPQuantTrackSetsFull`; the aggregates against `hit_aggregates`, 100 % in float32) | package 8; 4 (slim aggregates) |
| MEDIUM 9: material or minor for every criterion | adopted (every criterion in sections 4 and 5 labelled; "explained by the bridge" defined) | 4; 5 |
| MEDIUM 10: near-boundary share estimated too low | adopted with change. The estimate was recomputed per surface from the measured D121 module sizes: `trunc4744` about 0.4-0.6 % pooled, `trunc4444` 0.15-0.3 %. The criterion became "every differing cluster must be a flagged one" (material), with the share reported per surface (minor). The 0.5 % trigger was replaced by a gate entry for a factor-2 miss of the estimate, and open question 2 is now needed before package 3 | 4 (cluster level, in-job); pilot gate; 10 question 2 |
| MEDIUM 11: the coexist helpers add both collections | adopted (a per-collection switch in the tags and the helpers; the pilot is prompt only) | 2.6; package 5 |
| LOW 1: the normals are not needed | adopted (dropped from the core, the exporter and the tests) | 2.2; packages 1, 3; 4 |
| LOW 2: the "always sent" branch for clusters outside the geometry | adopted (replaced by an exception) | 2.2 |
| LOW 3: ties in the cap | adopted (a stable sort with the cluster-table index as its last key) | 2.2; 4 |
| LOW 4: the class test is a selection | adopted (taken at 12 bits as a key) | 2.2 |
| LOW 5: one source for the stored bit widths | adopted (a constexpr header used by the cluster table and the emulator) | 2.2; packages 3, 5 |
| LOW 6: the one-sided cost's σ | adopted | 2.4; 4 |
| LOW 7: input numbering and the input-28 check | adopted (1-based and 0-based stated; the check is marked as weak) | 2.7; package 6 |
| LOW 8: the reduced start-radius form, ported literally | adopted (the zero hit counts are ported as such; the missing-crossing sentinel is −999, with the reason stated) | 2.8 |
| LOW 9: corrections to the cannot-do list | adopted (the start radius can be retrained in both tiers; the six heads in the study tier only, because of their label) | 5 |
| LOW 10: `retrain_heads_q.py` is a shared file | adopted | 8 rule 6 |
| LOW 11: the truth guard as an allowlist | adopted (C++ and the Python reader; `flags` refused) | 2.7; 7 |
| LOW 12: the engine's payload paths | adopted (`seedlessRefitV3.quantPayloadManifest`; a copy of `arms.json` with its sha256) | 2.2, 2.4, 2.9 |
| LOW 13: where the refusals run | adopted (missing payload, checksum and model refusals in the C++ constructors) | 2.4, 2.7; 4 |
| LOW 14: a full build compiles another agent's untracked package | adopted (only touched packages are built) | 1 |
| LOW 15: effort | adopted and restated: about 29 agent-days (25-32), 24 elapsed, 22 h of lane. This is higher than the review's 27 because the development area and the merge check of HIGH 4 add 1.25 days | conclusions |
| LOW 16: stale saturation flags | adopted (cleared wherever the angle value is replaced; no refit code reads them, checked) | 2.2 |
| NIT 1: date against tt07 time | adopted (revision time in the header; section 8 restated at 22:35 CST) | header; 8 |
| NIT 2: reload through `emulate.Network` | adopted ("a reader equivalent to `Network.draw`") | package 1 |
| NIT 3: the OT heads have no quantization level | adopted (no quantization level in the OT model path) | 2.7 |
| NIT 4: "missing truth" is a run-time failure | adopted (moved out of the configuration refusals) | 2.2; 4 |
| NIT 5: the two-layer scores add the cost | adopted (only the ranking value replaces the neutral +1) | 2.4 |
| NIT 6: `SmartPixelsTruthMissing` after the output is closed | adopted (kept at the end of the job, consistent with the refit's guard; grid tooling must read the exit code, as CRAB does) | 2.2 |
| the existing hazard from HIGH 2 (`flags` exposes a TRUTH-ONLY bit under a title without a TRUTH mark) | listed for the physicist as a separate item, with the related "otlink truth" titles; not fixed in this feature | 11 |
