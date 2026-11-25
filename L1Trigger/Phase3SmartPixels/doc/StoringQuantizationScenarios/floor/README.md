# Stored-precision floor of the head outputs

2026-11-21, 09:45 CST (machine clock). PLAN.md, Round 2 amendment 2. Pre-registration: `PREREG_floor.txt` (written
before the run). Numbers: `floor_AAAA_f05.json`. Code: `ngtagger-train-spixbits/eval_refitq/spixbits/precision_floor.py`.
The angles are placeholders and the cluster network is a stand-in: nothing here is a statement about the sensor.

## Conclusions

1. **The floor** (share of prompt tracks with any of the six head outputs changing by more than 1e-3 when every stored
   position and angle is redrawn inside its stored-precision interval; mean of two draws, AAAA file 5, 100 events,
   18,884 tracks):

   | quantization scenario | seed 1 | seed 2 | floor |
   |---|---|---|---|
   | `notruncfloat` | 5.25 % | 5.15 % | **5.2 %** |
   | `truncfloat` | 5.63 % | 5.78 % | **5.7 %** |
   | `trunc4744` | 0.34 % | 0.41 % | **0.37 %** |
   | `trunc4444` | 0.08 % | 0.12 % | **0.10 %** |

   The two draws agree within the binomial spread (about 0.16 percentage points at 5 %).
2. **What it means under the decision of 2026-11-21** (every emulator input at stored precision): the CMSSW trunc
   scenarios see the stored values, so this floor does not enter their comparison with the Python (floor 0, material
   above 2 %, PLAN.md "Decision of 2026-11-21" item 3). The `notruncfloat` floor of 5.2 % stays: the canonical chain
   fits at full precision, and the enlarged `notruncfloat` heads were trained on the stored-precision replay.
3. **Where the floor comes from.** In `notruncfloat` and `truncfloat` almost every track's inputs move (99.8 %), and
   about 5 % cross a tree split by more than 1e-3; the median change of those is 0.015 in a margin. In `trunc4744` and
   `trunc4444` the grid absorbs the perturbation: only 0.4-0.5 % and 0.1-0.2 % of tracks have any input changed (a
   cluster moved across a code boundary), but those change by 0.15-0.27 in a margin (median).
4. **Found on the way:** the replay's visit-slot width is 8 in all ten 10-event chunks of this AAAA file, so numpy
   summed the float32 χ² totals pairwise; 0.8-1.0 % of refitted tracks had a total that differs at the last bit from a
   left-to-right sum. *Superseded by the physicist's ruling of 2026-11-21:* the Python now sums left to right
   (`heads.replay_columns`), as CMSSW does, and the affected heads are retrained (PLAN.md, "Rulings of 2026-11-21").

## Method

- Replay: `ext_scan`'s per-arm path (`emulate.base`, `emulate.emulate`, `arms.run_arm`, `heads.replay_columns`,
  `heads.matrix`) on the prompt collection, registry entries `implemented_now`, `network_float`, `up_y_7b`,
  `alloc_4444`.
- Perturbation: localX and localY at 16 mantissa bits, localCotAlpha, localCotBeta and the two true angles at 12 bits,
  each redrawn as v + u × step, u uniform on [−1/2, 1/2), step one unit of the stored mantissa; zeros and −999
  sentinels kept. Untouched: the hash, the sub-area, the class test, the true-angle bin, the cap's pT ranking, the
  has-flags. The network residual drawn for a class-T cluster is the same row; only the true angle it is added to moves.
- Heads: `parametrization/prompt_v2/heads/per_quantization_enlarged/<key>_AAAA.npz`, margins of the six outputs.
- Cross-check: the unperturbed inputs equal the inputs stored by scan p2 for the same file in float32 for 100 % of
  the 18,884 tracks in all four scenarios.
- Lane: job `20261121T153605Z-sp-precision-floor-f05-9568`, 368 s, peak 2.69 GB. Two 10-event development jobs before
  it (38 s and 29 s, peak 1.93 GB and 1.82 GB); the first stopped on my slot-width assertion, which became the
  measurement in conclusion 4.
