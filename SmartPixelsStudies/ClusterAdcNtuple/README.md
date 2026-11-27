# SmartPixelsStudies/ClusterAdcNtuple

`SmartPixelsClusterAdcNtuplizer` rebuilds the SmartPixels cluster and rec-hit chain and writes one TTree entry per pixel
cluster.

```bash
cmsRun SmartPixelsStudies/ClusterAdcNtuple/test/runClusterAdcNtuple_cfg.py inputFiles=file:<digi file> maxEvents=5 \
    outputFile=<file>
```

The two rec-hit payloads of `angleSource=payload` are options:

- `angleSet` defaults to the v6 PixelAV angle-response payload,
  `L1Trigger/Phase3SmartPixels/data/spix_angle_response_Conv1D_Full-2bit_v6.json`. It is part of the SmartPixels
  payload set and is found through the CMSSW search path once the set is installed
  (`L1Trigger/Phase3SmartPixels/data/README.md`).
- `noiseSet` defaults to none.

Ntuples made before v2p6 used `spix_angle_response_Conv1D_Full-2bit_v4fixed.json` and `smarthit_noise_v6.json` from a
local directory; pass those files as `angleSet=` and `noiseSet=` to reproduce them.
