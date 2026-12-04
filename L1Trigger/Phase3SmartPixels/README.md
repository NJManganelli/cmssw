# L1Trigger/Phase3SmartPixels

Phase-3 SmartPixels L1 tracking: the `L1SmartPixelsTrackProducer` (SmartPixels-modified
TTTrack collections: passthrough / regression-smeared / future fitted variants), the
customisation entry points for producing and injecting those collections, and the
standalone STEP1/STEP2 drivers. The companion NanoAOD tables live in
`DPGAnalysis/Phase3SmartPixelsNanoAOD`.

## Setup

Two branches on https://github.com/NJManganelli/cmssw carry the same SmartPixels code:

| release | branch | inputs it reads |
|---|---|---|
| CMSSW_20_1_0_pre1 | `smartpixels-phase3-tier2refit` | the 150X D121 RelVals (GEN-SIM-DIGI-RAW), and anything written by CMSSW_20 |
| CMSSW_17_0_0_pre4 | `smartpixels-phase3-tier2refit-17_0_0_pre4` | the older Phase-2 samples (e.g. Phase2Spring24, CMSSW_14_0_9, GEN-SIM-DIGI-RAW-MINIAOD) |

CMSSW_20 cannot open files written before CMSSW_20 (`io_v1`), and CMSSW_17 cannot open CMSSW_20 files. Our packages are
file-identical on both branches, apart from two class-checksum pins in `DataFormats/Phase3SmartPixels`.

Neither branch is based on its release tag; both carry later commits (cms-sw/cmssw#51503 and the SmartPixels work). A
working area is the release plus 40 package directories at the branch tip. Add them with `git-cms-addpkg`, which works
before the branch is checked out (with warnings). Do not edit `.git/info/sparse-checkout` by hand.

```bash
PKGS="Configuration/Applications Configuration/EventContent Configuration/Geometry Configuration/StandardSequences
DPGAnalysis/Phase2L1TNanoAOD DPGAnalysis/Phase3SmartPixelsNanoAOD DQMOffline/L1Trigger DataFormats/L1TCalorimeterPhase2
DataFormats/L1TCorrelator DataFormats/L1TMuonPhase2 DataFormats/L1TParticleFlow DataFormats/L1TrackTrigger
DataFormats/L1Trigger DataFormats/Phase3SmartPixels DataFormats/StdDictionaries Fireworks/Geometry
HLTriggerOffline/Common L1Trigger/Configuration L1Trigger/DemonstratorTools L1Trigger/L1CaloTrigger L1Trigger/L1TNtuples
L1Trigger/L1TTrackMatch L1Trigger/Phase2L1GMT L1Trigger/Phase2L1GT L1Trigger/Phase2L1ParticleFlow L1Trigger/Phase2L1Taus
L1Trigger/Phase3SmartPixels L1Trigger/TrackFindingTMTT L1Trigger/TrackFindingTracklet L1Trigger/TrackTrigger
L1Trigger/TrackerDTC L1Trigger/TrackerTFP L1Trigger/VertexFinder PhysicsTools/NanoAOD RecoLocalCalo/Configuration
SimDataFormats/Associations SimGeneral/MixingModule SimTracker/TrackTriggerAssociation Validation/RecoHI SmartPixelsStudies"

# CMSSW_20 (D121 RelVals). For CMSSW_17 use CMSSW_17_0_0_pre4 and the branch smartpixels-phase3-tier2refit-17_0_0_pre4.
export SCRAM_ARCH=el9_amd64_gcc13
cmsrel CMSSW_20_1_0_pre1 && cd CMSSW_20_1_0_pre1/src && cmsenv
git cms-init
git remote add njm https://github.com/NJManganelli/cmssw.git && git fetch njm smartpixels-phase3-tier2refit
for pkg in $PKGS; do git-cms-addpkg $pkg; done
git checkout -b smartpixels-phase3-tier2refit njm/smartpixels-phase3-tier2refit
scram b -j 8
scram b runtests          # includes testConfigHygiene, testCrabDatasetCampaign, testRefitModesConfig
```

The payload files of this package (the refit v3 payloads, the SmartPixels emulator models, the output payload, the
PixelAV angle sets, the smear set) are not in the repository. Install the SmartPixels payload set, a folder with a
`manifest.json`, into the area's external data folder, where `edm::FileInPath` finds each file under its usual name
(`data/README.md`):

```bash
python3 L1Trigger/Phase3SmartPixels/test/installSmartPixelsPayloads.py <payload set folder>   # after the first scram b
```

CRAB ships the external folder with `config.JobType.sendExternalFolder = True`, which the generators in `test/` set.
Every other data file is in cms-data or in the release, except the optional track heads' models (next section).

## Version

The SmartPixels simulation version is the pre-release **v2p6pre4**. It is written to every SmartPixels nano as nanoMetadata
`smartPixelsVersion`. From v2p6pre3 the production tier (`@L1TSPStudyNanoBRGBL`) has BR-GBL as the SmartPixels track;
the seedless refit v3 is a study mode. From v2p6pre4 the OT track columns that TTTrack holds as doubles are stored as
doubles, so the nano carries exactly the inputs of the SmartPixels producers. v2p6 is minted only once the downstream networks (track, PF-candidate and jet inputs) are trained
and frozen (the physicist, 2026-11-29). The pre-release v2p6pre1 is tagged
`smartpixels-phase3-digirefit-v2p6pre1` (CMSSW_20) and `smartpixels-phase3-digirefit-v2p6pre1-17_0_0_pre4` (CMSSW_17).
Changelog and class versions: `doc/RefitSidecarSpec.md`.

## Slim tagger tier: production for jet-tagger and track-MVA training

The tier itself (`@SPTaggerTier`: what it keeps, drops and adds) is described in
`DPGAnalysis/Phase3SmartPixelsNanoAOD/README.md`, "Tagger pseudo-nano tier". This section is the recipe.

### Producing it on the grid

`test/makeCrabTaggerTier.py` writes, per mask, a pset (cmsDriver `NANO:@L1TSPTaggerNanoV3+@SPActiveLayers<mask>`) and a
CRAB config. It never queries DAS and never submits, and no configuration reads its input file. The campaign comes from
the `--inputDataset` name:
- `..._STD_D121_.../GEN-SIM-DIGI-RAW` gives `d121`: CMSSW_20, geometry D121, era Phase2C22I13M9, generator inputs made in
  the job;
- `Phase2Spring24.../GEN-SIM-DIGI-RAW-MINIAOD` gives `spring24`: CMSSW_17 only; D110, Phase2C17I13M9, no `nano_l1_hlt`,
  the stored tracker-muon products dropped on input, the generator pruning maps rebuilt in the job. That name pattern
  has not been checked in DAS; if your name differs, pass `--campaign spring24`.
- An unrecognised name needs `--campaign d121|spring24`, and a campaign that contradicts the data tier is refused.

`--tier brgbl` writes the production tier's tasks (`NANO:@L1TSPStudyNanoBRGBL+@SPActiveLayers<mask>`, one per mask
of `--masks`, any but IIII, default AAAA, under `crab_brgbltier`). Each has the BR-GBL sets of its detector scenario:
the nano's default sets (AAAA only: another mask needs `--brgblPayloadTraining`), or those of
`--brgblQuantScenarios`, `--brgblAngleScenarios` (keeping both-angles) and `--brgblPayloadTraining`, which then also
name the task and its work area. Its BR-GBL payload sets are not in the CRAB sandbox: `--payloadTarball` (root:// or
https://) and `--payloadSha256` name a tarball of the payload folders, and the task's wrapper `brgbl_job.sh`
(`config.JobType.scriptExe`) fetches it (xrdcp or curl; exit 82 when that fails), checks its sha256 (exit 80), unpacks
it into the job area's external data folder, checks the manifest of each of the task's sets (exit 81), then runs
cmsRun. The area the task is submitted from must not hold the payload sets in its external folder, which the sandbox
carries. Without a source the CRAB config refuses to be loaded and the tool exits with 3.
`test/makeStreamlinedNano.py --tiers brgbl` writes the same production configuration for a local job (one
`--scenarios` mask, the same BR-GBL set options).

The 2024 production, from a CMSSW_17 area without installed payload sets (one task per mask; the tarball holds the
three masks' `elements_pre4v4_<mask>_trunc4444` sets):

```bash
python3 $CMSSW_BASE/src/L1Trigger/Phase3SmartPixels/test/makeCrabTaggerTier.py --tier brgbl --campaign spring24 \
  --masks AAAA AAAI IAAA --brgblQuantScenarios trunc4444 --brgblAngleScenarios both-angles \
  --brgblPayloadTraining elements_pre4v4 --payloadTarball <root:// or https:// path> --payloadSha256 <sha256> \
  --inputDataset <a Phase2Spring24 GEN-SIM-DIGI-RAW-MINIAOD dataset>
```

The tagger tier, tested first, then in production:

```bash
# test first: one mask, 2 files of 100 events
python3 L1Trigger/Phase3SmartPixels/test/makeCrabTaggerTier.py --masks AAAA --heads $PWD/models \
    --inputDataset /RelValTTbar_14TeV/CMSSW_20_1_0_pre2-PU_150X_mcRun4_realistic_v1_STD_D121_RegeneratedGS_PU_20260917_163358_RV24-v1/GEN-SIM-DIGI-RAW \
    --totalUnits 2 --requestName taggertier_test --outLFNDirBase /store/user/$USER/taggertier/test \
    --storageSite T2_CH_CERN --workDir crab_taggertier_test
crab submit --dryrun -c crab_taggertier_test/AAAA/crab_*.py && crab submit -c crab_taggertier_test/AAAA/crab_*.py
crab getoutput -d crab_projects/crab_<requestName> [--dump]
# production: drop --totalUnits; the default masks are AAAA AAAI IAAA IIII (IIII = the OT-only control, OT heads only);
# run the generator once per dataset
```

- **Local smoke test:** in `crab_taggertier_test/AAAA`, make a 3-line `smoke_cfg.py` that imports
  `taggertier_SPAAAA_cfg`, sets `process.source.fileNames` to one xrootd file of the dataset and `process.maxEvents.input =
  5`, then `cmsRun smoke_cfg.py`.
- **What a good file shows:** about 0.35 MB/event; `L1TExtTrack`, `L1TSmartPixelsExtTrack`, `L1TSmartPixelsExtRefitHit`,
  `L1PFCand`, `L1puppiJetSC4NG`, `GenPart`, `GenJet`; no `L1TSmartPixelsCluster`, `L1TTP` or `L1TOTStub*`;
  `spixRefitVersion` = 3; with `--heads`, the twelve `*_head_*` columns; in the Runs tree, nanoMetadata `smartPixelsVersion`
  = "v2p6pre4", `smartPixelsTier` and `smartPixelsRefit`.
- **Track heads:** the models are not in git. The reference set for v2p6pre1 is on the LPC EOS group area:
  ```bash
  xrdcp root://cmseos.fnal.gov//eos/uscms/store/user/lpcsmartpixelscms/slimtaggertier/v2p6/heads_models_reference_v2p6pre1.tgz .
  tar xzf heads_models_reference_v2p6pre1.tgz          # gives models/ (MANIFEST.json, OT/, SmartPixels/)
  ```
  Pass `--heads $PWD/models`; the generator ships each mask's models in the CRAB sandbox. Without `--heads` the tier has
  no head columns, but every head input is stored, so the heads can be evaluated later.
- **Output:** `<outLFNDirBase>/<primary dataset>/<request tag>/<timestamp>/0000/taggertier_<job>.root` at
  `--storageSite` (defaults `T3_US_FNALLPC`, `/store/user/lpcsmartpixelscms/taggertier/v1`). About 36 MB per 100-event
  file; about 7 s/event on one thread.

### Using it for training

- **One file per mask and job.** Pair masks by event identity (`run`, `luminosityBlock`, `event`), never by job number or
  entry: masks are separate CRAB tasks. Use the events present in every mask you compare; failed jobs leave gaps.
- **Tracks:** `L1TExtTrack` (OT) and `L1TSmartPixelsExtTrack` (refit, same index along axis 1). The per-hit refit records
  are in `L1TSmartPixelsExtRefitHit` (`trackIdx`). The prompt family (`L1TTrack`, `L1TSmartPixelsTrack`) is there too.
- **Truth, for labels and targets only:**
  - on the SmartPixels tracks, the OT track's matched particle: `otTpIdx`, `otTpPdgId`, `otGenuine`, `otLooselyGenuine`,
    `otCombinatoric`, `otUnknown`, `otTpFromHardInteraction`, `otTp_pt/eta/phi0/tanL/charge/rInv/d0/z0`;
  - on the OT tracks, `genuine`, `tp_*` and `tp_rInv`;
  - the selected cluster's particle on the refit hits, `selTpIdx`, which gives the wrong-hit count.

  These replace the dropped `L1TTP` and cluster tables.
- **Columns whose title says `TRUTH-ONLY`** (e.g. the refit hits' `clusterMerged`) are simulation truth. Never use them as
  model inputs. ngtagger-train's `refuse_truth_inputs` enforces this for the track MVAs.
- **Jets:** `L1puppiJetSC4NG` with its constituents (`L1PFCand`, `l1TrackIdx` to the track tables), and `GenJet` for
  labels.
- **Heads:** `L1TExtTrack_head_*` and `L1TSmartPixelsExtTrack_head_*`: `head_clean` = P(clean); `head_d0`, `head_z0`,
  `head_tanl`, `head_rinv`, `head_phi` = log of the predicted error width, with sigma in um (d0, z0), 1e-5 (tanL),
  1e-6/cm (1/R) and urad (phi). They are the extended family only, with prompt and displaced windows split at
  |d0| = 0.02 cm; the features are described in `plugins/L1SmartPixelsTrackHeadsTableProducer.cc` (DPGAnalysis).
- **Old "Trk1GeV" samples** store truth particles above 1 GeV only. Truth columns are therefore missing for lower-pT
  matches, and most SmartPixels clusters get the CNN stand-in angle (91 % of clusters against 29 % on D121; 2.7 % against
  0.9 % of the clusters the refit selects). "AllTP" samples behave like D121.

## Workflows

Two streamlined workflows are provided by
`L1Trigger/Phase3SmartPixels/python/customizeSmartPixels_cff.py`
(the nano tiers, their tables, sizes and cmsDriver lines are summarised in
`DPGAnalysis/Phase3SmartPixelsNanoAOD/README.md`):

- **Coexist (WF1)**: one L1Nano file containing BOTH the standard L1Tracks tables and
  SUFFIXED SmartPixels L1Tracks tables for one or more variants — in-file track-to-track
  comparisons. It never writes the canonical unsuffixed `L1TSmartPixelsTrack`, so it runs on a
  base nano flavor (it refuses the `@SPTrk` flavour, whose content that table is).
- **Co-opt (WF2, canonical)**: the SmartPixels nano add-on flavours (mode + mask tags, see
  `DPGAnalysis/Phase3SmartPixelsNanoAOD`) or `smartPixelsCoopt(process, variant=...)` make the standard
  L1 emulation available on demand and `injectSmartPixelsTrackProducer` rewires every
  downstream consumer of the standard tracklet tracks (GTT input, vertex finder, correlator
  layers, track jets/HT/MET, GMT tk muons, displaced vertices, GT) to ONE SmartPixels variant,
  written as the unsuffixed `L1TSmartPixelsTrack` table. Nano tables are never rewired.
  Comparisons are file-to-file.

## Track-input modes (`trackInputMode`)

The TT truth-association maps are Ref/Ptr-keyed to specific track/cluster/stub
collections; a stale map applied to remade tracks silently passes tracks through
the regression/refit producers unmodified (study-breaking). Both
`smartPixelsCoexist` and `smartPixelsCoopt` therefore take a closed
`trackInputMode` vocabulary of three modes. The pre-rename spellings (`inJob`,
`redigitizePVignorePU`, `fromFile`, `fromFileStubs`) and the `truthSource=`
keyword are **retired, not deprecated**: they raise, and the error names the
replacement. They were warned-about for a transition cycle in which nothing
migrated, so they had become a second vocabulary rather than a migration path.

- **`reemulateL1TrackFinding`** (default) — re-run the full L1TrackTrigger
  chain from the input's STORED digi tier, with all truth associators in-job
  against the stored simlinks. Fresh new-layout tracks with real covariance;
  **pileup is retained** (the stored digis carry it). Requires the
  digi+simlink tier in the input. A job that ALSO schedules a DIGI step is
  refused (signal-only re-digitization would destroy pileup) unless
  `allowSignalOnlyRedigitization=True`.
  Use for: fullnano production on any digi-carrying sample
  (Phase2Spring24 DIGIRECOMiniAOD, D121 RelVals).
- **`useStoredTracks`** — remove all in-process associators; read STEP1-style maps
  straight from the file. Real PU everywhere, but the file's tracks are the old
  (pre-PR#51503) layout so `helixCovMat` is all-zero. Use for: PU studies against
  the file's *own* downstream objects (file L1 jets, etc.), and old-release track
  studies. `seedlessRefit` **cannot** run on such a file: it always starts from the OT
  track's `helixCovMat` and an all-zero one throws `SmartPixelsOTCovMissing`.
- **`rebuildTracksFromStubs`** — rebuild NEW-layout tracks from the file's
  persisted stub tier (`ProducerDTC` → tracklet emulator(s) → re-run track
  associator vs the file's cluster/stub maps); remove only the cluster/stub
  associators, never DIGI. Real PU **and** real per-track covariance, at
  ~2-3 s/event with no pileup re-mixing. `extendedTracks=True` (default) also
  rebuilds the displaced chain. Use for: the primary PU development mode and
  any refit production.

seedlessRefit starts from the OT track's own `helixCovMat`, always. There is no
parametrized alternative: a fixed diagonal is not the OT fit's uncertainty, it
substitutes silently for a missing one, and every measurement that depends on
the OT covariance (window sizing, pull widths, layer ordering, the MS term) is
meaningless under it. So seedlessRefit requires a track collection whose covariance
is real:

| trackInputMode | tracks | seedlessRefit usable? |
|---|---|---|
| `reemulateL1TrackFinding` | fresh, new layout | **yes** (PU retained) |
| `useStoredTracks` | file, old layout | **no** — zero cov; `SmartPixelsOTCovMissing` fires at `endStream` |
| `useStoredTracks` | file, post-#51503 | **yes** |
| `rebuildTracksFromStubs` | fresh, new layout | **yes** (with PU) |

**The ✅ rows are per REBUILT COLLECTION, not per job.** With
`extendedTracks=False`, `rebuildTracksFromStubs` rebuilds only the prompt chain,
so the Extended producer still reads old-layout stored tracks and every extended
OT track is unusable for the refit. This is not special-cased at config time; it fails loudly at
runtime, by design.

## SmartPixels (re)fit modes

The modes are named as their nano mode tags (see `DPGAnalysis/Phase3SmartPixelsNanoAOD`):

- **SeedlessRefit** (`@SPSeedlessRefit`, implemented as producer mode `seedlessRefit`): Kalman
  projection only. The OT track is projected into the IT and refit with IT clusters; no IT
  track is built beforehand; pre-allocated binning may be used to improve latency. Today it
  uses the real pixel digis/clusters with synthesized angle information (the SmartPixels-output
  emulator or the PixelAV payload), with active-layer masks `A`/`I` per ILk+IDk
  (`@SPActiveLayers<mask>`, `smartPixelsActiveLayers`). Configured by
  `SEEDLESSREFIT_DEFAULTS` / `seedlessRefitConfig=`; it emits the refit sidecar below.
  Surfaces: the TBPX layers IL1-IL4 and, unless `discScope="none"`, the discs ID1-ID4 (TFPX
  disks 1-4, the side the track heads to), visited in path order along the OT track
  (`layerOrder`, default outside-in); a disc is on the path when the OT helix meets its plane
  within its radial extent. Disc windows are `windowDiscRPhi` (module-local x) and
  `windowDiscR` (module-local y = radius); disc measurements are the same local x/y plus the
  angles in the module frame. Multiple scattering (`multScattTerm / p` per surface, disc or
  layer) is charged for each surface the OT helix traverses within its module extent.
- **SeedlessRefit v3** (`@SPSeedlessRefitV3`, vocabulary `seedlessRefitV3`, producer mode
  `seedlessRefit` with `seedlessRefitPreset = "v3"`): the port of the Python replay's calibrated
  arm (two-layer hit choice, calibrated material and seed covariance, the angle tables, discs ID1-ID4,
  the 4-sigma window), configured by `seedlessRefitConfig['v3']` and the versioned payload set
  `data/refit_v3/<set>/`. Design, invariants and known limitations: `doc/RefitV3Design.md`;
  re-calibration (e.g. the real sensor's angles): `doc/RefitV3Calibration.md`. The nano marks the
  version per track (`spixRefitVersion`) and per file (nanoMetadata `smartPixelsRefit`).
- **ParallelSeedRefit** (`@SPParallelSeedRefit`, reserved: raises `NotImplementedError`): IT
  seeds are built and fitted purely from IT clusters, in parallel to the OT L1TrackFinder's
  processing, followed by a track-track refit (IT track + OT track).
- **JointSeedFit** (`@SPJointSeedFit`, reserved: raises `NotImplementedError`): seeding in the
  IT, the OT, and IT+OT jointly with all clusters and stubs available, then full track fitting.

Architecture: SeedlessRefit and ParallelSeedRefit can keep the OT L1TrackFinder in place and
add SmartPixels processing boards in series, or partly in parallel with a series join.
JointSeedFit might repurpose the boards or create a joint architecture, but much of its
processing is presumed to need a fully joint system that sees all clusters and stubs
simultaneously.

FPGA-fidelity handles live in `SEEDLESSREFIT_DEFAULTS` (float implementation, every
truncation switchable to chart resolution-vs-fidelity curves): `useAngles`
(`none`/`alpha`/`alphaBeta`, default `alphaBeta`), `maxHitsPerWindow` (combinatorics
truncation, default 8), `maxKFUpdates` (Kalman-update cap, default 8 = every IT surface), and `gainMode`
(`full` default / `lut` table-driven placeholder).

### seedlessRefit sidecar product and RNG scheme

`seedlessRefit` emits a `smartpixels::SmartPixelsRefitSidecar` next to the refit track
collection (same module, same instance label; prompt and extended each emit their own).
It is the single persistent home for every NEW SmartPixels fact absent from the OT-only
`TTTrack`: one `SmartPixelsRefitHitInfo` per attempted layer crossing (residuals,
synthesized angles + sigmas, KF pulls, per-crossing chi2 increments, window multiplicity,
truth-only simlink class + parent angles, and the projection of the unmodified OT track,
`projOT*`) plus one `SmartPixelsRefitTrackInfo` per track (status bits incl. `otCovOK`,
hit/update counts, chi2 totals, OT-vs-refit diagnostics `chi2ITAtOT`, `shiftChi2`, `logDetRatio`). The authoritative contract is
`doc/RefitSidecarSpec.md`; the quantizers and the 16-bit "compact" transmitted
word live header-only in `interface/SmartPixelsTransmittedSubset.h` (the single source of
truth ngtagger-train mirrors). A **1:1 output-sync invariant** (one output track and one
sidecar row per input track, in order) is asserted before `put()` and throws
`cms::Exception("SmartPixelsSyncBroken")` on any size mismatch — so PF/Puppi track refs,
DispVertex indices, and the truth table stay valid row-wise against the refit collection.

The refit itself uses no random numbers. The angle synthesis lives upstream in
`SmartPixelsRecHitProducer` (`spixSmartPixelsRecHits`), whose stochastic part is a hash-based
PRNG deterministic in the cluster inputs, so outputs are event-order-independent and split-job
invariant. No `RandomNumberGeneratorService` is wired for `seedlessRefit`.

Migration of the jet-tagging workflow (STEP1/STEP2 with the NGJet tagger) to
20_1/master is in progress; until that lands, the 15_1_0_pre1 instructions below
remain the reference for jet-tagging studies.

## 15_1_0_pre1 instructions with jet tagging for v2p1 of SmartPixels studies
Follow nominal instructions from installer script
```
#!/bin/bash

CMSSW_VERSION=CMSSW_15_1_0_pre1
CMSSW_FORK=CMS-L1T-Jet-Tagging:for-DPS

scram p CMSSW ${CMSSW_VERSION}
cd ${CMSSW_VERSION}/src
[ "$?" != "0" ] && { echo "Unable to set up CMSSW" >&2 ; exit 1; }
eval $(scram runtime -sh)
git cms-init  --upstream-only -q -y
echo "git cms-checkout-topic -u ${CMSSW_FORK}"
git cms-checkout-topic -u ${CMSSW_FORK}
echo "git remote add fork https://github.com/${CMSSW_FORK%%:*}/cmssw.git -t ${CMSSW_FORK##*:} -f"
git remote add fork https://github.com/${CMSSW_FORK%%:*}/cmssw.git -t ${CMSSW_FORK##*:} -f 2>&1 | grep -v 'new tag.*CMSSW'

git clone --quiet https://github.com/cms-hls4ml/hls4mlEmulatorExtras.git && \
  cd hls4mlEmulatorExtras &&
  git checkout -b v1.1.3 tags/v1.1.3
make
make install
cd ..
git clone --quiet https://github.com/Xilinx/HLS_arbitrary_Precision_Types.git hls

git clone https://github.com/CMS-L1T-Jet-Tagging/FastPUPPI.git -b 15_1_0/L1TSC4NGJetTagger
cd FastPUPPI
git reset --hard 8739780aeb4d7d761fbdb07eed1a77798cd62cfd
cd ../../..
```

Then augment with following (rough) instructions, take care with order, it's all very fragile
```
In src directory:
xrdcp root://cmseos.fnal.gov//store/group/lpcsmartpixelscms/jettagging/L1TSC4NGJetModels/L1TSC4NGJetModels.tar.gz .
xrdcp root://cmseos.fnal.gov//eos/uscms/store/group/lpcsmartpixelscms/toysim/resolution/spixel_smear_all_configs_barrel_CalV1_v2p1_compound.json L1Trigger/TrackFindingTracklet/data/
scram-venv cmsenv
cmsenv
python3 -m pip install --no-binary=correctionlib 'correctionlib>2.6' xxhash
git clone https://github.com/cms-hls4ml/L1TSC4NGJetModel.git
git clone https://github.com/CMS-L1T-Jet-Tagging/hls4ml-jettagger.git
mv hls4ml-jettagger L1TSC4NGJetModel
cd L1TSC4NGJetModel
make install
cd ..
# our customization to try and add in the SmartPixels for input production (step 1) too...
git cms-addpkg L1Trigger/TrackFindingTracklet
scram b clean && scram b -j8
# Make sure the runJetNtuple.py works, if needed point to the built modely by adding
# Patch the tagger path since this one isn't in cms-externals for this version of CMSSW, but we built it manually following https://codimd.web.cern.ch/pB3K4fFiSrmblUHFAMYoxA#
# process.l1tSC4NGJetProducer.l1tSC4NGJetModelPath = cms.string(os.environ['CMSSW_BASE']+"/src/L1TSC4NGJetModel/L1TSC4NGJetModel_v0")
git remote add njmanganelli-fork git@github.com:NJManganelli/cmssw.git
git fetch njmanganelli-fork CMS-L1T-Jet-Tagging_for-DPS_cmssw_15_1_0_pre1_v2p1_smartpixelstrackproducer
git checkout CMS-L1T-Jet-Tagging_for-DPS_cmssw_15_1_0_pre1_v2p1_smartpixelstrackproducer
export SCRAM_CXX_STANDARD=20; export USER_CXXFLAGS="$(correction config --cflags)"; export USER_CXXFLAGS=${USER_CXXFLAGS:s/17/20/};export USER_LDFLAGS="$(correction con\fig --ldflags --rpath)"; env | grep 'USER_CXXFLAGS\|USER_LDFLAGS\|SCRAM_CXX_STANDARD';
scram b
# this base-script is for the regular runJetNtuple.py
cmsRun FastPUPPI/NtupleProducer/python/runJetNTuple.py
STEP1 example:
# smartpixels augmented inputs production with ALL variations currently supported running concurrently so that the faster runJetNtuple can reference them (note the module labels having "W" in the name to separate the regular/extended producer from the version, and the replacement of "0" with "I" for inactive and "1" with "A" for active smartpix layers in correctionlib* modes
cmsRun -n 4 L1Trigger/TrackFindingTracklet/python/runInputs151X_withAllSmartPixelsCollections.py inputFiles=/store/mc/Phase2Spring24DIGIRECOMiniAOD/TT_TuneCP5_14TeV-powheg-pythia8/GEN-SIM-DIGI-RAW-MINIAOD/PU200_AllTP_140X_mcRun4_realistic_v4-v1/2560000/e5b69706-1a56-4df6-b18a-f79a7e4b0001.root outputFile=test.root
STEP2 example:
cmsRun -n 4 L1Trigger/TrackFindingTracklet/python/runJetNTuple_withSmartPixelsInjected.py emulatorMode=correctionlibRegression activeSP=1100
```

## OLD 14_2_0_pre1 instructions
### Ensure good correctionlib version
You must have correctionlib version > 2.2, this has been tested (as of writing) with 2.7 installed in-place of the default available with CMSSW 14. Ensure that an older version is not being picked up or linked against.

### Setup CMSSW
```bash
# Get CMSSW
echo $SCRAM_ARCH
cmsrel CMSSW_14_2_0_pre1
cd CMSSW_14_2_0_pre1/src
cmsenv
# Activate venv
scram-venv cmsenv
cmsenv

# install correctionlib
python3 -m pip install --no-binary=correctionlib 'correctionlib>2.6'

# Setup packages
git cms-init
git cms-addpkg DQMOffline/L1Trigger DataFormats/L1TCalorimeterPhase2 DataFormats/L1TCorrelator DataFormats/L1TParticleFlow DataFormats/L1TrackTrigger DataFormats/L1Trigger DataFormats/StdDictionaries L1Trigger/Configuration L1Trigger/DemonstratorTools L1Trigger/L1TNtuples L1Trigger/L1TTrackMatch L1Trigger/Phase2L1ParticleFlow L1Trigger/Phase2L1Taus L1Trigger/TrackFindingTracklet L1Trigger/TrackTrigger L1Trigger/VertexFinder PhysicsTools/NanoAOD SimTracker/TrackTriggerAssociation
git remote add njmanganelli-fork git@github.com:NJManganelli/cmssw.git
git fetch njmanganelli-fork cmssw_14_2_0_pre1_smartpixelstrackproducer
git checkout cmssw_14_2_0_pre1_smartpixelstrackproducer

# Add L1Nano repo (since merged into CMSSW, but code and instructions need to be adapted to central variation)
cd $CMSSW_BASE/src
git clone git@github.com:cms-l1-dpg/Phase2-L1Nano.git PhysicsTools/L1Nano
cd PhysicsTools/L1Nano
git remote add njmanganelli-fork git@github.com:NJManganelli/Phase2-L1Nano
git fetch njmanganelli-fork vX_1420pre1_gtttracks
get checkout vX_1420pre1_gtttracks
cd -

# compile with C++20, override correctionlib in case it returns -std=c++17, this is a hack until the necessary flags are in a BuildFile.xml
cd $CMSSW_BASE/src
export SCRAM_CXX_STANDARD=20; export USER_CXXFLAGS="$(correction config --cflags)"; export USER_CXXFLAGS=${USER_CXXFLAGS:s/17/20/};export USER_LDFLAGS="$(correction con\fig --ldflags --rpath)"; env | grep 'USER_CXXFLAGS\|USER_LDFLAGS\|SCRAM_CXX_STANDARD'; scram b clean && scram b -j8
```