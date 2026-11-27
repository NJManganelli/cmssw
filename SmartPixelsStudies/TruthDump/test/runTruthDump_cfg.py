"""Truth dump of every particle crossing an inner-tracker pixel module (SmartPixelsTruthDumper) to flat TTrees, on a geometry built without alignment.

  cmsRun runTruthDump_cfg.py sample=relval maxEvents=2 outputFile=truthdump.root
"""
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing

SAMPLES = {
    "relval": dict(
        files=["file:/host_volumes/NJM256GBSD/smartpixels-cmssw-testfiles/"
               "RelValTTbar_14TeV_PU_150X_mcRun4_realistic_v1_STD_D121_RegeneratedGS_PU-v1_file1.root"],
        geometry="Configuration.Geometry.GeometryExtendedRun4D121Reco_cff",
        era=("Configuration.Eras.Era_Phase2C22I13M9_cff", "Phase2C22I13M9"),
    ),
    "spring24": dict(
        files=["file:/host_volumes/WDMac/smartpixels_scratch/inputs_140X/"
               "TT_TuneCP5_14TeV-powheg-pythia8_PU200_Trk1GeV_140X_mcRun4_realistic_v4-v2_file1_100evts_numEvent100.root"],
        geometry="Configuration.Geometry.GeometryExtendedRun4D110Reco_cff",
        era=("Configuration.Eras.Era_Phase2C17I13M9_cff", "Phase2C17I13M9"),
    ),
}

o = VarParsing("analysis")
o.register("sample", "relval", VarParsing.multiplicity.singleton, VarParsing.varType.string,
           "relval | spring24 (sets input file, geometry and era)")
o.register("skip", 0, VarParsing.multiplicity.singleton, VarParsing.varType.int, "skipEvents")
o.register("chargeOnly", True, VarParsing.multiplicity.singleton, VarParsing.varType.bool,
           "also write linked (particle, module) pairs that have neither a sim hit nor a charged TrackingParticle")
o.setDefault("maxEvents", 2)
o.setDefault("outputFile", "/work/truth_dump/truthdump.root")
o.parseArguments()
if o.sample not in SAMPLES:
    raise ValueError(f"sample must be one of {sorted(SAMPLES)}, got {o.sample!r}")
S = SAMPLES[o.sample]

_era = __import__(S["era"][0], fromlist=[S["era"][1]])
process = cms.Process("TRUTHDUMP", getattr(_era, S["era"][1]))
process.load("FWCore.MessageService.MessageLogger_cfi")
process.load(S["geometry"])
process.load("Configuration.StandardSequences.MagneticField_cff")
process.load("Configuration.StandardSequences.FrontierConditions_GlobalTag_cff")
from Configuration.AlCa.GlobalTag import GlobalTag
process.GlobalTag = GlobalTag(process.GlobalTag, "auto:phase2_realistic_T35", "")
if not hasattr(process, "trackerGeometry"):
    raise RuntimeError(f"{S['geometry']} defines no trackerGeometry ES module; cannot switch the alignment off")
process.trackerGeometry.applyAlignment = False

process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(o.maxEvents))
process.source = cms.Source(
    "PoolSource",
    fileNames=cms.untracked.vstring(*(o.inputFiles or S["files"])),
    skipEvents=cms.untracked.uint32(o.skip),
    # read the truth products only; TrackingParticles descend from the (dropped) HepMC product, so keep descendants
    inputCommands=cms.untracked.vstring(
        "drop *",
        "keep PSimHits_g4SimHits_TrackerHitsPixel*_*",
        "keep SimTracks_g4SimHits_*_*",
        "keep SimVertexs_g4SimHits_*_*",
        "keep TrackingParticles_mix_MergedTrackTruth_*",
        "keep TrackingVertexs_mix_MergedTrackTruth_*",
        "keep PixelDigiSimLinkedmDetSetVector_simSiPixelDigis_Pixel_*",
        "keep PixelDigiedmDetSetVector_simSiPixelDigis_Pixel_*",
        "keep recoGenParticles_genParticles__*",
        "keep ints_genParticles__*",
    ),
    dropDescendantsOfDroppedBranches=cms.untracked.bool(False),
)
process.options.numberOfThreads = 1
process.MessageLogger.cerr.FwkReport.reportEvery = 1

process.truthDump = cms.EDAnalyzer("SmartPixelsTruthDumper", chargeOnlyCrossings=cms.bool(o.chargeOnly))
process.TFileService = cms.Service("TFileService", fileName=cms.string(o.outputFile))
process.p = cms.Path(process.truthDump)
