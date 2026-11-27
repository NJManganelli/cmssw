"""Cluster ADC-map ntuple: rebuilds the SmartPixels cluster and rec hit chain and writes one TTree entry per pixel cluster.

  cmsRun runClusterAdcNtuple_cfg.py inputFiles=file:<digi file> maxEvents=5 outputFile=<file>
"""
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing
from Configuration.Eras.Era_Phase2C22I13M9_cff import Phase2C22I13M9

o = VarParsing("analysis")
o.register("nThreads", 4, VarParsing.multiplicity.singleton, VarParsing.varType.int, "threads")
o.register("discScope", "all", VarParsing.multiplicity.singleton, VarParsing.varType.string,
           "disc clusters to ntuple (rec-hit producer discScope): none | sp | tfpx | all")
o.register("angleSource", "payload", VarParsing.multiplicity.singleton, VarParsing.varType.string,
           "rec-hit angle source: payload (pCot* = PixelAV draw) or emu (pCot* = the SmartPixels-output emulator, "
           "with its internals in the emu* branches; needs discScope none|sp)")
o.register("angleSet", "L1Trigger/Phase3SmartPixels/data/spix_angle_response_Conv1D_Full-2bit_v6.json",
           VarParsing.multiplicity.singleton, VarParsing.varType.string,
           "PixelAV angle-response payload of angleSource payload (FileInPath name)")
o.register("noiseSet", "", VarParsing.multiplicity.singleton, VarParsing.varType.string,
           "smart-hit noise payload of angleSource payload (FileInPath name; empty: none)")
o.register("skip", 0, VarParsing.multiplicity.singleton, VarParsing.varType.int, "skipEvents")
o.setDefault("maxEvents", 5)
o.setDefault("outputFile", "clusterAdcNtuple.root")
o.parseArguments()

process = cms.Process("SPIXCLNTUP", Phase2C22I13M9)
process.load("Configuration.StandardSequences.Services_cff")
process.load("FWCore.MessageService.MessageLogger_cfi")
process.load("Configuration.Geometry.GeometryExtendedRun4D121Reco_cff")
process.load("Configuration.StandardSequences.MagneticField_cff")
process.load("Configuration.StandardSequences.FrontierConditions_GlobalTag_cff")
from Configuration.AlCa.GlobalTag import GlobalTag
process.GlobalTag = GlobalTag(process.GlobalTag, "auto:phase2_realistic_T35", "")

process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(o.maxEvents))
process.source = cms.Source("PoolSource", fileNames=cms.untracked.vstring(*o.inputFiles),
                            skipEvents=cms.untracked.uint32(o.skip))
process.options.numberOfThreads = o.nThreads
process.options.numberOfStreams = 0
process.MessageLogger.cerr.FwkReport.reportEvery = 10

from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import ensureSmartPixelsRecHits
if o.angleSource == "emu":
    ensureSmartPixelsRecHits(process, "", "", angleSource="emu", discScope=o.discScope)
    process.spixSmartPixelsRecHits.emuDebug = True
else:
    ensureSmartPixelsRecHits(process, o.angleSet, o.noiseSet, discScope=o.discScope)

process.clusterAdcNtuple = cms.EDAnalyzer("SmartPixelsClusterAdcNtuplizer")
process.TFileService = cms.Service("TFileService", fileName=cms.string(o.outputFile))
process.p = cms.Path(process.clusterAdcNtuple, process.spixSmartPixelsRecHitTask)
