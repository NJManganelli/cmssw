"""Seedless refit on stored tracks: reads the tracks, pixel digis, association maps and tracking particles of the input file and remakes nothing.

  cmsRun L1Trigger/Phase3SmartPixels/test/runSeedlessRefitFromFile_cfg.py maxEvents=100 inputFiles=file:<GEN-SIM-DIGI-RAW> outputFile=seedlessrefit_pu.root
"""
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing
from Configuration.Eras.Era_Phase2C22I13M9_cff import Phase2C22I13M9

options = VarParsing('analysis')
options.register('useAngles', 'alphaBeta', VarParsing.multiplicity.singleton, VarParsing.varType.string,
                 "seedlessRefit angle usage: none | alpha | alphaBeta")
options.register('activeSP', '1100', VarParsing.multiplicity.singleton, VarParsing.varType.string,
                 "active layer encoding for the seedlessRefit variant")
options.register('pixelavAngleSet', 'L1Trigger/Phase3SmartPixels/data/spix_angle_response_Conv1D_Full-2bit_v6.json',
                 VarParsing.multiplicity.singleton, VarParsing.varType.string,
                 "PixelAV angle-response payload path")
options.setDefault('maxEvents', 100)
options.setDefault('outputFile', 'seedlessrefit_pu.root')
options.parseArguments()
if not options.inputFiles:
    raise SystemExit("runSeedlessRefitFromFile_cfg.py: pass inputFiles=file:<D121 PU200 GEN-SIM-DIGI-RAW>")

process = cms.Process("SPIXREFIT", Phase2C22I13M9)
process.load('Configuration.StandardSequences.Services_cff')
process.load('Configuration.Geometry.GeometryExtendedRun4D121Reco_cff')
process.load('Configuration.StandardSequences.MagneticField_cff')
process.load('Configuration.StandardSequences.FrontierConditions_GlobalTag_cff')
from Configuration.AlCa.GlobalTag import GlobalTag
process.GlobalTag = GlobalTag(process.GlobalTag, 'auto:phase2_realistic_T35', '')
# ES providers of the hph::Setup that the producer consumes
process.load('L1Trigger.TrackTrigger.TrackTrigger_cff')  # TTStub algorithm records
process.load('L1Trigger.TrackerDTC.Setup_cff')
process.load('L1Trigger.TrackFindingTracklet.ProducerHPH_cff')

process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(options.maxEvents))
process.source = cms.Source("PoolSource", fileNames=cms.untracked.vstring(options.inputFiles))
process.MessageLogger = cms.Service("MessageLogger",
                                    cerr=cms.untracked.PSet(FwkReport=cms.untracked.PSet(reportEvery=cms.untracked.int32(10))))

from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import addSmartPixelsTrackProducerVariants
process, spixModules = addSmartPixelsTrackProducerVariants(
    process,
    variants=[("passthrough", None), ("seedlessRefit", options.activeSP)],
    seedlessRefitConfig={"pixelavAngleSet": options.pixelavAngleSet,
                     "useAngles": options.useAngles})

process.p = cms.Path()
for m in spixModules:
    process.p += getattr(process, m)

process.out = cms.OutputModule("PoolOutputModule",
    fileName=cms.untracked.string(options.outputFile),
    outputCommands=cms.untracked.vstring(
        "drop *",
        "keep *_l1tSmartPixelsTrackProducer*_*_*",
        "keep *_l1tTTTracksFromTrackletEmulation_Level1TTTracks_*",
        "keep *_TTTrackAssociatorFromPixelDigis_Level1TTTracks_*",
        "keep *_mix_MergedTrackTruth_*",
    ))
process.e = cms.EndPath(process.out)
