"""Unified SmartPixels NanoAOD production, driven by CRAB: the L1 nano tier @L1PFTrkNanowithGen and the SmartPixels seedlessRefit tables in one job.

Local test:
  cmsRun runUnifiedNano_cfg.py maxEvents=2 activeSP=1100 pixelavAngleSet=<payload> inputFiles=file:<GEN-SIM-DIGI-RAW> outputFile=spix_unifiednano_test.root
"""
import os

import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing
from Configuration.Eras.Era_Phase2C22I13M9_cff import Phase2C22I13M9
from Configuration.ProcessModifiers.nano_l1_hlt_cff import nano_l1_hlt

options = VarParsing('analysis')
options.register('activeSP', '1100', VarParsing.multiplicity.singleton,
                 VarParsing.varType.string,
                 "SmartPixels seedlessRefit active-layer encoding")
options.register('tier', 'L1PFTrkNanowithGen', VarParsing.multiplicity.singleton,
                 VarParsing.varType.string,
                 "autoNANO flavor (fullest); documented, wiring is explicit below")
options.register('pixelavAngleSet', 'spix_angle_response.json',
                 VarParsing.multiplicity.singleton, VarParsing.varType.string,
                 "PixelAV angle-response payload (see resolution below)")
options.register('hasMiniAOD', False, VarParsing.multiplicity.singleton,
                 VarParsing.varType.bool,
                 "input carries the MINIAOD gen products (prunedGenParticles, "
                 "slimmedGenJets, ...). False for the D121 RelVals (DIGI-RAW + HLT "
                 "only): they are made in-job (produceMiniAODGenInputs)")
options.setDefault('maxEvents', -1)
options.setDefault('outputFile', 'file:spix_unifiednano.root')
# placeholder: CRAB replaces the input files
options.setDefault('inputFiles', 'file:placeholder.root')
options.parseArguments()


def _resolvePixelavAngleSet(payload):
  """CRAB payload resolution: if the given path exists use it; else try
  edm.FileInPath; else look in the job cwd (CRAB ships JobType.inputFiles
  there). For local testing pass an absolute path."""
  if os.path.isabs(payload) and os.path.exists(payload):
    return payload
  if os.path.exists(payload):
    return os.path.abspath(payload)
  try:
    from FWCore.ParameterSet.Types import FileInPath
    return FileInPath(payload).fullPath()
  except Exception:
    pass
  cwd_candidate = os.path.join(os.getcwd(), os.path.basename(payload))
  if os.path.exists(cwd_candidate):
    return cwd_candidate
  # fall through with the base name; the producer fails if it cannot be read
  return os.path.basename(payload)


_pixelavAngleSet = _resolvePixelavAngleSet(options.pixelavAngleSet)
print("runUnifiedNano: resolved pixelavAngleSet -> %s" % _pixelavAngleSet)

process = cms.Process('NANO', Phase2C22I13M9, nano_l1_hlt)

process.load('Configuration.StandardSequences.Services_cff')
process.load('SimGeneral.HepPDTESSource.pythiapdt_cfi')
process.load('FWCore.MessageService.MessageLogger_cfi')
process.load('Configuration.EventContent.EventContent_cff')
process.load('SimGeneral.MixingModule.mixNoPU_cfi')
process.load('Configuration.Geometry.GeometryExtendedRun4D121Reco_cff')
process.load('Configuration.StandardSequences.MagneticField_cff')
process.load('Configuration.StandardSequences.L1TrackTrigger_cff')
process.load('Configuration.StandardSequences.SimL1Emulator_cff')
process.load('Configuration.StandardSequences.SimPhase2L1GlobalTriggerEmulator_cff')
process.load('L1Trigger.Configuration.Phase2GTMenus.SeedDefinitions.step1_2024.l1tGTMenu_cff')
process.load('DPGAnalysis.Phase2L1TNanoAOD.l1tPh2Nano_cff')
process.load('Configuration.StandardSequences.EndOfProcess_cff')
process.load('Configuration.StandardSequences.FrontierConditions_GlobalTag_cff')

process.load('SimCalorimetry.HcalTrigPrimProducers.hcaltpdigi_cff')

# the outer-tracker PixelDigiSimLinks are at simSiPixelDigis:Tracker in the input, and this process's 'mix' shadows mix:Tracker
for _m in ["TTClusterAssociatorFromPixelDigis"]:
  if hasattr(process, _m):
    getattr(process, _m).digiSimLinks = cms.InputTag("simSiPixelDigis", "Tracker")

process.maxEvents = cms.untracked.PSet(
    input=cms.untracked.int32(options.maxEvents),
    output=cms.optional.untracked.allowed(cms.int32, cms.PSet),
)

process.source = cms.Source("PoolSource",
    fileNames=cms.untracked.vstring(options.inputFiles),
    secondaryFileNames=cms.untracked.vstring(),
)
process.options = cms.untracked.PSet(
    numberOfThreads=cms.untracked.uint32(1),
    numberOfStreams=cms.untracked.uint32(0),
    wantSummary=cms.untracked.bool(False),
)

process.configurationMetadata = cms.untracked.PSet(
    annotation=cms.untracked.string('runUnifiedNano (unified @%s + seedlessRefit %s)'
                                    % (options.tier, options.activeSP)),
    name=cms.untracked.string('Applications'),
    version=cms.untracked.string('$Revision: 1.0 $'),
)

process.NANOAODoutput = cms.OutputModule("NanoAODOutputModule",
    dataset=cms.untracked.PSet(
        dataTier=cms.untracked.string('NANOAOD'),
        filterName=cms.untracked.string(''),
    ),
    fileName=cms.untracked.string(options.outputFile),
    outputCommands=process.NANOAODEventContent.outputCommands,
)

from Configuration.AlCa.GlobalTag import GlobalTag
process.GlobalTag = GlobalTag(process.GlobalTag, 'auto:phase2_realistic_T35', '')

process.L1TrackTrigger_step = cms.Path(process.L1TrackTrigger)
process.L1simulation_step = cms.Path(process.SimL1Emulator)
process.Phase2L1GTProducer = cms.Path(process.l1tGTProducerSequence)
process.Phase2L1GTAlgoBlockProducer = cms.Path(process.l1tGTAlgoBlockProducerSequence)
# the GT algo-block producer reads the path status of every seed path, so the whole menu is scheduled
process.pDoubleEGEle37_24 = cms.Path(process.DoubleEGEle3724)
process.pDoubleIsoTkPho22_12 = cms.Path(process.DoubleIsoTkPho2212)
process.pDoublePuppiJet112_112 = cms.Path(process.DoublePuppiJet112112)
process.pDoublePuppiJet160_35_mass620 = cms.Path(process.DoublePuppiJet16035Mass620)
process.pDoublePuppiTau52_52 = cms.Path(process.DoublePuppiTau5252)
process.pDoubleTkEle25_12 = cms.Path(process.DoubleTkEle2512)
process.pDoubleTkElePuppiHT_8_8_390 = cms.Path(process.DoubleTkElePuppiHT)
process.pDoubleTkMuPuppiHT_3_3_300 = cms.Path(process.DoubleTkMuPuppiHT)
process.pDoubleTkMuPuppiJetPuppiMet_3_3_60_130 = cms.Path(process.DoubleTkMuPuppiJetPuppiMet)
process.pDoubleTkMuon15_7 = cms.Path(process.DoubleTkMuon157)
process.pDoubleTkMuonTkEle5_5_9 = cms.Path(process.DoubleTkMuonTkEle559)
process.pDoubleTkMuon_4_4_OS_Dr1p2 = cms.Path(process.DoubleTkMuon44OSDr1p2)
process.pDoubleTkMuon_4p5_4p5_OS_Er2_Mass7to18 = cms.Path(process.DoubleTkMuon4p5OSEr2Mass7to18)
process.pDoubleTkMuon_OS_Er1p5_Dr1p4 = cms.Path(process.DoubleTkMuonOSEr1p5Dr1p4)
process.pIsoTkEleEGEle22_12 = cms.Path(process.IsoTkEleEGEle2212)
process.pNNPuppiTauPuppiMet_55_190 = cms.Path(process.NNPuppiTauPuppiMet)
process.pPuppiHT400 = cms.Path(process.PuppiHT400)
process.pPuppiHT450 = cms.Path(process.PuppiHT450)
process.pPuppiMET200 = cms.Path(process.PuppiMET200)
process.pPuppiMHT140 = cms.Path(process.PuppiMHT140)
process.pPuppiTauTkIsoEle45_22 = cms.Path(process.PuppiTauTkIsoEle4522)
process.pPuppiTauTkMuon42_18 = cms.Path(process.PuppiTauTkMuon4218)
process.pQuadJet70_55_40_40 = cms.Path(process.QuadJet70554040)
process.pSingleEGEle51 = cms.Path(process.SingleEGEle51)
process.pSingleIsoTkEle28 = cms.Path(process.SingleIsoTkEle28)
process.pSingleIsoTkPho36 = cms.Path(process.SingleIsoTkPho36)
process.pSinglePuppiJet230 = cms.Path(process.SinglePuppiJet230)
process.pSingleTkEle36 = cms.Path(process.SingleTkEle36)
process.pSingleTkMuon22 = cms.Path(process.SingleTkMuon22)
process.pTkEleIsoPuppiHT_26_190 = cms.Path(process.TkEleIsoPuppiHT)
process.pTkElePuppiJet_28_40_MinDR = cms.Path(process.TkElePuppiJetMinDR)
process.pTkEleTkMuon10_20 = cms.Path(process.TkEleTkMuon1020)
process.pTkMuPuppiJetPuppiMet_3_110_120 = cms.Path(process.TkMuPuppiJetPuppiMet)
process.pTkMuTriPuppiJet_12_40_dRMax_DoubleJet_dEtaMax = cms.Path(process.TkMuTriPuppiJetdRMaxDoubleJetdEtaMax)
process.pTkMuonDoubleTkEle6_17_17 = cms.Path(process.TkMuonDoubleTkEle61717)
process.pTkMuonPuppiHT6_320 = cms.Path(process.TkMuonPuppiHT6320)
process.pTkMuonTkEle7_23 = cms.Path(process.TkMuonTkEle723)
process.pTkMuonTkIsoEle7_20 = cms.Path(process.TkMuonTkIsoEle720)
process.pTripleTkMuon5_3_3 = cms.Path(process.TripleTkMuon533)
process.pTripleTkMuon_5_3_0_DoubleTkMuon_5_3_OS_MassTo9 = cms.Path(process.TripleTkMuon530OSMassMax9)
process.pTripleTkMuon_5_3p5_2p5_OS_Mass5to17 = cms.Path(process.TripleTkMuon53p52p5OSMass5to17)
process.nanoAOD_step = cms.Path(process.l1tPh2NanoSequence)
process.endjob_step = cms.EndPath(process.endOfProcess)
process.NANOAODoutput_step = cms.EndPath(process.NANOAODoutput)

process.schedule = cms.Schedule(
    process.L1TrackTrigger_step,
    process.L1simulation_step,
    process.Phase2L1GTProducer,
    process.Phase2L1GTAlgoBlockProducer,
    process.pDoubleEGEle37_24, process.pDoubleIsoTkPho22_12,
    process.pDoublePuppiJet112_112, process.pDoublePuppiJet160_35_mass620,
    process.pDoublePuppiTau52_52, process.pDoubleTkEle25_12,
    process.pDoubleTkElePuppiHT_8_8_390, process.pDoubleTkMuPuppiHT_3_3_300,
    process.pDoubleTkMuPuppiJetPuppiMet_3_3_60_130, process.pDoubleTkMuon15_7,
    process.pDoubleTkMuonTkEle5_5_9, process.pDoubleTkMuon_4_4_OS_Dr1p2,
    process.pDoubleTkMuon_4p5_4p5_OS_Er2_Mass7to18, process.pDoubleTkMuon_OS_Er1p5_Dr1p4,
    process.pIsoTkEleEGEle22_12, process.pNNPuppiTauPuppiMet_55_190,
    process.pPuppiHT400, process.pPuppiHT450, process.pPuppiMET200, process.pPuppiMHT140,
    process.pPuppiTauTkIsoEle45_22, process.pPuppiTauTkMuon42_18,
    process.pQuadJet70_55_40_40, process.pSingleEGEle51, process.pSingleIsoTkEle28,
    process.pSingleIsoTkPho36, process.pSinglePuppiJet230, process.pSingleTkEle36,
    process.pSingleTkMuon22, process.pTkEleIsoPuppiHT_26_190,
    process.pTkElePuppiJet_28_40_MinDR, process.pTkEleTkMuon10_20,
    process.pTkMuPuppiJetPuppiMet_3_110_120,
    process.pTkMuTriPuppiJet_12_40_dRMax_DoubleJet_dEtaMax,
    process.pTkMuonDoubleTkEle6_17_17, process.pTkMuonPuppiHT6_320,
    process.pTkMuonTkEle7_23, process.pTkMuonTkIsoEle7_20, process.pTripleTkMuon5_3_3,
    process.pTripleTkMuon_5_3_0_DoubleTkMuon_5_3_OS_MassTo9,
    process.pTripleTkMuon_5_3p5_2p5_OS_Mass5to17,
    process.nanoAOD_step,
    process.endjob_step,
    process.NANOAODoutput_step,
)
from PhysicsTools.PatAlgos.tools.helpers import associatePatAlgosToolsTask
associatePatAlgosToolsTask(process)

from DPGAnalysis.Phase2L1TNanoAOD.l1tPh2Nano_cff import (
    addPh2L1Objects, addPh2GTObjects, addPh2L1Tracks, addPh2L1PFCandidates,
    addPh2L1TrackTruth, extendPh2L1DisplacedVertices, addGenObjects)

process = addPh2L1Objects(process)
process = addPh2GTObjects(process)
process = addPh2L1Tracks(process)
process = addPh2L1PFCandidates(process)
process = addPh2L1TrackTruth(process)
process = extendPh2L1DisplacedVertices(process)
process = addGenObjects(process)

from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import smartPixelsCoexist

process = smartPixelsCoexist(
    process,
    variants=[("seedlessRefit", options.activeSP)],
    trackInputMode="reemulateL1TrackFinding",
    addNanoTables=True,
    seedlessRefitConfig={
        "pixelavAngleSet": _pixelavAngleSet,
    },
)

# repeated in case the customisation recreated the module
for _m in ["TTClusterAssociatorFromPixelDigis"]:
  if hasattr(process, _m):
    getattr(process, _m).digiSimLinks = cms.InputTag("simSiPixelDigis", "Tracker")

# CRAB replaces fileNames after this file is loaded, so hasMiniAOD states whether the input carries the MINIAOD gen products
if not options.hasMiniAOD:
  from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNano_cff import produceMiniAODGenInputs
  process = produceMiniAODGenInputs(process)

from Configuration.StandardSequences.earlyDeleteSettings_cff import customiseEarlyDelete
process = customiseEarlyDelete(process)
