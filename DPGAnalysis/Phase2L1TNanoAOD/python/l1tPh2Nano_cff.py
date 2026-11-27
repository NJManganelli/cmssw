import FWCore.ParameterSet.Config as cms
from PhysicsTools.NanoAOD.nano_cff import nanoMetadata

l1tPh2NanoTask = cms.Task(nanoMetadata)
l1tPh2NanoSequence = cms.Sequence(l1tPh2NanoTask)

### P2GT objects
from DPGAnalysis.Phase2L1TNanoAOD.l1tPh2GTtables_cff import *
def addPh2GTObjects(process):
    process.l1tPh2NanoTask.add(p2GTL1TablesTask)
    return process

### Main Ph2L1 objects
from DPGAnalysis.Phase2L1TNanoAOD.l1tPh2Nanotables_cff import *
def addPh2L1Objects(process):
    process.l1tPh2NanoTask.add(p2L1TablesTask)

    # This modifier excludes the hpsTauTable, which is based on the l1tHPSPFTauProducerPuppi collection, no longer available in the L1 menu.
    # This allows to run the NANOAOD production from L1 and HLT steps, whitout requiring old inputs from the Spring24 datasets.
    from Configuration.ProcessModifiers.nano_l1_hlt_cff import nano_l1_hlt
    nano_l1_hlt.toReplaceWith(p2L1TablesTask, p2L1TablesTask.copyAndExclude([hpsTauTable]))

    return process

from DPGAnalysis.Phase2L1TNanoAOD.l1tPh2TrkNanotables_cff import *
def addPh2L1Tracks(process):
    process.l1tPh2NanoTask.add(p2L1TracksTask)
    return process

def _ensureTrackTruthAssociators(process):
    """Schedule the track-trigger truth associators in the nano task when the workflow did not run them."""
    if not hasattr(process, "TTTrackAssociatorFromPixelDigis"):
        process.load("SimTracker.TrackTriggerAssociation.TrackTriggerAssociator_cff")
        process.TTTrackAssociatorFromPixelDigis.TTTracks = cms.VInputTag(
            cms.InputTag("l1tTTTracksFromTrackletEmulation", "Level1TTTracks")
        )
    if not hasattr(process, "TTTrackAssociatorFromPixelDigisExtended"):
        process.TTTrackAssociatorFromPixelDigisExtended = process.TTTrackAssociatorFromPixelDigis.clone(
            TTTracks = [cms.InputTag("l1tTTTracksFromExtendedTrackletEmulation", "Level1TTTracks")]
        )
    process.l1tPh2NanoTask.add(*[getattr(process, label) for label in (
        "TTClusterAssociatorFromPixelDigis",
        "TTStubAssociatorFromPixelDigis",
        "TTTrackAssociatorFromPixelDigis",
        "TTTrackAssociatorFromPixelDigisExtended") if hasattr(process, label)])
    return process

def addPh2L1TrackTruth(process):
    """Add the track truth columns, scheduling the truth associators if needed."""
    _ensureTrackTruthAssociators(process)
    process.l1tPh2NanoTask.add(p2L1TrackTruthTask)
    return process

def addPh2L1TrackingParticles(process):
    """Add the TrackingParticle table L1TTP (charged, |p| > 1 GeV by default), which the truth links of the other tables index."""
    process.l1tPh2NanoTask.add(l1tTrackingParticleTable)
    return process

def addPh2L1TrackingParticlesWithGen(process):
    """Add the TrackingParticle table with its generator-particle link and heavy-flavour ancestry columns; needs addGenObjects."""
    process.l1tTrackingParticleTable = l1tTrackingParticleTable.clone(doGen = True)
    process.l1tPh2NanoTask.add(process.l1tTrackingParticleTable)
    return process

def addPh2L1PFCandTrackTruth(process):
    """Add the track truth columns to the Puppi candidate tables."""
    _ensureTrackTruthAssociators(process)
    process.l1tPh2NanoTask.add(p2L1PFCandTrackTruthTask)
    return process

def extendPh2L1DisplacedVertices(process):
    """Extend the upstream L1DispVertex table with the extended-track index columns; addPh2L1Objects must have run."""
    _ensureTrackTruthAssociators(process)
    if not hasattr(process, "DisplacedVertexProducer"):
        process.load("L1Trigger.L1TTrackMatch.DisplacedVertexProducer_cfi")
    process.l1tPh2NanoTask.add(process.DisplacedVertexProducer)
    process.l1tPh2NanoTask.add(p2L1DisplacedVertexTask)
    return process


from DPGAnalysis.Phase2L1TNanoAOD.l1tPh2PFCandsNanotables_cff import *
def addPh2L1PFCandidates(process):
    process.l1tPh2NanoTask.add(p2L1PFCandsTask)
    return process

#### GENERATOR INFO
## based on https://github.com/cms-sw/cmssw/blob/master/PhysicsTools/NanoAOD/python/nanogen_cff.py#L2-L36
from PhysicsTools.NanoAOD.genparticles_cff import * ## for GenParts
from PhysicsTools.NanoAOD.jetMC_cff import * ## for GenJets
from PhysicsTools.NanoAOD.met_cff import metMCTable ## for GenMET
from PhysicsTools.NanoAOD.globals_cff import puTable ## for PU
from PhysicsTools.NanoAOD.taus_cff import * ## for Gen taus
from PhysicsTools.NanoAOD.genVertex_cff import *
def addGenObjects(process):

    process.genNanoTask = cms.Task()

    ## add more GenVariables
    # from L1Ntuple Gen: https://github.com/artlbv/cmssw/blob/94a5ec13b8ce76afb8ea4f157bb92fb547fadee2/L1Trigger/L1TNtuples/plugins/L1GenTreeProducer.cc#L203
    genParticleTable.variables.vertX = Var("vertex.x", float, "vertex X")
    genParticleTable.variables.vertY = Var("vertex.y", float, "vertex Y")
    genParticleTable.variables.vertZ = Var("vertex.z", float, "vertex Z")
    genParticleTable.variables.lXY = Var("sqrt(vertex().x() * vertex().x() + vertex().y() * vertex().y())", float, "lXY")
    genParticleTable.variables.dXY = Var("-vertex().x() * sin(phi()) + vertex().y() * cos(phi())", float, "dXY")

    ## add pruned gen particles a la Mini
    if False: 
        ## Gen all 
        # genParticleTable.src = "genParticles" # see 
        ## Mini default, see  https://github.com/cms-sw/cmssw/blob/master/PhysicsTools/PatAlgos/python/slimming/prunedGenParticles_cfi.py
        # genParticleTable.src = "prunedGenParticles"
        ## Nano default, see https://github.com/cms-sw/cmssw/blob/master/PhysicsTools/NanoAOD/python/genparticles_cff.py#L8
        # genParticleTable.src = "finalGenParticles" 

        process.prunedGenParticleTable = genParticleTable.clone()
        process.prunedGenParticleTable.src = "prunedGenParticles"
        process.prunedGenParticleTable.name = "prunedGenPart"
        process.genNanoTask.add(process.prunedGenParticleTable)

    # lower genVisTau pt threshold
    process.genVisTauTable.cut = "pt > 1"
    # lower AK8 gen jet threshold
    process.genJetAK8Table.cut = "pt > 10"

    process.genNanoTask.add(
                puTable, metMCTable,
                genParticleTask, genParticleTablesTask,
                genTauTask, genVertexTablesTask,
    )
    
    # add all GenJets: AK4 and AK8
    process.genNanoTask.add(genJetTable,patJetPartonsNano,genJetFlavourTable)
    process.genNanoTask.add(genJetAK8Table,genJetAK8FlavourAssociation,genJetAK8FlavourTable)

    process.l1tPh2NanoTask.add(process.genNanoTask)
 
    # This modifier excludes all GEN sequences that depend on PAT collections.
    # This allows to run the NANOAOD production from L1 and HLT steps, whitout requiring PAT inputs.
    from Configuration.ProcessModifiers.nano_l1_hlt_cff import nano_l1_hlt
    nano_l1_hlt.toReplaceWith(process.genNanoTask, 
        process.genNanoTask.copyAndExclude(
            [puTable,
             metMCTable,
             genJetAK8Table, 
             genJetAK8FlavourAssociation, 
             genJetAK8FlavourTable]))

    return process

def addFullPh2L1Nano(process):
    addGenObjects(process)
    addPh2L1Objects(process)
    addPh2GTObjects(process)

    return process

