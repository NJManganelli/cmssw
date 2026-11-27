import FWCore.ParameterSet.Config as cms

# Phase-3 SmartPixels L1 track nano tables
from DPGAnalysis.Phase2L1TNanoAOD.l1tPh2TrkNanotables_cff import l1tTracksTable

l1tPh3SmartPixelsTracksTable = l1tTracksTable.clone(
    src = cms.InputTag("l1tSmartPixelsTrackProducer", "Level1TTTracks"),
    name = cms.string("L1TSmartPixelsTrack"),
    doc = cms.string("L1T Phase-3 SmartPixels Tracks"),
)

l1tPh3ExtSmartPixelsTracksTable = l1tTracksTable.clone(
    src = cms.InputTag("l1tSmartPixelsTrackProducerExtended", "Level1TTTracks"),
    name = cms.string("L1TSmartPixelsExtTrack"),
    doc = cms.string("L1T Phase-3 SmartPixels Extended Tracks"),
)

# Index of the OT track each SmartPixels track was built from
l1tPh3SmartPixelsOTTrackLinkTable = cms.EDProducer(
    "L1SmartPixelsOTTrackLinkTableProducer",
    src = cms.InputTag("l1tSmartPixelsTrackProducer", "Level1TTTracks"),
    otTracks = cms.InputTag("l1tTTTracksFromTrackletEmulation", "Level1TTTracks"),
    trackTableName = cms.string("L1TSmartPixelsTrack"),
    otTrackTableName = cms.string("L1TTrack"),
)

def addPh3L1SmartPixelsTracks(process,
                              srcLabel="l1tSmartPixelsTrackProducer",
                              srcExtendedLabel="l1tSmartPixelsTrackProducerExtended",
                              tableSuffix=""):
    """Add the prompt and extended SmartPixels track tables of one variant, each with the index of the OT track it was built from; tableSuffix distinguishes variants in one job."""
    nameSuffix = tableSuffix[:1].upper() + tableSuffix[1:] if tableSuffix else ""
    # Module labels must end in "Table": the NANOAOD event content keeps only nanoaodFlatTable_*Table_*_*.
    promptTableName = f"l1tPh3SmartPixelsTracks{nameSuffix}Table"
    extendedTableName = f"l1tPh3ExtSmartPixelsTracks{nameSuffix}Table"

    setattr(process, promptTableName, l1tPh3SmartPixelsTracksTable.clone(
        src = cms.InputTag(srcLabel, "Level1TTTracks"),
        name = cms.string(f"L1TSmartPixelsTrack{nameSuffix}"),
        doc = cms.string(f"L1T Phase-3 SmartPixels Tracks ({srcLabel})"),
    ))
    setattr(process, extendedTableName, l1tPh3ExtSmartPixelsTracksTable.clone(
        src = cms.InputTag(srcExtendedLabel, "Level1TTTracks"),
        name = cms.string(f"L1TSmartPixelsExtTrack{nameSuffix}"),
        doc = cms.string(f"L1T Phase-3 SmartPixels Extended Tracks ({srcExtendedLabel})"),
    ))

    promptLinkName = f"l1tPh3SmartPixelsOTTrackLink{nameSuffix}Table"
    extendedLinkName = f"l1tPh3ExtSmartPixelsOTTrackLink{nameSuffix}Table"
    setattr(process, promptLinkName, l1tPh3SmartPixelsOTTrackLinkTable.clone(
        src = cms.InputTag(srcLabel, "Level1TTTracks"),
        trackTableName = cms.string(f"L1TSmartPixelsTrack{nameSuffix}"),
    ))
    setattr(process, extendedLinkName, l1tPh3SmartPixelsOTTrackLinkTable.clone(
        src = cms.InputTag(srcExtendedLabel, "Level1TTTracks"),
        otTracks = cms.InputTag("l1tTTTracksFromExtendedTrackletEmulation", "Level1TTTracks"),
        trackTableName = cms.string(f"L1TSmartPixelsExtTrack{nameSuffix}"),
        otTrackTableName = cms.string("L1TExtTrack"),
    ))

    task = cms.Task(*[getattr(process, t) for t in (promptTableName, extendedTableName,
                                                   promptLinkName, extendedLinkName)])
    setattr(process, f"p3L1SmartPixelsTracksTask{nameSuffix}", task)
    process.l1tPh2NanoTask.add(task)
    return process


# Refit sidecar tables: the per-crossing table and the track-table extension
l1tPh3SmartPixelsRefitTable = cms.EDProducer(
    "L1SmartPixelsRefitTableProducer",
    tracks = cms.InputTag("l1tSmartPixelsTrackProducer", "Level1TTTracks"),
    sidecar = cms.InputTag("l1tSmartPixelsTrackProducer", "Level1TTTracks"),
    trackTableName = cms.string("L1TSmartPixelsTrack"),
    clusterTableName = cms.string("L1TSmartPixelsCluster"),
    hitTableName = cms.string("L1TSmartPixelsRefitHit"),
    form = cms.string("full"),
    rangeFlagColumns = cms.bool(False),
)


# Track-quality BDT outputs (extension table)
l1tSmartPixelsTrackHeadsTable = cms.EDProducer(
    "L1SmartPixelsTrackHeadsTableProducer",
    collection = cms.string("SmartPixels"),
    tableName = cms.string("L1TSmartPixelsExtTrack"),
    columnPrefix = cms.string("head_"),
    otTables = cms.VInputTag(),
    spTables = cms.VInputTag(),
    hitTable = cms.InputTag(""),
    dPromptMax = cms.double(0.02),
    heads = cms.VPSet(),
    writeFeatures = cms.bool(False),
    aggregates = cms.string("hitTable"),
    inputDefinition = cms.string("stored"),
    modelManifest = cms.string(""),
    startRadius = cms.PSet(file = cms.string(""), manifestKey = cms.string(""), mask = cms.string("AAAA")),
)


def addPh3L1SmartPixelsRefitTables(process,
                                   srcLabel="l1tSmartPixelsTrackProducer",
                                   srcExtendedLabel="l1tSmartPixelsTrackProducerExtended",
                                   tableSuffix=""):
    """Add the refit sidecar tables (per-crossing table and track-table extension) of one seedlessRefit variant."""
    nameSuffix = tableSuffix[:1].upper() + tableSuffix[1:] if tableSuffix else ""
    promptRefitLabel = f"l1tPh3SmartPixelsRefit{nameSuffix}Table"
    extendedRefitLabel = f"l1tPh3ExtSmartPixelsRefit{nameSuffix}Table"

    setattr(process, promptRefitLabel, l1tPh3SmartPixelsRefitTable.clone(
        tracks = cms.InputTag(srcLabel, "Level1TTTracks"),
        sidecar = cms.InputTag(srcLabel, "Level1TTTracks"),
        trackTableName = cms.string(f"L1TSmartPixelsTrack{nameSuffix}"),
        hitTableName = cms.string(f"L1TSmartPixelsRefitHit{nameSuffix}"),
    ))
    setattr(process, extendedRefitLabel, l1tPh3SmartPixelsRefitTable.clone(
        tracks = cms.InputTag(srcExtendedLabel, "Level1TTTracks"),
        sidecar = cms.InputTag(srcExtendedLabel, "Level1TTTracks"),
        trackTableName = cms.string(f"L1TSmartPixelsExtTrack{nameSuffix}"),
        hitTableName = cms.string(f"L1TSmartPixelsExtRefitHit{nameSuffix}"),
    ))

    task = cms.Task(getattr(process, promptRefitLabel), getattr(process, extendedRefitLabel))
    setattr(process, f"p3L1SmartPixelsRefitTask{nameSuffix}", task)
    process.l1tPh2NanoTask.add(task)
    return process


# Track -> OT stub link tables; the stub itself is read from L1TOTStub
l1tPh3TrackStubLinkTable = cms.EDProducer(
    "L1SmartPixelsTrackStubLinkTableProducer",
    tracks = cms.InputTag("l1tTTTracksFromTrackletEmulation", "Level1TTTracks"),
    stubs = cms.InputTag("TTStubsFromPhase2TrackerDigis", "StubAccepted"),
    linkTableName = cms.string("L1TTrackStub"),
    trackTableName = cms.string("L1TTrack"),
    stubTableName = cms.string("L1TOTStub"),
)

# SmartPixels track -> IT cluster link table, from the refit sidecar
l1tPh3SmartPixelsTrackClusterLinkTable = cms.EDProducer(
    "L1SmartPixelsTrackClusterLinkTableProducer",
    tracks = cms.InputTag("l1tSmartPixelsTrackProducer", "Level1TTTracks"),
    sidecar = cms.InputTag(""),
    linkTableName = cms.string("L1TSmartPixelsTrackCluster"),
    trackTableName = cms.string("L1TSmartPixelsTrack"),
    clusterTableName = cms.string("L1TSmartPixelsCluster"),
)


def addPh3L1SmartPixelsStubTables(process,
                                  promptSrc=("l1tTTTracksFromTrackletEmulation", "Level1TTTracks"),
                                  extendedSrc=("l1tTTTracksFromExtendedTrackletEmulation", "Level1TTTracks"),
                                  promptTrackTable="L1TTrack",
                                  extendedTrackTable="L1TExtTrack",
                                  doPrompt=True,
                                  doExtended=True):
    """Add L1TOTStub and the OT track -> stub link tables of the reference collections; each table is added once."""
    labels = ["l1tPh3SmartPixelsAllStubTable"]
    if not hasattr(process, labels[0]):
        process.l1tPh3SmartPixelsAllStubTable = l1tPh3SmartPixelsAllStubTable.clone()
    for do, label, src, trackTable in ((doPrompt, "l1tPh3TrackStubLinkTable", promptSrc, promptTrackTable),
                                       (doExtended, "l1tPh3ExtTrackStubLinkTable", extendedSrc, extendedTrackTable)):
        if not do:
            continue
        if not hasattr(process, label):
            setattr(process, label, l1tPh3TrackStubLinkTable.clone(
                tracks = cms.InputTag(*src),
                linkTableName = cms.string(f"{trackTable}Stub"),
                trackTableName = cms.string(trackTable),
            ))
        labels.append(label)
    if not hasattr(process, "p3L1SmartPixelsStubTask"):
        process.p3L1SmartPixelsStubTask = cms.Task()
        process.l1tPh2NanoTask.add(process.p3L1SmartPixelsStubTask)
    process.p3L1SmartPixelsStubTask.add(*[getattr(process, label) for label in labels])
    assertTrackTablesUncut(process)
    return process


# Track tables whose index must equal the position in the collection: every extension and link table relies on it.
_ROW_ALIGNED_TRACK_TABLES = ("L1TTrack", "L1TExtTrack", "L1TSmartPixelsTrack", "L1TSmartPixelsExtTrack")


def assertTrackTablesUncut(process):
    """Raise if a main L1 track table has a cut, which would shift it against every extension and link table."""
    def _val(mod, attr, default=None):
        # declared-but-unset (_RequiredParameter) parameters carry no value
        try:
            return getattr(mod, attr).value()
        except AttributeError:
            return default

    for label in process.producers_():
        mod = getattr(process, label)
        name, cut = _val(mod, "name"), _val(mod, "cut")
        if not isinstance(name, str) or not isinstance(cut, str) or _val(mod, "extension", False):
            continue
        if not name.startswith(_ROW_ALIGNED_TRACK_TABLES):
            continue
        if cut.strip():
            raise RuntimeError(
                f"track table '{label}' ({name}) has cut={cut!r}: its rows would no "
                "longer be collection positions, breaking trackIdx/otStubIdx links and the "
                "truth/refit extensions. Cut in analysis instead.")
    return process


# Output compression of the SmartPixels nano: ZSTD 5 instead of the cmsDriver default LZMA 9, which dominated the event time.
NANO_COMPRESSION_ALGORITHM = "ZSTD"
NANO_COMPRESSION_LEVEL = 5


def useSmartPixelsNanoCompression(process):
    """Set NANO_COMPRESSION_ALGORITHM/LEVEL on every NanoAODOutputModule defined so far
    (cmsDriver defines the output before the customisations run). Idempotent."""
    for out in process.outputModules_().values():
        if out.type_() == "NanoAODOutputModule":
            out.compressionAlgorithm = cms.untracked.string(NANO_COMPRESSION_ALGORITHM)
            out.compressionLevel = cms.untracked.int32(NANO_COMPRESSION_LEVEL)
    return process


def produceMiniAODGenInputs(process):
    """On an input without MINIAOD products (run with --procModifiers nano_l1_hlt), rebuild the MINIAOD gen products the stock gen tables read and schedule those tables."""
    from PhysicsTools.PatAlgos.slimming.genParticles_cff import (
        prunedGenParticlesWithStatusOne, prunedGenParticles, packedGenParticles)
    from PhysicsTools.PatAlgos.slimming.slimmedGenJets_cfi import slimmedGenJets, slimmedGenJetsAK8
    from PhysicsTools.PatAlgos.slimming.slimmedGenJetsFlavourInfos_cfi import slimmedGenJetsFlavourInfos
    from PhysicsTools.PatAlgos.slimming.slimmedAddPileupInfo_cfi import slimmedAddPileupInfo
    from PhysicsTools.JetMCAlgos.HadronAndPartonSelector_cfi import selectedHadronsAndPartonsForGenJetsFlavourInfos
    from PhysicsTools.JetMCAlgos.AK4GenJetFlavourInfos_cfi import ak4GenJetFlavourInfos
    from PhysicsTools.NanoAOD.simpleSingletonCandidateFlatTableProducer_cfi import (
        simpleSingletonCandidateFlatTableProducer)
    producers = {"prunedGenParticlesWithStatusOne": prunedGenParticlesWithStatusOne,
                 "prunedGenParticles": prunedGenParticles,
                 "packedGenParticles": packedGenParticles,
                 "slimmedGenJets": slimmedGenJets,
                 "slimmedGenJetsAK8": slimmedGenJetsAK8,
                 "selectedHadronsAndPartonsForGenJetsFlavourInfos": selectedHadronsAndPartonsForGenJetsFlavourInfos,
                 "ak4GenJetFlavourInfos": ak4GenJetFlavourInfos,
                 "slimmedGenJetsFlavourInfos": slimmedGenJetsFlavourInfos,
                 "slimmedAddPileupInfo": slimmedAddPileupInfo}
    # products whose presence in the job marks PAT in the job, beyond the ones made here
    miniAODMarkers = set(producers) | {"slimmedMETs", "offlineSlimmedPrimaryVertices"}

    if not hasattr(process, "genNanoTask"):
        raise RuntimeError("produceMiniAODGenInputs: the job has no gen tables (a withGen tier)")
    if process.genNanoTask.contains(process.metMCTable):
        raise RuntimeError("produceMiniAODGenInputs: the stock gen tables that read PAT products are "
                           "scheduled; it is meant for --procModifiers nano_l1_hlt, which removes them")
    defined = sorted(label for label in miniAODMarkers if hasattr(process, label))
    if defined:
        raise RuntimeError(f"produceMiniAODGenInputs: {defined} already defined in this job (PAT in the job?)")

    for label, module in producers.items():
        setattr(process, label, module.clone())
    process.genMetTrueTable = simpleSingletonCandidateFlatTableProducer.clone(
        src="genMetTrue",
        name=process.metMCTable.name,
        doc=process.metMCTable.doc,
        variables=cms.PSet(pt=process.metMCTable.variables.pt.clone(expr="pt"),
                           phi=process.metMCTable.variables.phi.clone(expr="phi")))
    process.genPileupTable = process.puTable.clone(savePUDensityVars=False)
    process.smartPixelsMiniAODGenTask = cms.Task(
        *[getattr(process, label) for label in producers],
        process.genJetAK8Table, process.genJetAK8FlavourAssociation, process.genJetAK8FlavourTable,
        process.genMetTrueTable, process.genPileupTable)
    process.l1tPh2NanoTask.add(process.smartPixelsMiniAODGenTask)
    return process


def rebuildGenPruningMaps(process):
    """On an input with MINIAOD products, rerun the two stock gen-particle pruners to rebuild the maps the TrackingParticle generator link follows."""
    from PhysicsTools.PatAlgos.slimming.genParticles_cff import prunedGenParticlesWithStatusOne, prunedGenParticles
    tp = getattr(process, "l1tTrackingParticleTable", None)
    if tp is None or not tp.doGen.value():
        raise RuntimeError("rebuildGenPruningMaps: the job has no TrackingParticle generator link (doGen)")
    defined = sorted(label for label in ("prunedGenParticlesWithStatusOne", "prunedGenParticles")
                     if hasattr(process, label))
    if defined:
        raise RuntimeError(f"rebuildGenPruningMaps: {defined} already defined in this job")
    process.prunedGenParticlesWithStatusOne = prunedGenParticlesWithStatusOne.clone()
    process.prunedGenParticles = prunedGenParticles.clone()
    process.smartPixelsGenPruningMapsTask = cms.Task(process.prunedGenParticlesWithStatusOne,
                                                     process.prunedGenParticles)
    process.l1tPh2NanoTask.add(process.smartPixelsGenPruningMapsTask)
    if hasattr(process, "mergedGenParticles"):
        process.mergedGenParticles.inputPruned = cms.InputTag("prunedGenParticles", "", "@skipCurrentProcess")
    return process


def customiseSpring24Inputs(process):
    """Input fixes for the Phase2Spring24 GEN-SIM-DIGI-RAW-MINIAOD samples: drop the stored tracker muons, rebuild the gen pruning maps, and compute the boosted DeepTau ID and the Puppi-jet pileup ID in the job."""
    if hasattr(process, "genNanoTask") and hasattr(process, "metMCTable") and \
            not process.genNanoTask.contains(process.metMCTable):
        raise RuntimeError("customiseSpring24Inputs: run without --procModifiers nano_l1_hlt (the input carries "
                           "MINIAOD; nano_l1_hlt removes the stock gen tables that read it)")
    commands = list(getattr(process.source, "inputCommands", cms.untracked.vstring("keep *")))
    process.source.inputCommands = cms.untracked.vstring(*(commands + ["drop l1tTrackerMuons_l1tTkMuonsGmt*_*_*"]))
    process.source.dropDescendantsOfDroppedBranches = cms.untracked.bool(False)
    tp = getattr(process, "l1tTrackingParticleTable", None)
    if tp is not None and tp.doGen.value():
        rebuildGenPruningMaps(process)
    # the regular nano reads these from the input when the job does not make them itself (no PAT in the job)
    if hasattr(process, "boostedTauTask") and not hasattr(process, "slimmedTausBoosted"):
        from PhysicsTools.NanoAOD.nano_cff import nanoAOD_addBoostedTauIds
        nanoAOD_addBoostedTauIds(process, ["boostedDeepTauRunIIv2p0"])
    if hasattr(process, "jetPuppiTask") and not hasattr(process, "pileupJetIdPuppi"):
        from CommonTools.PileupAlgos.Puppi_cff import puppi
        from RecoJets.JetProducers.PileupJetID_cfi import pileupJetIdPuppi
        process.packedpuppiSpring24 = puppi.clone(useExistingWeights=True, candName="packedPFCandidates",
                                                  vertexName="offlineSlimmedPrimaryVertices")
        # the MINIAOD label: the userFloat name is the InputTag "pileupJetIdPuppi:fullDiscriminant"
        process.pileupJetIdPuppi = pileupJetIdPuppi.clone(
            jets="slimmedJetsPuppi", srcConstituentWeights="packedpuppiSpring24", vertexes="offlineSlimmedPrimaryVertices",
            inputIsCorrected=True, applyJec=False)
        process.updatedJetsPuppi.userData.userFloats.src.append(cms.InputTag("pileupJetIdPuppi", "fullDiscriminant"))
        process.jetPuppiTask.add(process.packedpuppiSpring24, process.pileupJetIdPuppi)
    return process


# Untruncated IT cluster table: all TBPX clusters, then the disc clusters in discScope
l1tPh3SmartPixelsClusterTable = cms.EDProducer(
    "L1SmartPixelsClusterTableProducer",
    smartPixelsRecHits = cms.InputTag("spixSmartPixelsRecHits"),
    tableName = cms.string("L1TSmartPixelsCluster"),
    discScope = cms.string("sp"),  # must equal spixSmartPixelsRecHits.discScope
    maxLayer = cms.uint32(4),
    doTruth = cms.bool(True),
)


# The complete OT stub collection
l1tPh3SmartPixelsAllStubTable = cms.EDProducer(
    "L1SmartPixelsAllStubTableProducer",
    stubs = cms.InputTag("TTStubsFromPhase2TrackerDigis", "StubAccepted"),
    stubTruth = cms.InputTag("TTStubAssociatorFromPixelDigis", "StubAccepted"),
    clusterTruth = cms.InputTag("TTClusterAssociatorFromPixelDigis", "ClusterAccepted"),
    tableName = cms.string("L1TOTStub"),
    doTruth = cms.bool(True),
)

# DTC stub frames the tracklet track finder reads; needs the in-job TTDTC, so it is scheduled only next to the tracklet chain.
l1tPh3SmartPixelsDTCStubTable = cms.EDProducer(
    "L1SmartPixelsDTCStubTableProducer",
    dtc = cms.InputTag("ProducerDTC", "StubAccepted"),
    stubs = cms.InputTag("TTStubsFromPhase2TrackerDigis", "StubAccepted"),
    tableName = cms.string("L1TOTStubDTC"),
    withPositions = cms.bool(False),
)


def addPh3L1SmartPixelsClusters(process, recHitLabel="spixSmartPixelsRecHits", doTruth=True):
    """Add the untruncated IT cluster table and the complete OT stub table; the rec hits must be the ones the refit reads."""
    # The rec-hit producer need not exist yet: the InputTag resolves at run time.
    process.l1tPh3SmartPixelsClusterTable = l1tPh3SmartPixelsClusterTable.clone(
        smartPixelsRecHits = cms.InputTag(recHitLabel),
        doTruth = cms.bool(doTruth),
    )
    # Follow the rec hits' disc scope when they already exist; if they are built
    # later, ensureSmartPixelsRecHits sets it on this table.
    if hasattr(process, recHitLabel) and hasattr(getattr(process, recHitLabel), "discScope"):
        process.l1tPh3SmartPixelsClusterTable.discScope = getattr(process, recHitLabel).discScope
    process.l1tPh3SmartPixelsAllStubTable = l1tPh3SmartPixelsAllStubTable.clone(
        doTruth = cms.bool(doTruth),
    )
    task = cms.Task(process.l1tPh3SmartPixelsClusterTable,
                    process.l1tPh3SmartPixelsAllStubTable)
    process.p3L1SmartPixelsClusterTask = task
    process.l1tPh2NanoTask.add(task)
    return process

