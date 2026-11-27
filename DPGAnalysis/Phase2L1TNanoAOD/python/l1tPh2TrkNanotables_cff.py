import FWCore.ParameterSet.Config as cms
from PhysicsTools.NanoAOD.common_cff import Var
from DPGAnalysis.Phase2L1TNanoAOD.l1tPh2Nanotables_cff import dispVtxTable

#### L1T tracks from the tracklet emulation, with the track-fit helix covariance
l1tTracksTable = cms.EDProducer(
    "L1TTTrackFlatTableProducer",
    src = cms.InputTag("l1tTTTracksFromTrackletEmulation", "Level1TTTracks"),
    name = cms.string("L1TTrack"),
    doc = cms.string("L1T Prompt Tracks"),
    cut = cms.string(""),
    singleton = cms.bool(False),
    helixCov = cms.bool(True),
    variables = cms.PSet(
        rInv = Var("rInv()", float, doc="rInv"),
        pt = Var("momentum().perp()", float, doc="pt"),
        eta = Var("eta()", float, doc="eta"),
        phi = Var("phi()", float, doc="phi"),
        localPhi = Var("localPhi()", float, doc="local phi"),
        tanL = Var("tanL()", float, doc="tanL"),
        z0 = Var("z0()", float, doc="z0"),
        d0 = Var("d0()", float, doc="d0"),
        trkMVA1 = Var("trkMVA1()", float, doc="track MVA1"),
        trkMVA2 = Var("trkMVA2()", float, doc="track MVA2"),
        trkMVA3 = Var("trkMVA3()", float, doc="track MVA3"),
        hitPattern = Var("hitPattern()", "uint", doc="hit pattern"),
        chi2XYRed = Var("chi2XYRed()", float, doc="chi2XY per dof"),
        chi2ZRed = Var("chi2ZRed()", float, doc="chi2Z per dof"),
        chi2BendRed = Var("chi2BendRed()", float, doc="stub bend chi2 per stub (formerly stubPtConsistency)"),
        chi2Bend = Var("chi2Bend()", float, doc="stub bend chi2"),
        phiSector = Var("phiSector()", "uint", doc = "phi sector number"),
        etaSector = Var("etaSector()", "uint", doc = "eta sector number"),
        hwValid = Var("getValidBits()", "uint", doc = "hardware valid bit"),
        hwRinv = Var("getRinvBits()", "uint", doc = "hardware 1/R before GTT conversion"),
        hwTanl = Var("getTanlBits()", "uint", doc = "hardware tanL before GTT conversion"),
        hwPhi = Var("getPhiBits()", "uint", doc = "hardware phi"),
        hwZ0 = Var("getZ0Bits()", "uint", doc = "hardware z0"),
        hwD0 = Var("getD0Bits()", "uint", doc = "hardware d0"),
        hwChi2RPhi = Var("getChi2RPhiBits()", "uint", doc = "hardware Chi2RPhi"),
        hwChi2RZ = Var("getChi2RZBits()", "uint", doc = "hardware Chi2RZ"),
        hwBendChi2 = Var("getBendChi2Bits()", "uint", doc = "hardware BendChi2"),
        hwHitPattern = Var("getHitPatternBits()", "uint", doc = "hardware HitPattern"),
        hwMVAQuality = Var("getMVAQualityBits()", "uint", doc = "hardware MVA Quality, corresponding to trkMVA1"),
        hwMVAOther = Var("getMVAOtherBits()", "uint", doc = "hardware MVA Other, reserved for trkMVA2 and trkMVA3"),
     )
)

#### hardware values after GTT input conversion, as extension tables of the main track tables
gttTracksTable = l1tTracksTable.clone(
    src = cms.InputTag('l1tGTTInputProducer','Level1TTTracksConverted'),
    extension = cms.bool(True),
    helixCov = False,
    variables = cms.PSet(
        hwPt = Var("getRinvBits()", "uint", doc = "hardware pt after GTT conversion"),
        hwEta = Var("getTanlBits()", "uint", doc = "hardware eta after GTT conversion"),
        )
)

l1tExtTracksTable = l1tTracksTable.clone(
    src = cms.InputTag("l1tTTTracksFromExtendedTrackletEmulation", "Level1TTTracks"),
    name = cms.string("L1TExtTrack"),
    doc = cms.string("L1T Extended Tracks"),
)

gttExtTracksTable = l1tExtTracksTable.clone(
    src = cms.InputTag('l1tGTTInputProducerExtended','Level1TTTracksExtendedConverted'),
    extension = cms.bool(True),
    helixCov = False,
    variables = cms.PSet(
        hwPt = Var("getRinvBits()", "uint", doc = "hardware pt after GTT conversion"),
        hwEta = Var("getTanlBits()", "uint", doc = "hardware eta after GTT conversion"),
        )
)


#### MC truth extension of the track tables
l1tTracksTruthTable = cms.EDProducer(
    "L1TrackTruthTableProducer",
    tracks = cms.InputTag("l1tTTTracksFromTrackletEmulation", "Level1TTTracks"),
    truthAssociation = cms.InputTag("TTTrackAssociatorFromPixelDigis", "Level1TTTracks"),
    trackTableName = cms.string("L1TTrack"),
)

l1tExtTracksTruthTable = l1tTracksTruthTable.clone(
    tracks = cms.InputTag("l1tTTTracksFromExtendedTrackletEmulation", "Level1TTTracks"),
    truthAssociation = cms.InputTag("TTTrackAssociatorFromPixelDigisExtended", "Level1TTTracks"),
    trackTableName = cms.string("L1TExtTrack"),
)

#### TrackingParticle table, and the map every tpIdx column is derived from
l1tTrackingParticleTable = cms.EDProducer(
    "L1TrackingParticleTableProducer",
    trackingParticles = cms.InputTag("mix", "MergedTrackTruth"),
    name = cms.string("L1TTP"),
    selection = cms.string("charged1GeV"),
    minP = cms.double(1.0),
    linkedStubAssociations = cms.VInputTag(),
    linkedTrackAssociations = cms.VInputTag(),
    linkedTrackingParticles = cms.VInputTag(),
    doGen = cms.bool(False),
    # GenParticlePruner chain from the TrackingParticles' GenParticles to the GenPart table
    genParticlePruningMaps = cms.VInputTag("prunedGenParticlesWithStatusOne", "prunedGenParticles",
                                           "finalGenParticles"),
)

p2L1TrackTruthTask = cms.Task(
    l1tTracksTruthTable,
    l1tExtTracksTruthTable,
)

#### GTT displaced vertices: columns added to the upstream dispVtxTable, which must be scheduled too
l1tDisplacedVertexTable = dispVtxTable.clone(
    extension = cms.bool(True),
    variables = cms.PSet(
        firstIndexTrk = Var("firstIndexTrk()", "int", doc="index of the higher-pt track in the L1TExtTrack table"),
        secondIndexTrk = Var("secondIndexTrk()", "int", doc="index of the lower-pt track in the L1TExtTrack table"),
        inTraj = Var("inTraj()", "int", doc="trajectory consistency code"),
    )
)

p2L1DisplacedVertexTask = cms.Task(
    l1tDisplacedVertexTable,
)

p2L1TracksTask = cms.Task(
    l1tTracksTable,
    gttTracksTable,
    l1tExtTracksTable,
    gttExtTracksTable,
)
