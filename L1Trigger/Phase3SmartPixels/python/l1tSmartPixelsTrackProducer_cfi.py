import FWCore.ParameterSet.Config as cms

l1tSmartPixelsTrackProducer = cms.EDProducer('L1SmartPixelsTrackProducer',
    # unsigned PDG ID selecting the tracking particles (11, 13, 211, 15, 6 = pions in jets, 1 = all)
    MyProcess = cms.int32(1),
    DebugMode = cms.bool(False),      # print debug statements
    L1Tk_minNStub = cms.int32(4),     # minimum number of stubs on an L1 track
    L1TrackInputTag = cms.InputTag("l1tTTTracksFromTrackletEmulation",  "Level1TTTracks"),         # TTTrack input
    MCTruthTrackInputTag = cms.InputTag( "TTTrackAssociatorFromPixelDigis",  "Level1TTTracks"),  # track truth association input
    L1StubInputTag = cms.InputTag("TTStubsFromPhase2TrackerDigis","StubAccepted"),
    MCTruthClusterInputTag = cms.InputTag("TTClusterAssociatorFromPixelDigis", "ClusterAccepted"),
    MCTruthStubInputTag = cms.InputTag("TTStubAssociatorFromPixelDigis", "StubAccepted"),
    TrackingParticleInputTag = cms.InputTag("mix", "MergedTrackTruth"),
    outputCollectionName = cms.string("Level1TTTracks"),
    smartPixelsEmulatorMode = cms.string("passthrough"),  # passthrough, passthroughFloat, passthroughHW, trackingParticleTruth, correctionlibRegression or correctionlibTPToySmear
    smartPixelsActiveLayers = cms.string("0000"),
    smartPixelsCorrectionSet = cms.FileInPath("L1Trigger/Phase3SmartPixels/data/spixel_smear_all_configs_barrel_CalV1_v2p1_compound.json")
)

l1tSmartPixelsTrackProducerExtended = l1tSmartPixelsTrackProducer.clone(
    # extended (5-parameter) hybrid tracks
    L1TrackInputTag = cms.InputTag("l1tTTTracksFromExtendedTrackletEmulation",  "Level1TTTracks"),
    MCTruthTrackInputTag = cms.InputTag( "TTTrackAssociatorFromPixelDigisExtended",  "Level1TTTracks"),
)
