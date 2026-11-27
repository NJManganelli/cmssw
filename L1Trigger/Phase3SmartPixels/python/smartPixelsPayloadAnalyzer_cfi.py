import FWCore.ParameterSet.Config as cms

# Records, per L1 track and barrel pixel layer crossing, the pixel digis in a window with their truth class and local angles.
smartPixelsPayloadAnalyzer = cms.EDAnalyzer(
    'SmartPixelsPayloadAnalyzer',
    l1TracksInputTag           = cms.InputTag("l1tTTTracksFromTrackletEmulation", "Level1TTTracks"),
    mcTruthTrackInputTag       = cms.InputTag("TTTrackAssociatorFromPixelDigis", "Level1TTTracks"),
    trackingParticleInputTag   = cms.InputTag("mix", "MergedTrackTruth"),
    pixelDigiInputTag          = cms.InputTag("simSiPixelDigis", "Pixel"),
    pixelDigiSimLinkInputTag   = cms.InputTag("simSiPixelDigis", "Pixel"),
    simTrackInputTag           = cms.InputTag("g4SimHits"),
    simVertexInputTag          = cms.InputTag("g4SimHits"),
    # Per-layer window half-widths in cm, wide enough to contain the full extrapolation residual distribution.
    windowRPhi                 = cms.vdouble(0.15, 0.5, 1.5, 2.7),
    windowZ                    = cms.vdouble(0.7, 0.6, 0.5, 0.4),
    nLayers                    = cms.int32(4),   # number of barrel pixel layers
    debug                      = cms.bool(False),
)
