import FWCore.ParameterSet.Config as cms

spixSmartPixelsOutputs = cms.EDProducer(
    "SmartPixelsOutputEmulator",
    smartPixelsRecHits=cms.InputTag("spixSmartPixelsRecHits"),
    smartPixelsRecHitTruth=cms.InputTag("spixSmartPixelsRecHits"),
    payloadManifest=cms.string("L1Trigger/Phase3SmartPixels/data/smartpixels_outputs/v2/manifest.json"),
    scenarios=cms.vstring("truncfloat", "trunc4744", "trunc4444"),
    truncfloatCaps=cms.VPSet(),
    testOutputs=cms.bool(False),
)
