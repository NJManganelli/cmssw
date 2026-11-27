import FWCore.ParameterSet.Config as cms

# Emulated SmartPixels sensor outputs for the truncated quantization scenarios.
spixSmartPixelsOutputs = cms.EDProducer(
    "SmartPixelsOutputEmulator",
    smartPixelsRecHits=cms.InputTag("spixSmartPixelsRecHits"),
    smartPixelsRecHitTruth=cms.InputTag("spixSmartPixelsRecHits"),
    payloadManifest=cms.string("L1Trigger/Phase3SmartPixels/data/smartpixels_outputs/v1/manifest.json"),
    scenarios=cms.vstring("truncfloat", "trunc4744", "trunc4444"),
    testOutputs=cms.bool(False),
)
