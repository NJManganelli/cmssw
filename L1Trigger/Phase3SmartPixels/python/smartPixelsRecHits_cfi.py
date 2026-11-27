import FWCore.ParameterSet.Config as cms

# Inner-tracker pixel rec hits with the SmartPixels sensor angle estimate.
smartPixelsRecHits = cms.EDProducer(
    "SmartPixelsRecHitProducer",
    pixelRecHits=cms.InputTag("spixPixelRecHits"),
    pixelDigiSimLink=cms.InputTag("simSiPixelDigis", "Pixel"),
    trackingParticles=cms.InputTag("mix", "MergedTrackTruth"),
    maxLayer=cms.uint32(4),
    discScope=cms.string("sp"),  # disc clusters given rec hits: none, sp (ID1-ID4), tfpx or all
    clusterMergeFrac=cms.double(0.1),
    angleSet=cms.string(""),   # required: angle-response payload file
    noiseSet=cms.string(""),   # noise-angle inverse CDF; if empty, clusters without a truth link get no angle
    angleSource=cms.string("payload"),  # "payload" or "emu" (the SmartPixels-output emulator)
    pixelDigis=cms.InputTag("simSiPixelDigis", "Pixel"),
    # the emu* parameters are used only when angleSource is "emu"
    emuBarrelModel=cms.string(""),
    emuDiscModel=cms.string(""),
    emuBarrelA1=cms.string(""),
    emuDiscA1=cms.string(""),
    emuBarrelScalars=cms.vstring(),
    emuDiscScalars=cms.vstring(),
    emuLibrary=cms.string(""),
    emuSigmaSet=cms.string(""),
    emuInflation=cms.double(1.5),
    emuDiscAlphaOffset=cms.double(-0.312),
    emuSatEpsDeg=cms.double(0.01),
    emuDumpK=cms.uint32(32),
    emuTruthMaxHelixDist=cms.double(1.0),
    emuHelixStep=cms.double(0.2),
    emuDebug=cms.bool(False),
)
