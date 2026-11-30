"""BR-GBL: cluster ranking and broken-line fit of the OT tracks on the SmartPixels board, with its track MVAs.

  from L1Trigger.Phase3SmartPixels.customizeSmartPixels_brgbl_cff import addSmartPixelsBRGBL
  addSmartPixelsBRGBL(process)                                  # AAAA, notruncfloat

One track producer and one MVA producer per (detector scenario, quantization scenario), labelled
l1tSmartPixelsBRGBLTrackProducer<det><Q> and l1tSmartPixelsBRGBLTrackMVAProducer<det><Q>, <Q> empty for notruncfloat
and quantScenarioSuffix(q) otherwise. They read the prompt OT tracks and the rec hits, never a refit producer.
"""
import FWCore.ParameterSet.Config as cms

from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import (
    QUANT_EMULATOR_LABEL, QUANT_TRUNC_SCENARIOS, ensureSmartPixelsOutputs, quantScenarioSuffix)

BRGBL_PAYLOADS = {
    ("AAAA", "notruncfloat", "both-angles"):
        "L1Trigger/Phase3SmartPixels/data/brgbl_v1_four_surface_integer_canon_v6_mva/manifest.json"}
BRGBL_QUANT_SCENARIOS = ("notruncfloat",) + QUANT_TRUNC_SCENARIOS
BRGBL_ANGLE_SCENARIOS = ("both-angles",)
BRGBL_MVAS = ("six+five", "six")
BRGBL_OT_TRACKS = cms.InputTag("l1tTTTracksFromTrackletEmulation", "Level1TTTracks")
BRGBL_RECHITS = "spixSmartPixelsRecHits"
BRGBL_TASK = "l1tSmartPixelsBRGBLTask"


def brgblSuffix(detector, quant):
    return detector + ("" if quant == "notruncfloat" else quantScenarioSuffix(quant))


def brgblLabels(detector, quant):
    """(track producer, MVA producer) labels of one set."""
    s = brgblSuffix(detector, quant)
    return f"l1tSmartPixelsBRGBLTrackProducer{s}", f"l1tSmartPixelsBRGBLTrackMVAProducer{s}"


def brgblSets(process):
    """The configured sets as (detector, quantization scenario) pairs."""
    if not hasattr(process, "smartPixelsBRGBL"):
        return []
    return [tuple(x.split(":")) for x in process.smartPixelsBRGBL.sets]


def brgblHasPayload(detector, quant, angleScenario="both-angles", payloadManifests=None):
    return (detector, quant, angleScenario) in BRGBL_PAYLOADS or f"{detector}:{quant}" in (payloadManifests or {})


def addSmartPixelsBRGBL(process, detectorScenarios=("AAAA",), quantScenarios=("notruncfloat",),
                        angleScenario="both-angles", payloadManifests=None, hardwareLimits=True, mvas="six+five",
                        mvaAbsent=(), expectedOTFitParameters=5, testPayloads=False):
    """Adds the BR-GBL producers of every (detector, quantization) scenario pair; idempotent per pair.

    payloadManifests: {"<det>:<quant>": manifest} overriding BRGBL_PAYLOADS. A trunc scenario without its own payload
    runs on the notruncfloat payload only with testPayloads=True. mvaAbsent: "<det>:<quant>" entries whose MVA producer
    writes empty records (no model for that track set)."""
    if angleScenario not in BRGBL_ANGLE_SCENARIOS:
        raise ValueError(f"BR-GBL: unknown angle scenario {angleScenario!r}; valid: {BRGBL_ANGLE_SCENARIOS}")
    if mvas not in BRGBL_MVAS:
        raise ValueError(f"BR-GBL: mvas must be one of {BRGBL_MVAS}, not {mvas!r}")
    if not hasattr(process, BRGBL_RECHITS):
        raise RuntimeError(f"BR-GBL needs the SmartPixels rec hits ({BRGBL_RECHITS}): add a seedless refit variant "
                           "or ensureSmartPixelsRecHits first")
    tracklet = getattr(process, BRGBL_OT_TRACKS.getModuleLabel(), None)
    if tracklet is not None and hasattr(tracklet, "Hnpar") and tracklet.Hnpar.value() != expectedOTFitParameters:
        raise ValueError(f"BR-GBL: the prompt OT tracks are fitted with Hnpar={tracklet.Hnpar.value()}, "
                         f"{expectedOTFitParameters} expected")
    payloads = dict(BRGBL_PAYLOADS)
    for key, manifest in (payloadManifests or {}).items():
        if not isinstance(key, str) or key.count(":") != 1:
            raise ValueError(f"BR-GBL: payloadManifests key {key!r} is not '<det>:<quant>'")
        payloads[tuple(key.split(":")) + (angleScenario,)] = manifest
    unknown = [e for e in mvaAbsent if tuple(e.split(":")) not in
               {(d, q) for d in detectorScenarios for q in quantScenarios}]
    if unknown:
        raise ValueError(f"BR-GBL: mvaAbsent entries {unknown} name no configured set")
    if not hasattr(process, "smartPixelsBRGBL"):
        process.smartPixelsBRGBL = cms.PSet(sets=cms.vstring(), payloads=cms.vstring(), angleScenario=cms.string(
            angleScenario))
    if process.smartPixelsBRGBL.angleScenario.value() != angleScenario:
        raise ValueError("BR-GBL: one angle scenario per job")
    from L1Trigger.Phase3SmartPixels.l1tSmartPixelsBRGBLTrackProducer_cfi import l1tSmartPixelsBRGBLTrackProducer
    from L1Trigger.Phase3SmartPixels.l1tSmartPixelsBRGBLTrackMVAProducer_cfi import l1tSmartPixelsBRGBLTrackMVAProducer
    labels = []
    for det in detectorScenarios:
        for q in quantScenarios:
            if q not in BRGBL_QUANT_SCENARIOS:
                raise ValueError(f"BR-GBL: unknown quantization scenario {q!r}; valid: {BRGBL_QUANT_SCENARIOS}")
            manifest = payloads.get((det, q, angleScenario))
            if manifest is None:
                fallback = payloads.get((det, "notruncfloat", angleScenario))
                if fallback is None:
                    raise ValueError(f"BR-GBL: no payload set for detector scenario {det}")
                if not testPayloads:
                    raise ValueError(f"BR-GBL: no payload set for {det} {q}; testPayloads=True runs it on the "
                                     "notruncfloat payload (TEST)")
                manifest = fallback
            recHits = cms.InputTag(BRGBL_RECHITS)
            if q != "notruncfloat":
                ensureSmartPixelsOutputs(process)
                recHits = cms.InputTag(QUANT_EMULATOR_LABEL, q)
            trackLabel, mvaLabel = brgblLabels(det, q)
            if not hasattr(process, trackLabel):
                setattr(process, trackLabel, l1tSmartPixelsBRGBLTrackProducer.clone())
                setattr(process, mvaLabel, l1tSmartPixelsBRGBLTrackMVAProducer.clone())
            t, m = getattr(process, trackLabel), getattr(process, mvaLabel)
            t.tracks = BRGBL_OT_TRACKS
            t.recHits = recHits
            t.payloadManifest = manifest
            t.readWidths = hardwareLimits
            t.expectedOTFitParameters = expectedOTFitParameters
            m.tracks = cms.InputTag(trackLabel, "Level1TTTracks")
            m.payloadManifest = manifest
            m.corrections = mvas == "six+five"
            m.mvaAbsent = f"{det}:{q}" in mvaAbsent
            labels += [trackLabel, mvaLabel]
            key = f"{det}:{q}"
            if key not in process.smartPixelsBRGBL.sets:
                process.smartPixelsBRGBL.sets.append(key)
                process.smartPixelsBRGBL.payloads.append(manifest)
    if not hasattr(process, BRGBL_TASK):
        setattr(process, BRGBL_TASK, cms.Task())
    task = getattr(process, BRGBL_TASK)
    for label in labels:
        task.add(getattr(process, label))
    for _, path in list(process.paths_().items()) + list(process.endpaths_().items()):
        path.associate(task)
        if hasattr(process, "spixSmartPixelsRecHitTask"):
            path.associate(process.spixSmartPixelsRecHitTask)
        if hasattr(process, "spixSmartPixelsOutputsTask"):
            path.associate(process.spixSmartPixelsOutputsTask)
    return process
