"""BR-GBL: cluster ranking and broken-line fit of the OT tracks on the SmartPixels board, with its track MVAs.

  from L1Trigger.Phase3SmartPixels.customizeSmartPixels_brgbl_cff import addSmartPixelsBRGBL
  addSmartPixelsBRGBL(process)                                  # AAAA, notruncfloat

One track producer and one MVA producer per (detector scenario, quantization scenario, angle scenario), labelled
l1tSmartPixelsBRGBLTrackProducer<det><Q><A> and l1tSmartPixelsBRGBLTrackMVAProducer<det><Q><A>, <Q> empty for
notruncfloat and quantScenarioSuffix(q) otherwise, <A> empty for both-angles (the global form) and the angle scenario's
suffix otherwise (the sensor frame). They read the prompt OT tracks and the rec hits, never a refit producer.
"""
import FWCore.ParameterSet.Config as cms

from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import (
    QUANT_EMULATOR_LABEL, QUANT_PAYLOAD_MANIFEST, QUANT_TRUNC_SCENARIOS, ensureSmartPixelsOutputs, quantScenarioSuffix)

BRGBL_QUANT_SCENARIOS = ("notruncfloat",) + QUANT_TRUNC_SCENARIOS
# both-angles: the global form; the others compare each kept local slope in the sensor frame
BRGBL_ANGLE_SCENARIOS = ("both-angles", "both-angles-local", "bending-only", "non-bending-only", "neither")
_ANGLE_PAYLOAD_NAME = {"both-angles-local": "both_angles_local", "bending-only": "bending_only",
                       "non-bending-only": "nonbending_only", "neither": "no_angles"}
BRGBL_PAYLOADS = {
    ("AAAA", "notruncfloat", "both-angles"):
        "L1Trigger/Phase3SmartPixels/data/brgbl_v1_four_surface_integer_canon_v6_mva/manifest.json"}
BRGBL_PAYLOADS.update({
    ("AAAA", q, a): "L1Trigger/Phase3SmartPixels/data/brgbl_v1_four_surface_integer_canon_v6_angle_"
                    f"{'' if q == 'notruncfloat' else q + '_'}{n}/manifest.json"
    for q in BRGBL_QUANT_SCENARIOS for a, n in _ANGLE_PAYLOAD_NAME.items()})
BRGBL_MVAS = ("six+five", "six")
BRGBL_OT_TRACKS = cms.InputTag("l1tTTTracksFromTrackletEmulation", "Level1TTTracks")
BRGBL_RECHITS = "spixSmartPixelsRecHits"
BRGBL_TASK = "l1tSmartPixelsBRGBLTask"


def brgblAngleSuffix(angle):
    return "" if angle == "both-angles" else "".join(w.capitalize() for w in angle.split("-"))


def brgblSuffix(detector, quant, angle="both-angles"):
    return detector + ("" if quant == "notruncfloat" else quantScenarioSuffix(quant)) + brgblAngleSuffix(angle)


def brgblLabels(detector, quant, angle="both-angles"):
    """(track producer, MVA producer) labels of one set."""
    s = brgblSuffix(detector, quant, angle)
    return f"l1tSmartPixelsBRGBLTrackProducer{s}", f"l1tSmartPixelsBRGBLTrackMVAProducer{s}"


def brgblSetKey(detector, quant, angle="both-angles"):
    """'<det>:<quant>' for both-angles, '<det>:<quant>:<angle>' for an angle scenario."""
    return f"{detector}:{quant}" + ("" if angle == "both-angles" else f":{angle}")


def brgblSets(process):
    """The configured sets as (detector, quantization scenario, angle scenario) triples."""
    if not hasattr(process, "smartPixelsBRGBL"):
        return []
    return [tuple(x.split(":")) + (("both-angles",) if x.count(":") == 1 else ()) for x in process.smartPixelsBRGBL.sets]


def brgblHasPayload(detector, quant, angleScenario="both-angles", payloadManifests=None):
    return ((detector, quant, angleScenario) in BRGBL_PAYLOADS
            or brgblSetKey(detector, quant, angleScenario) in (payloadManifests or {}))


def addSmartPixelsBRGBL(process, detectorScenarios=("AAAA",), quantScenarios=("notruncfloat",),
                        angleScenarios=("both-angles",), payloadManifests=None, hardwareLimits=True, mvas="six+five",
                        mvaAbsent=(), expectedOTFitParameters=5, testPayloads=False):
    """Adds the BR-GBL producers of every (detector, quantization, angle) scenario combination; idempotent per set.

    payloadManifests: {"<det>:<quant>": manifest} (both-angles) or {"<det>:<quant>:<angle>": manifest}, overriding
    BRGBL_PAYLOADS. A trunc scenario without its own payload runs on the notruncfloat payload only with
    testPayloads=True, and only in both-angles. mvaAbsent: set keys (as in payloadManifests) whose MVA producer writes
    empty records (no model for that track set)."""
    if isinstance(angleScenarios, str):
        raise ValueError("BR-GBL: angleScenarios is a list of angle scenarios")
    unknownAngles = [a for a in angleScenarios if a not in BRGBL_ANGLE_SCENARIOS]
    if unknownAngles:
        raise ValueError(f"BR-GBL: unknown angle scenario {unknownAngles[0]!r}; valid: {BRGBL_ANGLE_SCENARIOS}")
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
        if not isinstance(key, str) or key.count(":") not in (1, 2):
            raise ValueError(f"BR-GBL: payloadManifests key {key!r} is not '<det>:<quant>' or '<det>:<quant>:<angle>'")
        parts = tuple(key.split(":"))
        payloads[parts if len(parts) == 3 else parts + ("both-angles",)] = manifest
    configured = {brgblSetKey(d, q, a) for d in detectorScenarios for q in quantScenarios for a in angleScenarios}
    unknown = [e for e in mvaAbsent if e not in configured]
    if unknown:
        raise ValueError(f"BR-GBL: mvaAbsent entries {unknown} name no configured set")
    if not hasattr(process, "smartPixelsBRGBL"):
        process.smartPixelsBRGBL = cms.PSet(sets=cms.vstring(), payloads=cms.vstring())
    from L1Trigger.Phase3SmartPixels.l1tSmartPixelsBRGBLTrackProducer_cfi import l1tSmartPixelsBRGBLTrackProducer
    from L1Trigger.Phase3SmartPixels.l1tSmartPixelsBRGBLTrackMVAProducer_cfi import l1tSmartPixelsBRGBLTrackMVAProducer
    labels = []
    for det in detectorScenarios:
        for q in quantScenarios:
            if q not in BRGBL_QUANT_SCENARIOS:
                raise ValueError(f"BR-GBL: unknown quantization scenario {q!r}; valid: {BRGBL_QUANT_SCENARIOS}")
            for a in angleScenarios:
                manifest = payloads.get((det, q, a))
                if manifest is None:
                    fallback = payloads.get((det, "notruncfloat", a))
                    if fallback is None:
                        raise ValueError(f"BR-GBL: no payload set for detector scenario {det}")
                    if not testPayloads or a != "both-angles":
                        raise ValueError(f"BR-GBL: no payload set for {det} {q}; testPayloads=True runs it on the "
                                         "notruncfloat payload (TEST)")
                    manifest = fallback
                recHits = cms.InputTag(BRGBL_RECHITS)
                if q != "notruncfloat":
                    ensureSmartPixelsOutputs(process)
                    recHits = cms.InputTag(QUANT_EMULATOR_LABEL, q)
                trackLabel, mvaLabel = brgblLabels(det, q, a)
                if not hasattr(process, trackLabel):
                    setattr(process, trackLabel, l1tSmartPixelsBRGBLTrackProducer.clone())
                    setattr(process, mvaLabel, l1tSmartPixelsBRGBLTrackMVAProducer.clone())
                t, m = getattr(process, trackLabel), getattr(process, mvaLabel)
                t.tracks = BRGBL_OT_TRACKS
                t.recHits = recHits
                t.payloadManifest = manifest
                t.readWidths = hardwareLimits
                t.expectedOTFitParameters = expectedOTFitParameters
                # the sensor frame without truncation applies the emulator's edge rule to the rec hits' slopes; the
                # emulator's outputs already carry it
                t.sentSlopeEdge = a != "both-angles" and q == "notruncfloat"
                if t.sentSlopeEdge.value():
                    t.outputPayloadManifest = QUANT_PAYLOAD_MANIFEST
                m.tracks = cms.InputTag(trackLabel, "Level1TTTracks")
                m.payloadManifest = manifest
                m.corrections = mvas == "six+five"
                key = brgblSetKey(det, q, a)
                m.mvaAbsent = key in mvaAbsent
                labels += [trackLabel, mvaLabel]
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
