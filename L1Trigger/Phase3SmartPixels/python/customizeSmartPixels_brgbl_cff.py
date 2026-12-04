"""BR-GBL: cluster ranking and broken-line fit of the OT tracks on the SmartPixels board, with its track MVAs.

  from L1Trigger.Phase3SmartPixels.customizeSmartPixels_brgbl_cff import addSmartPixelsBRGBL
  addSmartPixelsBRGBL(process)       # AAAA: every quantization x angle scenario, the cap scenarios both-angles (22 sets)

One track producer and one MVA producer per (detector scenario, quantization scenario, angle scenario), labelled
l1tSmartPixelsBRGBLTrackProducer<det><Q><A> and l1tSmartPixelsBRGBLTrackMVAProducer<det><Q><A>, <Q> empty for
notruncfloat and quantScenarioSuffix(q) otherwise, <A> empty for both-angles (the global form) and the angle scenario's
suffix otherwise (the sensor frame). They read the prompt OT tracks and the rec hits, never a refit producer.

copySmartPixelsBRGBLChains copies the L1 emulation downstream of one set's tracks for other sets.
"""
import os

import FWCore.ParameterSet.Config as cms

from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import (
    INJECTOR_PROTECTED_TYPES, QUANT_CAP_SCENARIOS, QUANT_EMULATOR_LABEL, QUANT_PAYLOAD_MANIFEST, QUANT_TRUNC_SCENARIOS,
    _mapInputTags, downstreamProducers, ensureSmartPixelsOutputs, inputLabels,
    quantScenarioSuffix, removeModules, smartPixelsTrackAssociator, smartPixelsTrackAssociatorLabel)

# the quantization scenarios, all in the default; the cap scenarios have a both-angles set only
BRGBL_QUANT_SCENARIOS = ("notruncfloat",) + QUANT_TRUNC_SCENARIOS + tuple(QUANT_CAP_SCENARIOS)
# both-angles: the global form; the others compare each kept local slope in the sensor frame
BRGBL_ANGLE_SCENARIOS = ("both-angles", "both-angles-local", "bending-only", "non-bending-only", "neither")
_ANGLE_PAYLOAD_NAME = {"both-angles-local": "both_angles_local", "bending-only": "bending_only",
                       "non-bending-only": "nonbending_only", "neither": "no_angles"}
# the training of the payload sets read by name (brgblPayloadManifest); one switch for a retrained set of all scenarios
BRGBL_PAYLOAD_TRAINING = "elements"
BRGBL_PAYLOAD_DETECTORS = ("AAAA",)
BRGBL_MVAS = ("six+five", "six")
BRGBL_OT_TRACKS = cms.InputTag("l1tTTTracksFromTrackletEmulation", "Level1TTTracks")
BRGBL_RECHITS = "spixSmartPixelsRecHits"
BRGBL_LABEL_PREFIX = "l1tSmartPixelsBRGBL"
BRGBL_TASK = "l1tSmartPixelsBRGBLTask"
BRGBL_CHAIN_TASK = "l1tSmartPixelsBRGBLChainTask"
# never copied: track producers and their truth associators are each chain's own inputs
_NOT_DOWNSTREAM_TYPES = INJECTOR_PROTECTED_TYPES + ("L1SmartPixelsBRGBLTrackMVAProducer",)


def brgblPayloadManifest(quant, angle="both-angles", training=BRGBL_PAYLOAD_TRAINING):
    """The payload set of an AAAA set: brgbl_v1_four_surface_integer_<training>_<kind>, <kind> = mva (notruncfloat,
    both-angles), <quant> (trunc or cap scenario, both-angles) or angle_[<quant>_]<angle> (the other angle scenarios;
    no cap scenario)."""
    if angle == "both-angles":
        kind = "mva" if quant == "notruncfloat" else quant
    else:
        kind = "angle_" + ("" if quant == "notruncfloat" else quant + "_") + _ANGLE_PAYLOAD_NAME[angle]
    return f"L1Trigger/Phase3SmartPixels/data/brgbl_v1_four_surface_integer_{training}_{kind}/manifest.json"


def brgblAngleSuffix(angle):
    return "" if angle == "both-angles" else "".join(w.capitalize() for w in angle.split("-"))


def brgblSuffix(detector, quant, angle="both-angles"):
    return detector + ("" if quant == "notruncfloat" else quantScenarioSuffix(quant)) + brgblAngleSuffix(angle)


def brgblLabels(detector, quant, angle="both-angles"):
    """(track producer, MVA producer) labels of one set."""
    s = brgblSuffix(detector, quant, angle)
    return f"{BRGBL_LABEL_PREFIX}TrackProducer{s}", f"{BRGBL_LABEL_PREFIX}TrackMVAProducer{s}"


def brgblSetKey(detector, quant, angle="both-angles"):
    """'<det>:<quant>' for both-angles, '<det>:<quant>:<angle>' for an angle scenario."""
    return f"{detector}:{quant}" + ("" if angle == "both-angles" else f":{angle}")


def brgblSets(process):
    """The configured sets as (detector, quantization scenario, angle scenario) triples."""
    if not hasattr(process, "smartPixelsBRGBL"):
        return []
    return [tuple(x.split(":")) + (("both-angles",) if x.count(":") == 1 else ()) for x in process.smartPixelsBRGBL.sets]


def missingPayloads(manifests):
    """The manifests that edm::FileInPath would not find (a plain path is taken as it is)."""
    roots = [r for r in os.environ.get("CMSSW_SEARCH_PATH", "").split(":") if r]
    return sorted({m for m in manifests if not (os.path.isabs(m) and os.path.isfile(m))
                   and not any(os.path.isfile(os.path.join(r, m)) for r in roots)})


def brgblQuantAngles(quantScenarios=BRGBL_QUANT_SCENARIOS, angleScenarios=BRGBL_ANGLE_SCENARIOS):
    """The (quantization, angle) scenarios of the sets: every pair, the cap scenarios with both-angles only."""
    return [(q, a) for q in quantScenarios for a in angleScenarios if q not in QUANT_CAP_SCENARIOS or a == "both-angles"]


def checkBRGBLScenarios(quantScenarios, angleScenarios):
    for kind, given, valid in (("quantization", quantScenarios, BRGBL_QUANT_SCENARIOS),
                               ("angle", angleScenarios, BRGBL_ANGLE_SCENARIOS)):
        if isinstance(given, str) or not given or len(set(given)) != len(given):
            raise ValueError(f"BR-GBL: the {kind} scenarios are a non-empty list without repeats, not {given!r}")
        unknown = [x for x in given if x not in valid]
        if unknown:
            raise ValueError(f"BR-GBL: unknown {kind} scenario {unknown[0]!r}; valid: {valid}")


class _BRGBLState(cms.PSet):
    """The configured sets; refuses to enter the process description while a set's payload is not installed, so that a
    later call (e.g. a single scenario, or another payload training) decides."""

    def pythonTypeName(self):
        return "cms.PSet"

    def insertInto(self, parameterSet, myname):
        validateBRGBL(self)
        super().insertInto(parameterSet, myname)


def validateBRGBL(state):
    if list(state.missing):
        caps = any(f"_{q}/manifest.json" in m for m in state.missing for q in QUANT_CAP_SCENARIOS)
        raise RuntimeError(f"BR-GBL: {len(state.missing)} payload set(s) not installed: {', '.join(state.missing)}"
                           + (" (a cap scenario without a set in this training: leave it out of quantScenarios or "
                              "give it in payloadManifests)" if caps else ""))


def addSmartPixelsBRGBL(process, detectorScenarios=("AAAA",), quantScenarios=BRGBL_QUANT_SCENARIOS,
                        angleScenarios=BRGBL_ANGLE_SCENARIOS, payloadManifests=None,
                        payloadTraining=BRGBL_PAYLOAD_TRAINING, hardwareLimits=True, mvas="six+five", mvaAbsent=(),
                        expectedOTFitParameters=5):
    """Configures the BR-GBL producers of every (detector, quantization, angle) scenario combination, and only those:
    a set configured by an earlier call and not by this one is removed. A cap scenario (onetruncfloat, twotruncfloat)
    has the both-angles set only.

    Each set reads brgblPayloadManifest(quant, angle, payloadTraining) (detector scenarios of BRGBL_PAYLOAD_DETECTORS),
    unless payloadManifests gives {"<det>:<quant>": manifest} (both-angles) or {"<det>:<quant>:<angle>": manifest}.
    A payload set that is not installed is refused when the process description is made (validateBRGBL). mvaAbsent:
    set keys (as in payloadManifests) whose MVA producer writes empty records (no model for that track set)."""
    if isinstance(detectorScenarios, str) or not detectorScenarios or len(set(detectorScenarios)) != len(detectorScenarios):
        raise ValueError(f"BR-GBL: the detector scenarios are a non-empty list without repeats, not {detectorScenarios!r}")
    checkBRGBLScenarios(quantScenarios, angleScenarios)
    if set(quantScenarios) & set(QUANT_CAP_SCENARIOS) and "both-angles" not in angleScenarios:
        raise ValueError("BR-GBL: the cap scenarios have a both-angles set only; keep 'both-angles' in angleScenarios")
    if mvas not in BRGBL_MVAS:
        raise ValueError(f"BR-GBL: mvas must be one of {BRGBL_MVAS}, not {mvas!r}")
    if not hasattr(process, BRGBL_RECHITS):
        raise RuntimeError(f"BR-GBL needs the SmartPixels rec hits ({BRGBL_RECHITS}): ensureSmartPixelsRecHits first")
    tracklet = getattr(process, BRGBL_OT_TRACKS.getModuleLabel(), None)
    if tracklet is not None and hasattr(tracklet, "Hnpar") and tracklet.Hnpar.value() != expectedOTFitParameters:
        raise ValueError(f"BR-GBL: the prompt OT tracks are fitted with Hnpar={tracklet.Hnpar.value()}, "
                         f"{expectedOTFitParameters} expected")
    sets = [(d, q, a) for d in detectorScenarios for q, a in brgblQuantAngles(quantScenarios, angleScenarios)]
    configured = {brgblSetKey(*s) for s in sets}
    for name, keys in (("payloadManifests", payloadManifests or {}), ("mvaAbsent", mvaAbsent)):
        unknown = [k for k in keys if k not in configured]
        if unknown:
            raise ValueError(f"BR-GBL: {name} entries {unknown} name no configured set ('<det>:<quant>' for "
                             "both-angles, '<det>:<quant>:<angle>' for another angle scenario)")
    manifests = {}
    for s in sets:
        manifests[s] = (payloadManifests or {}).get(brgblSetKey(*s)) or (
            brgblPayloadManifest(s[1], s[2], payloadTraining) if s[0] in BRGBL_PAYLOAD_DETECTORS else None)
        if manifests[s] is None:
            raise ValueError(f"BR-GBL: no payload set for {brgblSetKey(*s)}: give it in payloadManifests")
    if not hasattr(process, "smartPixelsBRGBL"):
        process.smartPixelsBRGBL = _BRGBLState(sets=cms.vstring(), payloads=cms.vstring(), missing=cms.vstring())
    if not hasattr(process, BRGBL_TASK):
        setattr(process, BRGBL_TASK, cms.Task())
    task = getattr(process, BRGBL_TASK)
    removeModules(process, [label for s in brgblSets(process) if brgblSetKey(*s) not in configured
                                  for label in brgblLabels(*s)])
    from L1Trigger.Phase3SmartPixels.l1tSmartPixelsBRGBLTrackProducer_cfi import l1tSmartPixelsBRGBLTrackProducer
    from L1Trigger.Phase3SmartPixels.l1tSmartPixelsBRGBLTrackMVAProducer_cfi import l1tSmartPixelsBRGBLTrackMVAProducer
    for det, q, a in sets:
        manifest = manifests[(det, q, a)]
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
        m.mvaAbsent = brgblSetKey(det, q, a) in mvaAbsent
        task.add(t, m)
    process.smartPixelsBRGBL.sets = cms.vstring(*[brgblSetKey(*s) for s in sets])
    process.smartPixelsBRGBL.payloads = cms.vstring(*[manifests[s] for s in sets])
    process.smartPixelsBRGBL.missing = cms.vstring(*missingPayloads(manifests.values()))
    if hasattr(process, QUANT_EMULATOR_LABEL):
        caps = sorted({q for _, q, _ in sets if q in QUANT_CAP_SCENARIOS})
        getattr(process, QUANT_EMULATOR_LABEL).truncfloatCaps = cms.VPSet(*[
            cms.PSet(name=cms.string(q), capPerSubarea=cms.int32(QUANT_CAP_SCENARIOS[q])) for q in caps])
    for _, path in list(process.paths_().items()) + list(process.endpaths_().items()):
        path.associate(task)
        if hasattr(process, "spixSmartPixelsRecHitTask"):
            path.associate(process.spixSmartPixelsRecHitTask)
        if hasattr(process, "spixSmartPixelsOutputsTask"):
            path.associate(process.spixSmartPixelsOutputsTask)
    return process


class BRGBLChainCopy:
    """InputTag mapping of one chain copy (for _mapInputTags): the source tracks -> the copy's tracks, their associator
    -> the copy tracks' associator (made when a copied module reads it), a copied producer -> its copy."""

    def __init__(self, process, source, target, suffix, producers):
        self.process, self.source, self.target, self.suffix = process, source, target, suffix
        self.producers = producers

    def get(self, label):
        if label == self.source:
            return self.target
        if label == smartPixelsTrackAssociatorLabel(self.source):
            associator = smartPixelsTrackAssociator(self.process, self.target)
            if associator not in self.process.smartPixelsBRGBL.chainAssociators:
                self.process.smartPixelsBRGBL.chainAssociators.append(associator)
            return associator
        return label + self.suffix if label in self.producers else None


def brgblDownstream(process, source):
    """The EDProducers that read the source track producer or its associator, through any InputTag, directly or through
    each other; nano tables, EDFilters, track producers, associators and BR-GBL MVA producers excluded."""
    return downstreamProducers(process, {source, smartPixelsTrackAssociatorLabel(source)}, _NOT_DOWNSTREAM_TYPES)


def removeSmartPixelsBRGBLChains(process, keep):
    """Removes the copies of copySmartPixelsBRGBLChains and the associators made for them, except the associator of the
    track producer keep."""
    state = getattr(process, "smartPixelsBRGBL", None)
    if state is None or not hasattr(state, "chainCopies"):
        return
    removeModules(process, list(state.chainCopies)
                  + [a for a in state.chainAssociators if a != smartPixelsTrackAssociatorLabel(keep)])
    state.chainCopies, state.chainAssociators = cms.vstring(), cms.vstring()


def copySmartPixelsBRGBLChains(process, source, targets, consumers):
    """Copies, for each {suffix: track producer label} of targets, the producers of brgblDownstream(source) that the
    consumers read, directly or through each other, labelled <label><suffix> and reading the target's tracks and the
    copies. Returns {suffix: BRGBLChainCopy}, which maps a source-chain label to its copy. Copies of an earlier call
    must be removed first (removeSmartPixelsBRGBLChains)."""
    if not hasattr(process, "smartPixelsBRGBL"):
        raise RuntimeError("copySmartPixelsBRGBLChains: configure the BR-GBL sets first (addSmartPixelsBRGBL)")
    if not targets:
        return {}
    if not hasattr(process, BRGBL_CHAIN_TASK):
        setattr(process, BRGBL_CHAIN_TASK, cms.Task())
    task = getattr(process, BRGBL_CHAIN_TASK)
    for _, path in list(process.paths_().items()) + list(process.endpaths_().items()):
        path.associate(task)
    state = process.smartPixelsBRGBL
    if not hasattr(state, "chainCopies"):
        state.chainCopies, state.chainAssociators = cms.vstring(), cms.vstring()
    downstream = brgblDownstream(process, source)
    producers, frontier = set(), set().union(*(inputLabels(getattr(process, c)) for c in consumers)) & downstream
    while frontier:
        producers |= frontier
        frontier = set().union(*(inputLabels(getattr(process, label)) for label in frontier)) & downstream - producers
    maps = {}
    for suffix, target in targets.items():
        chain = BRGBLChainCopy(process, source, target, suffix, producers)
        for label in sorted(producers):
            if hasattr(process, label + suffix):
                raise RuntimeError(f"copySmartPixelsBRGBLChains: {label + suffix} already exists")
            module = getattr(process, label).clone()
            _mapInputTags(module, chain)
            stray = [n for n in module.parameterNames_() if isinstance(getattr(module, n), (cms.string, cms.vstring))
                     and set(getattr(module, n).value() if isinstance(getattr(module, n), cms.vstring)
                             else [getattr(module, n).value()]) & (producers | {source})]
            if stray:
                raise RuntimeError(f"copySmartPixelsBRGBLChains: {label} names a source-chain module in {stray}, "
                                   "which an InputTag mapping does not reach")
            setattr(process, label + suffix, module)
            task.add(module)
            state.chainCopies.append(label + suffix)
        maps[suffix] = chain
    return maps
