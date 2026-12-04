"""BR-GBL: cluster ranking and broken-line fit of the OT tracks on the SmartPixels board, with its track MVAs.

  from L1Trigger.Phase3SmartPixels.customizeSmartPixels_brgbl_cff import addSmartPixelsBRGBL
  addSmartPixelsBRGBL(process)       # AAAA: every quantization x angle scenario, the cap scenarios both-angles (22 sets)

One track producer and one MVA producer per (detector scenario, quantization scenario, angle scenario), labelled
l1tSmartPixelsBRGBLTrackProducer<det><Q><A> and l1tSmartPixelsBRGBLTrackMVAProducer<det><Q><A>, <Q> empty for
notruncfloat and quantScenarioSuffix(q) otherwise, <A> empty for both-angles (the global form) and the angle scenario's
suffix otherwise (the sensor frame). They read the prompt OT tracks (an extended set the extended ones) and the rec
hits, never a refit producer. An extended set (extendedSets, both-angles only) is labelled
l1tSmartPixelsBRGBLExtTrackProducer<det><Q> and l1tSmartPixelsBRGBLExtTrackMVAProducer<det><Q>, its payload of the
training <training>ext. A detector scenario's switched-off surfaces (letter k for layer ILk and disc IDk, I switched
off) are never fetched: their clusters are not read, the track crosses none of them.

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
# the trainings whose set names carry no detector scenario: AAAA sets only
BRGBL_BARE_TRAININGS = ("elements", "canon_v6")
# every active-layer mask but IIII, which leaves no surface
BRGBL_DETECTORS = tuple(m for m in (a + b + c + d for a in "AI" for b in "AI" for c in "AI" for d in "AI")
                        if m != "IIII")
BRGBL_MVAS = ("six+five", "six")
BRGBL_OT_TRACKS = cms.InputTag("l1tTTTracksFromTrackletEmulation", "Level1TTTracks")
BRGBL_OT_EXT_TRACKS = cms.InputTag("l1tTTTracksFromExtendedTrackletEmulation", "Level1TTTracks")
BRGBL_RECHITS = "spixSmartPixelsRecHits"
BRGBL_LABEL_PREFIX = "l1tSmartPixelsBRGBL"
BRGBL_TASK = "l1tSmartPixelsBRGBLTask"
BRGBL_CHAIN_TASK = "l1tSmartPixelsBRGBLChainTask"
# never copied: track producers and their truth associators are each chain's own inputs
_NOT_DOWNSTREAM_TYPES = INJECTOR_PROTECTED_TYPES + ("L1SmartPixelsBRGBLTrackMVAProducer",)


def brgblPayloadManifest(quant, angle="both-angles", training=BRGBL_PAYLOAD_TRAINING, detector="AAAA"):
    """The payload set brgbl_v1_four_surface_integer_<training>_<detector>_<kind>, <kind> = mva (notruncfloat,
    both-angles), <quant> (trunc or cap scenario, both-angles) or angle_[<quant>_]<angle> (the other angle scenarios;
    no cap scenario). A training of BRGBL_BARE_TRAININGS names its AAAA sets without the detector scenario; it has no
    other. An extended set's training, <training>ext, is never one of them."""
    if angle == "both-angles":
        kind = "mva" if quant == "notruncfloat" else quant
    else:
        kind = "angle_" + ("" if quant == "notruncfloat" else quant + "_") + _ANGLE_PAYLOAD_NAME[angle]
    name = f"{training}_{kind}" if training in BRGBL_BARE_TRAININGS and detector == "AAAA" else \
        f"{training}_{detector}_{kind}"
    return f"L1Trigger/Phase3SmartPixels/data/brgbl_v1_four_surface_integer_{name}/manifest.json"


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


def brgblExtLabels(detector, quant):
    """(track producer, MVA producer) labels of one extended set."""
    s = brgblSuffix(detector, quant)
    return f"{BRGBL_LABEL_PREFIX}ExtTrackProducer{s}", f"{BRGBL_LABEL_PREFIX}ExtTrackMVAProducer{s}"


def brgblExtSetKey(detector, quant):
    """'<det>:<quant>:extended', the key of an extended set."""
    return f"{detector}:{quant}:extended"


def brgblExtSets(process):
    """The configured extended sets as (detector, quantization scenario) pairs."""
    state = getattr(process, "smartPixelsBRGBL", None)
    return [tuple(x.split(":")[:2]) for x in getattr(state, "extSets", [])]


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
        bare = any(f"_integer_{t}_{d}_" in m for m in state.missing for t in BRGBL_BARE_TRAININGS
                   for d in BRGBL_DETECTORS if d != "AAAA")
        raise RuntimeError(f"BR-GBL: {len(state.missing)} payload set(s) not installed: {', '.join(state.missing)}"
                           + (" (a cap scenario without a set in this training: leave it out of quantScenarios, or "
                              "extendedSets for an extended set, or give a payload set of that scenario in "
                              "payloadManifests)" if caps else "")
                           + (f" (the trainings {', '.join(BRGBL_BARE_TRAININGS)} have AAAA sets only: give a "
                              "payloadTraining with this detector scenario's sets)" if bare else ""))


def addSmartPixelsBRGBL(process, detectorScenarios=("AAAA",), quantScenarios=BRGBL_QUANT_SCENARIOS,
                        angleScenarios=BRGBL_ANGLE_SCENARIOS, payloadManifests=None,
                        payloadTraining=BRGBL_PAYLOAD_TRAINING, hardwareLimits=True, mvas="six+five", mvaAbsent=(),
                        expectedOTFitParameters=5, extendedSets=()):
    """Configures the BR-GBL producers of every (detector, quantization, angle) scenario combination, and only those:
    a set configured by an earlier call and not by this one is removed. A cap scenario (onetruncfloat, twotruncfloat)
    has the both-angles set only.

    Each set reads brgblPayloadManifest(quant, angle, payloadTraining, detector), unless payloadManifests gives
    {"<det>:<quant>": manifest} (both-angles) or {"<det>:<quant>:<angle>": manifest}, a payload set of the set's
    detector and quantization scenarios (the producers refuse another). A payload set that is not installed is refused
    when the process description is made (validateBRGBL). mvaAbsent: set keys (as in payloadManifests) whose MVA
    producer writes empty records (no model for that track set).

    extendedSets: quantization scenarios with a both-angles set on the extended OT tracks as well, keyed
    '<det>:<quant>:extended', reading brgblPayloadManifest(quant, 'both-angles', payloadTraining + 'ext')."""
    if isinstance(detectorScenarios, str) or not detectorScenarios or len(set(detectorScenarios)) != len(detectorScenarios):
        raise ValueError(f"BR-GBL: the detector scenarios are a non-empty list without repeats, not {detectorScenarios!r}")
    unknown = [d for d in detectorScenarios if d not in BRGBL_DETECTORS]
    if unknown:
        raise ValueError(f"BR-GBL: unknown detector scenario {unknown[0]!r}: four letters A (active) or I (switched off), "
                         "not IIII")
    checkBRGBLScenarios(quantScenarios, angleScenarios)
    if not isinstance(extendedSets, (list, tuple)) or len(set(extendedSets)) != len(extendedSets) or \
            set(extendedSets) - set(BRGBL_QUANT_SCENARIOS):
        raise ValueError(f"BR-GBL: the extended sets are a list, without repeats, of {BRGBL_QUANT_SCENARIOS}, not "
                         f"{extendedSets!r}")
    if set(quantScenarios) & set(QUANT_CAP_SCENARIOS) and "both-angles" not in angleScenarios:
        raise ValueError("BR-GBL: the cap scenarios have a both-angles set only; keep 'both-angles' in angleScenarios")
    if mvas not in BRGBL_MVAS:
        raise ValueError(f"BR-GBL: mvas must be one of {BRGBL_MVAS}, not {mvas!r}")
    if not hasattr(process, BRGBL_RECHITS):
        raise RuntimeError(f"BR-GBL needs the SmartPixels rec hits ({BRGBL_RECHITS}): ensureSmartPixelsRecHits first")
    for name, tracks, used in (("prompt", BRGBL_OT_TRACKS, True), ("extended", BRGBL_OT_EXT_TRACKS, extendedSets)):
        tracklet = getattr(process, tracks.getModuleLabel(), None)
        if used and tracklet is not None and hasattr(tracklet, "Hnpar") and \
                tracklet.Hnpar.value() != expectedOTFitParameters:
            raise ValueError(f"BR-GBL: the {name} OT tracks are fitted with Hnpar={tracklet.Hnpar.value()}, "
                             f"{expectedOTFitParameters} expected")
    sets = [(d, q, a) for d in detectorScenarios for q, a in brgblQuantAngles(quantScenarios, angleScenarios)]
    extSets = [(d, q) for d in detectorScenarios for q in extendedSets]
    configured = {brgblSetKey(*s) for s in sets} | {brgblExtSetKey(*s) for s in extSets}
    for name, keys in (("payloadManifests", payloadManifests or {}), ("mvaAbsent", mvaAbsent)):
        unknown = [k for k in keys if k not in configured]
        if unknown:
            raise ValueError(f"BR-GBL: {name} entries {unknown} name no configured set ('<det>:<quant>' for "
                             "both-angles, '<det>:<quant>:<angle>' for another angle scenario, "
                             "'<det>:<quant>:extended' for an extended set; a call that drops a set gives these "
                             "again without its key)")
    manifests = {}
    for key, det, q, a, training in [(brgblSetKey(*s), *s, payloadTraining) for s in sets] + \
            [(brgblExtSetKey(*s), *s, "both-angles", payloadTraining + "ext") for s in extSets]:
        manifests[key] = (payloadManifests or {}).get(key) or brgblPayloadManifest(q, a, training, det)
    if not hasattr(process, "smartPixelsBRGBL"):
        process.smartPixelsBRGBL = _BRGBLState(sets=cms.vstring(), payloads=cms.vstring(), missing=cms.vstring())
    if not hasattr(process, BRGBL_TASK):
        setattr(process, BRGBL_TASK, cms.Task())
    task = getattr(process, BRGBL_TASK)
    removeModules(process, [label for s in brgblSets(process) if brgblSetKey(*s) not in configured
                                  for label in brgblLabels(*s)] +
                  [label for s in brgblExtSets(process) if brgblExtSetKey(*s) not in configured
                   for label in brgblExtLabels(*s)])
    from L1Trigger.Phase3SmartPixels.l1tSmartPixelsBRGBLTrackProducer_cfi import l1tSmartPixelsBRGBLTrackProducer
    from L1Trigger.Phase3SmartPixels.l1tSmartPixelsBRGBLTrackMVAProducer_cfi import l1tSmartPixelsBRGBLTrackMVAProducer
    for key, det, q, a, tracks, (trackLabel, mvaLabel) in \
            [(brgblSetKey(*s), *s, BRGBL_OT_TRACKS, brgblLabels(*s)) for s in sets] + \
            [(brgblExtSetKey(*s), *s, "both-angles", BRGBL_OT_EXT_TRACKS, brgblExtLabels(*s)) for s in extSets]:
        manifest = manifests[key]
        recHits = cms.InputTag(BRGBL_RECHITS)
        if q != "notruncfloat":
            ensureSmartPixelsOutputs(process)
            recHits = cms.InputTag(QUANT_EMULATOR_LABEL, q)
        if not hasattr(process, trackLabel):
            setattr(process, trackLabel, l1tSmartPixelsBRGBLTrackProducer.clone())
            setattr(process, mvaLabel, l1tSmartPixelsBRGBLTrackMVAProducer.clone())
        t, m = getattr(process, trackLabel), getattr(process, mvaLabel)
        t.tracks = tracks
        t.recHits = recHits
        t.payloadManifest = manifest
        t.detectorScenario = m.detectorScenario = det
        t.quantizationScenario = m.quantizationScenario = q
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
        m.mvaAbsent = key in mvaAbsent
        task.add(t, m)
    process.smartPixelsBRGBL.sets = cms.vstring(*[brgblSetKey(*s) for s in sets])
    if extSets:
        process.smartPixelsBRGBL.extSets = cms.vstring(*[brgblExtSetKey(*s) for s in extSets])
    elif hasattr(process.smartPixelsBRGBL, "extSets"):
        delattr(process.smartPixelsBRGBL, "extSets")
    process.smartPixelsBRGBL.payloads = cms.vstring(*manifests.values())
    process.smartPixelsBRGBL.missing = cms.vstring(*missingPayloads(manifests.values()))
    if hasattr(process, QUANT_EMULATOR_LABEL):
        caps = sorted(({q for _, q, _ in sets} | {q for _, q in extSets}) & set(QUANT_CAP_SCENARIOS))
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
