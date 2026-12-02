"""BR-GBL: cluster ranking and broken-line fit of the OT tracks on the SmartPixels board, with its track MVAs.

  from L1Trigger.Phase3SmartPixels.customizeSmartPixels_brgbl_cff import addSmartPixelsBRGBL
  addSmartPixelsBRGBL(process)       # AAAA: every quantization scenario x every angle scenario (20 sets)

One track producer and one MVA producer per (detector scenario, quantization scenario, angle scenario), labelled
l1tSmartPixelsBRGBLTrackProducer<det><Q><A> and l1tSmartPixelsBRGBLTrackMVAProducer<det><Q><A>, <Q> empty for
notruncfloat and quantScenarioSuffix(q) otherwise, <A> empty for both-angles (the global form) and the angle scenario's
suffix otherwise (the sensor frame). They read the prompt OT tracks and the rec hits, never a refit producer.

copySmartPixelsBRGBLChains copies the L1 emulation downstream of one set's tracks for other sets.
"""
import os

import FWCore.ParameterSet.Config as cms

from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import (
    QUANT_EMULATOR_LABEL, QUANT_PAYLOAD_MANIFEST, QUANT_TRUNC_SCENARIOS, _isNanoTable, _mapInputTags,
    ensureSmartPixelsOutputs, quantScenarioSuffix, smartPixelsTrackAssociator, smartPixelsTrackAssociatorLabel)

BRGBL_QUANT_SCENARIOS = ("notruncfloat",) + QUANT_TRUNC_SCENARIOS
# both-angles: the global form; the others compare each kept local slope in the sensor frame
BRGBL_ANGLE_SCENARIOS = ("both-angles", "both-angles-local", "bending-only", "non-bending-only", "neither")
_ANGLE_PAYLOAD_NAME = {"both-angles-local": "both_angles_local", "bending-only": "bending_only",
                       "non-bending-only": "nonbending_only", "neither": "no_angles"}
# the training of the payload sets read by name (brgblPayloadManifest); one switch for a retrained set of all scenarios
BRGBL_PAYLOAD_TRAINING = "canon_v6"
BRGBL_PAYLOAD_DETECTORS = ("AAAA",)
BRGBL_MVAS = ("six+five", "six")
BRGBL_OT_TRACKS = cms.InputTag("l1tTTTracksFromTrackletEmulation", "Level1TTTracks")
BRGBL_RECHITS = "spixSmartPixelsRecHits"
BRGBL_TASK = "l1tSmartPixelsBRGBLTask"
BRGBL_CHAIN_TASK = "l1tSmartPixelsBRGBLChainTask"
BRGBL_PRODUCER_TYPES = ("L1SmartPixelsBRGBLTrackProducer", "L1SmartPixelsBRGBLTrackMVAProducer")


def brgblPayloadManifest(quant, angle="both-angles", training=BRGBL_PAYLOAD_TRAINING):
    """The payload set of an AAAA set: brgbl_v1_four_surface_integer_<training>_<kind>, <kind> = mva (notruncfloat,
    both-angles), <quant> (trunc, both-angles) or angle_[<quant>_]<angle> (the other angle scenarios)."""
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
    return f"l1tSmartPixelsBRGBLTrackProducer{s}", f"l1tSmartPixelsBRGBLTrackMVAProducer{s}"


def brgblSetKey(detector, quant, angle="both-angles"):
    """'<det>:<quant>' for both-angles, '<det>:<quant>:<angle>' for an angle scenario."""
    return f"{detector}:{quant}" + ("" if angle == "both-angles" else f":{angle}")


def brgblSets(process):
    """The configured sets as (detector, quantization scenario, angle scenario) triples."""
    if not hasattr(process, "smartPixelsBRGBL"):
        return []
    return [tuple(x.split(":")) + (("both-angles",) if x.count(":") == 1 else ()) for x in process.smartPixelsBRGBL.sets]


def _installed(fileInPath):
    return any(os.path.isfile(os.path.join(root, fileInPath))
               for root in os.environ.get("CMSSW_SEARCH_PATH", "").split(":") if root)


def checkBRGBLScenarios(quantScenarios, angleScenarios):
    for kind, given, valid in (("quantization", quantScenarios, BRGBL_QUANT_SCENARIOS),
                               ("angle", angleScenarios, BRGBL_ANGLE_SCENARIOS)):
        if isinstance(given, str) or not given:
            raise ValueError(f"BR-GBL: the {kind} scenarios are a non-empty list, not {given!r}")
        unknown = [x for x in given if x not in valid]
        if unknown:
            raise ValueError(f"BR-GBL: unknown {kind} scenario {unknown[0]!r}; valid: {valid}")


def removeModules(process, task, labels):
    """Delete modules, out of their task first: deleting a module a nested task holds would replace that task, where
    it is nested, by an anonymous copy."""
    for label in labels:
        if hasattr(process, label):
            task.remove(getattr(process, label))
            delattr(process, label)


def addSmartPixelsBRGBL(process, detectorScenarios=("AAAA",), quantScenarios=BRGBL_QUANT_SCENARIOS,
                        angleScenarios=BRGBL_ANGLE_SCENARIOS, payloadManifests=None,
                        payloadTraining=BRGBL_PAYLOAD_TRAINING, hardwareLimits=True, mvas="six+five", mvaAbsent=(),
                        expectedOTFitParameters=5):
    """Configures the BR-GBL producers of every (detector, quantization, angle) scenario combination, and only those:
    a set configured by an earlier call and not by this one is removed.

    Each set reads brgblPayloadManifest(quant, angle, payloadTraining) (detector scenarios of BRGBL_PAYLOAD_DETECTORS),
    unless payloadManifests gives {"<det>:<quant>": manifest} (both-angles) or {"<det>:<quant>:<angle>": manifest}.
    Refused when a payload set is not installed. mvaAbsent: set keys (as in payloadManifests) whose MVA producer writes
    empty records (no model for that track set)."""
    checkBRGBLScenarios(quantScenarios, angleScenarios)
    if mvas not in BRGBL_MVAS:
        raise ValueError(f"BR-GBL: mvas must be one of {BRGBL_MVAS}, not {mvas!r}")
    if not hasattr(process, BRGBL_RECHITS):
        raise RuntimeError(f"BR-GBL needs the SmartPixels rec hits ({BRGBL_RECHITS}): ensureSmartPixelsRecHits first")
    tracklet = getattr(process, BRGBL_OT_TRACKS.getModuleLabel(), None)
    if tracklet is not None and hasattr(tracklet, "Hnpar") and tracklet.Hnpar.value() != expectedOTFitParameters:
        raise ValueError(f"BR-GBL: the prompt OT tracks are fitted with Hnpar={tracklet.Hnpar.value()}, "
                         f"{expectedOTFitParameters} expected")
    given = {}
    for key, manifest in (payloadManifests or {}).items():
        if not isinstance(key, str) or key.count(":") not in (1, 2):
            raise ValueError(f"BR-GBL: payloadManifests key {key!r} is not '<det>:<quant>' or '<det>:<quant>:<angle>'")
        parts = tuple(key.split(":"))
        given[parts if len(parts) == 3 else parts + ("both-angles",)] = manifest
    sets = [(d, q, a) for d in detectorScenarios for q in quantScenarios for a in angleScenarios]
    configured = {brgblSetKey(*s) for s in sets}
    unknown = [e for e in mvaAbsent if e not in configured]
    if unknown:
        raise ValueError(f"BR-GBL: mvaAbsent entries {unknown} name no configured set")
    manifests = {}
    for s in sets:
        manifests[s] = given.get(s) or (brgblPayloadManifest(s[1], s[2], payloadTraining)
                                        if s[0] in BRGBL_PAYLOAD_DETECTORS else None)
        if manifests[s] is None:
            raise ValueError(f"BR-GBL: no payload set for {brgblSetKey(*s)}: give it in payloadManifests")
    missing = sorted({m for m in manifests.values() if not _installed(m)})
    if missing:
        raise RuntimeError(f"BR-GBL: {len(missing)} payload set(s) not installed: {', '.join(missing)}")
    if not hasattr(process, "smartPixelsBRGBL"):
        process.smartPixelsBRGBL = cms.PSet(sets=cms.vstring(), payloads=cms.vstring())
    if not hasattr(process, BRGBL_TASK):
        setattr(process, BRGBL_TASK, cms.Task())
    task = getattr(process, BRGBL_TASK)
    removeModules(process, task, [label for s in brgblSets(process) if brgblSetKey(*s) not in configured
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
    for _, path in list(process.paths_().items()) + list(process.endpaths_().items()):
        path.associate(task)
        if hasattr(process, "spixSmartPixelsRecHitTask"):
            path.associate(process.spixSmartPixelsRecHitTask)
        if hasattr(process, "spixSmartPixelsOutputsTask"):
            path.associate(process.spixSmartPixelsOutputsTask)
    return process


class _LabelCollector:
    """A mapping for _mapInputTags that rewrites nothing and records every module label it is asked for."""

    def __init__(self):
        self.labels = set()

    def get(self, label):
        self.labels.add(label)


def _inputLabels(pset):
    collector = _LabelCollector()
    _mapInputTags(pset, collector)
    return collector.labels


class _ChainMap:
    """InputTag mapping of one copy: the source tracks -> the copy's tracks, their associator -> the copy tracks'
    associator (made when a copied module reads it), a copied producer -> its copy."""

    def __init__(self, process, source, target, suffix, producers):
        self.process, self.source, self.target, self.suffix = process, source, target, suffix
        self.producers = producers

    def get(self, label):
        if label == self.source:
            return self.target
        if label == smartPixelsTrackAssociatorLabel(self.source):
            return smartPixelsTrackAssociator(self.process, self.target)
        return label + self.suffix if label in self.producers else None


def brgblDownstream(process, source):
    """The EDProducers that read the source track producer or its associator, through any InputTag, directly or through
    each other; nano tables, EDFilters, the BR-GBL producers and the copies of copySmartPixelsBRGBLChains excluded."""
    copies = set(getattr(getattr(process, "smartPixelsBRGBL", cms.PSet()), "chainCopies", []))
    readers = {}
    for label, module in process.producers_().items():
        if label in copies or module.type_() in BRGBL_PRODUCER_TYPES or _isNanoTable(label, module):
            continue
        for src in _inputLabels(module):
            readers.setdefault(src, set()).add(label)
    found, frontier = set(), {source, smartPixelsTrackAssociatorLabel(source)}
    while frontier:
        frontier = set().union(*(readers.get(label, set()) for label in frontier)) - found
        found |= frontier
    return found


def copySmartPixelsBRGBLChains(process, source, targets, consumers):
    """Copies, for each {suffix: track producer label} of targets, the producers of brgblDownstream(source) that the
    consumers read, directly or through each other, labelled <label><suffix> and reading the target's tracks and the
    copies; the copies of an earlier call are removed first. Returns {suffix: _ChainMap}, which maps a source-chain
    label to its copy."""
    if not hasattr(process, "smartPixelsBRGBL"):
        raise RuntimeError("copySmartPixelsBRGBLChains: configure the BR-GBL sets first (addSmartPixelsBRGBL)")
    if not hasattr(process, BRGBL_CHAIN_TASK):
        setattr(process, BRGBL_CHAIN_TASK, cms.Task())
        for _, path in list(process.paths_().items()) + list(process.endpaths_().items()):
            path.associate(getattr(process, BRGBL_CHAIN_TASK))
    task = getattr(process, BRGBL_CHAIN_TASK)
    removeModules(process, task, list(getattr(process.smartPixelsBRGBL, "chainCopies", [])))
    process.smartPixelsBRGBL.chainCopies = cms.vstring()
    downstream = brgblDownstream(process, source)
    producers, frontier = set(), set().union(*(_inputLabels(getattr(process, c)) for c in consumers)) & downstream
    while frontier:
        producers |= frontier
        frontier = set().union(*(_inputLabels(getattr(process, label)) for label in frontier)) & downstream - producers
    maps, copies = {}, []
    for suffix, target in targets.items():
        chain = _ChainMap(process, source, target, suffix, producers)
        for label in sorted(producers):
            if hasattr(process, label + suffix):
                raise RuntimeError(f"copySmartPixelsBRGBLChains: {label + suffix} already exists")
            module = getattr(process, label).clone()
            _mapInputTags(module, chain)
            setattr(process, label + suffix, module)
            task.add(module)
            copies.append(label + suffix)
        maps[suffix] = chain
    for label in copies:
        module = getattr(process, label)
        stray = [n for n in module.parameterNames_() if isinstance(getattr(module, n), cms.string)
                 and getattr(module, n).value() in producers | {source}]
        if stray:
            raise RuntimeError(f"copySmartPixelsBRGBLChains: {label} names a source-chain module in {stray}, "
                               "which an InputTag mapping does not reach")
    process.smartPixelsBRGBL.chainCopies = cms.vstring(*copies)
    return maps
