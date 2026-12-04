import json

import FWCore.ParameterSet.Config as cms

# SmartPixels L1 nano add-on flavours (PhysicsTools/NanoAOD/autoNANO.py), composed after the base tier in any order.
# Each add-on only adds tables and ends with _reconcile, which derives every link between tables, the wiring of
# the selected variant and the TrackingParticle selection from what the job contains.

_STATE = "smartPixelsNano"

_TIER_SEEDLESSREFIT_DEFAULTS = {"angleSource": "emu"}

_MODE_TAGS = {"SPSeedlessRefit": "seedlessRefit", "SPSeedlessRefitV3": "seedlessRefitV3", "SPBRGBL": "brgbl"}
_TP_TRUTH_TAGS = {"TPTruth1GeV": "charged1GeV",
                  "TPTruthLinked": "linked",
                  "TPTruth1GeVLinked": "charged1GeVOrLinked",
                  "TPTruthAll": "all"}
SMARTPIXELS_VERSION = "v2p6pre4"
MASKS = [a + b + c + d for a in "AI" for b in "AI" for c in "AI" for d in "AI"]
PASSTHROUGH_MASK = "IIII"

_OT_TABLES = {"prompt": ("l1tTracksTable", "L1TTrack"), "ext": ("l1tExtTracksTable", "L1TExtTrack")}
_OT_DOUBLE_COLUMNS = ("rInv", "phi", "tanL", "z0", "d0", "chi2XYRed", "chi2ZRed", "chi2BendRed", "trkMVA1")
_SP_TABLES = {"prompt": ("l1tPh3SmartPixelsTracksTable", "L1TSmartPixelsTrack"),
              "ext": ("l1tPh3ExtSmartPixelsTracksTable", "L1TSmartPixelsExtTrack")}
_OT_TRACKS = {"prompt": "l1tTTTracksFromTrackletEmulation", "ext": "l1tTTTracksFromExtendedTrackletEmulation"}
_OT_ASSOCIATORS = {"prompt": "TTTrackAssociatorFromPixelDigis", "ext": "TTTrackAssociatorFromPixelDigisExtended"}
_CAND_SIDE = {"L1PuppiCand": "prompt", "L1ExtPuppiCand": "ext"}
_OT_STUB_TABLE = "l1tPh3SmartPixelsAllStubTable"
_OT_DTC_TABLE = "l1tPh3SmartPixelsDTCStubTable"
_CLUSTER_TABLE = "l1tPh3SmartPixelsClusterTable"
_TP_TABLE = "l1tTrackingParticleTable"


class _SmartPixelsNanoState(cms.PSet):
    """The composition record; validated when the process description is filled."""

    def pythonTypeName(self):
        return "cms.PSet"

    def insertInto(self, parameterSet, myname):
        _validateComposition(self)
        super().insertInto(parameterSet, myname)


def _state(process):
    if not hasattr(process, _STATE):
        setattr(process, _STATE, _SmartPixelsNanoState(
            addOns=cms.vstring(),
            modeTag=cms.string(""),
            mask=cms.string(""),
            tpTruth=cms.string(""),
            variant=cms.string(""),
            coexistVariants=cms.vstring(),
            trackInputMode=cms.string("reemulateL1TrackFinding"),
            trackInputModeApplied=cms.string(""),
            extendedTracks=cms.bool(True),
            promptHnpar=cms.uint32(5),
            seedlessRefitConfig=cms.string(json.dumps(_TIER_SEEDLESSREFIT_DEFAULTS, sort_keys=True)),
            tier=cms.string(""),
        ))
    return getattr(process, _STATE)


def _validateComposition(st):
    addOns = list(st.addOns)
    modeTag, mask = st.modeTag.value(), st.mask.value()
    if modeTag and not mask:
        raise RuntimeError(f"SmartPixels nano: the mode tag @{modeTag} needs a mask tag "
                           f"(@SPActiveLayers<mask>, e.g. @SPActiveLayersAAAA)")
    if mask and mask != PASSTHROUGH_MASK and not modeTag:
        raise RuntimeError(f"SmartPixels nano: the mask tag @SPActiveLayers{mask} needs a mode tag "
                           f"(e.g. @SPSeedlessRefit); only @SPActiveLayers{PASSTHROUGH_MASK} stands alone")
    if getattr(st, "quantForm", None) is not None and st.quantForm.value():
        if not st.variant.value():
            raise RuntimeError("SmartPixels nano: the quantization-scenario track sets need a seedless refit v3 "
                               "variant (@SPSeedlessRefitV3 and a mask tag)")
        if list(st.quantHeadsPending):
            raise RuntimeError(f"SmartPixels nano: no heads for {list(st.quantHeadsPending)}: set "
                               "smartPixelsNanoParams(process, quantHeadsDir=...) or list them in headsAbsent "
                               "(the physicist's word per production)")
    if "SPTrk" in addOns and not st.variant.value():
        raise RuntimeError("SmartPixels nano: @SPTrk needs a SmartPixels variant: compose a mode tag "
                           f"and a mask tag, or @SPActiveLayers{PASSTHROUGH_MASK} for the passthrough control")
    if getattr(st, "_physNeedsMiniAOD", "") and getattr(st, "_inputHasMiniAOD", None) is not True:
        raise RuntimeError(st._physNeedsMiniAOD)


def _scheduled(process):
    return set(process.l1tPh2NanoTask.moduleNames())


def addCooptNanoTables(process, variant):
    """smartPixelsCoopt(addNanoTables=True) on a stock flavour (e.g. @L1PFTrkNanowithGen): the
    canonical SmartPixels track tables of the variant coopt wired, L1TOTStub, and every link,
    as the add-on flavours derive them."""
    st = _begin(process, "coopt")
    if st.variant.value():
        raise RuntimeError(f"addCooptNanoTables: variant {st.variant.value()} is already wired")
    st.variant = _variantString(variant)
    _addSPTrackTables(process)
    _addOTStubTable(process)
    return _reconcile(process)


def addCoexistNanoTables(process, variants, trackInputMode, seedlessRefitConfig):
    """smartPixelsCoexist(addNanoTables=True), after it made the suffixed variant tables: records
    the variants, their posture and refit settings, so that every reconcile, now or by a later
    add-on, gives each variant the links the add-on flavours give the canonical tables
    (<track table>Stub, <track table>Cluster)."""
    st = _state(process)
    applied = st.trackInputModeApplied.value()
    if applied and applied != trackInputMode:
        raise RuntimeError(f"smartPixelsCoexist: trackInputMode {trackInputMode!r}, but this job already "
                           f"applied {applied!r}")
    st.trackInputMode = trackInputMode
    st.trackInputModeApplied = trackInputMode
    st.seedlessRefitConfig = json.dumps(seedlessRefitConfig or {}, sort_keys=True)
    for variant in variants:
        if _variantString(variant) not in st.coexistVariants:
            st.coexistVariants.append(_variantString(variant))
    return _reconcile(process)


def _begin(process, tag):
    if not hasattr(process, "l1tPh2NanoTask") or not (
            set(process.p2L1TablesTask.moduleNames()) & _scheduled(process)):
        raise RuntimeError(f"SmartPixels nano: @{tag} is an add-on; compose it after the base tier, "
                           "e.g. NANO:@Phase2L1DPGwithGen+@" + tag)
    st = _state(process)
    st.addOns.append(tag)
    return st


def _withGen(process):
    return hasattr(process, "genNanoTask") and process.genNanoTask in process.l1tPh2NanoTask._collection


def _seedlessRefitConfig(st):
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import _resolveSeedlessRefitConfig
    return _resolveSeedlessRefitConfig(json.loads(st.seedlessRefitConfig.value()))


def _variant(st):
    """(mode, activeSP) the tags select, or None while incomplete."""
    mask = st.mask.value()
    if not mask:
        return None
    if mask == PASSTHROUGH_MASK:
        return ("passthrough", None)
    if not st.modeTag.value():
        return None
    return (_MODE_TAGS[st.modeTag.value()], mask.replace("A", "1").replace("I", "0"))


def _variantString(variant):
    return f"{variant[0]}:{variant[1] or ''}"


def _wiredVariant(st):
    if not st.variant.value():
        return None
    mode, _, activeSP = st.variant.value().partition(":")
    return (mode, activeSP or None)


def _addToNano(process, taskName, labels):
    if not hasattr(process, taskName):
        setattr(process, taskName, cms.Task())
        process.l1tPh2NanoTask.add(getattr(process, taskName))
    task = getattr(process, taskName)
    for label in labels:
        task.add(getattr(process, label))


def addL1TrkTables(process):
    """@L1Trk: L1TTrack / L1TExtTrack (with the helix covariance) and their GTT columns;
    with the gen tier also the track truth columns."""
    _begin(process, "L1Trk")
    from DPGAnalysis.Phase2L1TNanoAOD.l1tPh2Nano_cff import addPh2L1Tracks, addPh2L1TrackTruth
    addPh2L1Tracks(process)
    if _withGen(process):
        addPh2L1TrackTruth(process)
    return _reconcile(process)


def addL1PFTables(process):
    """@L1PF: L1 PF / Puppi candidates, HGCal clusters and the SC4/SC8/SC4NG constituent links."""
    _begin(process, "L1PF")
    from DPGAnalysis.Phase2L1TNanoAOD.l1tPh2Nano_cff import addPh2L1PFCandidates
    addPh2L1PFCandidates(process)
    return _reconcile(process)


def _addOTStubTable(process):
    if not hasattr(process, _OT_STUB_TABLE):
        from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNano_cff import l1tPh3SmartPixelsAllStubTable
        setattr(process, _OT_STUB_TABLE, l1tPh3SmartPixelsAllStubTable.clone())
    _addToNano(process, "p3L1SmartPixelsStubTask", [_OT_STUB_TABLE])


def addTrkStubTables(process):
    """@TrkStubs: every OT stub (L1TOTStub, with truth)."""
    _begin(process, "TrkStubs")
    _addOTStubTable(process)
    return _reconcile(process)


def addSPTrkTables(process):
    """@SPTrk: L1TSmartPixelsTrack / L1TSmartPixelsExtTrack of the wired variant."""
    _begin(process, "SPTrk")
    _addSPTrackTables(process)
    return _reconcile(process)


def _addSPTrackTables(process):
    from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNano_cff import (
        l1tPh3SmartPixelsTracksTable, l1tPh3ExtSmartPixelsTracksTable)
    for side, template in (("prompt", l1tPh3SmartPixelsTracksTable), ("ext", l1tPh3ExtSmartPixelsTracksTable)):
        label = _SP_TABLES[side][0]
        if not hasattr(process, label):
            setattr(process, label, template.clone())
    _addToNano(process, "p3L1SmartPixelsTracksTask", [label for label, _ in _SP_TABLES.values()])


def addSPClusterStubTables(process):
    """@SPClustersStubs: every OT stub (L1TOTStub) and every IT cluster (L1TSmartPixelsCluster)."""
    _begin(process, "SPClustersStubs")
    _addOTStubTable(process)
    if not hasattr(process, _CLUSTER_TABLE):
        from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNano_cff import l1tPh3SmartPixelsClusterTable
        setattr(process, _CLUSTER_TABLE, l1tPh3SmartPixelsClusterTable.clone())
    _addToNano(process, "p3L1SmartPixelsClusterTask", [_CLUSTER_TABLE])
    return _reconcile(process)


def _useModeTag(process, tag):
    st = _begin(process, tag)
    if st.modeTag.value():
        raise RuntimeError(f"SmartPixels nano: two mode tags, @{st.modeTag.value()} and @{tag}; compose one")
    st.modeTag = tag
    return _reconcile(process)


def useSPSeedlessRefit(process):
    """@SPSeedlessRefit: the seedlessRefit variant (OT track + IT hits, Kalman refit); adds its
    per-crossing refit hit tables and spix* columns on the SmartPixels track tables."""
    return _useModeTag(process, "SPSeedlessRefit")


def useSPSeedlessRefitV3(process):
    """@SPSeedlessRefitV3: the seedless refit v3, with the two-layer hit choice; the same tables as @SPSeedlessRefit, with the v3 columns filled."""
    return _useModeTag(process, "SPSeedlessRefitV3")


def useSPBRGBL(process):
    """@SPBRGBL: BR-GBL is the SmartPixels track (the mask tag names its detector scenario). Every BR-GBL set (by default
    each quantization x angle scenario, the cap scenarios both-angles only) writes its track, surface and track-cluster
    tables; the L1 emulation downstream of the prompt OT tracks, with its tables, runs once per quantization scenario,
    from that scenario's both-angles set (_configureBRGBL, _configureBRGBLChains). No extended object is written but the
    optional extended sets and the extended OT tracks they link to (_configureBRGBLExtendedChain)."""
    return _useModeTag(process, "SPBRGBL")


QUANT_TAGS = {"SPQuantTrackSetsSlim": "slim", "SPQuantTrackSetsFull": "full"}
QUANT_COLLECTIONS = ("prompt", "ext")
_QUANT_KEYS = ("quantCollections", "quantHeadsDir", "quantHeadsFlat", "headsAbsent", "quantTestOutputs", "quantStartRadius")


def _quantState(st):
    if not hasattr(st, "quantForm"):
        st.quantForm = cms.string("")
        st.quantCollections = cms.vstring(*QUANT_COLLECTIONS)
        st.quantHeadsDir = cms.string("")
        st.quantHeadsFlat = cms.bool(False)
        st.headsAbsent = cms.vstring()
        st.quantTestOutputs = cms.bool(False)
        st.quantSlimLabels = cms.vstring()
        st.quantHeadsPending = cms.vstring()
        st.quantStartRadius = cms.bool(True)
    return st


def _put(process, label, module):
    """Add a module, or give an existing one the new module's parameters (every reconcile re-derives them)."""
    if not hasattr(process, label):
        setattr(process, label, module)
    else:
        from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import _copyParameters
        _copyParameters(getattr(process, label), module)
    return label


def _useQuantTag(process, tag):
    st = _quantState(_begin(process, tag))
    form = QUANT_TAGS[tag]
    if st.quantForm.value() and st.quantForm.value() != form:
        raise RuntimeError(f"SmartPixels nano: two track-set forms, {st.quantForm.value()} and {form}; compose one")
    st.quantForm = form
    return _reconcile(process)


def useSPQuantTrackSetsSlim(process):
    """@SPQuantTrackSetsSlim: the trunc quantization scenarios' slim track sets and the heads of all four."""
    return _useQuantTag(process, "SPQuantTrackSetsSlim")


def useSPQuantTrackSetsFull(process):
    """@SPQuantTrackSetsFull: the trunc quantization scenarios' full track sets and the heads of all four."""
    return _useQuantTag(process, "SPQuantTrackSetsFull")


def quantHeadModelFile(modelDir, coll, side, mask, scenario, window, head, flat=False):
    """<modelDir>/SmartPixels/<prompt|ext>/<mask>/<quantization scenario>/<window>/<head>.json (SmartPixels) or
    <modelDir>/OT/<prompt|ext>/IIII/<window>/<head>.json (OT, no quantization level); flat: the levels joined by _."""
    parts = [coll, side, mask] + ([scenario] if coll == "SmartPixels" else []) + [window, f"{head}.json"]
    return f"{modelDir}/{'_'.join(parts)}" if flat else f"{modelDir}/{'/'.join(parts)}"


def quantHeadsModule(process, label, side, mask, scenario, tableName, spTracks, headsDir, flat=False,
                     writeFeatures=False, startRadius=False):
    """The heads table of one quantization scenario's track set (spTracks: the refit tracks, whose producer also writes
    the sidecar), with the models of quantHeadModelFile under headsDir; returns the label."""
    from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNano_cff import l1tSmartPixelsTrackHeadsTable

    def key(w, h):
        return quantHeadModelFile("", "SmartPixels", side, mask, scenario, w, h, False)[1:]
    return _put(process, label, l1tSmartPixelsTrackHeadsTable.clone(
        collection="SmartPixels", tableName=tableName, columnPrefix="head_",
        otTracks=getattr(process, spTracks.getModuleLabel()).L1TrackInputTag, spTracks=spTracks, sidecar=spTracks,
        inputDefinition="hitsum",
        writeFeatures=writeFeatures,
        startRadius=cms.PSet(
            file=cms.string(quantHeadModelFile(headsDir, "SmartPixels", side, mask, scenario, "", "start_radius", flat)
                            .replace("//", "/").replace("__", "_") if startRadius else ""),
            manifestKey=cms.string(f"SmartPixels/{side}/{mask}/{scenario}/start_radius.json"),
            mask=cms.string(mask)),
        modelManifest=f"{headsDir}/MANIFEST.json",
        heads=cms.VPSet(*[cms.PSet(name=cms.string(h), output=cms.string(out), models=cms.VPSet(
            *[cms.PSet(window=cms.string(w), manifestKey=cms.string(key(w, h)),
                       file=cms.string(quantHeadModelFile(headsDir, "SmartPixels", side, mask, scenario, w, h, flat)))
              for w in ("prompt", "displaced")])) for h, out in TRACK_HEADS])))


TAGGER_TIER = "SPTaggerTier"
TAGGER_TIER_DROPPED = ("L1TSmartPixelsCluster", "L1TTP", "L1TOTStub", "L1TOTStubDTC")


def useSPTaggerTier(process):
    """@SPTaggerTier: the tagger pseudo-nano tier: the output drops L1TSmartPixelsCluster, L1TTP, L1TOTStub
    and L1TOTStubDTC (their producers still run when another table needs them). Compose it last or anywhere:
    every reconcile re-derives the drops from the job's tables."""
    st = _begin(process, TAGGER_TIER)
    st.tier = TAGGER_TIER
    return _reconcile(process)


def _applyTier(process, st):
    if not st.tier.value():
        return
    labels = sorted(label for label, module in process.producers_().items()
                    if any(isinstance(getattr(module, p, None), cms.string)
                           and getattr(module, p).value() in TAGGER_TIER_DROPPED for p in ("name", "tableName")))
    drops = [f"drop nanoaodFlatTable_{label}_*_*" for label in labels]
    for module in process.outputModules_().values():
        if module.type_() != "NanoAODOutputModule":
            continue
        cmds = list(module.outputCommands)
        module.outputCommands = cms.untracked.vstring(*(cmds + [d for d in drops if d not in cmds]))
    if not hasattr(process, "nanoMetadata"):
        return
    process.nanoMetadata.strings.smartPixelsTier = cms.string(
        f"{st.tier.value()}: drops {', '.join(TAGGER_TIER_DROPPED)}")


TRACK_HEADS = (("clean", "probability"), ("d0", "margin"), ("z0", "margin"), ("tanl", "margin"),
               ("rinv", "margin"), ("phi", "margin"))


def trackHeadModelFile(modelDir, coll, mask, window, head, flat=False):
    """<modelDir>/<OT|SmartPixels>/<mask>/<window>/<head>.json, or <modelDir>/<coll>_<mask>_<window>_<head>.json
    (flat: one directory, e.g. the files a grid job receives in its working directory)."""
    return f"{modelDir}/{coll}_{mask}_{window}_{head}.json" if flat else f"{modelDir}/{coll}/{mask}/{window}/{head}.json"


def addSmartPixelsTrackHeads(process, modelDir, heads=TRACK_HEADS, columnPrefix="head_", writeFeatures=False,
                             flat=False):
    """The per-track heads on the extended (5-parameter) track tables of the job: the OT models on L1TExtTrack
    and, on the SmartPixels extended table of the wired seedless variant, the models of its mask
    (trackHeadModelFile). Call after the add-on flavours, e.g. in --customise_commands. The prompt
    (4-parameter) family has no models."""
    from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNano_cff import l1tSmartPixelsTrackHeadsTable
    st = _state(process)
    sched = _scheduled(process)
    if getattr(st, "quantForm", None) is not None and st.quantForm.value() and "ext" in st.quantCollections:
        raise RuntimeError("addSmartPixelsTrackHeads would write the head_ columns of L1TSmartPixelsExtTrack, which the "
                           "quantization-scenario track sets (@SPQuantTrackSets*) already write")

    def models(coll, mask, windows):
        return [cms.PSet(name=cms.string(h), output=cms.string(out), models=cms.VPSet(
            *[cms.PSet(window=cms.string(w), file=cms.string(trackHeadModelFile(modelDir, coll, mask, w, h, flat)))
              for w in windows])) for h, out in heads]

    added = []
    if "l1tExtTracksTable" in sched:
        setattr(process, "l1tExtTracksHeadsTable", l1tSmartPixelsTrackHeadsTable.clone(
            collection="OT", tableName="L1TExtTrack", columnPrefix=columnPrefix,
            otTracks=process.l1tExtTracksTable.src,
            heads=cms.VPSet(*models("OT", "IIII", ("all",))), writeFeatures=writeFeatures))
        added.append("l1tExtTracksHeadsTable")
    variant = _wiredVariant(st)
    table, refit = "l1tPh3ExtSmartPixelsTracksTable", "l1tPh3ExtSmartPixelsRefitTable"
    if variant is not None and variant[0] in _MODE_TAGS.values() and table in sched and refit in sched:
        mask = _maskOf(variant)
        spTracks = getattr(process, table).src
        setattr(process, "l1tPh3ExtSmartPixelsHeadsTable", l1tSmartPixelsTrackHeadsTable.clone(
            collection="SmartPixels", tableName="L1TSmartPixelsExtTrack", columnPrefix=columnPrefix,
            otTracks=getattr(process, spTracks.getModuleLabel()).L1TrackInputTag, spTracks=spTracks,
            sidecar=getattr(process, refit).sidecar,
            heads=cms.VPSet(*models("SmartPixels", mask, ("prompt", "displaced"))),
            writeFeatures=writeFeatures))
        added.append("l1tPh3ExtSmartPixelsHeadsTable")
    _addToNano(process, "p3L1SmartPixelsHeadsTask", added)
    return process


def _reserved(tag):
    def customise(process):
        raise NotImplementedError(f"SmartPixels nano: @{tag} is RESERVED; the mode is not implemented. "
                                  "Use @SPSeedlessRefit.")
    customise.__name__ = f"use{tag}"
    return customise


useSPParallelSeedRefit = _reserved("SPParallelSeedRefit")
useSPJointSeedFit = _reserved("SPJointSeedFit")


def _maskTag(mask):
    def customise(process):
        st = _begin(process, f"SPActiveLayers{mask}")
        if st.mask.value():
            raise RuntimeError(f"SmartPixels nano: two mask tags, @SPActiveLayers{st.mask.value()} and "
                               f"@SPActiveLayers{mask}; compose one")
        st.mask = mask
        return _reconcile(process)
    customise.__name__ = f"useSPActiveLayers{mask}"
    customise.__doc__ = (f"@SPActiveLayers{mask}: active IT layers of the wired variant "
                         "(character k = ILk and IDk; A active, I inactive)"
                         + ("; IIII = passthrough control" if mask == PASSTHROUGH_MASK else ""))
    return customise


for _mask in MASKS:
    globals()[f"useSPActiveLayers{_mask}"] = _maskTag(_mask)


def _tpTruthTag(tag):
    def customise(process):
        st = _begin(process, tag)
        if st.tpTruth.value():
            raise RuntimeError(f"SmartPixels nano: TrackingParticle truth flavours are mutually exclusive; "
                               f"got @{st.tpTruth.value()} and @{tag}")
        st.tpTruth = tag
        from DPGAnalysis.Phase2L1TNanoAOD.l1tPh2Nano_cff import (
            addPh2L1TrackingParticles, addPh2L1TrackingParticlesWithGen)
        (addPh2L1TrackingParticlesWithGen if _withGen(process) else addPh2L1TrackingParticles)(process)
        return _reconcile(process)
    customise.__name__ = f"use{tag}"
    return customise


for _tag in _TP_TRUTH_TAGS:
    globals()[f"use{_tag}"] = _tpTruthTag(_tag)


_POSTURE_KEYS = ("trackInputMode", "extendedTracks", "promptHnpar")
_INPUT_KEYS = ("inputHasMiniAOD",)


def smartPixelsNanoParams(process, **params):
    """Settings of the SmartPixels nano that no tag names: trackInputMode, extendedTracks, promptHnpar, any seedlessRefitConfig key, v3 (a dict of refit v3 settings), the quantization-scenario settings, brgbl (a dict of BR-GBL settings, BRGBL_SETTINGS, merged into the earlier ones) and inputHasMiniAOD; they are applied to what the tags already built."""
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import (
        SEEDLESSREFIT_DEFAULTS, _resolveSeedlessRefitConfig, _resolveTrackInputMode)
    st = _state(process)
    unknown = (set(params) - set(_POSTURE_KEYS) - set(_INPUT_KEYS) - set(SEEDLESSREFIT_DEFAULTS) - {"v3", "brgbl"}
               - set(_QUANT_KEYS))
    if unknown:
        raise ValueError(f"smartPixelsNanoParams: unknown setting(s) {sorted(unknown)}")
    if any(k in params for k in _QUANT_KEYS):
        _quantState(st)
        if "quantCollections" in params:
            bad = [c for c in params["quantCollections"] if c not in QUANT_COLLECTIONS]
            if bad or not params["quantCollections"]:
                raise ValueError(f"smartPixelsNanoParams: quantCollections {params['quantCollections']} must be a "
                                 f"non-empty subset of {QUANT_COLLECTIONS}")
            st.quantCollections = cms.vstring(*params["quantCollections"])
        if "quantHeadsDir" in params:
            st.quantHeadsDir = str(params["quantHeadsDir"])
        if "quantHeadsFlat" in params:
            st.quantHeadsFlat = bool(params["quantHeadsFlat"])
        if "headsAbsent" in params:
            from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import QUANT_SCENARIOS
            for e in params["headsAbsent"]:
                side, mask, q = (e.split(":") + ["", "", ""])[:3]
                if side not in QUANT_COLLECTIONS or mask not in MASKS or q not in QUANT_SCENARIOS:
                    raise ValueError(f"smartPixelsNanoParams: headsAbsent entry {e!r} is not "
                                     f"<prompt|ext>:<mask>:<quantization scenario>")
            st.headsAbsent = cms.vstring(*params["headsAbsent"])
        if "quantTestOutputs" in params:
            st.quantTestOutputs = bool(params["quantTestOutputs"])
        if "quantStartRadius" in params:
            st.quantStartRadius = bool(params["quantStartRadius"])
    if "brgbl" in params:
        unknownBRGBL = set(params["brgbl"]) - set(BRGBL_SETTINGS)
        if unknownBRGBL:
            raise ValueError(f"smartPixelsNanoParams: unknown brgbl setting(s) {sorted(unknownBRGBL)}; valid: "
                             f"{BRGBL_SETTINGS} (the mask tag gives the detector scenario)")
        from L1Trigger.Phase3SmartPixels.customizeSmartPixels_brgbl_cff import (
            BRGBL_ANGLE_SCENARIOS, BRGBL_QUANT_SCENARIOS, checkBRGBLScenarios)
        merged = dict(_brgblParams(st), **params["brgbl"])
        angles = merged.get("angleScenarios", BRGBL_ANGLE_SCENARIOS)
        checkBRGBLScenarios(merged.get("quantScenarios", BRGBL_QUANT_SCENARIOS), angles)
        if not isinstance(merged.get("extendedChain", False), bool):
            raise ValueError("smartPixelsNanoParams: brgbl extendedChain is True or False")
        chains = merged.get("chainScenarios", merged.get("quantScenarios", BRGBL_QUANT_SCENARIOS))
        if (isinstance(chains, str) or not chains or len(set(chains)) != len(chains)
                or set(chains) - set(merged.get("quantScenarios", BRGBL_QUANT_SCENARIOS))):
            raise ValueError(f"smartPixelsNanoParams: brgbl chainScenarios {chains!r} is not a non-empty list, without "
                             "repeats, of the configured quantization scenarios (a chainScenarios given earlier must be "
                             "given again with new quantScenarios)")
        if "both-angles" not in angles:
            raise ValueError("smartPixelsNanoParams: the downstream chains read the both-angles BR-GBL sets; keep "
                             "'both-angles' in brgbl={'angleScenarios': [...]}")
        st.brgblParams = cms.string(json.dumps(merged, sort_keys=True))
    if "inputHasMiniAOD" in params:
        st._inputHasMiniAOD = bool(params["inputHasMiniAOD"])
    if "trackInputMode" in params:
        mode = _resolveTrackInputMode(params["trackInputMode"])
        current = st.trackInputMode.value()
        if mode != current and current != "reemulateL1TrackFinding":
            raise RuntimeError(f"smartPixelsNanoParams: trackInputMode is already {current!r}")
        st.trackInputMode = mode
    if "extendedTracks" in params:
        st.extendedTracks = bool(params["extendedTracks"])
    if "promptHnpar" in params:
        st.promptHnpar = int(params["promptHnpar"])
    overrides = json.loads(st.seedlessRefitConfig.value())
    overrides.update({k: v for k, v in params.items() if k in SEEDLESSREFIT_DEFAULTS})
    if "v3" in params:
        overrides["v3"] = dict(overrides.get("v3", {}), **params["v3"])
    _resolveSeedlessRefitConfig(overrides)
    st.seedlessRefitConfig = json.dumps(overrides, sort_keys=True)
    _applySeedlessRefitSettings(process, st)
    if list(st.addOns):
        _reconcile(process)
    return process


def _applySeedlessRefitSettings(process, st):
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import (
        _applySeedlessRefitConfig, configureSmartPixelsRecHits, smartPixelsVariantLabels)
    resolved = _seedlessRefitConfig(st)
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import SEEDLESSREFIT_PRESETS
    presets = set()
    for spec in [st.variant.value()] + list(st.coexistVariants):
        mode, _, activeSP = spec.partition(":")
        if mode not in SEEDLESSREFIT_PRESETS:
            continue
        if resolved["angleSource"] == "payload" and not resolved["pixelavAngleSet"]:
            raise ValueError("smartPixelsNanoParams: angleSource='payload' needs pixelavAngleSet")
        for label in smartPixelsVariantLabels(mode, activeSP or None):
            _applySeedlessRefitConfig(getattr(process, label), resolved, SEEDLESSREFIT_PRESETS[mode])
        presets.add(SEEDLESSREFIT_PRESETS[mode])
    strings = getattr(getattr(process, "nanoMetadata", None), "strings", None)
    if presets and strings is not None and hasattr(strings, "smartPixelsRefit"):
        strings.smartPixelsRefit = cms.string(";".join(sorted(
            "v2" if pre == "v2" else f"v3 {resolved['v3']['payloadManifest']}" for pre in presets)))
    if hasattr(process, "spixSmartPixelsRecHits"):
        configureSmartPixelsRecHits(process, resolved["pixelavAngleSet"], resolved["smarthitFakeSet"],
                                    angleSource=resolved["angleSource"], discScope=resolved["discScope"])


def _reconcile(process):
    from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNano_cff import useSmartPixelsNanoCompression
    useSmartPixelsNanoCompression(process)
    st = _state(process)
    _recordRecoInputs(process, st)
    _wireVariant(process, st)
    _applyPosture(process, st)
    sched = _scheduled(process)
    variant = _wiredVariant(st)
    _configureSmartPixelsTracks(process, st, variant, sched)
    _configureModeTables(process, variant, sched)
    _configureQuantTrackSets(process, st, variant, sched)
    _configureBRGBL(process, st)
    _configureBRGBLExtendedChain(process, st)
    sched = _scheduled(process)
    _configureStubLinks(process, st, variant, sched)
    if _CLUSTER_TABLE in sched:
        _ensureRecHits(process, st)
    _configureCandidateLinks(process, st, variant, sched)
    _configureDisplacedVertexLink(process, variant, sched)
    _configureGTTColumns(process, variant, sched)
    _configureTrackingParticles(process, st, variant, sched)
    _configureOTStubDTC(process, sched)
    _configureOTSeedType(process, sched)
    _configureOTPrecision(process, sched)
    _configureLinkedTruth(process, sched)
    _configureBRGBLChains(process, st)
    _applyTier(process, st)
    _markVersion(process)
    return process


BRGBL_SETTINGS = ("quantScenarios", "angleScenarios", "extendedSets", "payloadManifests", "payloadTraining",
                  "hardwareLimits", "mvas", "mvaAbsent", "extendedChain", "chainScenarios")
# the settings of the nano only; the others are addSmartPixelsBRGBL's
_BRGBL_NANO_SETTINGS = ("extendedChain", "chainScenarios")
_BRGBL_CHAIN_TABLE_TASK = "p3L1SmartPixelsBRGBLChainTask"


def _brgblParams(st):
    return json.loads(st.brgblParams.value()) if hasattr(st, "brgblParams") else {}


def _maskOf(variant):
    return variant[1].replace("1", "A").replace("0", "I")


def _brgblChains(st):
    """[(quantization scenario, suffix)] of the downstream chains: one per quantization scenario of chainScenarios
    (default: every configured one), from its both-angles set; the first in BRGBL_QUANT_SCENARIOS order keeps the
    unsuffixed labels and table names."""
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_brgbl_cff import BRGBL_QUANT_SCENARIOS
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import quantScenarioSuffix
    params = _brgblParams(st)
    chained = params.get("chainScenarios", params.get("quantScenarios", BRGBL_QUANT_SCENARIOS))
    quants = [q for q in BRGBL_QUANT_SCENARIOS if q in chained]
    return [(q, "" if i == 0 else quantScenarioSuffix(q)) for i, q in enumerate(quants)]


def _configureBRGBL(process, st):
    """BR-GBL mode: the sets of brgbl={...} (default: every quantization x angle scenario of the mask's detector
    scenario, the cap scenarios both-angles only), each with its track table (TTTrack columns) and its sidecar, MVA,
    surface and track-cluster tables; the extended sets the same as L1TSmartPixelsBRGBLExt*, linked to L1TExtTrack."""
    variant = _wiredVariant(st)
    if variant is None or variant[0] != "brgbl":
        return
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_brgbl_cff import (
        BRGBL_LABEL_PREFIX, addSmartPixelsBRGBL, brgblAngleSuffix, brgblExtLabels, brgblExtSets, brgblLabels, brgblSets,
        brgblSuffix, removeSmartPixelsBRGBLChains)
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import quantScenarioSuffix, removeModules
    from DPGAnalysis.Phase2L1TNanoAOD.l1tPh2TrkNanotables_cff import l1tTracksTable
    from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tSmartPixelsBRGBLTable_cfi import l1tSmartPixelsBRGBLTable
    rebuild = getattr(process, "l1tSmartPixelsStubRebuildTask", None)
    if _brgblParams(st).get("extendedSets") and rebuild is not None and _OT_TRACKS["ext"] not in rebuild.moduleNames():
        raise RuntimeError("SmartPixels nano: brgbl={'extendedSets': [...]} fits the extended OT tracks, which this job "
                           "does not rebuild (trackInputMode='rebuildTracksFromStubs' applied with extendedTracks=False)")
    # the chain copies are remade at the end of the reconcile, after the steps that configure what they copy
    if hasattr(st, "brgblChainTables"):
        removeModules(process, list(st.brgblChainTables))
        st.brgblChainTables = cms.vstring()
    removeSmartPixelsBRGBLChains(process, keep=_spLabels(process, variant)["prompt"])
    _ensureRecHits(process, st)

    def tableLabels(det, q, a, kind=""):
        return (f"{BRGBL_LABEL_PREFIX}{kind}Track{brgblSuffix(det, q, a)}Table",
                f"{BRGBL_LABEL_PREFIX}{kind}{brgblSuffix(det, q, a)}Table")

    def entries(sets, extSets):
        return [(det, q, a, "", brgblLabels(det, q, a)) for det, q, a in sets] + \
            [(det, q, "both-angles", "Ext", brgblExtLabels(det, q)) for det, q in extSets]
    previous = entries(brgblSets(process), brgblExtSets(process))
    addSmartPixelsBRGBL(process, detectorScenarios=(_maskOf(variant),),
                        **{k: v for k, v in _brgblParams(st).items() if k not in _BRGBL_NANO_SETTINGS})
    current = entries(brgblSets(process), brgblExtSets(process))
    removeModules(process, [label for e in previous if e not in current for label in tableLabels(*e[:4])])
    labels = []
    for det, q, a, kind, (trackLabel, mvaLabel) in current:
        name = (f"L1TSmartPixelsBRGBL{kind}Track" + ("" if q == "notruncfloat" else quantScenarioSuffix(q))
                + brgblAngleSuffix(a))
        otTable = _OT_TABLES["ext" if kind else "prompt"][1]
        mva = getattr(process, mvaLabel)
        ttTable, sidecarTable = tableLabels(det, q, a, kind)
        if not hasattr(process, ttTable):
            setattr(process, ttTable, l1tTracksTable.clone(
                src=cms.InputTag(trackLabel, "Level1TTTracks"), name=name,
                doc=f"BR-GBL fit of each {'extended' if kind else 'prompt'} OT track (one entry per {otTable})"))
            # the fit's columns stay float, whatever _configureOTPrecision made of the definition cloned here
            for column in _OT_DOUBLE_COLUMNS:
                getattr(getattr(process, ttTable).variables, column).type = "float"
        if not hasattr(process, sidecarTable):
            setattr(process, sidecarTable, l1tSmartPixelsBRGBLTable.clone(
                tracks=cms.InputTag(trackLabel, "Level1TTTracks"),
                trackTableName=name,
                surfaceTableName=name.replace("Track", "Surface", 1),
                linkTableName=name + "Cluster",
                otTrackTableName=otTable))
        # every call: a later smartPixelsNanoParams(brgbl=...) changes the MVA producer after the table exists
        table = getattr(process, sidecarTable)
        table.mvas = "" if mva.mvaAbsent.value() else mvaLabel
        table.payloadManifest = mva.payloadManifest.value()
        table.wordLayout = mva.wordLayout.value()
        table.setNumberBits = mva.setNumberBits.value()
        labels += [ttTable, sidecarTable]
    _addToNano(process, "p3L1SmartPixelsBRGBLTask", labels)


def _configureBRGBLExtendedChain(process, st):
    """Unless brgbl={'extendedChain': True} (the extended consumers on the OT extended tracks), no extended object is
    written: the nano tables that read the OT extended tracks or the emulation downstream of them are taken out (and put
    back when the setting turns it on), so none of it runs but the GT emulator's displaced track jets and HT, which it
    needs for its objects and decisions. With extended BR-GBL sets the tables of the extended OT tracks themselves stay
    (the tracks, their truth, their stub links: those reading the tracks and nothing downstream of them), for the sets'
    links."""
    variant = _wiredVariant(st)
    if variant is None or variant[0] != "brgbl":
        return
    if not hasattr(st, "_brgblExtendedTables"):
        st._brgblExtendedTables = {}

    def restore(label):
        if hasattr(process, label):
            raise RuntimeError(f"SmartPixels nano: {label} was made again while the extended tables were out")
        module, tasks = st._brgblExtendedTables.pop(label)
        setattr(process, label, module)
        for task in tasks:
            getattr(process, task).add(module)
    if _brgblParams(st).get("extendedChain", False):
        for label in list(st._brgblExtendedTables):
            restore(label)
        return
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_brgbl_cff import brgblExtSets
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import (
        INJECTOR_PROTECTED_TYPES, _isNanoTable, downstreamProducers, inputLabels, removeModules)
    sources = {_OT_TRACKS["ext"], _OT_ASSOCIATORS["ext"]}
    # the GT emulator reads the extended track jets and HT, and its own tables stay
    extended = downstreamProducers(process, sources, INJECTOR_PROTECTED_TYPES + ("L1GTProducer",)) | sources

    def describesTracks(module):
        reads = inputLabels(module) & extended
        return bool(brgblExtSets(process)) and bool(reads) and reads <= sources
    for label in [label for label, (module, _) in st._brgblExtendedTables.items() if describesTracks(module)]:
        restore(label)
    removed = removeModules(process, [
        label for label in _scheduled(process) if label != _TP_TABLE and _isNanoTable(label, getattr(process, label))
        and inputLabels(getattr(process, label)) & extended and not describesTracks(getattr(process, label))])
    unheld = [label for label, (_, tasks) in removed.items() if not tasks]
    if unheld:
        raise RuntimeError(f"SmartPixels nano: the extended tables {unheld} are in no named task")
    st._brgblExtendedTables.update(removed)


def _ownTableNames(module):
    """The tables a nano table producer writes, as opposed to those it extends or refers to."""
    extension = getattr(module, "extension", None)
    return {getattr(module, n).value() for n in module.parameterNames_() if isinstance(getattr(module, n), cms.string)
            and getattr(module, n).value()
            and ((n == "name" and not (extension is not None and extension.value()))
                 or n in ("linkTableName", "hitTableName", "surfaceTableName"))}


def _configureBRGBLChains(process, st):
    """BR-GBL mode: for each chain after the first (_brgblChains), a copy of every nano table that reads the L1
    emulation downstream of the first chain's tracks, and of the producers those tables read
    (copySmartPixelsBRGBLChains), reading that chain's both-angles set. A copied table's label and the table names it
    writes take the chain's suffix (<track table><suffix><rest> for a link table named <track table><rest>); a table
    name it refers to that the first chain writes is the copy's."""
    variant = _wiredVariant(st)
    if variant is None or variant[0] != "brgbl":
        return
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_brgbl_cff import (
        BRGBL_LABEL_PREFIX, brgblDownstream, brgblLabels, brgblSetKey, copySmartPixelsBRGBLChains)
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import (
        _isNanoTable, _mapInputTags, inputLabels, smartPixelsTrackAssociatorLabel)
    mask = _maskOf(variant)
    chains = _brgblChains(st)
    source = _spLabels(process, variant)["prompt"]
    chain = brgblDownstream(process, source) | {source, smartPixelsTrackAssociatorLabel(source)}
    tables, own = [], set()
    for label in sorted(_scheduled(process)):
        module = getattr(process, label)
        # the TrackingParticle table is one for every chain: it reads the associators of the first chain's tracks
        if (not _isNanoTable(label, module) or label == _TP_TABLE or label.startswith(BRGBL_LABEL_PREFIX)
                or not inputLabels(module) & chain):
            continue
        if not label.endswith("Table"):
            raise RuntimeError(f"SmartPixels nano: the table {label} reads the BR-GBL chain; its label must end in Table")
        tables.append(label)
        own |= _ownTableNames(module)
    maps = copySmartPixelsBRGBLChains(process, source, {suffix: brgblLabels(mask, q)[0] for q, suffix in chains[1:]},
                                      tables)
    copies = []
    for q, suffix in chains[1:]:
        for label in tables:
            original = getattr(process, label)
            module = original.clone()
            _mapInputTags(module, maps[suffix])
            for n in module.parameterNames_():
                param = getattr(module, n)
                if isinstance(param, cms.string) and param.value() in own and (n == "name" or n.endswith("TableName")):
                    setattr(module, n, param.value() + suffix)
            track, link = (getattr(original, n, None) for n in ("trackTableName", "linkTableName"))
            if (track is not None and link is not None and track.value() in own
                    and link.value().startswith(track.value())):
                module.linkTableName = module.trackTableName.value() + link.value()[len(track.value()):]
            if _ownTableNames(module) & _ownTableNames(original) or not _ownTableNames(module) and all(
                    getattr(module, n).value() == getattr(original, n).value() for n in module.parameterNames_()
                    if isinstance(getattr(module, n), cms.string)):
                raise RuntimeError(f"SmartPixels nano: the copy of {label} for {q} would write the tables of the first "
                                   "chain")
            if isinstance(getattr(module, "doc", None), cms.string):
                module.doc = f"{module.doc.value()} ({q} chain)"
            copy = label[:-len("Table")] + suffix + "Table"
            setattr(process, copy, module)
            copies.append(copy)
    written = [name for label in tables + copies for name in _ownTableNames(getattr(process, label))]
    twice = sorted({name for name in written if written.count(name) > 1})
    if twice:
        raise RuntimeError(f"SmartPixels nano: the BR-GBL chains write the tables {twice} twice")
    if copies or hasattr(st, "brgblChainTables"):
        st.brgblChainTables = cms.vstring(*copies)
    if copies:
        _addToNano(process, _BRGBL_CHAIN_TABLE_TASK, copies)
    strings = getattr(getattr(process, "nanoMetadata", None), "strings", None)
    if strings is not None:
        strings.smartPixelsTrack = cms.string(
            "BR-GBL; downstream chains (table suffix <- set): "
            + ", ".join(f"'{suffix}' <- {brgblSetKey(mask, q)}" for q, suffix in chains)
            + ("; the extended consumers read the OT extended tracks" if _brgblParams(st).get("extendedChain", False)
               else ("; of the extended objects only the OT extended tracks and their BR-GBL sets (no chain reads them)"
                     if hasattr(process.smartPixelsBRGBL, "extSets") else "; no extended object")
               + "; the GT's displaced track jets and HT come from the OT extended tracks with the chain's BR-GBL "
                 "vertex"))
        strings.smartPixelsBRGBLSets = cms.string(",".join(list(process.smartPixelsBRGBL.sets) +
                                                           list(getattr(process.smartPixelsBRGBL, "extSets", []))))
        strings.smartPixelsBRGBLPayloads = cms.string(",".join(process.smartPixelsBRGBL.payloads))


def _markVersion(process):
    """File-level marker of the SmartPixels simulation version: nanoMetadata's smartPixelsVersion string."""
    if hasattr(process, "nanoMetadata"):
        process.nanoMetadata.strings.smartPixelsVersion = cms.string(SMARTPIXELS_VERSION)


_OT_TRUTH_TABLES = {"L1TTrack": "l1tTracksTruthTable", "L1TExtTrack": "l1tExtTracksTruthTable"}


def _configureLinkedTruth(process, sched):
    """Truth that travels with the tracks: every SmartPixels track table copies its OT track's truth columns when the OT truth table is in the job, and every refit hit table carries the selected cluster's tpIdx when the cluster table has truth."""
    slim = set(_state(process).quantSlimLabels) if hasattr(_state(process), "quantSlimLabels") else set()
    for label, module in process.producers_().items():
        if label not in sched or label in slim:
            continue
        if module.type_() == "L1SmartPixelsOTTrackLinkTableProducer":
            truth = _OT_TRUTH_TABLES.get(module.otTrackTableName.value())
            module.otTruthTable = cms.InputTag(truth if truth in sched else "")
        elif module.type_() == "L1SmartPixelsRefitTableProducer":
            withTruth = (_CLUSTER_TABLE in sched and module.clusterTableName.value()
                         and getattr(process, _CLUSTER_TABLE).doTruth.value())
            module.clusterTable = cms.InputTag(_CLUSTER_TABLE if withTruth else "")


def _wireVariant(process, st):
    selected, wired = _variant(st), _wiredVariant(st)
    if selected is not None and wired is None and selected[0] == "brgbl":
        from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import _applyTrackInputMode, attachL1EmulationOnDemand
        _applyTrackInputMode(process, st.trackInputMode.value(), [], extendedTracks=st.extendedTracks.value(),
                             promptHnpar=st.promptHnpar.value())
        attachL1EmulationOnDemand(process)
        st.variant = _variantString(selected)
        st.trackInputModeApplied = st.trackInputMode.value()
        wired = selected
    elif selected is not None and wired is None:
        from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import smartPixelsCoopt
        smartPixelsCoopt(process, variant=selected, addNanoTables=False,
                         trackInputMode=st.trackInputMode.value(), extendedTracks=st.extendedTracks.value(),
                         promptHnpar=st.promptHnpar.value(), seedlessRefitConfig=_seedlessRefitConfig(st))
        st.variant = _variantString(selected)
        st.trackInputModeApplied = st.trackInputMode.value()
        return
    if selected is not None and selected != wired:
        raise RuntimeError(f"SmartPixels nano: variant {st.variant.value()} is already wired, "
                           f"the tags select {_variantString(selected)}")
    if wired is not None:
        # consumers added after the wiring (e.g. the displaced-vertex producer) are rewired too
        from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import injectSmartPixelsTrackProducer
        labels = _spLabels(process, wired)
        if wired[0] == "brgbl":
            _moveBRGBLFirstChain(process, st, labels["prompt"])
        injectSmartPixelsTrackProducer(process, addAssociation=False, l1tSmartPixelsTrackProducerLabel=labels["prompt"],
                                       l1tSmartPixelsTrackProducerExtendedLabel=labels.get("ext"),
                                       skipModuleLabels=[conv for conv, _ in _OT_GTT_CONVERSIONS.values()])


def _moveBRGBLFirstChain(process, st, tracks):
    """A later brgbl={...} can give the first chain another set: its consumers and those of its associator move to the
    new set, and the old associator goes (the tables that read it are reconfigured later in the reconcile)."""
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import (
        INJECTOR_PROTECTED_TYPES, _isNanoTable, _mapInputTags, removeModules,
        smartPixelsTrackAssociator, smartPixelsTrackAssociatorLabel)
    previous = st.brgblWired.value() if hasattr(st, "brgblWired") else ""
    st.brgblWired = cms.string(tracks)
    if not previous or previous == tracks:
        return
    mapping = {previous: tracks}
    oldAssociator = smartPixelsTrackAssociatorLabel(previous)
    if hasattr(process, oldAssociator):
        mapping[oldAssociator] = smartPixelsTrackAssociator(process, tracks)
    for label, module in list(process.producers_().items()) + list(process.filters_().items()):
        if module.type_() not in INJECTOR_PROTECTED_TYPES and not _isNanoTable(label, module):
            _mapInputTags(module, mapping)
    if hasattr(process, oldAssociator):
        removeModules(process, [oldAssociator])


_FILE_ASSOCIATORS = {"useStoredTracks": None,
                     "rebuildTracksFromStubs": ("TTClusterAssociatorFromPixelDigis", "TTStubAssociatorFromPixelDigis")}


def _applyPosture(process, st):
    """trackInputMode applies to the whole job, SmartPixels or not. After it is applied, every
    reconcile removes again the associators whose maps must come from the input, since a
    later add-on may have loaded them."""
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import (
        TRUTH_ASSOCIATOR_LABELS, _applyTrackInputMode, useTruthAssociationFromFile)
    mode = st.trackInputMode.value()
    if mode == "reemulateL1TrackFinding":
        return
    if st.trackInputModeApplied.value() != mode:
        _applyTrackInputMode(process, mode, [], extendedTracks=st.extendedTracks.value(),
                             promptHnpar=st.promptHnpar.value())
        st.trackInputModeApplied = mode
    else:
        useTruthAssociationFromFile(process, _FILE_ASSOCIATORS[mode] or TRUTH_ASSOCIATOR_LABELS)


def _ensureRecHits(process, st):
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import ensureSmartPixelsRecHits
    resolved = _seedlessRefitConfig(st)
    ensureSmartPixelsRecHits(process, resolved["pixelavAngleSet"], resolved["smarthitFakeSet"],
                             angleSource=resolved["angleSource"], discScope=resolved["discScope"])


def _spLabels(process, variant):
    """{side: track producer} of a variant; BR-GBL has the prompt side only, its first chain's both-angles set."""
    if variant[0] == "brgbl":
        from L1Trigger.Phase3SmartPixels.customizeSmartPixels_brgbl_cff import brgblLabels
        return {"prompt": brgblLabels(_maskOf(variant), _brgblChains(_state(process))[0][0])[0]}
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import smartPixelsVariantLabels
    prompt, extended = smartPixelsVariantLabels(*variant)
    return {"prompt": prompt, "ext": extended}


def _spTrackTables(st, variant, sched):
    """(variant, side, table label suffix, track table name) of every SmartPixels track table in
    the nano: the canonical pair of the wired variant and the suffixed pairs of coexist variants."""
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import smartPixelsVariantSuffix
    tables = []
    if variant is not None:
        tables += [(variant, side, "", name) for side, (label, name) in _SP_TABLES.items() if label in sched]
    for spec in st.coexistVariants:
        mode, _, activeSP = spec.partition(":")
        coexist = (mode, activeSP or None)
        suffix = smartPixelsVariantSuffix(*coexist)
        suffix = suffix[:1].upper() + suffix[1:]
        for side, (label, name) in _SP_TABLES.items():
            ext = "Ext" if side == "ext" else ""
            if f"l1tPh3{ext}SmartPixelsTracks{suffix}Table" in sched:
                tables.append((coexist, side, suffix, f"{name}{suffix}"))
    return tables


def _configureSmartPixelsTracks(process, st, variant, sched):
    """SmartPixels track tables read the wired variant; l1TrackIdx links each one to the OT
    track it was built from when that OT table is in the nano."""
    from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNano_cff import l1tPh3SmartPixelsOTTrackLinkTable
    labels = _spLabels(process, variant) if variant is not None else {}
    if variant is not None and "ext" not in labels and _SP_TABLES["ext"][0] in sched:
        from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import removeModules
        removeModules(process, [_SP_TABLES["ext"][0]])
        sched = _scheduled(process)
    for side, (label, name) in _SP_TABLES.items():
        if label not in sched:
            continue
        if variant is not None:
            getattr(process, label).src = cms.InputTag(labels[side], "Level1TTTracks")
        linkLabel = f"l1tPh3{'Ext' if side == 'ext' else ''}SmartPixelsOTTrackLinkTable"
        if _OT_TABLES[side][0] in sched and variant is not None:
            if not hasattr(process, linkLabel):
                setattr(process, linkLabel, l1tPh3SmartPixelsOTTrackLinkTable.clone(
                    otTracks=cms.InputTag(_OT_TRACKS[side], "Level1TTTracks"),
                    trackTableName=name,
                    otTrackTableName=_OT_TABLES[side][1]))
                _addToNano(process, "p3L1SmartPixelsLinkTask", [linkLabel])
            getattr(process, linkLabel).src = cms.InputTag(labels[side], "Level1TTTracks")


def _configureModeTables(process, variant, sched):
    """The seedlessRefit variant's own tables: per-crossing refit hits (trackIdx -> SmartPixels
    track, selClusterIdx -> L1TSmartPixelsCluster when those tables are present) and the spix*
    columns on the SmartPixels track tables."""
    if variant is None or variant[0] not in ("seedlessRefit", "seedlessRefitV3"):
        return
    from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNano_cff import l1tPh3SmartPixelsRefitTable
    for side, (spLabel, spName) in _SP_TABLES.items():
        ext = "Ext" if side == "ext" else ""
        label = f"l1tPh3{ext}SmartPixelsRefitTable"
        if not hasattr(process, label):
            setattr(process, label, l1tPh3SmartPixelsRefitTable.clone(
                tracks=cms.InputTag(_spLabels(process, variant)[side], "Level1TTTracks"),
                sidecar=cms.InputTag(_spLabels(process, variant)[side], "Level1TTTracks"),
                hitTableName=f"L1TSmartPixels{ext}RefitHit"))
            _addToNano(process, "p3L1SmartPixelsRefitTask", [label])
        module = getattr(process, label)
        module.trackTableName = spName if spLabel in sched else ""
        module.clusterTableName = "L1TSmartPixelsCluster" if _CLUSTER_TABLE in sched else ""


def _configureQuantTrackSets(process, st, variant, sched):
    """The trunc quantization scenarios' track sets and the heads of all four (@SPQuantTrackSetsSlim / Full), for
    each collection of quantCollections; re-derived on every reconcile (deriveQuantVariantProducer)."""
    if not hasattr(st, "quantForm") or not st.quantForm.value():
        return
    if variant is None:
        return
    if variant[0] != "seedlessRefitV3":
        raise RuntimeError(f"@SPQuantTrackSets{st.quantForm.value().capitalize()} needs the seedless refit v3 "
                           f"(@SPSeedlessRefitV3), not {variant[0]}")
    sched = _scheduled(process)
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import (
        QUANT_PAYLOAD_MANIFEST, QUANT_QUANTIZED_SCENARIOS, QUANT_SCENARIOS, QUANT_TRUNC_SCENARIOS,
        deriveQuantVariantProducer, ensureSmartPixelsOutputs, quantScenarioSuffix, removeModules)
    from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNano_cff import (
        l1tPh3SmartPixelsTracksTable, l1tPh3ExtSmartPixelsTracksTable, l1tPh3SmartPixelsOTTrackLinkTable,
        l1tPh3SmartPixelsRefitTable, l1tPh3SmartPixelsTrackClusterLinkTable, l1tPh3TrackStubLinkTable)
    slim = st.quantForm.value() == "slim"
    mask = _maskOf(variant)
    emulator = ensureSmartPixelsOutputs(process, st.quantTestOutputs.value())
    if st.quantTestOutputs.value():
        keep = "keep nanoaodFlatTable_spixSmartPixelsOutputs_*_*"
        for module in process.outputModules_().values():
            if module.type_() != "NanoAODOutputModule":
                continue
            cmds = [c for c in module.outputCommands if c != keep]
            module.outputCommands = cms.untracked.vstring(*(cmds if st.tier.value() else cmds + [keep]))
    absent = set(st.headsAbsent)
    headsDir, flat = st.quantHeadsDir.value(), st.quantHeadsFlat.value()
    slimLabels, added = [], []

    pending = []

    def heads(side, scenario, label, tableName, spTracks):
        if f"{side}:{mask}:{scenario}" in absent:
            if hasattr(process, label):
                raise RuntimeError(f"headsAbsent names {side}:{mask}:{scenario}, whose heads table {label} exists: "
                                   "set headsAbsent before quantHeadsDir")
            return None
        if not headsDir:
            pending.append(f"{side}:{mask}:{scenario}")
            return None
        return quantHeadsModule(process, label, side, mask, scenario, tableName, spTracks, headsDir, flat,
                                writeFeatures=st.quantTestOutputs.value(), startRadius=st.quantStartRadius.value())

    for side in set(QUANT_COLLECTIONS) - set(st.quantCollections):
        ext = "Ext" if side == "ext" else ""
        gone = [f"l1tPh3{ext}SmartPixelsHeadsNotruncfloatTable"]
        for q in QUANT_TRUNC_SCENARIOS:
            Q = quantScenarioSuffix(q)
            gone += [_spLabels(process, variant)[side] + Q] + [f"l1tPh3{ext}SmartPixels{kind}{Q}Table" for kind in (
                "Tracks", "OTTrackLink", "Refit", "TrackClusterLink", "TrackStubLink", "Heads")]
        removeModules(process, gone)
    for side in st.quantCollections:
        ext = "Ext" if side == "ext" else ""
        canonical = _spLabels(process, variant)[side]
        spLabel, spName = _SP_TABLES[side]
        refitLabel = f"l1tPh3{ext}SmartPixelsRefitTable"
        if spLabel not in sched or refitLabel not in sched or _OT_TABLES[side][0] not in sched:
            raise RuntimeError(f"the quantization scenarios need the canonical {side} tables ({spLabel}, {refitLabel}, "
                               f"{_OT_TABLES[side][0]}) in the job")
        h = heads(side, "notruncfloat", f"l1tPh3{ext}SmartPixelsHeadsNotruncfloatTable", spName,
                  cms.InputTag(canonical, "Level1TTTracks"))
        if h is not None:
            added.append(h)
        for q in QUANT_TRUNC_SCENARIOS:
            Q = quantScenarioSuffix(q)
            prod = deriveQuantVariantProducer(process, canonical, q)
            tracks = cms.InputTag(prod, "Level1TTTracks")
            tname = f"{spName}{Q}"
            template = l1tPh3ExtSmartPixelsTracksTable if side == "ext" else l1tPh3SmartPixelsTracksTable
            tlabel = f"l1tPh3{ext}SmartPixelsTracks{Q}Table"
            _put(process, tlabel, template.clone(
                src=tracks, name=tname,
                doc=(f"L1T Phase-3 SmartPixels {'Extended ' if ext else ''}Tracks, quantization scenario {q} "
                     f"({QUANT_SCENARIOS[q]}): refitted on emulated sensor outputs (clusters with angle truth carry the "
                     f"true angle plus a network residual)")))
            linkLabel = f"l1tPh3{ext}SmartPixelsOTTrackLink{Q}Table"
            _put(process, linkLabel, l1tPh3SmartPixelsOTTrackLinkTable.clone(
                src=tracks, otTracks=cms.InputTag(_OT_TRACKS[side], "Level1TTTracks"), trackTableName=tname,
                otTrackTableName=_OT_TABLES[side][1]))
            rlabel = f"l1tPh3{ext}SmartPixelsRefit{Q}Table"
            _put(process, rlabel, l1tPh3SmartPixelsRefitTable.clone(
                tracks=tracks, sidecar=tracks, trackTableName=tname, hitTableName=f"L1TSmartPixels{ext}RefitHit{Q}",
                clusterTableName="L1TSmartPixelsCluster" if (_CLUSTER_TABLE in sched and not slim) else "",
                form="slim" if slim else "full", rangeFlagColumns=(not slim and q in QUANT_QUANTIZED_SCENARIOS)))
            labels = [prod, tlabel, linkLabel, rlabel]
            if slim:
                slimLabels += [linkLabel, rlabel]
            if _CLUSTER_TABLE in sched:
                clabel = f"l1tPh3{ext}SmartPixelsTrackClusterLink{Q}Table"
                _put(process, clabel, l1tPh3SmartPixelsTrackClusterLinkTable.clone(
                    tracks=tracks, sidecar=tracks, linkTableName=f"{tname}Cluster", trackTableName=tname))
                labels.append(clabel)
            if not slim and _OT_STUB_TABLE in sched:
                slabel = f"l1tPh3{ext}SmartPixelsTrackStubLink{Q}Table"
                _put(process, slabel, l1tPh3TrackStubLinkTable.clone(
                    tracks=tracks, linkTableName=f"{tname}Stub", trackTableName=tname))
                labels.append(slabel)
            h = heads(side, q, f"l1tPh3{ext}SmartPixelsHeads{Q}Table", tname, tracks)
            if h is not None:
                labels.append(h)
            added += labels
    _addToNano(process, "p3L1SmartPixelsQuantTask", added + [emulator.label_()])
    st.quantSlimLabels = cms.vstring(*slimLabels)
    st.quantHeadsPending = cms.vstring(*pending)
    strings = getattr(getattr(process, "nanoMetadata", None), "strings", None)
    if strings is not None:
        strings.smartPixelsQuantScenarios = cms.string(
            f"{' '.join(QUANT_SCENARIOS)}; {st.quantForm.value()} track sets of {', '.join(st.quantCollections)}; "
            f"payload {QUANT_PAYLOAD_MANIFEST}; the trunc scenarios' clusters with angle truth carry the true angle "
            f"plus a full-MLP network residual (others the CNN stand-in angle)")
        strings.smartPixelsHeadsAbsent = cms.string(",".join(sorted(absent)) or "none")


def _configureStubLinks(process, st, variant, sched):
    """Link-only track -> stub tables (<track table>Stub: trackIdx, otStubIdx -> L1TOTStub)
    for the OT and the SmartPixels track tables (canonical and coexist), and SmartPixels
    track -> cluster tables (<track table>Cluster: trackIdx, clusterIdx -> L1TSmartPixelsCluster;
    for seedlessRefit the hits accepted into the refit), each when both of its tables are in
    the nano."""
    from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNano_cff import (
        addPh3L1SmartPixelsStubTables, l1tPh3TrackStubLinkTable, l1tPh3SmartPixelsTrackClusterLinkTable)
    if _OT_STUB_TABLE in sched:
        doPrompt, doExtended = (_OT_TABLES[s][0] in sched for s in ("prompt", "ext"))
        if doPrompt or doExtended:
            addPh3L1SmartPixelsStubTables(process, doPrompt=doPrompt, doExtended=doExtended)
    for spVariant, side, suffix, tableName in _spTrackTables(st, variant, sched):
        ext = "Ext" if side == "ext" else ""
        tracks = cms.InputTag(_spLabels(process, spVariant)[side], "Level1TTTracks")
        if _OT_STUB_TABLE in sched:
            label = f"l1tPh3{ext}SmartPixelsTrackStubLink{suffix}Table"
            if not hasattr(process, label):
                setattr(process, label, l1tPh3TrackStubLinkTable.clone(
                    linkTableName=f"{tableName}Stub", trackTableName=tableName))
                _addToNano(process, "p3L1SmartPixelsLinkTask", [label])
            getattr(process, label).tracks = tracks
        if _CLUSTER_TABLE in sched and spVariant[0] != "brgbl":
            label = f"l1tPh3{ext}SmartPixelsTrackClusterLink{suffix}Table"
            if not hasattr(process, label):
                setattr(process, label, l1tPh3SmartPixelsTrackClusterLinkTable.clone(
                    tracks=tracks, linkTableName=f"{tableName}Cluster", trackTableName=tableName,
                    sidecar=tracks if spVariant[0] in ("seedlessRefit", "seedlessRefitV3") else cms.InputTag("")))
                _addToNano(process, "p3L1SmartPixelsLinkTask", [label])


def _configureCandidateLinks(process, st, variant, sched):
    """Candidate l1TrackIdx -> the tracks the correlator was built from: the SmartPixels
    tracks when the wired variant has that side, else the OT tracks; no column without that table.
    Candidate track truth (stock withGen PF flavours) uses the associator of those tracks."""
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import smartPixelsTrackAssociator
    for label, module in process.producers_().items():
        if label not in sched or module.type_() not in ("L1JetCandLinkTableProducer",
                                                        "L1PFCandTrackTruthTableProducer"):
            continue
        side = _CAND_SIDE[module.candTableName.value()]
        smartPixels = variant is not None and side in _spLabels(process, variant)
        if smartPixels:
            tracks, (tableLabel, tableName) = _spLabels(process, variant)[side], _SP_TABLES[side]
        else:
            tracks, (tableLabel, tableName) = _OT_TRACKS[side], _OT_TABLES[side]
        module.tracks = cms.InputTag(tracks, "Level1TTTracks")
        if module.type_() == "L1PFCandTrackTruthTableProducer":
            associator = (smartPixelsTrackAssociator(process, tracks, side == "ext") if smartPixels
                          else _OT_ASSOCIATORS[side])
            module.truthAssociation = cms.InputTag(associator, "Level1TTTracks")
            module.trackTableName = tableName
        else:
            module.trackTableName = tableName if tableLabel in sched else ""


def _configureDisplacedVertexLink(process, variant, sched):
    """L1DispVertex firstIndexTrk/secondIndexTrk -> the extended tracks the vertex finder
    ran on (SmartPixels when the wired variant has extended tracks), when that table is in the nano."""
    if "dispVtxTable" not in sched:
        return
    smartPixels = variant is not None and "ext" in _spLabels(process, variant)
    tableLabel, tableName = _SP_TABLES["ext"] if smartPixels else _OT_TABLES["ext"]
    if tableLabel not in sched:
        # the link was made before a variant was wired and its target is not in the nano
        if process.p2L1DisplacedVertexTask in process.l1tPh2NanoTask._collection:
            process.l1tPh2NanoTask.remove(process.p2L1DisplacedVertexTask)
        return
    from DPGAnalysis.Phase2L1TNanoAOD.l1tPh2Nano_cff import extendPh2L1DisplacedVertices
    extendPh2L1DisplacedVertices(process)
    for col, which in (("firstIndexTrk", "higher"), ("secondIndexTrk", "lower")):
        getattr(process.l1tDisplacedVertexTable.variables, col).doc = cms.string(
            f"index of the {which}-pt track in the {tableName} table")


_OT_GTT_CONVERSIONS = {"gttTracksTable": ("l1tGTTInputProducerOT", "Level1TTTracksConverted"),
                       "gttExtTracksTable": ("l1tGTTInputProducerExtendedOT", "Level1TTTracksExtendedConverted")}


def _configureGTTColumns(process, variant, sched):
    """The GTT hardware columns of L1TTrack / L1TExtTrack describe the OT tracks. Where the
    wired variant replaces them, the L1 GTT input converts the SmartPixels tracks, so the OT
    tables get a GTT input conversion of their own."""
    if variant is None:
        return
    from L1Trigger.L1TTrackMatch.l1tGTTInputProducer_cfi import l1tGTTInputProducer, l1tGTTInputProducerExtended
    for table, cfi, side in (("gttTracksTable", l1tGTTInputProducer, "prompt"),
                             ("gttExtTracksTable", l1tGTTInputProducerExtended, "ext")):
        conv, instance = _OT_GTT_CONVERSIONS[table]
        if table not in sched or side not in _spLabels(process, variant):
            continue
        if not hasattr(process, conv):
            setattr(process, conv, cfi.clone(l1TracksInputTag=cms.InputTag(_OT_TRACKS[side], "Level1TTTracks")))
            _addToNano(process, "smartPixelsOTGTTConversionTask", [conv])
        getattr(process, table).src = cms.InputTag(conv, instance)


def _configureOTStubDTC(process, sched):
    """L1TOTStubDTC next to L1TOTStub whenever the prompt tracklet chain runs in the job: it reads
    the chain's TTDTC, which is transient and exists only there."""
    if _OT_STUB_TABLE not in sched or not hasattr(process, _OT_TRACKS["prompt"]):
        return
    dtc = getattr(process, _OT_TRACKS["prompt"]).InputTagTTDTC
    if not hasattr(process, dtc.getModuleLabel()):
        return
    if not hasattr(process, _OT_DTC_TABLE):
        from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNano_cff import l1tPh3SmartPixelsDTCStubTable
        setattr(process, _OT_DTC_TABLE, l1tPh3SmartPixelsDTCStubTable.clone(
            dtc=dtc, stubs=getattr(process, _OT_STUB_TABLE).stubs))
    _addToNano(process, "p3L1SmartPixelsStubTask", [_OT_DTC_TABLE])


def _configureOTSeedType(process, sched):
    """The tracklet seed type of every OT track (TTTrack::trackSeedType: L1L2 = 0, L2L3 = 1, L3L4 = 2,
    L5L6 = 3, D1D2 = 4, D3D4 = 5, L1D1 = 6, L2D1 = 7; the extended seeds above)."""
    from PhysicsTools.NanoAOD.common_cff import Var
    for label, _ in _OT_TABLES.values():
        if label in sched and not hasattr(getattr(process, label).variables, "seedType"):
            getattr(process, label).variables.seedType = Var("trackSeedType()", "int", doc="tracklet seed type")


def _configureOTPrecision(process, sched):
    """The OT track columns that TTTrack holds as doubles (the covariance and pt are floats there), so that a reader
    of the nano gets exactly the inputs of the SmartPixels producers."""
    for label, _ in _OT_TABLES.values():
        if label in sched:
            for name in _OT_DOUBLE_COLUMNS:
                getattr(getattr(process, label).variables, name).type = "double"


def _configureTrackingParticles(process, st, variant, sched):
    """L1TTP selection of the TrackingParticle flavour. The linked selections take their
    TrackingParticles from the truth associations of the objects the nano writes: OT stubs
    (L1TOTStub; stub association, and the owners of both clusters of each stub), OT tracks,
    SmartPixels tracks (the associator of the wired variant) and IT clusters (their dominant
    TrackingParticle)."""
    if _TP_TABLE not in sched or not st.tpTruth.value():
        return
    selection = _TP_TRUTH_TAGS[st.tpTruth.value()]
    module = getattr(process, _TP_TABLE)
    module.selection = selection
    if selection not in ("linked", "charged1GeVOrLinked"):
        return
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import smartPixelsTrackAssociator
    stubs, tracks, tps = [], [], []
    if _OT_STUB_TABLE in sched:
        stubTable = getattr(process, _OT_STUB_TABLE)
        stubs.append(stubTable.stubTruth)
        if not hasattr(process, "l1tPh3SmartPixelsStubClusterTPs"):
            process.l1tPh3SmartPixelsStubClusterTPs = cms.EDProducer(
                "L1SmartPixelsStubClusterTPLinkProducer",
                stubs=stubTable.stubs, clusterTruth=stubTable.clusterTruth,
                trackingParticles=module.trackingParticles)
            _addToNano(process, "p3L1SmartPixelsStubTask", ["l1tPh3SmartPixelsStubClusterTPs"])
        tps.append(cms.InputTag("l1tPh3SmartPixelsStubClusterTPs"))
    for side in ("prompt", "ext"):
        if _OT_TABLES[side][0] in sched:
            tracks.append(cms.InputTag(_OT_ASSOCIATORS[side], "Level1TTTracks"))
        if variant is not None and _SP_TABLES[side][0] in sched:
            tracks.append(cms.InputTag(smartPixelsTrackAssociator(process, _spLabels(process, variant)[side], side == "ext"),
                                       "Level1TTTracks"))
    if _CLUSTER_TABLE in sched:
        if not hasattr(process, "l1tPh3SmartPixelsClusterTPs"):
            process.l1tPh3SmartPixelsClusterTPs = cms.EDProducer(
                "L1SmartPixelsClusterTPLinkProducer",
                smartPixelsRecHits=getattr(process, _CLUSTER_TABLE).smartPixelsRecHits)
            _addToNano(process, "p3L1SmartPixelsClusterTask", ["l1tPh3SmartPixelsClusterTPs"])
        tps.append(cms.InputTag("l1tPh3SmartPixelsClusterTPs"))
    module.linkedStubAssociations = cms.VInputTag(*stubs)
    module.linkedTrackAssociations = cms.VInputTag(*tracks)
    module.linkedTrackingParticles = cms.VInputTag(*tps)


_PHYS_MINIAOD_PRODUCTS = ("packedPFCandidates", "slimmedJets", "slimmedMuons", "prunedGenParticles")
_RECO_STEPS = "RAW2DIGI,RECO,RECOSIM,PAT"


def _pathLabels(path):
    labels = set()

    class Visitor:
        def enter(self, x):
            if hasattr(x, "label_"):
                try:
                    labels.add(x.label_())
                except Exception:
                    pass

        def leave(self, x):
            pass
    path.visit(Visitor())
    return labels


def _recordRecoInputs(process, st):
    """With @PHYS composed and no RECO+PAT in the job, the job reads MINIAOD products from its input. The
    configuration never reads the input file, so it records the requirement, which _validateComposition enforces
    when the process description is built: smartPixelsNanoParams(process, inputHasMiniAOD=True) states it."""
    st._physNeedsMiniAOD = ""
    if not hasattr(process, "nanoAOD_step") or not (
            _pathLabels(process.nanoAOD_step) & {"nanoSequence", "nanoSequenceMC", "nanoSequenceFS"}):
        return
    recoInJob = hasattr(process, "reconstruction_step") and hasattr(process, "patTask") and (
        process.schedule is None or any(t is process.patTask for t in process.schedule._tasks))
    if recoInJob:
        return
    # the NANO spec as given to cmsDriver; the add-ons seen so far otherwise (e.g. under cmsRun)
    import sys
    given = [arg.split("NANO:", 1)[1].split(",")[0] for arg in sys.argv if "NANO:" in arg]
    spec = given[0] if given else "+".join(["@Phase2L1DPGwithGen" if _withGen(process) else "@Phase2L1DPG"]
                                           + ["@" + tag for tag in st.addOns if tag != "coopt"] + ["@PHYS"])
    st._physNeedsMiniAOD = (
        f"SmartPixels nano: @PHYS reads MINIAOD products ({', '.join(_PHYS_MINIAOD_PRODUCTS)}) and this job runs no "
        "RECO+PAT. On an input that carries them (GEN-SIM-DIGI-RAW-MINIAOD), state it: "
        "smartPixelsNanoParams(process, inputHasMiniAOD=True). Otherwise run RECO and PAT in the job, with the "
        f"RelVal workflow's own step-3 options: -s {_RECO_STEPS},NANO:{spec} "
        "(L1Trigger/Phase3SmartPixels/test/makeSpixConfig.py --reco emits the full command)")
