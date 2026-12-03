import FWCore.ParameterSet.Config as cms

# A SmartPixels track variant is (mode, activeSP): an emulator mode of L1SmartPixelsTrackProducer and, for the modes
# that use it, the 4-character pixel-layer mask, written in labels with A (active) for 1 and I (inactive) for 0.

PASSTHROUGH_MODES = ["passthrough", "passthroughFloat", "passthroughHW", "trackingParticleTruth"]
ACTIVE_LAYER_MODES = ["correctionlibRegression", "seedlessRefit", "seedlessRefitV3"]
# both names run the producer mode seedlessRefit; the name selects the preset
SEEDLESSREFIT_PRESETS = {"seedlessRefit": "v2", "seedlessRefitV3": "v3"}
TRUTH_REQUIRED_MODES = ["trackingParticleTruth", "correctionlibRegression", "seedlessRefit", "seedlessRefitV3"]
RESERVED_MODES = ["refit"]
ALL_MODES = PASSTHROUGH_MODES + ACTIVE_LAYER_MODES + RESERVED_MODES

REGRESSION_CONFIGS = ["0000",
                      "0001", "0010", "0100", "1000",
                      "0011", "0101", "0110", "1001", "1010", "1100",
                      "0111", "1011", "1101", "1110",
                      "1111",
                      ]

# The compound correction stacks describe the barrel layers only, not the discs that a mask character also switches.
DEFAULT_CORRECTION_SET = "L1Trigger/Phase3SmartPixels/data/spixel_smear_all_configs_barrel_CalV1_v2p1_compound.json"


SEEDLESSREFIT_USEANGLES_CHOICES = ("none", "alpha", "alphaBeta")
SEEDLESSREFIT_GAINMODE_CHOICES = ("full", "lut")
SEEDLESSREFIT_LAYERORDER_CHOICES = ("outsideIn", "insideOut")
SEEDLESSREFIT_ANGLESOURCE_CHOICES = ("payload", "emu")
DISCSCOPE_CHOICES = ("none", "sp", "tfpx", "all")

# Files of the SmartPixels-output emulator; the scalar lists must be in the input order of the networks.
_SPIX_EMU_SHAPE = ["sizeX", "sizeY", "size", "logq", "adcSum", "truncX", "truncY", "nPxLost"]
_SPIX_EMU_POS = ["sideZ", "pu", "pv", "pw", "globalR", "globalZ", "localX", "localY"]
_SPIX_EMU_DATA = "L1Trigger/Phase3SmartPixels/data/smartpixels_emu/"
SPIX_EMU_ANGLE_SOURCE = dict(
    emuBarrelModel=_SPIX_EMU_DATA + "spix_emu_cnn_barrel_v2.onnx",
    emuBarrelA1=_SPIX_EMU_DATA + "spix_emu_a1_barrel_v2.onnx",
    emuBarrelScalars=["l1", "l2", "l3", "l4"] + _SPIX_EMU_SHAPE + ["is3D", "axXr", "axZr"] + _SPIX_EMU_POS,
    emuDiscModel=_SPIX_EMU_DATA + "spix_emu_cnn_disc_v2.onnx",
    emuDiscA1=_SPIX_EMU_DATA + "spix_emu_a1_disc_v2.onnx",
    emuDiscScalars=["d1", "d2", "d3", "d4"] + _SPIX_EMU_SHAPE + ["axZz"] + _SPIX_EMU_POS,
    emuLibrary=_SPIX_EMU_DATA + "spix_emu_library_v2.root",
    emuSigmaSet=_SPIX_EMU_DATA + "spix_emu_sigma_v2.json",
)

SEEDLESSREFIT_DEFAULTS = {
    "windowRPhi": (0.05, 0.17, 0.5, 0.9),  # r-phi half-widths [cm]
    "windowZ": (0.45, 0.35, 0.25, 0.2),    # z half-widths [cm]
    "windowDiscRPhi": (0.2, 0.2, 0.2, 0.2),  # r-phi half-widths [cm]
    "windowDiscR": (0.3, 0.3, 0.3, 0.3),     # radial half-widths [cm]
    "minHits": 1,             # min attached IT hits required to emit a refit track
    "useAngles": "alphaBeta",  # "none" | "alpha" | "alphaBeta"
    "maxHitsPerWindow": 8,    # combinatorics truncation: max in-window digis kept per layer
    "maxKFUpdates": 8,        # max Kalman updates applied (surface/update cap; 8 = every IT surface)
    "gainMode": "full",       # "full" (exact gain) | "lut" (reserved)
    "jacobianMaxAbs": 1.0e4,  # |H[k][j]| above this (or non-finite) zeroes that Jacobian column
    "chi2UpdateGate": 2.0e6,  # scalar update with r^2/S above this is skipped entirely
    "measAngleMaxAbs": 12.0,  # |measured cot| above this: the refit does not use that angle
    "predAngleMaxAbs": 12.0,  # |predicted crossing cot| above this invalidates the crossing
    "layerOrder": "outsideIn",  # "outsideIn" (L4->L1) | "insideOut" (L1->L4)
    "applyProcessNoise": True,
    "multScattTerm": 0.00075,   # TMTT KalmanMultiScattTerm convention [rad*GeV]
    "otNPar": 5,              # 4 | 5: OT track parameters entering the KF
    "smarthitTrueSet": "",    # reserved; not consumed
    "smarthitFakeSet": "",    # "smarthit_fake" payload (inclusive noise-angle model)
    "pixelavAngleSet": "",    # PixelAV angle sigma/bias response payload
    # "payload": angle drawn from the response payload, keyed on the truth angle; "emu": the SmartPixels-output emulator (discScope none or sp only)
    "angleSource": "payload",
    # disc clusters in the rec hits and the cluster table (DISCSCOPE_CHOICES), and whether the refit visits the discs
    "discScope": "sp",
    "bdtModel": "",           # optional path to the refit TkQuality BDT model (empty = none)
}


SEEDLESSREFIT_V3_ANGLE_USE = tuple(f"{c}:{a}:{r}" for c in ("rank", "update") for a in ("alpha", "beta")
                                   for r in ("barrel", "disc"))
SEEDLESSREFIT_V3_DEFAULTS = {
    "payloadManifest": "L1Trigger/Phase3SmartPixels/data/refit_v3/v1/manifest.json",
    "nsig": 4.0,
    "hitChoice": "tree2",       # "tree2" (the two-layer choice) | "best"
    "seedCov": "smooth",        # "smooth" (+ the seed model) | "reported"
    "scattering": "highland",
    "innerMaterial": True,
    "posErr": "rtables",        # "rtables" | "published"
    "angErr": "table",          # "table" | "published"
    "metric": "innovation",     # "innovation" | "producer"
    "angleUse": SEEDLESSREFIT_V3_ANGLE_USE,
    "angleSteps": "all",        # "all" | "first" | "later"
}
SEEDLESSREFIT_V3_CHOICES = {"hitChoice": ("tree2", "best"), "seedCov": ("smooth", "reported"),
                            "scattering": ("highland",), "posErr": ("rtables", "published"),
                            "angErr": ("table", "published"), "metric": ("innovation", "producer"),
                            "angleSteps": ("all", "first", "later")}


def _resolveSeedlessRefitV3Config(v3=None):
  """seedlessRefitConfig['v3'] merged over SEEDLESSREFIT_V3_DEFAULTS, validated loudly."""
  resolved = dict(SEEDLESSREFIT_V3_DEFAULTS)
  if v3 is None:
    return resolved
  unknown = set(v3) - set(SEEDLESSREFIT_V3_DEFAULTS)
  if unknown:
    raise ValueError(f"seedlessRefitConfig['v3'] has unknown key(s) {sorted(unknown)}; "
                     f"valid keys are {sorted(SEEDLESSREFIT_V3_DEFAULTS)}")
  resolved.update(v3)
  for k, allowed in SEEDLESSREFIT_V3_CHOICES.items():
    if resolved[k] not in allowed:
      raise ValueError(f"seedlessRefitConfig['v3']['{k}']={resolved[k]!r} invalid; must be one of {allowed}")
  bad = [u for u in resolved["angleUse"] if u not in SEEDLESSREFIT_V3_ANGLE_USE]
  if bad:
    raise ValueError(f"seedlessRefitConfig['v3']['angleUse'] entries {bad} are not consumer:angle:region with "
                     f"consumer rank|update, angle alpha|beta, region barrel|disc")
  resolved["angleUse"] = tuple(resolved["angleUse"])
  if not resolved["nsig"] > 0:
    raise ValueError(f"seedlessRefitConfig['v3']['nsig'] must be positive, got {resolved['nsig']!r}")
  return resolved


def _resolveSeedlessRefitConfig(seedlessRefitConfig=None):
  """Merge a user seedlessRefitConfig dict over SEEDLESSREFIT_DEFAULTS and validate it; returns a new dict."""
  resolved = dict(SEEDLESSREFIT_DEFAULTS)
  resolved["v3"] = _resolveSeedlessRefitV3Config()
  if seedlessRefitConfig is None:
    return resolved
  if not isinstance(seedlessRefitConfig, dict):
    raise ValueError(f"seedlessRefitConfig must be a dict, got {type(seedlessRefitConfig).__name__}")
  seedlessRefitConfig = dict(seedlessRefitConfig)
  resolved["v3"] = _resolveSeedlessRefitV3Config(seedlessRefitConfig.pop("v3", None))
  unknown = set(seedlessRefitConfig) - set(SEEDLESSREFIT_DEFAULTS)
  if unknown:
    raise ValueError(
        f"seedlessRefitConfig has unknown key(s) {sorted(unknown)}; "
        f"valid keys are {sorted(SEEDLESSREFIT_DEFAULTS)}")
  resolved.update(seedlessRefitConfig)
  if resolved["useAngles"] not in SEEDLESSREFIT_USEANGLES_CHOICES:
    raise ValueError(
        f"seedlessRefitConfig['useAngles']={resolved['useAngles']!r} invalid; "
        f"must be one of {SEEDLESSREFIT_USEANGLES_CHOICES}")
  if resolved["gainMode"] not in SEEDLESSREFIT_GAINMODE_CHOICES:
    raise ValueError(
        f"seedlessRefitConfig['gainMode']={resolved['gainMode']!r} invalid; "
        f"must be one of {SEEDLESSREFIT_GAINMODE_CHOICES}")
  if resolved["layerOrder"] not in SEEDLESSREFIT_LAYERORDER_CHOICES:
    raise ValueError(
        f"seedlessRefitConfig['layerOrder']={resolved['layerOrder']!r} invalid; "
        f"must be one of {SEEDLESSREFIT_LAYERORDER_CHOICES}")
  if resolved["angleSource"] not in SEEDLESSREFIT_ANGLESOURCE_CHOICES:
    raise ValueError(
        f"seedlessRefitConfig['angleSource']={resolved['angleSource']!r} invalid; "
        f"must be one of {SEEDLESSREFIT_ANGLESOURCE_CHOICES}")
  if resolved["discScope"] not in DISCSCOPE_CHOICES:
    raise ValueError(
        f"seedlessRefitConfig['discScope']={resolved['discScope']!r} invalid; "
        f"must be one of {DISCSCOPE_CHOICES}")
  if resolved["angleSource"] == "emu" and resolved["discScope"] not in ("none", "sp"):
    raise ValueError(
        f"seedlessRefitConfig['angleSource']='emu' supports discScope none|sp (its library covers ID1-ID4), "
        f"got {resolved['discScope']!r}")
  if resolved["angleSource"] == "emu" and (resolved["pixelavAngleSet"] or resolved["smarthitFakeSet"]):
    raise ValueError(
        "seedlessRefitConfig['angleSource']='emu' takes no pixelavAngleSet/smarthitFakeSet: "
        "every cluster gets the emulated angle, so a payload would silently go unused")
  if resolved["otNPar"] not in (4, 5):
    raise ValueError(
        f"seedlessRefitConfig['otNPar']={resolved['otNPar']!r} invalid; must be 4 or 5")
  for wk in ("windowRPhi", "windowZ", "windowDiscRPhi", "windowDiscR"):
    wv = resolved[wk]
    if isinstance(wv, (int, float)):
      wv = (float(wv),) * 4
    wv = tuple(float(x) for x in wv)
    if len(wv) != 4 or any(x <= 0 for x in wv):
      raise ValueError(
          f"seedlessRefitConfig['{wk}'] must be a positive scalar or 4 per-surface "
          f"positive values (TBPX L1-L4 or ID1-ID4), got {resolved[wk]!r}")
    resolved[wk] = wv
  for gk in ("jacobianMaxAbs", "chi2UpdateGate", "measAngleMaxAbs", "predAngleMaxAbs"):
    gv = resolved[gk]
    if not isinstance(gv, (int, float)) or isinstance(gv, bool) or gv <= 0:
      raise ValueError(
          f"seedlessRefitConfig['{gk}'] must be a positive number, got {resolved[gk]!r}")
    resolved[gk] = float(gv)
  if not isinstance(resolved["bdtModel"], str):
    raise ValueError(
        f"seedlessRefitConfig['bdtModel'] must be a string path (\"\" = none), "
        f"got {resolved['bdtModel']!r}")
  return resolved


def _checkReservedMode(mode):
  """Raise NotImplementedError for reserved modes."""
  if mode in RESERVED_MODES:
    raise NotImplementedError(
        f"SmartPixels mode '{mode}' is RESERVED for the true SmartTracklet-input "
        f"system (Tier 3): it will ingest a real SmartTracklet collection from an "
        f"L1SmartTracksFinder. Not implemented. Use mode 'seedlessRefit' for the "
        f"interim Tier 2 refit (real pixel digis + synthesized angles).")


def smartPixelsVariantSuffix(mode, activeSP=None):
  """Unique label and table suffix of a variant, e.g. 'passthrough' or 'correctionlibRegressionAAII'."""
  if mode not in ALL_MODES:
    raise ValueError(f"unknown SmartPixels mode '{mode}'; valid modes are {ALL_MODES}")
  _checkReservedMode(mode)
  if mode in ACTIVE_LAYER_MODES:
    if activeSP is None:
      raise ValueError(f"SmartPixels mode '{mode}' requires activeSP (e.g. '1100')")
    return mode + activeSP.replace("0", "I").replace("1", "A")
  return mode


def smartPixelsVariantLabels(mode, activeSP=None):
  """(promptLabel, extendedLabel) of the collections produced for a variant."""
  suffix = smartPixelsVariantSuffix(mode, activeSP)
  return (f"l1tSmartPixelsTrackProducerW{suffix}",
          f"l1tSmartPixelsTrackProducerExtendedW{suffix}")


def _normalizeVariants(variants):
  """Accept 'mode', ('mode', activeSP) or {'mode':..., 'activeSP':...}; return [(mode, activeSP)]."""
  normalized = []
  for variant in variants:
    if isinstance(variant, str):
      normalized.append((variant, None))
    elif isinstance(variant, dict):
      normalized.append((variant["mode"], variant.get("activeSP")))
    else:
      mode, activeSP = variant
      normalized.append((mode, activeSP))
  return normalized


def _allVariants():
  return ([(mode, None) for mode in PASSTHROUGH_MODES]
          + [("correctionlibRegression", rconf) for rconf in REGRESSION_CONFIGS])


def _applySeedlessRefitConfig(module, resolved, preset="v2"):
  """Push a resolved (validated) seedlessRefit config dict onto a producer module; preset v3 also sets
  the v3 element switches (seedlessRefitV3)."""
  module.seedlessRefitPreset = cms.string(preset)
  v3 = resolved["v3"]
  module.seedlessRefitV3 = cms.PSet(
      payloadManifest=cms.string(v3["payloadManifest"]),
      nsig=cms.double(float(v3["nsig"])),
      hitChoice=cms.string(v3["hitChoice"]),
      seedCov=cms.string(v3["seedCov"]),
      scattering=cms.string(v3["scattering"]),
      innerMaterial=cms.bool(bool(v3["innerMaterial"])),
      posErr=cms.string(v3["posErr"]),
      angErr=cms.string(v3["angErr"]),
      metric=cms.string(v3["metric"]),
      angleUse=cms.vstring(*v3["angleUse"]),
      angleSteps=cms.string(v3["angleSteps"]),
      quantScenario=cms.string(""),
      quantPayloadManifest=cms.string(""),
      rangeGroupInputTag=cms.InputTag(""))
  module.seedlessRefitWindowRPhi = cms.vdouble(*resolved["windowRPhi"])
  module.seedlessRefitWindowZ = cms.vdouble(*resolved["windowZ"])
  module.seedlessRefitWindowDiscRPhi = cms.vdouble(*resolved["windowDiscRPhi"])
  module.seedlessRefitWindowDiscR = cms.vdouble(*resolved["windowDiscR"])
  module.seedlessRefitDiscScope = cms.string(resolved["discScope"])
  module.seedlessRefitMinHits = cms.int32(resolved["minHits"])
  module.seedlessRefitUseAngles = cms.string(resolved["useAngles"])
  module.seedlessRefitMaxHitsPerWindow = cms.int32(resolved["maxHitsPerWindow"])
  module.seedlessRefitMaxKFUpdates = cms.int32(resolved["maxKFUpdates"])
  module.seedlessRefitGainMode = cms.string(resolved["gainMode"])
  module.seedlessRefitJacobianMaxAbs = cms.double(resolved["jacobianMaxAbs"])
  module.seedlessRefitChi2UpdateGate = cms.double(resolved["chi2UpdateGate"])
  module.seedlessRefitMeasAngleMaxAbs = cms.double(resolved["measAngleMaxAbs"])
  module.seedlessRefitPredAngleMaxAbs = cms.double(resolved["predAngleMaxAbs"])
  module.seedlessRefitLayerOrder = cms.string(resolved["layerOrder"])
  module.seedlessRefitApplyProcessNoise = cms.bool(bool(resolved["applyProcessNoise"]))
  module.seedlessRefitMultScattTerm = cms.double(float(resolved["multScattTerm"]))
  module.seedlessRefitOTNPar = cms.int32(resolved["otNPar"])
  module.smartPixelsRecHitInputTag = cms.InputTag("spixSmartPixelsRecHits")
  module.smartPixelsRecHitTruthInputTag = cms.InputTag("spixSmartPixelsRecHits")
  module.seedlessRefitBdtModel = cms.string(resolved["bdtModel"])


def _markSeedlessRefitVersion(process, preset, manifest):
  """File-level marker of the refit version(s) in the job: nanoMetadata's smartPixelsRefit string (Runs tree),
  e.g. "v3 L1Trigger/Phase3SmartPixels/data/refit_v3/v1/manifest.json"; several variants are ';'-joined."""
  if not hasattr(process, "nanoMetadata"):
    return
  tag = "v2" if preset == "v2" else f"v3 {manifest}"
  strings = process.nanoMetadata.strings
  have = strings.smartPixelsRefit.value().split(";") if hasattr(strings, "smartPixelsRefit") else []
  strings.smartPixelsRefit = cms.string(";".join(sorted(set(have + [tag]))))


def addSmartPixelsTrackProducerVariants(process, variants=None, correctionSet=DEFAULT_CORRECTION_SET,
                                        seedlessRefitConfig=None):
  """Instantiate the prompt and extended SmartPixels track producers for each variant; returns (process, moduleNames) and leaves scheduling to the caller."""
  if variants is None:
    variants = _allVariants()
  variants = _normalizeVariants(variants)

  seedlessRefitResolved = _resolveSeedlessRefitConfig(seedlessRefitConfig)

  process.load('L1Trigger.Phase3SmartPixels.l1tSmartPixelsTrackProducer_cfi')
  modules = []
  for mode, activeSP in variants:
    prompt, extended = smartPixelsVariantLabels(mode, activeSP)

    if mode in SEEDLESSREFIT_PRESETS and seedlessRefitResolved["angleSource"] == "payload" and not seedlessRefitResolved["pixelavAngleSet"]:
      raise ValueError(
          "seedlessRefit variant requested but seedlessRefitConfig['pixelavAngleSet'] is empty; "
          "the PixelAV angle-response payload is REQUIRED (see doc/PixelAVAngleResponseSpec.md; "
          "validatePixelAVAngleSet.py --write-example emits a structural stand-in for testing)")

    modules.append(prompt)
    modules.append(extended)

    setattr(process, prompt, process.l1tSmartPixelsTrackProducer.clone())
    setattr(process, extended, process.l1tSmartPixelsTrackProducerExtended.clone())
    for label in (prompt, extended):
      module = getattr(process, label)
      module.smartPixelsEmulatorMode = cms.string("seedlessRefit" if mode in SEEDLESSREFIT_PRESETS else mode)
      if mode in ACTIVE_LAYER_MODES:
        module.smartPixelsActiveLayers = activeSP
        module.smartPixelsCorrectionSet = cms.FileInPath(correctionSet)
      if mode in SEEDLESSREFIT_PRESETS:
        _applySeedlessRefitConfig(module, seedlessRefitResolved, SEEDLESSREFIT_PRESETS[mode])
        _markSeedlessRefitVersion(process, SEEDLESSREFIT_PRESETS[mode], seedlessRefitResolved["v3"]["payloadManifest"])
        ensureSmartPixelsRecHits(process, seedlessRefitResolved["pixelavAngleSet"],
                                 seedlessRefitResolved["smarthitFakeSet"],
                                 angleSource=seedlessRefitResolved["angleSource"],
                                 discScope=seedlessRefitResolved["discScope"])

  return process, modules


QUANT_SCENARIOS = {"notruncfloat": "implemented_now", "truncfloat": "network_float", "trunc4744": "up_y_7b",
                   "trunc4444": "alloc_4444"}
QUANT_TRUNC_SCENARIOS = ("truncfloat", "trunc4744", "trunc4444")
# truncfloat with a lower on-sensor cap of clusters per 2.4 mm sub-area (the emulator's truncfloatCaps); the order
# here is the order of their sets and chains
QUANT_CAP_SCENARIOS = {"onetruncfloat": 1, "twotruncfloat": 2}
QUANT_QUANTIZED_SCENARIOS = ("trunc4744", "trunc4444")
QUANT_PAYLOAD_MANIFEST = "L1Trigger/Phase3SmartPixels/data/smartpixels_outputs/v2/manifest.json"
QUANT_EMULATOR_LABEL = "spixSmartPixelsOutputs"
QUANT_VARIANT_KEYS = ("smartPixelsRecHitInputTag", "smartPixelsRecHitTruthInputTag",
                      "seedlessRefitV3.quantScenario", "seedlessRefitV3.quantPayloadManifest",
                      "seedlessRefitV3.rangeGroupInputTag")


def quantScenarioSuffix(scenario):
  """The label and table suffix of a quantization scenario other than notruncfloat, e.g. 'Trunc4744'."""
  if scenario not in QUANT_TRUNC_SCENARIOS + tuple(QUANT_CAP_SCENARIOS):
    raise ValueError(f"unknown quantization scenario {scenario!r} (notruncfloat has no suffix); valid: "
                     f"{QUANT_TRUNC_SCENARIOS + tuple(QUANT_CAP_SCENARIOS)}")
  return scenario[:1].upper() + scenario[1:]


def ensureSmartPixelsOutputs(process, testOutputs=False):
  """The SmartPixels output emulator (one instance for every detector scenario), reading spixSmartPixelsRecHits,
  which must have angleSource 'emu'; idempotent. testOutputs switches its TEST-ONLY tables on; a later call without
  it (another consumer of the emulator) leaves them on."""
  if not hasattr(process, "spixSmartPixelsRecHits"):
    raise RuntimeError("the quantization scenarios need spixSmartPixelsRecHits (a seedless refit variant)")
  source = process.spixSmartPixelsRecHits.angleSource.value()
  if source != "emu":
    raise ValueError(f"the quantization scenarios need angleSource 'emu', not {source!r}")
  if not hasattr(process, QUANT_EMULATOR_LABEL):
    from L1Trigger.Phase3SmartPixels.spixSmartPixelsOutputs_cfi import spixSmartPixelsOutputs
    setattr(process, QUANT_EMULATOR_LABEL, spixSmartPixelsOutputs.clone(
        smartPixelsRecHits=cms.InputTag("spixSmartPixelsRecHits"),
        smartPixelsRecHitTruth=cms.InputTag("spixSmartPixelsRecHits"),
        payloadManifest=cms.string(QUANT_PAYLOAD_MANIFEST),
        scenarios=cms.vstring(*QUANT_TRUNC_SCENARIOS)))
    process.spixSmartPixelsOutputsTask = cms.Task(getattr(process, QUANT_EMULATOR_LABEL))
    if hasattr(process, "l1tPh2NanoTask"):
      process.l1tPh2NanoTask.add(process.spixSmartPixelsOutputsTask)
  emulator = getattr(process, QUANT_EMULATOR_LABEL)
  if testOutputs:
    emulator.testOutputs = True
  return emulator


def _copyParameters(dst, src):
  import copy
  for name in src.parameterNames_():
    setattr(dst, name, copy.deepcopy(getattr(src, name)))


def deriveQuantVariantProducer(process, canonicalLabel, scenario):
  """The refit producer of a trunc quantization scenario: the canonical producer's CURRENT configuration with the
  declared keys (QUANT_VARIANT_KEYS) overridden; on every call it is derived again, so a later setting of the
  canonical producer reaches it. Returns its label (<canonical label><Suffix>)."""
  canonical = getattr(process, canonicalLabel)
  if canonical.smartPixelsEmulatorMode.value() != "seedlessRefit" or canonical.seedlessRefitPreset.value() != "v3":
    raise ValueError(f"{canonicalLabel}: the quantization scenarios need the seedless refit v3")
  if canonical.seedlessRefitV3.quantScenario.value():
    raise ValueError(f"{canonicalLabel} is itself a quantization-scenario producer")
  label = canonicalLabel + quantScenarioSuffix(scenario)
  if not hasattr(process, label):
    setattr(process, label, canonical.clone())
  variant = getattr(process, label)
  _copyParameters(variant, canonical)
  variant.smartPixelsRecHitInputTag = cms.InputTag(QUANT_EMULATOR_LABEL, scenario)
  variant.smartPixelsRecHitTruthInputTag = cms.InputTag(canonical.smartPixelsRecHitInputTag.getModuleLabel())
  v3 = variant.seedlessRefitV3
  v3.quantScenario = cms.string(scenario)
  v3.quantPayloadManifest = cms.string(QUANT_PAYLOAD_MANIFEST)
  v3.rangeGroupInputTag = cms.InputTag(QUANT_EMULATOR_LABEL, "rangeGroup")
  return label


def quantVariantDifferences(process, canonicalLabel, variantLabel):
  """The parameters (dotted names) in which a variant producer differs from its canonical producer."""
  def flat(pset, prefix=""):
    out = {}
    for name in pset.parameterNames_():
      p = getattr(pset, name)
      if isinstance(p, cms.PSet):
        out.update(flat(p, prefix + name + "."))
      else:
        out[prefix + name] = p.dumpPython()
    return out
  a, b = flat(getattr(process, canonicalLabel)), flat(getattr(process, variantLabel))
  return sorted(k for k in set(a) | set(b) if a.get(k) != b.get(k))


# Own-labelled cluster and rec hit chain, clustered from the same digis the refit reads so that the cluster to truth chain is consistent.
SPIX_PIXEL_DIGI_TAG = cms.InputTag("simSiPixelDigis", "Pixel")




def ensureSmartPixelsRecHits(process, angleSet, noiseSet="", digiTag=SPIX_PIXEL_DIGI_TAG, angleSource="payload",
                             discScope="sp"):
  """Create spixSmartPixelsRecHits (cluster -> rec hit -> angle) if absent; idempotent."""
  if angleSource not in SEEDLESSREFIT_ANGLESOURCE_CHOICES:
    raise ValueError(f"angleSource={angleSource!r} invalid; must be one of {SEEDLESSREFIT_ANGLESOURCE_CHOICES}")
  if discScope not in DISCSCOPE_CHOICES:
    raise ValueError(f"discScope={discScope!r} invalid; must be one of {DISCSCOPE_CHOICES}")
  ensurePixelRecHitChain(process, digiTag)
  if hasattr(process, "spixSmartPixelsRecHits"):
    for name, want in (("angleSource", angleSource), ("discScope", discScope)):
      have = getattr(process.spixSmartPixelsRecHits, name).value()
      if have != want:
        raise ValueError(
            f"spixSmartPixelsRecHits already exists with {name}={have!r}; refusing to reuse it for {want!r}")
  else:
    from L1Trigger.Phase3SmartPixels.smartPixelsRecHits_cfi import smartPixelsRecHits
    process.spixSmartPixelsRecHits = smartPixelsRecHits.clone(
        pixelRecHits=cms.InputTag("spixPixelRecHits"),
        pixelDigiSimLink=digiTag,
        pixelDigis=digiTag)
    configureSmartPixelsRecHits(process, angleSet, noiseSet, angleSource=angleSource, discScope=discScope)
    process.spixSmartPixelsRecHitTask = cms.Task(process.spixSmartPixelsRecHits)
    if hasattr(process, "spixPixelRecHitTask"):
      process.spixSmartPixelsRecHitTask.add(process.spixPixelRecHitTask)
  # the cluster nano table runs unscheduled from l1tPh2NanoTask, so the chain must be in that task too
  if hasattr(process, "l1tPh2NanoTask"):
    process.l1tPh2NanoTask.add(process.spixSmartPixelsRecHitTask)
  return process


def configureSmartPixelsRecHits(process, angleSet, noiseSet="", angleSource="payload", discScope="sp"):
  """(Re)set the angle source and disc scope of spixSmartPixelsRecHits, and the disc scope of
  the cluster nano table that must describe the same rec hits."""
  module = process.spixSmartPixelsRecHits
  module.angleSet = cms.string(angleSet)
  module.noiseSet = cms.string(noiseSet)
  module.angleSource = cms.string(angleSource)
  module.discScope = cms.string(discScope)
  for name, value in SPIX_EMU_ANGLE_SOURCE.items():
    emu = angleSource == "emu"
    setattr(module, name, cms.vstring(*(value if emu else [])) if isinstance(value, list)
            else cms.string(value if emu else ""))
  if hasattr(process, "l1tPh3SmartPixelsClusterTable"):
    process.l1tPh3SmartPixelsClusterTable.discScope = cms.string(discScope)
  return process


def ensurePixelRecHitChain(process, digiTag=SPIX_PIXEL_DIGI_TAG):
  """Create spixPixelClusters -> spixPixelRecHits if absent; idempotent."""
  if not hasattr(process, "spixPixelClusters"):
    from RecoLocalTracker.SiPixelClusterizer.SiPixelClusterizer_cfi import siPixelClusters
    process.spixPixelClusters = siPixelClusters.clone(src=digiTag)
  if not hasattr(process, "spixPixelRecHits"):
    process.load("RecoLocalTracker.SiPixelRecHits.PixelCPEGeneric_cfi")
    from RecoLocalTracker.SiPixelRecHits.SiPixelRecHits_cfi import siPixelRecHits
    process.spixPixelRecHits = siPixelRecHits.clone(src="spixPixelClusters", CPE="PixelCPEGeneric")
  if not hasattr(process, "spixPixelRecHitTask"):
    process.spixPixelRecHitTask = cms.Task(process.spixPixelClusters, process.spixPixelRecHits)
  return process


TRUTH_ASSOCIATOR_LABELS = ("TTClusterAssociatorFromPixelDigis",
                           "TTStubAssociatorFromPixelDigis",
                           "TTTrackAssociatorFromPixelDigis",
                           "TTTrackAssociatorFromPixelDigisExtended")


def useTruthAssociationFromFile(process, associatorLabels=TRUTH_ASSOCIATOR_LABELS):
  """Remove the in-process truth associators so that the association maps are read from the input file."""
  for label in associatorLabels:
    if not hasattr(process, label):
      continue
    module = getattr(process, label)
    for container in (list(process.tasks.values()) + list(process.sequences.values())
                      + list(process.paths.values()) + list(process.endpaths.values())):
      try:
        container.remove(module)
      except Exception:
        pass
    delattr(process, label)
    print(f"SmartPixels: removed in-process associator '{label}' (maps read from input file)")
  return process


# Track-input modes. reemulateL1TrackFinding: re-run the L1 track trigger chain from the stored digis.
# useStoredTracks: read the tracks and association maps from the input file.
# rebuildTracksFromStubs: rebuild the tracks from the stored stubs and re-run only the track associator.
TRACKINPUTMODE_CHOICES = ("reemulateL1TrackFinding", "useStoredTracks", "rebuildTracksFromStubs")
_TRACKINPUTMODE_RETIRED = {
    "inJob": "reemulateL1TrackFinding",
    "redigitizePVignorePU": "reemulateL1TrackFinding",
    "fromFile": "useStoredTracks",
    "fromFileStubs": "rebuildTracksFromStubs",
}


def _resolveTrackInputMode(trackInputMode):
  """Validate trackInputMode, naming the replacement for retired spellings."""
  if trackInputMode in _TRACKINPUTMODE_RETIRED:
    raise ValueError(
        f"trackInputMode={trackInputMode!r} is a RETIRED pre-rename spelling; "
        f"use {_TRACKINPUTMODE_RETIRED[trackInputMode]!r}. The truthSource= "
        "keyword is also gone; pass trackInputMode=. See "
        "L1Trigger/Phase3SmartPixels/doc/ConfigProvenance.md.")
  if trackInputMode not in TRACKINPUTMODE_CHOICES:
    raise ValueError(
        f"trackInputMode must be one of {TRACKINPUTMODE_CHOICES}, "
        f"got '{trackInputMode}'")
  return trackInputMode


# Helix-parameter count of the prompt tracklet fit; 5 gives the prompt tracks a fitted d0 and a 5x5 covariance.
PROMPT_HNPAR_CHOICES = (4, 5)


def attachStubRebuildChain(process, extendedTracks=True, promptHnpar=5):
  """Rebuild the L1 tracks and their truth association from the input file's stubs (DTC -> tracklet -> track associator); returns (process, moduleNames)."""
  if promptHnpar not in PROMPT_HNPAR_CHOICES:
    raise ValueError(f"promptHnpar must be one of {PROMPT_HNPAR_CHOICES}, got {promptHnpar!r}")
  if hasattr(process, "l1tSmartPixelsStubRebuildTask"):
    attached = process.l1tSmartPixelsStubRebuildTask.moduleNames()
    if (process.l1tTTTracksFromTrackletEmulation.Hnpar.value() != promptHnpar
        or ("l1tTTTracksFromExtendedTrackletEmulation" in attached) != extendedTracks):
      raise RuntimeError("attachStubRebuildChain: the chain is already attached with different settings")
    return process, sorted(attached)

  process.load('L1Trigger.TrackTrigger.TrackTrigger_cff')
  process.load('L1Trigger.TrackerDTC.DTC_cff')
  process.load('L1Trigger.TrackFindingTracklet.l1tTTTracksFromTrackletEmulation_cfi')
  process.load('L1Trigger.TrackFindingTracklet.ProducerHPH_cff')
  process.load('SimTracker.TrackTriggerAssociation.TTTrackAssociation_cfi')

  process.l1tTTTracksFromTrackletEmulation.Hnpar = cms.uint32(promptHnpar)

  process.TTTrackAssociatorFromPixelDigis.TTTracks = cms.VInputTag(
      cms.InputTag("l1tTTTracksFromTrackletEmulation", "Level1TTTracks"))

  chainModules = ["ProducerDTC",
                  "l1tTTTracksFromTrackletEmulation",
                  "TTTrackAssociatorFromPixelDigis"]

  if extendedTracks:
    process.TTTrackAssociatorFromPixelDigisExtended = \
        process.TTTrackAssociatorFromPixelDigis.clone(
            TTTracks=cms.VInputTag(
                cms.InputTag("l1tTTTracksFromExtendedTrackletEmulation", "Level1TTTracks")))
    chainModules += ["l1tTTTracksFromExtendedTrackletEmulation",
                     "TTTrackAssociatorFromPixelDigisExtended"]

  process.l1tSmartPixelsStubRebuildTask = cms.Task(
      *[getattr(process, m) for m in chainModules])
  for _, path in process.paths_().items():
    path.associate(process.l1tSmartPixelsStubRebuildTask)
  for _, epath in process.endpaths_().items():
    epath.associate(process.l1tSmartPixelsStubRebuildTask)
  print(f"SmartPixels rebuildTracksFromStubs: prompt tracklet Hnpar={promptHnpar} "
        + ("(5-par PRIME target: real d0 + 5x5 cov -> usable prompt seedlessRefit start)"
           if promptHnpar == 5
           else "(4-par: d0 pinned 0 -> prompt seedlessRefit weak-d0-prior fallback)"))
  return process, chainModules


def _applyTrackInputMode(process, trackInputMode, variants, extendedTracks=True, promptHnpar=5,
                         allowSignalOnlyRedigitization=False):
  trackInputMode = _resolveTrackInputMode(trackInputMode)
  if trackInputMode == "reemulateL1TrackFinding":
    # a scheduled digitisation step would remake the digis from signal-only sim hits and lose the pileup
    if hasattr(process, "digitisation_step") and not allowSignalOnlyRedigitization:
      raise RuntimeError(
          "trackInputMode='reemulateL1TrackFinding' with a scheduled digitisation "
          "step: re-digitization from signal-only g4SimHits DESTROYS pileup and its "
          "truth. Drop the DIGI step (the input's stored digis are used directly), "
          "or pass allowSignalOnlyRedigitization=True if a signal-only sample is "
          "really intended.")
    print("SmartPixels reemulateL1TrackFinding: L1TrackTrigger re-runs on the "
          "input's STORED digis (pileup retained); the input must carry the "
          "tracker digi+simlink tier (e.g. simSiPixelDigis Pixel/Tracker).")
  truthModes = [mode for mode, _ in variants if mode in TRUTH_REQUIRED_MODES]
  if truthModes:
    print(f"SmartPixels: modes {truthModes} REQUIRE the TP/truth association "
          f"(trackInputMode={trackInputMode}); without it tracks pass through unmodified.")
  removed = []
  attached = []
  if trackInputMode == "useStoredTracks":
    process = useTruthAssociationFromFile(process)
    removed = list(TRUTH_ASSOCIATOR_LABELS)
  elif trackInputMode == "rebuildTracksFromStubs":
    process = useTruthAssociationFromFile(
        process, associatorLabels=("TTClusterAssociatorFromPixelDigis",
                                   "TTStubAssociatorFromPixelDigis"))
    process, attached = attachStubRebuildChain(process, extendedTracks=extendedTracks,
                                                 promptHnpar=promptHnpar)
    removed = ["TTClusterAssociatorFromPixelDigis", "TTStubAssociatorFromPixelDigis"]
  if trackInputMode == "reemulateL1TrackFinding":
    chainDesc = "none (in-process associators run unscheduled)"
  else:
    chainDesc = attached or "none"
  ext = extendedTracks if trackInputMode == "rebuildTracksFromStubs" else "n/a"
  print(f"SmartPixels trackInputMode={trackInputMode}: chain attached={chainDesc}; "
        f"removed in-process modules={removed or 'none'}; extendedTracks={ext}")
  return process


def _scheduleVariantModules(process, modules, taskName):
  task = cms.Task(*[getattr(process, label) for label in modules])
  setattr(process, taskName, task)
  for _, path in process.paths_().items():
    path.associate(task)
    if hasattr(process, "spixSmartPixelsRecHitTask"):
      path.associate(process.spixSmartPixelsRecHitTask)
    elif hasattr(process, "spixPixelRecHitTask"):
      path.associate(process.spixPixelRecHitTask)
  return process


TRACKLET_TRACK_LABELS = ("l1tTTTracksFromTrackletEmulation", "l1tTTTracksFromExtendedTrackletEmulation")
TRACKLET_ASSOCIATOR_LABELS = ("TTTrackAssociatorFromPixelDigis", "TTTrackAssociatorFromPixelDigisExtended")
INJECTOR_PROTECTED_TYPES = ("L1SmartPixelsTrackProducer", "L1SmartPixelsBRGBLTrackProducer",
                            "TTTrackAssociator_Phase2TrackerDigi_", "L1FPGATrackProducer")


def _isNanoTable(label, module):
  return module.type_().endswith("TableProducer") or label.endswith("Table")


def removeModules(process, labels):
  """Delete modules, each out of the named tasks that hold it directly first: deleting a module that a nested task
  holds would replace that task, where it is nested, by an anonymous copy. Returns {label: (module, [task labels])}."""
  removed = {}
  for label in labels:
    if not hasattr(process, label):
      continue
    module = getattr(process, label)
    holders = [name for name, task in process.tasks_().items() if module in task._collection]
    for name in holders:
      getattr(process, name).remove(module)
    removed[label] = (module, holders)
    delattr(process, label)
  return removed


def _mapInputTags(pset, mapping, prefix=""):
  """Rewrite, in place and recursively (PSet/VPSet/VInputTag), every InputTag whose
  module label is a key of `mapping`; return [(parameter path, old, new)]."""
  changed = []

  def _mapped(tag):
    new = mapping.get(tag.getModuleLabel())
    if new is None:
      return None
    return cms.InputTag(new, tag.getProductInstanceLabel(), tag.getProcessName())

  for name in pset.parameterNames_():
    param = getattr(pset, name)
    if isinstance(param, cms.InputTag):
      new = _mapped(param)
      if new is not None:
        changed.append((prefix + name, param.configValue(), new.configValue()))
        setattr(pset, name, new)
    elif isinstance(param, cms.VInputTag):
      tags = [t if isinstance(t, cms.InputTag) else cms.InputTag(str(t)) for t in param]
      news = [_mapped(t) for t in tags]
      if any(n is not None for n in news):
        for i, (t, n) in enumerate(zip(tags, news)):
          if n is not None:
            changed.append((f"{prefix}{name}[{i}]", t.configValue(), n.configValue()))
        setattr(pset, name, cms.VInputTag(*[n if n is not None else t for t, n in zip(tags, news)]))
    elif isinstance(param, cms.PSet):
      changed += _mapInputTags(param, mapping, f"{prefix}{name}.")
    elif isinstance(param, cms.VPSet):
      for i, sub in enumerate(param):
        changed += _mapInputTags(sub, mapping, f"{prefix}{name}[{i}].")
  return changed


class _LabelCollector:
  """A mapping for _mapInputTags that rewrites nothing and records every module label it is asked for."""

  def __init__(self):
    self.labels = set()

  def get(self, label):
    self.labels.add(label)


def inputLabels(pset):
  """The module labels of every InputTag of a module or PSet, recursively."""
  collector = _LabelCollector()
  _mapInputTags(pset, collector)
  return collector.labels


def downstreamProducers(process, sources, skipTypes=()):
  """The EDProducers that read the sources through any InputTag, directly or through each other; nano tables and the
  producers of skipTypes are neither returned nor followed."""
  readers = {}
  for label, module in process.producers_().items():
    if module.type_() in skipTypes or _isNanoTable(label, module):
      continue
    for src in inputLabels(module):
      readers.setdefault(src, set()).add(label)
  found, frontier = set(), set(sources)
  while frontier:
    frontier = set().union(*(readers.get(label, set()) for label in frontier)) - found
    found |= frontier
  return found


SMARTPIXELS_ASSOCIATOR_TASK = "smartPixelsTrackAssociatorTask"


def smartPixelsTrackAssociatorLabel(trackLabel, extended=False):
  return f"TTTrackAssociatorFromPixelDigis{'Extended' if extended else ''}W{trackLabel}"


def smartPixelsTrackAssociator(process, trackLabel, extended=False):
  """TTTrackAssociator for a SmartPixels track collection (idempotent); returns its label. Every such associator is
  in one task, so that removeModules removes one without leaving an empty task."""
  label = smartPixelsTrackAssociatorLabel(trackLabel, extended)
  if not hasattr(process, SMARTPIXELS_ASSOCIATOR_TASK):
    setattr(process, SMARTPIXELS_ASSOCIATOR_TASK, cms.Task())
  task = getattr(process, SMARTPIXELS_ASSOCIATOR_TASK)
  if not hasattr(process, label):
    from SimTracker.TrackTriggerAssociation.TTTrackAssociation_cfi import TTTrackAssociatorFromPixelDigis
    setattr(process, label, TTTrackAssociatorFromPixelDigis.clone(
        TTTracks=cms.VInputTag(cms.InputTag(trackLabel, "Level1TTTracks"))))
    task.add(getattr(process, label))
  for _, path in list(process.paths_().items()) + list(process.endpaths_().items()):
    path.associate(task)
  return label


class _AssociatorMap:
  """InputTag mapping tracklet associator -> associator of the injected collection,
  created only when a rewired consumer actually reads it."""
  def __init__(self, process, trackMap):
    self.process, self.trackMap = process, trackMap

  def get(self, label):
    if label not in TRACKLET_ASSOCIATOR_LABELS:
      return None
    extended = label == TRACKLET_ASSOCIATOR_LABELS[1]
    tracks = self.trackMap.get(TRACKLET_TRACK_LABELS[extended])
    return None if tracks is None else smartPixelsTrackAssociator(self.process, tracks, extended)


def injectSmartPixelsTrackProducer(process,
                                   smartPixelsEmulatorMode="passthrough",
                                   addAssociation=True,
                                   l1tSmartPixelsTrackProducerLabel="l1tSmartPixelsTrackProducer",
                                   l1tSmartPixelsTrackProducerExtendedLabel="l1tSmartPixelsTrackProducerExtended",
                                   skipModuleTypes=None,
                                   skipModuleLabels=(),
                                   printProcessInfo=False):
  """Rewrite every InputTag of a non-table producer that reads the standard tracklet tracks, or their truth association, to the given SmartPixels collections; an extended label None leaves the extended tracklet tracks to their consumers."""
  protected = set(INJECTOR_PROTECTED_TYPES) | set(skipModuleTypes or ())

  def print_helper(item):
    if hasattr(item, "items"):
      for key, value in item.items():
        print("\t>>", key, "== ", value)
    else:
      print("\t==", item)

  if printProcessInfo:
    print("====Process Info====")
    for section in ["source_", "schedule_", "sequences_", "paths_", "endpaths_",
                    "producers_", "filters_", "analyzers_"]:
      print(section, "\n")
      print_helper(getattr(process, section)())

  trackMap = {ot: sp for ot, sp in zip(TRACKLET_TRACK_LABELS,
                                       (l1tSmartPixelsTrackProducerLabel, l1tSmartPixelsTrackProducerExtendedLabel))
              if sp is not None}
  nRewired, modules = 0, set()
  for modname, module in list(process.producers_().items()) + list(process.filters_().items()):
    if module.type_() in protected or modname in skipModuleLabels or _isNanoTable(modname, module):
      continue
    changed = _mapInputTags(module, trackMap)
    if not changed:
      continue
    changed += _mapInputTags(module, _AssociatorMap(process, trackMap))
    modules.add(modname)
    nRewired += len(changed)
    for param, old, new in changed:
      print(f"SmartPixels injector: {modname} ({module.type_()}) {param}: {old} -> {new}")
  print(f"SmartPixels injector: rewired {nRewired} InputTag(s) in {len(modules)} module(s); "
        "nano tables untouched")

  if addAssociation:
    process.load('L1Trigger.Phase3SmartPixels.l1tSmartPixelsTrackProducer_cfi')
    process.l1tSmartPixelsTrackProducer.smartPixelsEmulatorMode = cms.string(smartPixelsEmulatorMode)
    process.l1tSmartPixelsTrackProducerExtended.smartPixelsEmulatorMode = cms.string(smartPixelsEmulatorMode)
    process.l1tSmartPixelsTrackProducerTask = cms.Task(process.l1tSmartPixelsTrackProducer, process.l1tSmartPixelsTrackProducerExtended)

    print("Associating L1SmartPixelsTrackProducer into the process")
    for pathname, cmspath in process.paths_().items():
      cmspath.associate(process.l1tSmartPixelsTrackProducerTask)

  return process


P2GT_MENU = "step1_2024"


def attachL1EmulationOnDemand(process, gtMenu=P2GT_MENU):
  """Make the standard Phase-2 L1 emulation and the P2GT emulator available on demand by associating their tasks with every path; idempotent."""
  if not hasattr(process, "SimL1EmulatorTask"):
    process.load("Configuration.StandardSequences.SimL1Emulator_cff")
  # the calo emulators read the HCAL TP transcoder, which a DIGI step would otherwise provide
  if not hasattr(process, "CaloTPGTranscoder"):
    process.load("SimCalorimetry.HcalTrigPrimProducers.hcaltpdigi_cff")
  if not hasattr(process, "l1tGTProducer"):
    import importlib
    process.load("Configuration.StandardSequences.SimPhase2L1GlobalTriggerEmulator_cff")
    menuPaths = []
    for pathFile in importlib.import_module(f"L1Trigger.Configuration.Phase2GTMenus.{gtMenu}").menu:
      process.load(pathFile)
      module = importlib.import_module(pathFile)
      menuPaths += [name for name in dir(module) if isinstance(getattr(module, name), cms.Path)]
    if process.schedule is not None:
      process.schedule.extend([getattr(process, name) for name in sorted(menuPaths)])
  process.l1tP2GTEmulationTask = cms.Task(process.l1tGTProducer, process.l1tGTAlgoBlockProducer)
  for _, path in list(process.paths_().items()) + list(process.endpaths_().items()):
    path.associate(process.SimL1EmulatorTask, process.l1tP2GTEmulationTask)
  return process


CANONICAL_SMARTPIXELS_TRACK_TABLES = ("L1TSmartPixelsTrack", "L1TSmartPixelsExtTrack")


def smartPixelsCoexist(process, variants=None, correctionSet=DEFAULT_CORRECTION_SET, addNanoTables=True,
                       trackInputMode="reemulateL1TrackFinding", seedlessRefitConfig=None,
                       extendedTracks=True, promptHnpar=5,
                       allowSignalOnlyRedigitization=False):
  """Add SmartPixels track collections alongside the standard tracks, with one pair of suffixed L1Nano track tables per variant; nothing downstream is rewired.

  cmsDriver: --customise L1Trigger/Phase3SmartPixels/customizeSmartPixels_cff.smartPixelsCoexist
  """
  trackInputMode = _resolveTrackInputMode(trackInputMode)
  canonical = sorted(label for label, module in process.producers_().items()
                     if isinstance(getattr(module, "name", None), cms.string)
                     and module.name.value() in CANONICAL_SMARTPIXELS_TRACK_TABLES)
  if canonical:
    raise RuntimeError(
        f"smartPixelsCoexist: this job already defines the canonical SmartPixels track tables "
        f"({', '.join(canonical)}), i.e. it uses the @SPTrk nano flavour. Coexist writes "
        "only suffixed variant tables; use the base flavor (e.g. NANO:@L1PFTrkNanowithGen, "
        "plus addPh3L1SmartPixelsClusters for the cluster tables), or smartPixelsCoopt for "
        "the canonical L1TSmartPixelsTrack.")
  if variants is None:
    variants = [("passthrough", None)]
  variants = _normalizeVariants(variants)

  process, modules = addSmartPixelsTrackProducerVariants(process, variants, correctionSet,
                                                         seedlessRefitConfig=seedlessRefitConfig)
  process = _scheduleVariantModules(process, modules, "l1tSmartPixelsCoexistTask")
  process = _applyTrackInputMode(process, trackInputMode, variants, extendedTracks=extendedTracks,
                                 promptHnpar=promptHnpar,
                                 allowSignalOnlyRedigitization=allowSignalOnlyRedigitization)
  process = attachL1EmulationOnDemand(process)

  if addNanoTables:
    from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNano_cff import (
        addPh3L1SmartPixelsTracks, addPh3L1SmartPixelsRefitTables,
        addPh3L1SmartPixelsStubTables, useSmartPixelsNanoCompression)
    useSmartPixelsNanoCompression(process)
    for mode, activeSP in variants:
      prompt, extended = smartPixelsVariantLabels(mode, activeSP)
      suffix = smartPixelsVariantSuffix(mode, activeSP)
      addPh3L1SmartPixelsTracks(process, srcLabel=prompt, srcExtendedLabel=extended, tableSuffix=suffix)
      if mode in SEEDLESSREFIT_PRESETS:
        addPh3L1SmartPixelsRefitTables(process, srcLabel=prompt, srcExtendedLabel=extended, tableSuffix=suffix)
    addPh3L1SmartPixelsStubTables(process, doExtended=extendedTracks)
    from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNanoFlavours_cff import addCoexistNanoTables
    addCoexistNanoTables(process, variants, trackInputMode, seedlessRefitConfig)
  return process


def smartPixelsCoopt(process, variant=("passthrough", None),
                     correctionSet=DEFAULT_CORRECTION_SET, addNanoTables=True,
                     skipModuleTypes=None,
                     trackInputMode="reemulateL1TrackFinding", seedlessRefitConfig=None,
                     extendedTracks=True, promptHnpar=5,
                     allowSignalOnlyRedigitization=False):
  """One SmartPixels track variant replaces the tracklet tracks for the whole standard L1 emulation.

  cmsDriver: --customise_commands 'from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import smartPixelsCoopt; process = smartPixelsCoopt(process, variant=("seedlessRefit", "1111"), trackInputMode="rebuildTracksFromStubs")'
  """
  trackInputMode = _resolveTrackInputMode(trackInputMode)
  (mode, activeSP), = _normalizeVariants([variant])
  process, modules = addSmartPixelsTrackProducerVariants(process, [(mode, activeSP)], correctionSet,
                                                         seedlessRefitConfig=seedlessRefitConfig)
  process = _scheduleVariantModules(process, modules, "l1tSmartPixelsCooptTask")
  process = _applyTrackInputMode(process, trackInputMode, [(mode, activeSP)], extendedTracks=extendedTracks,
                                 promptHnpar=promptHnpar,
                                 allowSignalOnlyRedigitization=allowSignalOnlyRedigitization)
  process = attachL1EmulationOnDemand(process)

  prompt, extended = smartPixelsVariantLabels(mode, activeSP)
  process = injectSmartPixelsTrackProducer(process,
                                           addAssociation=False,
                                           l1tSmartPixelsTrackProducerLabel=prompt,
                                           l1tSmartPixelsTrackProducerExtendedLabel=extended,
                                           skipModuleTypes=skipModuleTypes)

  if addNanoTables:
    from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNanoFlavours_cff import addCooptNanoTables
    addCooptNanoTables(process, (mode, activeSP))
  return process


def injectSmartPixelsTrackProducer_passthrough(process):
  return injectSmartPixelsTrackProducer(process, smartPixelsEmulatorMode="passthrough")

def injectSmartPixelsTrackProducer_passthroughFloat(process):
  return injectSmartPixelsTrackProducer(process, smartPixelsEmulatorMode="passthroughFloat")

def injectSmartPixelsTrackProducer_passthroughHW(process):
  return injectSmartPixelsTrackProducer(process, smartPixelsEmulatorMode="passthroughHW")

def injectSmartPixelsTrackProducer_trackingParticleTruth(process):
  return injectSmartPixelsTrackProducer(process, smartPixelsEmulatorMode="trackingParticleTruth")

def injectSmartPixelsTrackProducer_correctionlibRegression(process):
  return injectSmartPixelsTrackProducer(process, smartPixelsEmulatorMode="correctionlibRegression")

def referenceSmartPixelsTrackProducer(process):
  return injectSmartPixelsTrackProducer(process, addAssociation=False)
