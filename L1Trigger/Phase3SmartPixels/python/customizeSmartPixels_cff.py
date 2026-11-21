import FWCore.ParameterSet.Config as cms

# ---------------------------------------------------------------------------
# Phase-3 SmartPixels customisations
#
# Variant model: a SmartPixels track variant is (mode, activeSP), where mode is
# an emulator mode of L1SmartPixelsTrackProducer and activeSP (for the modes
# that use it) is the 4-bit pixel-layer configuration, e.g. "1100".
# Collection labels encode the variant: activeSP maps 1->A(ctive), 0->I(nactive),
# e.g. mode="correctionlibRegression", activeSP="1100" ->
#   l1tSmartPixelsTrackProducerWcorrectionlibRegressionAAII
# Future modes (e.g. a genuinely fitted L1SmartPixelsTracks collection) only
# need to be appended to the mode lists below; nothing structural assumes
# "regression"/"correctionlib".
#
# Two workflow entry points; both make the standard L1 emulation available on
# demand (attachL1EmulationOnDemand):
#  - smartPixelsCoexist (WF1): standard tracks AND suffixed SmartPixels variant
#    tables in one L1Nano file (multi-variant track studies); L1 objects follow
#    the tracklet tracks.
#  - smartPixelsCoopt (WF2, canonical): the generic injector rewires the L1
#    emulation to ONE variant, written as the unsuffixed L1TSmartPixelsTrack
#    table; compare nano files job-to-job.
# ---------------------------------------------------------------------------

# Modes that produce one collection per producer instance, no activeSP config
PASSTHROUGH_MODES = ["passthrough", "passthroughFloat", "passthroughHW", "trackingParticleTruth"]
# Modes parametrized by the active pixel-layer configuration (need activeSP).
# seedlessRefit reuses the activeSP encoding to select the refit layer set (BPIX
# layers), e.g. "1100" -> suffix AAII selects the two inner barrel layers.
ACTIVE_LAYER_MODES = ["correctionlibRegression", "correctionlibTPToySmear", "seedlessRefit", "seedlessRefitV3"]
# The seedless refit's two presets: one producer mode (seedlessRefit), the vocabulary name selects the preset.
SEEDLESSREFIT_PRESETS = {"seedlessRefit": "v2", "seedlessRefitV3": "v3"}
# Modes for which the TP/truth association is LOAD-BEARING: without it the
# producer silently passes tracks through unmodified (per-track fallback),
# which invalidates any study. Truth availability must be guaranteed.
# seedlessRefit additionally needs the pixel digis + PixelDigiSimLinks
# (reemulateL1TrackFinding, or file-present IT products),
# not just the TTTrack association maps; the requirement is flagged the same way.
TRUTH_REQUIRED_MODES = ["trackingParticleTruth", "correctionlibRegression",
                        "correctionlibTPToySmear", "seedlessRefit", "seedlessRefitV3"]
# Refit "tier model" (see L1Trigger/Phase3SmartPixels/README.md):
#   seedlessRefit = Tier 2 interim refit (real pixel digis + synthesized angles).
#               Active-layer + truth-required; implementation lands in Phase 2.
#   refit     = Tier 3 true system (ingests a real SmartTracklet collection from
#               an L1SmartTracksFinder). RESERVED: accepted by the mode
#               vocabulary but building a variant with it raises NotImplementedError.
RESERVED_MODES = ["refit"]
# The complete accepted mode vocabulary (order = documentation order, not priority).
ALL_MODES = PASSTHROUGH_MODES + ACTIVE_LAYER_MODES + RESERVED_MODES

REGRESSION_CONFIGS = ["0000",
                      "0001", "0010", "0100", "1000",
                      "0011", "0101", "0110", "1001", "1010", "1100",
                      "0111", "1011", "1101", "1110",
                      "1111",
                      ]

# BARREL-ERA: the *_compound_<activeSP> stacks were derived when a mask character
# meant TBPX layer k only. Since character k switches ILk AND IDk, they do not describe
# the disc half of a mask; they are kept as derived, not re-derived.
DEFAULT_CORRECTION_SET = "L1Trigger/Phase3SmartPixels/data/spixel_smear_all_configs_barrel_CalV1_v2p1_compound.json"


# ---------------------------------------------------------------------------
# seedlessRefit (Tier 2) config surface — defined in full now (Phase 0); the
# producer that consumes it lands in Phase 2. Every entry is documented with
# units where relevant. Enum-valued entries are validated against the *_CHOICES
# sets below; unknown keys or out-of-vocabulary values raise loudly at config
# time (ValueError), so the surface is exercised even though nothing runs yet.
# ---------------------------------------------------------------------------
SEEDLESSREFIT_USEANGLES_CHOICES = ("none", "alpha", "alphaBeta")
SEEDLESSREFIT_GAINMODE_CHOICES = ("full", "lut")
SEEDLESSREFIT_LAYERORDER_CHOICES = ("outsideIn", "insideOut")
SEEDLESSREFIT_ANGLESOURCE_CHOICES = ("payload", "emu")
# Disc clusters in the rec hits and the cluster table: none | sp = ID1-ID4 (TFPX
# disks 1-4, the smart-pixel discs) | tfpx = TFPX 1-8 | all = TFPX + TEPX (studies).
DISCSCOPE_CHOICES = ("none", "sp", "tfpx", "all")

# Angle source "emu": the SmartPixels-output emulator (ngtagger-train
# eval_spixel_angles/cluster_cnn, emu_*.py): the tiny CNNs and the A1 class-C residual
# models (ONNX), the rescaled SmartPixels dump (library) and the static resolution
# table (data/README.md). Scalar lists are the CNNs' norm.json "cols", in order
# (emu_export_onnx.py prints them).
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
    # --- search windows (module-local frame, PER-LAYER TBPX L1-L4) ---
    # rphi spread of the beamline-constrained extrapolation GROWS outward
    # (MS-compensation bulge between origin anchor and OT stubs; PSimHit-
    # verified q68 0.04/0.16/0.49/0.90 cm at 2-5 GeV); z shrinks outward.
    # A scalar is accepted and broadcast to all four layers.
    "windowRPhi": (0.05, 0.17, 0.5, 0.9),  # r-phi half-widths [cm]
    "windowZ": (0.45, 0.35, 0.25, 0.2),    # z half-widths [cm]
    # --- search windows on the discs ID1-ID4 (module-local x = r-phi, y = radius) ---
    # ~98% joint containment of the OT track's own cluster at a disc visited first (the
    # widest cone), PU200 TTbar file 2, 20 events (the barrel L4 window holds ~97%).
    "windowDiscRPhi": (0.2, 0.2, 0.2, 0.2),  # r-phi half-widths [cm]
    "windowDiscR": (0.3, 0.3, 0.3, 0.3),     # radial half-widths [cm]
    # --- track emission ---
    "minHits": 1,             # min attached IT hits required to emit a refit track
    # --- fidelity handle: which synthesized angle(s) enter the refit ---
    # alphaBeta (both angles) is the INTENDED PRODUCTION SETTING; none/alpha are ablations.
    "useAngles": "alphaBeta",  # "none" | "alpha" | "alphaBeta"
    # --- FPGA-fidelity / truncation handles (float impl, switchable) ---
    "maxHitsPerWindow": 8,    # combinatorics truncation: max in-window digis kept per layer
    "maxKFUpdates": 8,        # max Kalman updates applied (surface/update cap; 8 = every IT surface)
    "gainMode": "full",       # "full" (exact gain) | "lut" (RESERVED table-driven placeholder)
    # KF numerical guards (spec §6b, FPGA-fidelity handles). Defaults from the PU
    # chi2-tail investigation: physical |H|<~200 and the physical (incl. wrong-hit)
    # chi2-increment ceiling is ~1.9e6, so 1e4/2e6 kill only the non-physical
    # grazing-crossing tail (chi2 up to ~1e10) and leave the physical bulk untouched.
    "jacobianMaxAbs": 1.0e4,  # |H[k][j]| above this (or non-finite) zeroes that Jacobian column
    "chi2UpdateGate": 2.0e6,  # scalar update with r^2/S above this is skipped entirely
    # Grazing-angle clamps (spec §6b). measAngleMaxAbs is LOAD-BEARING (a
    # synthesized measured cotAlpha/cotBeta beyond it invalidates that angle only,
    # removing the measurement-driven chi2 pathology at source); predAngleMaxAbs is
    # secondary hygiene (a predicted crossing angle beyond it invalidates the
    # crossing at the projector). Both default 12.0.
    "measAngleMaxAbs": 12.0,  # |measured cot| above this: the refit does not use that angle
    "predAngleMaxAbs": 12.0,  # |predicted crossing cot| above this invalidates the crossing
    # --- Kalman layer visit order ---
    # The particle traverses L1->L4 outward, but the OT track is an OT-ONLY fit, so
    # the state enters from outside. The projection to a layer therefore carries
    # the unmodelled multiple scattering accumulated between that layer and the
    # innermost OT layer, and that budget grows INWARD. "outsideIn" commits the
    # first update -- the one that collapses the covariance -- on the
    # least-extrapolated projection; "insideOut" instead takes the tightest
    # r-phi window (L1) first. Both arguments are real; this is the knob that
    # lets them be measured against each other.
    "layerOrder": "outsideIn",  # "outsideIn" (L4->L1) | "insideOut" (L1->L4)
    # Multiple-scattering process noise. Without it C never grows and correct-hit
    # pulls follow VISIT ORDER rather than layer identity.
    "applyProcessNoise": True,
    "multScattTerm": 0.00075,   # TMTT KalmanMultiScattTerm convention [rad*GeV]
    # --- Kalman start (the starting COVARIANCE is always the OT track's helixCovMat) ---
    "otNPar": 5,              # 4 | 5: OT track parameters entering the KF
    # --- correctionlib payload paths (empty defaults acceptable for Phase 0) ---
    # RESERVED: "smarthit_true" payload. Tier-2 does NOT consume it (position
    # comes from the real digis, angle from the PixelAV response; smarthit_true only
    # CHARACTERIZES true hits). The key is kept (present + validated) for a future
    # SmartPixels ASIC on-chip readout-inefficiency model (smarthit_true_eff), so
    # wiring is drop-in. Shipped recipes pass no path; if set, the producer warns
    # (SmartPixelsStackAUnused) and loads nothing.
    "smarthitTrueSet": "",    # RESERVED (see note above) -- do not ship a real path
    "smarthitFakeSet": "",    # "smarthit_fake" payload (inclusive noise-angle model)
    "pixelavAngleSet": "",    # PixelAV angle sigma/bias response payload
    # --- where the rec-hit angle comes from ---
    # "payload": PixelAV draw keyed on the TP truth angle (+ smarthitFakeSet for unlinked).
    # "emu": the SmartPixels-output emulator (truth-derived pseudo-truth + the SmartPixels
    # dump response, x1.5 spread), every cluster, discs included. Takes no
    # pixelavAngleSet/smarthitFakeSet; discScope none|sp only.
    "angleSource": "payload",
    # Disc clusters in the rec hits and in L1TSmartPixelsCluster (DISCSCOPE_CHOICES), and
    # the discs the refit visits (none = barrel only; otherwise ID1-ID4).
    # The payload source gives disc clusters no angle; the emu source does.
    "discScope": "sp",
    # --- optional refit-aware TkQuality BDT ---
    "bdtModel": "",           # optional path to the refit TkQuality BDT model (empty = none)
}


# Refit v3 (seedlessRefitV3, doc/RefitV3Design.md): the replay's calibrated arm INN-D with the two-layer hit
# choice. Every calibrated number is in the versioned payload set; the angle use is configuration, so the real
# sensor angles drop in through new payloads (doc/RefitV3Calibration.md). The shared seedlessRefit keys
# (maxKFUpdates, minHits, otNPar, chi2UpdateGate, jacobianMaxAbs, predAngleMaxAbs, measAngleMaxAbs,
# layerOrder) apply to v3 too.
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
    "knownBad": "",             # TEST ONLY: a planted closure known-bad
    "closureDumpFile": "",      # TEST ONLY: per-track JSON lines in double precision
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
  """Merge a user seedlessRefitConfig dict over SEEDLESSREFIT_DEFAULTS with loud validation.

  Returns a NEW dict (defaults never mutated). Unknown keys and out-of-vocabulary
  enum values raise ValueError at config time (Phase 0 requirement: the surface
  is exercised and mistakes fail loudly, not silently). Passing None yields a
  fresh copy of the defaults.
  """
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
      wv = (float(wv),) * 4  # scalar convenience: broadcast to all layers / discs
    wv = tuple(float(x) for x in wv)
    if len(wv) != 4 or any(x <= 0 for x in wv):
      raise ValueError(
          f"seedlessRefitConfig['{wk}'] must be a positive scalar or 4 per-surface "
          f"positive values (TBPX L1-L4 or ID1-ID4), got {resolved[wk]!r}")
    resolved[wk] = wv
  # KF numerical guards + grazing-angle clamps must be positive doubles (spec §6b).
  for gk in ("jacobianMaxAbs", "chi2UpdateGate", "measAngleMaxAbs", "predAngleMaxAbs"):
    gv = resolved[gk]
    if not isinstance(gv, (int, float)) or isinstance(gv, bool) or gv <= 0:
      raise ValueError(
          f"seedlessRefitConfig['{gk}'] must be a positive number, got {resolved[gk]!r}")
    resolved[gk] = float(gv)
  # Refit-quality BDT model path (spec §6a): a string; "" disables scoring.
  # Feature-count validation (n_features == 17) happens producer-side at load.
  if not isinstance(resolved["bdtModel"], str):
    raise ValueError(
        f"seedlessRefitConfig['bdtModel'] must be a string path (\"\" = none), "
        f"got {resolved['bdtModel']!r}")
  return resolved


def _checkReservedMode(mode):
  """Raise NotImplementedError for RESERVED modes (accepted by the vocabulary
  but not buildable). Currently only 'refit' (Tier 3)."""
  if mode in RESERVED_MODES:
    raise NotImplementedError(
        f"SmartPixels mode '{mode}' is RESERVED for the true SmartTracklet-input "
        f"system (Tier 3): it will ingest a real SmartTracklet collection from an "
        f"L1SmartTracksFinder. Not implemented. Use mode 'seedlessRefit' for the "
        f"interim Tier 2 refit (real pixel digis + synthesized angles).")


def smartPixelsVariantSuffix(mode, activeSP=None):
  """Unique label/table suffix for a variant, e.g. 'passthrough' or 'correctionlibRegressionAAII'.

  seedlessRefit reuses the activeSP encoding (e.g. '1100' -> 'AAII'), so
  smartPixelsVariantSuffix('seedlessRefit', '1100') -> 'seedlessRefitAAII' and the
  derived table labels still end in 'Table' downstream (nano keep-pattern gotcha).
  """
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
      knownBad=cms.string(v3["knownBad"]),
      closureDumpFile=cms.string(v3["closureDumpFile"]),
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
  # pixelavAngleSet now configures the UPSTREAM SmartPixelsRecHitProducer (the
  # single source of the angle); the refit just reads its output.
  module.smartPixelsRecHitInputTag = cms.InputTag("spixSmartPixelsRecHits")
  module.smartPixelsRecHitTruthInputTag = cms.InputTag("spixSmartPixelsRecHits")
  # RESERVED, not consumed by Tier-2: passed through so future ASIC-efficiency
  # wiring is drop-in. Non-empty triggers a LogWarning in the producer ctor.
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
  """STEP1: instantiate the SmartPixels track producer (prompt+extended) for each variant.

  variants=None reproduces the legacy behavior: all passthrough-family modes plus
  all 16 regression configs, produced concurrently (they are cheap smears/copies
  of the same base tracklet tracks).

  seedlessRefitConfig: a dict merged over SEEDLESSREFIT_DEFAULTS (validated loudly; see
  _resolveSeedlessRefitConfig). Only relevant when a seedlessRefit variant is present.
  Phase 2: seedlessRefit variants are fully wired (params only); the producer seeds a
  local RNG per-event from hash(module label, run, lumi, event), so no
  RandomNumberGeneratorService is needed. pixelavAngleSet is REQUIRED (ValueError).

  Returns (process, moduleNames); scheduling the modules is up to the caller
  (see smartPixelsCoexist/smartPixelsCoopt for path association).
  """
  if variants is None:
    variants = _allVariants()
  variants = _normalizeVariants(variants)

  # Resolve+validate the seedlessRefit surface up front so a malformed dict fails
  # loudly at config time regardless of where the seedlessRefit variant sits.
  seedlessRefitResolved = _resolveSeedlessRefitConfig(seedlessRefitConfig)

  process.load('L1Trigger.Phase3SmartPixels.l1tSmartPixelsTrackProducer_cfi')
  modules = []
  for mode, activeSP in variants:
    # smartPixelsVariantLabels -> smartPixelsVariantSuffix rejects unknown modes
    # and raises the RESERVED (Tier 3 'refit') NotImplementedError here.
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
        # The angle now comes from SmartPixelsRecHitProducer upstream, so the
        # payload configures THAT and the refit is engine-free (its old local RNG
        # existed only for the noise-angle draw, which moved with the synthesis).
        ensureSmartPixelsRecHits(process, seedlessRefitResolved["pixelavAngleSet"],
                                 seedlessRefitResolved["smarthitFakeSet"],
                                 angleSource=seedlessRefitResolved["angleSource"],
                                 discScope=seedlessRefitResolved["discScope"])

  return process, modules


# The quantization scenarios (the physicist's names, 2026-11-20; the Python registry key in eval_refitq/spixbits of
# ngtagger-train): what the SmartPixels sensor sends. notruncfloat is the canonical chain, unchanged; the three trunc
# scenarios get their sensor outputs from one SmartPixelsOutputEmulator (spixSmartPixelsOutputs) and their own refit
# producers, derived from the canonical producer (deriveQuantVariantProducer). Tracks and heads only: PF, PUPPI,
# jets, vertices and GT read the canonical tracks.
QUANT_SCENARIOS = {"notruncfloat": "implemented_now", "truncfloat": "network_float", "trunc4744": "up_y_7b",
                   "trunc4444": "alloc_4444"}
QUANT_TRUNC_SCENARIOS = ("truncfloat", "trunc4744", "trunc4444")
QUANT_QUANTIZED_SCENARIOS = ("trunc4744", "trunc4444")
QUANT_PAYLOAD_MANIFEST = "L1Trigger/Phase3SmartPixels/data/smartpixels_outputs/v1/manifest.json"
QUANT_EMULATOR_LABEL = "spixSmartPixelsOutputs"
# the variant producers differ from the canonical one in these keys only (anything else is a configuration error)
QUANT_VARIANT_KEYS = ("smartPixelsRecHitInputTag", "smartPixelsRecHitTruthInputTag",
                      "seedlessRefitV3.quantScenario", "seedlessRefitV3.quantPayloadManifest",
                      "seedlessRefitV3.rangeGroupInputTag", "seedlessRefitV3.closureDumpFile")


def quantScenarioSuffix(scenario):
  """The label and table suffix of a trunc quantization scenario, e.g. 'Trunc4744'."""
  if scenario not in QUANT_TRUNC_SCENARIOS:
    raise ValueError(f"unknown trunc quantization scenario {scenario!r}; valid: {QUANT_TRUNC_SCENARIOS}")
  return scenario[:1].upper() + scenario[1:]


def ensureSmartPixelsOutputs(process, testOutputs=False):
  """The SmartPixels output emulator (one instance for every detector scenario), reading spixSmartPixelsRecHits,
  which must have angleSource 'emu'; idempotent."""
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
  getattr(process, QUANT_EMULATOR_LABEL).testOutputs = cms.bool(bool(testOutputs))
  return getattr(process, QUANT_EMULATOR_LABEL)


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
  dump = canonical.seedlessRefitV3.closureDumpFile.value()
  v3.closureDumpFile = cms.string(f"{dump}.{scenario}" if dump else "")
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


# SmartPixels-owned IT cluster + rec hit chain. Scheduling notes, all deliberate:
#  * OUR OWN LABELS (spixPixelClusters / spixPixelRecHits), so we can never collide
#    with a standard siPixelClusters/siPixelRecHits that some other sequence may
#    schedule, and provenance says plainly that these are ours.
#  * A cms.Task, never a Path or Sequence: unscheduled, so these run ONLY because
#    the refit producer consumes them. No seedlessRefit variant => not even added.
#  * Never added to outputCommands. Nano event content is table-driven, so nothing
#    leaks into nano; for any other output the products are simply not listed.
#  * Clustered from the SAME digi collection the refit producer reads, so the
#    cluster -> digi channel -> PixelDigiSimLink truth chain is consistent BY
#    CONSTRUCTION rather than conditional on nobody re-digitizing. Stored
#    siPixelClusters would silently diverge the moment a workflow re-runs DIGI.
#  * PixelCPEGeneric under the Phase-2 era gives UseErrorsFromTemplates,
#    LoadTemplatesFromDB, Alpha2Order and useLAWidthFromDB, i.e. Lorentz- and
#    angle-corrected positions with template errors. That is what replaces the
#    pitch/sqrt(12) error model. It is offline-quality Phase-2 pixel reco, NOT a
#    model of what a smart-pixel ASIC computes on-chip -- do not quote CPE
#    resolution as an ASIC capability.
SPIX_PIXEL_DIGI_TAG = cms.InputTag("simSiPixelDigis", "Pixel")




def ensureSmartPixelsRecHits(process, angleSet, noiseSet="", digiTag=SPIX_PIXEL_DIGI_TAG, angleSource="payload",
                             discScope="sp"):
  """Create spixSmartPixelsRecHits (cluster -> rec hit -> +angle) if absent; idempotent.

  Downstream of the cluster chain, upstream of any refit. Single source of the
  sensor angle estimate: before this existed the synthesis lived inside the refit
  producer's event loop and could only be reused by copying it.

  angleSource="emu" configures the SmartPixels-output emulator (SPIX_EMU_ANGLE_SOURCE;
  angleSet and noiseSet must be empty). discScope (DISCSCOPE_CHOICES) selects the disc clusters, and an
  existing cluster nano table is set to the same scope (the table also checks it at run time).
  """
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
  # The cluster nano table (@SPClustersStubs) runs UNSCHEDULED off l1tPh2NanoTask, which is a
  # different task from the refit paths, so the chain has to be visible there too
  # or the table dies with ProductNotFound at the first event.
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
  # the emu files, or the cfi's empty values for the payload source
  for name, value in SPIX_EMU_ANGLE_SOURCE.items():
    emu = angleSource == "emu"
    setattr(module, name, cms.vstring(*(value if emu else [])) if isinstance(value, list)
            else cms.string(value if emu else ""))
  if hasattr(process, "l1tPh3SmartPixelsClusterTable"):
    process.l1tPh3SmartPixelsClusterTable.discScope = cms.string(discScope)
  return process


def ensurePixelRecHitChain(process, digiTag=SPIX_PIXEL_DIGI_TAG):
  """Create spixPixelClusters -> spixPixelRecHits if absent; idempotent.

  Public because two independent callers need it and MUST get the same chain: the
  seedlessRefit producer wiring, and the untruncated cluster nano table
  (addPh3L1SmartPixelsClusters). They run in either order -- autoNANO --customise
  functions execute BEFORE --customise_commands, so the table's customize can fire
  first -- and whichever runs first must build a chain the other simply reuses. A
  second, separately-configured clusterizer is the failure this prevents: the
  cluster table would then describe different clusters than the refit was offered,
  with nothing in the config dump showing the disagreement.
  """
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
  """Force the TT truth association maps to be read FROM THE INPUT FILE.

  The associators need mix:Tracker PixelDigiSimLinks, which are TRANSIENT DIGI
  products: they exist in-memory in a job that runs DIGI (central .774-style
  DIGI+L1+NANO jobs, or GEN-SIM-DIGI-RAW(-MINIAOD) inputs that retained them),
  but are dropped from most stripped tiers/RelVals. When the input file instead
  carries the READY-MADE association maps (STEP1-style output with
  'keep *_TTTrackAssociatorFromPixelDigis*_*_*' etc., as in the b-tagging
  runJetNTuple workflow), the in-process associator modules must be REMOVED so
  consumption resolves to the file products instead of re-running in-job.
  The file must also carry the TrackingParticles the maps point to
  (mix:MergedTrackTruth).
  """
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


# The three valid track-input modes. Association maps are Ref/Ptr-keyed to
# specific collections; mixing modes yields a stale map + remade tracks =
# SILENT passthrough (study-breaking), so the vocabulary is closed and
# validated loudly.
# The mode names describe what happens to the TRACKS; the truth wiring is
# derived from that (consistency forces it), and every mode yields PV+PU
# truth when its input requirements are met:
#  - reemulateL1TrackFinding: re-run the full L1TrackTrigger chain
#    (cluster/stub builders -> DTC -> tracklet) from the input's STORED digi
#    tier, with all truth associators in-job against the stored simlinks.
#    Fresh new-layout tracks with real covariance; PILEUP IS RETAINED (the
#    stored digis carry it). Requires the digi+simlink tier in the input.
#    PU is destroyed ONLY if the job also schedules a DIGI step (signal-only
#    re-digitization) -- guarded against in _applyTrackInputMode.
#  - useStoredTracks: use the input file's tracks and stored association
#    maps (all in-process associators removed). Pileup kept, but the stored
#    tracks may predate the current layout (helixCovMat can be all-zero, in
#    which case seedlessRefit cannot run at all -- there is no parametrized
#    fallback, by design; the starting covariance must be the OT fit's own).
#  - rebuildTracksFromStubs: rebuild new-layout tracks from the file's
#    persisted stubs (DTC -> tracklet chain), read the cluster/stub maps
#    from the file, and re-run only the track associator. Pileup AND a real
#    per-track covariance; for inputs without a usable digi tier or jobs
#    that must not schedule the full L1TrackTrigger step.
TRACKINPUTMODE_CHOICES = ("reemulateL1TrackFinding", "useStoredTracks", "rebuildTracksFromStubs")
# The pre-rename spellings (inJob, redigitizePVignorePU, fromFile,
# fromFileStubs) and the truthSource= keyword are GONE, not deprecated. They were
# accepted with a warning for a transition cycle during which NOTHING migrated:
# of the 222 archived scratch configs, 106 used truthSource= and zero used
# trackInputMode=. A warning nobody reads is not a migration path, it is a second
# vocabulary. The archive (config-archive/, tag spxsmoke-archive-2026-09-03)
# holds every affected config, and doc/ConfigProvenance.md maps old to new.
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


# promptHnpar=5 is the default so the PROMPT reference (OT-only L1TTrack)
# carries a real fitted d0 + 5x5 covariance -- the right OT track for b-tagging
# impact-parameter / vertexing resolution studies and for the prompt seedlessRefit
# (which always starts from helixCovMat). 4-par (d0 pinned to 0) remains selectable for
# ablation. The prompt tracklet producer's shipped default is Extended=False,
# Hnpar=4; no guard couples Hnpar to Extended (the prompt USEHYBRID path runs
# TMTT KFParamsComb dimensioned purely by nHelixPar: KFbase.cc pins d0 only on
# nHelixPar==4, and L1fittedTrack.h fills the full 5x5 for nHelixPar==5). The
# extended chain is always Hnpar=5 regardless.
PROMPT_HNPAR_CHOICES = (4, 5)


def attachStubRebuildChain(process, extendedTracks=True, promptHnpar=5):
  """POSTURE C: rebuild NEW-layout L1 tracks from the FILE'S persisted stub tier.

  promptHnpar (4 | 5): helix-parameter count of the PROMPT tracklet fit. 5 (DEFAULT,
  the 5-par-only framing) makes the prompt collection carry a REAL fitted d0 + 5x5
  covariance, so the prompt seedlessRefit starts from a genuine 5-par covariance
  and the OT-only prompt reference has real d0 for b-tagging /
  resolution-vs-truth. 4 (ablation only) keeps d0 pinned to 0 with a 4x4 covariance --
  the prompt seedlessRefit then starts with the weak-d0-prior fallback (the producer's
  nFitPars()==5 guard auto-selects it). The extended chain is always Hnpar=5 regardless.
  Only affects the OT track helix/covariance; the stub geometry (and hence the Part-B stub
  tables) is identical either way.

  The PU RelVal persists the entire stub tier WITH pileup (TTStubs + all three
  truth-association map sets + TrackingParticles + offlineBeamSpot, all HLT-process).
  The tracklet track finder consumes STUBS, not digis, so we re-run in-job:

    file TTStubsFromPhase2TrackerDigis:StubAccepted
      -> trackerDTC::ProducerDTC (TTDTC, transient)
      -> l1tTTTracksFromTrackletEmulation (readMoreMcTruth=False, file beamspot)
      -> TTTrackAssociatorFromPixelDigis re-run vs the FILE'S cluster/stub maps

  giving NEW TTTracks (post-PR#51503 layout, real helix covariance, PU tracks
  included) + a FRESH track-truth map keyed to the new collection. No DIGI, no
  mixing, no cluster/stub remaking -> so seedlessRefit becomes VALID on PU files
  (it always starts from helixCovMat, and these tracks have a real one). Same-label in-process production shadows the file's HLT branches for
  every downstream consumer configured without a process name (identical to the
  reemulateL1TrackFinding labeling model), so the seedlessRefit producer defaults need no changes.

  Process-name handling of the file maps: the re-run associators consume
  TTClusterAssociatorFromPixelDigis:ClusterAccepted and
  TTStubAssociatorFromPixelDigis:StubAccepted with NO process name; because we do
  NOT schedule in-process producers with those labels, consumption resolves to the
  file's HLT products (the new tracks' stub Refs point into the file's stub
  product, the same ProductID the file maps are keyed by -> coherent by
  construction). Likewise offlineBeamSpot (no in-process producer scheduled) and
  the TrackingParticles (mix:MergedTrackTruth) resolve to the file.

  extendedTracks: also rebuild the extended (displaced) chain
  (l1tTTTracksFromExtendedTrackletEmulation + TTTrackAssociatorFromPixelDigisExtended,
  Hnpar=5) so the extended seedlessRefit variant's inputs are fresh new-layout tracks
  and seedlessRefit is valid for them too. The prompt-only PoC left it off because its
  extended inputs would have resolved to old-layout file tracks (tripping the
  OT-covariance guard) -- with the chain rebuilt that no longer applies.

  NEVER schedules DIGI, the cluster/stub producers, the cluster/stub associators,
  or offlineBeamSpot: those need mix:Tracker PixelDigiSimLinks (transient DIGI
  products) and would recompute the beamspot signal-only. Only ProducerDTC, the
  tracklet emulator(s), and the track associator(s) are put on a Task.
  """
  # ES chain (mirrors the PoC's imports). DTC_cff pulls trackerDTC::ProducerSetup;
  # the tracklet cfi pulls trklet::ProducerSetup; ProducerHPH_cff pulls hph::Setup
  # (consumed by the seedlessRefit producer). TrackTrigger_cff provides the TTStub
  # algorithm ES records the setups reference.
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

  # PRIME TARGET: 5-par PROMPT OT track. Keep Extended=False (the prompt seeding geometry)
  # and only bump the helix-parameter count so the prompt fit floats a real d0 + 5x5
  # covariance. Extended stays Hnpar=5 unconditionally (its shipped clone default).
  process.l1tTTTracksFromTrackletEmulation.Hnpar = cms.uint32(promptHnpar)

  # Re-run the PROMPT track associator against the NEW tracks; cluster/stub maps
  # and TPs resolve to the file's HLT branches (no in-process producer for them).
  process.TTTrackAssociatorFromPixelDigis.TTTracks = cms.VInputTag(
      cms.InputTag("l1tTTTracksFromTrackletEmulation", "Level1TTTracks"))

  chainModules = ["ProducerDTC",
                  "l1tTTTracksFromTrackletEmulation",
                  "TTTrackAssociatorFromPixelDigis"]

  if extendedTracks:
    # Extended (displaced) chain: same stubs/beamspot, Hnpar=5, its own associator
    # (clone of the prompt one pointed at the extended tracks), mirroring
    # L1HybridEmulationTracks_cff.
    process.TTTrackAssociatorFromPixelDigisExtended = \
        process.TTTrackAssociatorFromPixelDigis.clone(
            TTTracks=cms.VInputTag(
                cms.InputTag("l1tTTTracksFromExtendedTrackletEmulation", "Level1TTTracks")))
    chainModules += ["l1tTTTracksFromExtendedTrackletEmulation",
                     "TTTrackAssociatorFromPixelDigisExtended"]

  # A Task so unscheduled mode auto-runs the chain; associate it to every path.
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
    # PU-safety guard: this mode re-runs L1TrackTrigger from the INPUT's digi
    # tier, so pileup is retained. If the process ALSO schedules a
    # digitisation step, the digis are remade from signal-only g4SimHits and
    # pileup (and its truth) is silently destroyed -- refuse unless the
    # caller explicitly acknowledges a signal-only sample is intended.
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
  # Truth is load-bearing for these modes (silent per-track passthrough otherwise):
  # make the requirement visible in the log either way.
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
    # Rebuild tracks + track-truth map(s) from the file's stubs; remove ONLY
    # the cluster/stub associators (they need mix:Tracker simlinks) -- the
    # TRACK associator IS re-run (that is the difference from useStoredTracks),
    # and the DIGI-tier + cluster/stub producers are never scheduled here either.
    process = useTruthAssociationFromFile(
        process, associatorLabels=("TTClusterAssociatorFromPixelDigis",
                                   "TTStubAssociatorFromPixelDigis"))
    process, attached = attachStubRebuildChain(process, extendedTracks=extendedTracks,
                                                 promptHnpar=promptHnpar)
    removed = ["TTClusterAssociatorFromPixelDigis", "TTStubAssociatorFromPixelDigis"]
  # Load-bearing summary line (mode, chains attached, what was removed).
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
    # The SmartPixels-owned IT cluster/rec hit chain, when a seedlessRefit variant
    # created it. Associated (not scheduled) so it runs on demand only, i.e.
    # exactly when a refit producer asks for its rec hits.
    # spixSmartPixelsRecHitTask already CONTAINS spixPixelRecHitTask, so
    # associating it schedules the whole cluster -> rec hit -> +angle chain.
    if hasattr(process, "spixSmartPixelsRecHitTask"):
      path.associate(process.spixSmartPixelsRecHitTask)
    elif hasattr(process, "spixPixelRecHitTask"):
      path.associate(process.spixPixelRecHitTask)
  return process


# The standard tracklet collections and their truth associators. The injector maps
# each onto the injected SmartPixels collection / an associator of that collection.
TRACKLET_TRACK_LABELS = ("l1tTTTracksFromTrackletEmulation", "l1tTTTracksFromExtendedTrackletEmulation")
TRACKLET_ASSOCIATOR_LABELS = ("TTTrackAssociatorFromPixelDigis", "TTTrackAssociatorFromPixelDigisExtended")
# Producers the injector never rewires: the SmartPixels producers (their input IS
# the tracklet collection), the truth associators and the tracklet track finder.
# Nano tables are never rewired either (_isNanoTable): a table describes the
# collection it names, and the table wiring is explicit (see smartPixelsCoopt).
INJECTOR_PROTECTED_TYPES = ("L1SmartPixelsTrackProducer", "TTTrackAssociator_Phase2TrackerDigi_", "L1FPGATrackProducer")


def _isNanoTable(label, module):
  # nano FlatTable producers are *TableProducer types, and their labels end in
  # "Table" (the NANOAOD keep pattern)
  return module.type_().endswith("TableProducer") or label.endswith("Table")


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


def smartPixelsTrackAssociator(process, trackLabel, extended=False):
  """TTTrackAssociator for a SmartPixels track collection (idempotent); returns its label.

  Truth maps are keyed by track Ptr, so a consumer of the SmartPixels tracks must use
  an association of THAT collection, never the tracklet associator. The SmartPixels
  tracks carry the stub refs of the OT track they were built from, so the association
  resolves exactly as for that OT track. Runs on demand (associated task).
  """
  label = f"TTTrackAssociatorFromPixelDigis{'Extended' if extended else ''}W{trackLabel}"
  if not hasattr(process, label):
    from SimTracker.TrackTriggerAssociation.TTTrackAssociation_cfi import TTTrackAssociatorFromPixelDigis
    setattr(process, label, TTTrackAssociatorFromPixelDigis.clone(
        TTTracks=cms.VInputTag(cms.InputTag(trackLabel, "Level1TTTracks"))))
    task = cms.Task(getattr(process, label))
    setattr(process, label + "Task", task)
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
    return smartPixelsTrackAssociator(self.process, self.trackMap[TRACKLET_TRACK_LABELS[extended]], extended)


def injectSmartPixelsTrackProducer(process,
                                   smartPixelsEmulatorMode="passthrough",
                                   addAssociation=True,
                                   l1tSmartPixelsTrackProducerLabel="l1tSmartPixelsTrackProducer",
                                   l1tSmartPixelsTrackProducerExtendedLabel="l1tSmartPixelsTrackProducerExtended",
                                   skipModuleTypes=None,
                                   skipModuleLabels=(),
                                   printProcessInfo=False):
  """WF2 core: rewrite every InputTag of a non-table producer that reads the standard
  tracklet tracks (l1tTTTracksFromTrackletEmulation[Extended]) to the given
  SmartPixels collections, co-opting the full downstream L1 emulation (GTT input,
  vertex finder, correlator layers, track jets/HT/MET, GMT tk muons, displaced
  vertices, ...). Nested PSet/VPSet/VInputTag parameters are rewired too. A rewired
  consumer that also reads the tracklet TRUTH association is repointed to an
  associator of the injected collection (smartPixelsTrackAssociator).

  The L1 emulation modules must already be in the process (attachL1EmulationOnDemand);
  the injector only rewires, and on-demand scheduling then runs the SmartPixels
  producer because the rewired consumers ask for it.

  Never rewired: nano table producers (_isNanoTable) and the INJECTOR_PROTECTED_TYPES
  (plus skipModuleTypes, e.g. PFTrackProducerFromL1Tracks to keep the correlator on
  the tracklet tracks, and skipModuleLabels). Every rewired InputTag is logged ("SmartPixels injector: ...").
  """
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

  trackMap = dict(zip(TRACKLET_TRACK_LABELS,
                      (l1tSmartPixelsTrackProducerLabel, l1tSmartPixelsTrackProducerExtendedLabel)))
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


# The Phase-2 GT menu the cmsDriver L1P2GT step loads by default.
P2GT_MENU = "step1_2024"


def attachL1EmulationOnDemand(process, gtMenu=P2GT_MENU):
  """Make the STANDARD Phase-2 L1 emulation available on demand: SimL1EmulatorTask
  (the cmsDriver L1 step) and the P2GT emulator (the L1P2GT step: l1tGTProducer,
  l1tGTAlgoBlockProducer and the gtMenu algorithm paths, loaded as the step does).

  The tasks are associated with every path, so a module runs only if something
  consumes its product -- a nano table, the GT menu, or another L1 module those
  need -- and then re-emulates it in this job, shadowing the input's same-label
  product. With the injector (coopt) the rewired consumers pull in the SmartPixels
  producer the same way. Idempotent; a job that already runs the L1 steps keeps them.
  """
  if not hasattr(process, "SimL1EmulatorTask"):
    process.load("Configuration.StandardSequences.SimL1Emulator_cff")
  # The calo emulators read the HCAL TP transcoder (CaloTPGRecord), which a DIGI step
  # would provide; a job re-emulating L1 on stored TPs loads it itself.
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


# The canonical single-variant track tables (@SPTrk, filled by coopt).
CANONICAL_SMARTPIXELS_TRACK_TABLES = ("L1TSmartPixelsTrack", "L1TSmartPixelsExtTrack")


# ---------------------------------------------------------------------------
# WF1: coexist — standard tracks AND SmartPixels variant tables in one L1Nano
# ---------------------------------------------------------------------------
def smartPixelsCoexist(process, variants=None, correctionSet=DEFAULT_CORRECTION_SET, addNanoTables=True,
                       trackInputMode="reemulateL1TrackFinding", seedlessRefitConfig=None,
                       extendedTracks=True, promptHnpar=5,
                       allowSignalOnlyRedigitization=False):
  """Add SmartPixels track collections (default: one passthrough variant)
  alongside the standard tracks, plus one pair of SUFFIXED L1Nano track tables per
  variant (multi-variant track studies), each with its track -> stub and track -> cluster
  link tables whenever L1TOTStub / L1TSmartPixelsCluster are in the nano, whichever comes
  first (the add-on flavours' link machinery). Nothing downstream is rewired: the L1
  emulation (attachL1EmulationOnDemand) runs from the standard tracklet tracks, so
  every other L1 object is coherent with L1TTrack/L1TExtTrack.

  Coexist never writes the unsuffixed L1TSmartPixelsTrack/L1TSmartPixelsExtTrack:
  those are the canonical single-variant tables, which only smartPixelsCoopt fills.
  The @SPTrk add-on flavour creates them, so coexist refuses to run with it: use
  the base flavor (e.g. NANO:@L1PFTrkNanowithGen), plus addPh3L1SmartPixelsClusters
  for the cluster tables.

  trackInputMode (see TRACKINPUTMODE_CHOICES for full semantics):
   - 'reemulateL1TrackFinding' (default): re-run L1TrackTrigger from the
     input's STORED digis with all associators in-job -- pileup retained,
     fresh covariance. Requires the digi+simlink tier in the input; a
     scheduled DIGI step is refused (signal-only re-digitization would
     destroy pileup) unless allowSignalOnlyRedigitization=True.
   - 'useStoredTracks': stored tracks may carry an all-zero helixCovMat, in
     which case seedlessRefit throws (SmartPixelsOTCovMissing). There is no
     parametrized fallback -- use one of the rebuilding modes.
   - 'rebuildTracksFromStubs': rebuilt tracks carry a real covariance, so
     seedlessRefit works on PU files without a usable digi tier. NOTE this holds
     only for the collections the mode actually rebuilds: with
     extendedTracks=False the extended chain still reads stored tracks.
  Truth is REQUIRED for the regression/TP/seedlessRefit modes (silent per-track
  passthrough otherwise). The truthSource= keyword is RETIRED, not deprecated:
  passing it is a TypeError.

  extendedTracks (rebuildTracksFromStubs only): also rebuild the extended
  (displaced) chain so the extended seedlessRefit variant's inputs are fresh
  new-layout tracks (a real helixCovMat for them too). Default True.

  promptHnpar (rebuildTracksFromStubs only; 4 | 5): helix-parameter count of
  the PROMPT tracklet fit. Default 5: the prompt collection then carries a
  real fitted d0 + 5x5 covariance, giving the OT-only reference a real d0
  and the prompt seedlessRefit variant a genuine 5-par starting covariance.
  promptHnpar=4 (ablation only) pins d0 to 0; the prompt seedlessRefit then uses
  the weak-d0-prior fallback (auto-selected per-collection via nFitPars()).
  The extended chain is always Hnpar=5. The other two modes use the shipped
  prompt cfi default of 4.

  seedlessRefitConfig: dict merged over SEEDLESSREFIT_DEFAULTS (validated loudly),
  relevant only for a seedlessRefit variant. trackInputMode='useStoredTracks' on
  an old-layout file is not special-cased at config time -- it fails loudly at
  runtime via the SmartPixelsOTCovMissing guard, by design; use
  'rebuildTracksFromStubs' instead.

  cmsDriver (defaults):  --customise L1Trigger/Phase3SmartPixels/customizeSmartPixels_cff.smartPixelsCoexist
  cmsDriver (explicit):  --customise_commands 'from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import smartPixelsCoexist; process = smartPixelsCoexist(process, variants=[("correctionlibRegression", "1100")])'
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
      # seedlessRefit variants ALSO emit a SmartPixelsRefitSidecar -> add the per-hit
      # link table + track extension table. Other modes produce no sidecar.
      if mode in SEEDLESSREFIT_PRESETS:
        addPh3L1SmartPixelsRefitTables(process, srcLabel=prompt, srcExtendedLabel=extended, tableSuffix=suffix)
    # L1TOTStub and the link-only track -> stub tables of the reference L1TTrack /
    # L1TExtTrack collections (the refit reuses the same stub refs). Idempotent.
    addPh3L1SmartPixelsStubTables(process, doExtended=extendedTracks)
    from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNanoFlavours_cff import addCoexistNanoTables
    addCoexistNanoTables(process, variants, trackInputMode, seedlessRefitConfig)
  return process


# ---------------------------------------------------------------------------
# WF2: co-opt — ONE variant feeds the entire downstream chain (canonical nano)
# ---------------------------------------------------------------------------
def smartPixelsCoopt(process, variant=("passthrough", None),
                     correctionSet=DEFAULT_CORRECTION_SET, addNanoTables=True,
                     skipModuleTypes=None,
                     trackInputMode="reemulateL1TrackFinding", seedlessRefitConfig=None,
                     extendedTracks=True, promptHnpar=5,
                     allowSignalOnlyRedigitization=False):
  """The canonical (single coherent view) SmartPixels job: ONE track variant replaces
  the tracklet tracks for the whole standard L1 emulation.

  variant is THE selector: 'mode', (mode, activeSP) or {'mode':..., 'activeSP':...},
  the same forms as a smartPixelsCoexist variants entry, e.g. ("seedlessRefit", "1111").
  A future producer (e.g. joint IT+OT seeding/finding/fitting, the RESERVED 'refit'
  mode) is selected the same way once its mode exists.

  The standard L1 emulation is made available on demand (attachL1EmulationOnDemand)
  and the generic injector rewires its track inputs (and their truth associations)
  to the variant; on-demand scheduling then runs the variant producer because the
  rewired consumers ask for it. Nano tables are never rewired by the injector.

  addNanoTables (a nano job on a stock flavour): the variant is written as the canonical
  UNSUFFIXED L1TSmartPixelsTrack/L1TSmartPixelsExtTrack (+ L1TSmartPixels[Ext]RefitHit for
  seedlessRefit) next to the untouched OT tables L1TTrack/L1TExtTrack, with L1TOTStub and every
  link, exactly as the add-on flavours derive them (addCooptNanoTables). The add-on
  flavours call this with addNanoTables=False: their tags choose the variant and the
  tables are theirs.

  trackInputMode, extendedTracks, promptHnpar, seedlessRefitConfig: as smartPixelsCoexist.
  skipModuleTypes: extra C++ types the injector must not rewire (e.g.
  "PFTrackProducerFromL1Tracks" keeps the correlator on the tracklet tracks).

  cmsDriver:  --customise_commands 'from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import smartPixelsCoopt; process = smartPixelsCoopt(process, variant=("seedlessRefit", "1111"), trackInputMode="rebuildTracksFromStubs")'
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


# ---------------------------------------------------------------------------
# Legacy no-argument wrappers (cmsDriver --customise calls func(process) only)
# ---------------------------------------------------------------------------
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
