"""Configuration checks of BR-GBL (@SPBRGBL, addSmartPixelsBRGBL), on configurations made by cmsDriver (--no_exec):

 (a) the BR-GBL producers and tables exist and are scheduled; every table label ends in Table; no BR-GBL module
     reads a truth product;
 (b) every module of the configuration without @SPBRGBL is configured identically with it;
 (c) with a quantization tag and testPayloads, each trunc scenario's set reads that scenario's rec hits;
 (d) refusals: an unknown quantization scenario, an unknown angle scenario, a trunc scenario without a payload set,
     a prompt OT fit with another parameter count.
  python3 $CMSSW_BASE/src/L1Trigger/Phase3SmartPixels/test/testBRGBLConfig.py
"""
import json
import os
import subprocess
import sys
import tempfile

sys.path.insert(0, os.path.join(os.environ["CMSSW_BASE"], "src/L1Trigger/Phase3SmartPixels/test"))
from makeCrabTaggerTier import POSTURE, GEN  # noqa: E402
from makeSpixConfig import CAMPAIGNS  # noqa: E402

_failures = []
TMP = None
TRUTH_WORDS = ("TrackingParticle", "MCTruth", "simSiPixelDigis", "mix", "TTTrackAssociator", "g4SimHits")


def check(cond, msg):
    print(("  ok:   " if cond else "  FAIL: ") + msg)
    if not cond:
        _failures.append(msg)


def summarize(path):
    ns = {}
    exec(open(path).read(), ns)
    p = ns["process"]
    p.dumpPython()
    from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNanoFlavours_cff import _validateComposition
    _validateComposition(p.smartPixelsNano)
    scheduled = set()
    for pth in p.schedule:
        scheduled |= pth.moduleNames()
    brgbl = {lab: m for lab, m in p.producers_().items() if "BRGBL" in lab}
    print(json.dumps({
        "dumps": {lab: m.dumpPython() for lab, m in p.producers_().items()},
        "scheduled": sorted(scheduled),
        "brgbl": {lab: {"type": m.type_(), "inputs": [str(getattr(m, n).value()) for n in m.parameterNames_()
                                                      if isinstance(getattr(m, n).value(), str)
                                                      or n in ("tracks", "recHits")]} for lab, m in brgbl.items()},
        "tables": sorted(lab for lab, m in p.producers_().items() if m.type_().endswith("TableProducer")
                         and lab in scheduled),
        "brgblOT": {lab: m.tracks.value() for lab, m in brgbl.items() if m.type_() == "L1SmartPixelsBRGBLTrackProducer"}}))


def driver(name, flavours, custom="", expect_fail=None):
    camp = CAMPAIGNS["d121"]
    path = os.path.join(TMP, name + "_cfg.py")
    cmd = ["cmsDriver.py", name, "-s", "NANO:" + "+".join(flavours), "--conditions", "auto:phase2_realistic_T35",
           "--geometry", camp["geometry"], "--era", camp["era"], "--procModifiers", ",".join(camp["modifiers"]),
           "--datatier", "NANOAODSIM", "--eventcontent", "NANOAODSIM", "--filein", "file:placeholder.root",
           "--fileout", "file:" + os.path.join(TMP, name + ".root"), "--python_filename", path, "-n", "1", "--mc",
           "--no_exec", "--customise_commands", POSTURE + "; " + GEN["d121"] + (("; " + custom) if custom else "")]
    r = subprocess.run(cmd, capture_output=True, text=True)
    out = r.stdout + r.stderr
    if r.returncode == 0:
        s = subprocess.run([sys.executable, os.path.abspath(__file__), "--summarize", path], capture_output=True,
                           text=True)
        out += s.stdout + s.stderr
        ok = s.returncode == 0
    else:
        ok = False
    if expect_fail is not None:
        check(not ok and expect_fail in out, f"{name}: refused ({expect_fail})")
        return None
    if not ok:
        check(False, f"{name}: failed: {out[-800:]}")
        return None
    return json.loads(s.stdout.strip().splitlines()[-1])


if len(sys.argv) == 3 and sys.argv[1] == "--summarize":
    summarize(sys.argv[2])
    sys.exit(0)
TMP = tempfile.mkdtemp(prefix="brgblcfg_")

NP = "from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNanoFlavours_cff import smartPixelsNanoParams; "
BASE = ["@L1TSPStudyNanoV3", "@SPActiveLayersAAAA"]
ABSENT = "headsAbsent=[" + ", ".join(f"'prompt:AAAA:{q}'" for q in ("notruncfloat", "truncfloat", "trunc4744", "trunc4444")) + "]"
plain = driver("plain", BASE)
with_ = driver("brgbl", BASE + ["@SPBRGBL"])
if plain and with_:
    labels = ("l1tSmartPixelsBRGBLTrackProducerAAAA", "l1tSmartPixelsBRGBLTrackMVAProducerAAAA",
              "l1tSmartPixelsBRGBLTrackAAAATable", "l1tSmartPixelsBRGBLAAAATable")
    check(all(lab in with_["scheduled"] for lab in labels), "the BR-GBL producers and tables are scheduled")
    check(all(lab.endswith("Table") for lab in with_["tables"]), "every scheduled table label ends in Table")
    check(with_["brgblOT"] == {"l1tSmartPixelsBRGBLTrackProducerAAAA": "l1tTTTracksFromTrackletEmulation:Level1TTTracks"},
          f"the BR-GBL producer reads the prompt OT tracks, not a SmartPixels track producer {with_['brgblOT']}")
    bad = [lab for lab, b in with_["brgbl"].items() if any(w in v for v in b["inputs"] for w in TRUTH_WORDS)]
    check(not bad, f"no BR-GBL module reads a truth product {bad}")
    changed = sorted(lab for lab, d in plain["dumps"].items() if with_["dumps"].get(lab) != d)
    check(not changed, f"the modules without @SPBRGBL are unchanged by it {changed}")
quant = driver("quant", BASE + ["@SPQuantTrackSetsSlim", "@SPBRGBL"],
               NP + "smartPixelsNanoParams(process, quantCollections=['prompt'], "
               + ABSENT + ", brgbl={'testPayloads': True})")
if quant:
    for q in ("Truncfloat", "Trunc4744", "Trunc4444"):
        b = quant["brgbl"].get(f"l1tSmartPixelsBRGBLTrackProducerAAAA{q}")
        check(b is not None and any(q.lower() in v for v in b["inputs"]), f"the {q} set reads its rec hits")
quanttest = driver("quanttest", BASE + ["@SPQuantTrackSetsSlim", "@SPBRGBL"],
                   NP + "smartPixelsNanoParams(process, quantCollections=['prompt'], quantTestOutputs=True, "
                   + ABSENT + ", brgbl={'testPayloads': True})")
if quanttest:
    check("testOutputs = cms.bool(True)" in quanttest["dumps"].get("spixSmartPixelsOutputs", ""),
          "the emulator's test tables stay on when the BR-GBL trunc sets also use the emulator")
driver("badquant", BASE + ["@SPBRGBL"], NP + "smartPixelsNanoParams(process, brgbl={'quantScenarios': ['trunc9999']})",
       expect_fail="unknown quantization scenario")
driver("badangle", BASE + ["@SPBRGBL"], NP + "smartPixelsNanoParams(process, brgbl={'angleScenarios': ['alpha']})",
       expect_fail="unknown angle scenario")
angles = driver("angles", BASE + ["@SPBRGBL"],
                NP + "smartPixelsNanoParams(process, brgbl={'quantScenarios': ['notruncfloat', 'trunc4744'], "
                "'angleScenarios': ['both-angles', 'bending-only'], "
                "'payloadManifests': {'AAAA:trunc4744': 'L1Trigger/Phase3SmartPixels/data/brgbl_trunc4744/manifest.json'}})")
if angles:
    for suf, payload, rechits, edge in (("AAAA", "canon_v6_mva", "spixSmartPixelsRecHits", False),
                                        ("AAAATrunc4744", "brgbl_trunc4744", "trunc4744", False),
                                        ("AAAABendingOnly", "canon_v6_angle_bending_only", "spixSmartPixelsRecHits", True),
                                        ("AAAATrunc4744BendingOnly", "canon_v6_angle_trunc4744_bending_only", "trunc4744",
                                         False)):
        t = angles["brgbl"].get("l1tSmartPixelsBRGBLTrackProducer" + suf)
        m = angles["brgbl"].get("l1tSmartPixelsBRGBLTrackMVAProducer" + suf)
        check(t is not None and m is not None and any(payload in v for v in t["inputs"])
              and any(payload in v for v in m["inputs"]) and any(rechits in v for v in t["inputs"]),
              f"the set {suf} reads its own payload and rec hits")
        check(f"sentSlopeEdge = cms.bool({edge})" in angles["dumps"].get("l1tSmartPixelsBRGBLTrackProducer" + suf, ""),
              f"the set {suf} applies the edge rule to its rec hits' slopes: {edge}")
        check(all(lab in angles["scheduled"] for lab in (f"l1tSmartPixelsBRGBL{suf}Table",
                                                         f"l1tSmartPixelsBRGBLTrack{suf}Table")),
              f"the set {suf}'s tables are scheduled")
driver("nopayload", BASE + ["@SPBRGBL"],
       NP + "smartPixelsNanoParams(process, brgbl={'quantScenarios': ['notruncfloat', 'trunc4744']})",
       expect_fail="no payload set for AAAA trunc4744")
GIVEN = "L1Trigger/Phase3SmartPixels/data/brgbl_trunc4744/manifest.json"
given = driver("givenpayload", BASE + ["@SPBRGBL"],
               NP + "smartPixelsNanoParams(process, brgbl={'quantScenarios': ['notruncfloat', 'trunc4744'], "
               f"'payloadManifests': {{'AAAA:trunc4744': '{GIVEN}'}}}})")
if given:
    sets = [given["brgbl"].get(lab + "AAAATrunc4744") for lab in ("l1tSmartPixelsBRGBLTrackProducer",
                                                                  "l1tSmartPixelsBRGBLTrackMVAProducer")]
    check(all(b is not None and GIVEN in b["inputs"] for b in sets),
          "a trunc set reads the manifest given through smartPixelsNanoParams(brgbl={'payloadManifests': ...})")
OTHER = "L1Trigger/Phase3SmartPixels/data/brgbl_other/manifest.json"
other = driver("otherpayload", BASE + ["@SPBRGBL"],
               NP + f"smartPixelsNanoParams(process, brgbl={{'payloadManifests': {{'AAAA:notruncfloat': '{OTHER}'}}}})")
if other:
    labs = ("l1tSmartPixelsBRGBLTrackProducerAAAA", "l1tSmartPixelsBRGBLTrackMVAProducerAAAA", "l1tSmartPixelsBRGBLAAAATable")
    check(all(other["brgbl"].get(lab) is not None and OTHER in other["brgbl"][lab]["inputs"] for lab in labs),
          "a payload given after @SPBRGBL reaches both producers and the table")
driver("hnpar", BASE + ["@SPBRGBL"], "process.l1tTTTracksFromTrackletEmulation.Hnpar = 4; " + NP +
       "smartPixelsNanoParams(process)", expect_fail="5 expected")
driver("quantpending", BASE + ["@SPQuantTrackSetsSlim", "@SPBRGBL"],
       NP + "smartPixelsNanoParams(process, quantCollections=['prompt'], " + ABSENT + ")",
       expect_fail="no BR-GBL payload for")

print()
if _failures:
    print(f"RESULT: FAILED ({len(_failures)} failing check(s))")
    for f in _failures:
        print("  - " + f)
    sys.exit(1)
print("RESULT: PASSED (all checks green)")
sys.exit(0)
