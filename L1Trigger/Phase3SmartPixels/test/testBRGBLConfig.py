"""Configuration checks of BR-GBL as the SmartPixels track (@SPBRGBL, @L1TSPStudyNanoBRGBL), on configurations made by
cmsDriver (--no_exec); skipped when the BR-GBL payload sets are not installed:

 (a) the default: every quantization x angle scenario's set, its producers and tables scheduled, every table label
     ending in Table, the BR-GBL producers reading the prompt OT tracks and no truth product, each set its own payload
     and rec hits; no refit-v3 module or table;
 (b) the downstream chains: the prompt consumers of the first chain read the notruncfloat both-angles set, each copy
     its scenario's set; the candidates link into each chain's L1TSmartPixelsTrack table; no extended table, the GT
     objects kept; with brgbl={'extendedChain': True} (given after the tags) the extended tables are back, their
     consumers on the OT extended tracks;
 (c) one chain (a single quantization scenario): no copy, the unsuffixed chain reads that scenario's set, no module or
     table of the default sets left; settings changed twice, with the candidate truth tables (which read the
     associators): every SmartPixels InputTag names a module of the job, one associator per chain, each of its own set;
 (d) a payload given through payloadManifests reaches both producers and the table; the cap scenarios
     (onetruncfloat, twotruncfloat): both-angles sets on the emulator's capped outputs, with or without chains;
 (e) refusals: refit v3 and BR-GBL in one job, an unknown quantization or angle scenario, no both-angles set, an
     unknown setting, a payload set that is not installed, a prompt OT fit with another parameter count.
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
from L1Trigger.Phase3SmartPixels.customizeSmartPixels_brgbl_cff import (  # noqa: E402
    BRGBL_ANGLE_SCENARIOS, BRGBL_QUANT_SCENARIOS, brgblPayloadManifest, missingPayloads)

_failures = []
TMP = None
TRUTH_WORDS = ("TrackingParticle", "MCTruth", "simSiPixelDigis", "mix", "TTTrackAssociator", "g4SimHits")
OT, OTX = "l1tTTTracksFromTrackletEmulation:Level1TTTracks", "l1tTTTracksFromExtendedTrackletEmulation:Level1TTTracks"
CONSUMERS = ("l1tPFTracksFromL1Tracks", "l1tGTTInputProducer", "gmtTkMuons", "l1tTkMuonsGmt")
EXT_CONSUMERS = ("l1tPFTracksFromL1TracksExtended", "l1tGTTInputProducerExtended", "DisplacedVertexProducer")
EXT_TABLES = ("L1TExtTrack", "L1ExtPuppiCand", "L1SC4NGJetCands", "L1puppiJetSC4NG", "L1puppiExtJetSC4", "L1ExtTrack",
              "L1DispVertex", "L1TSmartPixelsExt")


def check(cond, msg):
    print(("  ok:   " if cond else "  FAIL: ") + msg)
    if not cond:
        _failures.append(msg)


def summarize(path):
    import FWCore.ParameterSet.Config as cms
    ns = {}
    exec(open(path).read(), ns)
    p = ns["process"]
    p.dumpPython()
    from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNanoFlavours_cff import _validateComposition
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_brgbl_cff import validateBRGBL
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import inputLabels
    _validateComposition(p.smartPixelsNano)
    validateBRGBL(p.smartPixelsBRGBL)
    scheduled = set(p.l1tPh2NanoTask.moduleNames())
    for pth in list(p.paths_().values()) + list(p.endpaths_().values()):
        scheduled |= pth.moduleNames()
    brgbl = {lab: m for lab, m in p.producers_().items() if lab.startswith("l1tSmartPixelsBRGBL")}

    def tags(m):
        return {n: getattr(m, n).value() for n in m.parameterNames_() if isinstance(getattr(m, n), cms.InputTag)}
    print(json.dumps({
        "scheduled": sorted(scheduled),
        "producers": sorted(p.producers_()),
        "brgbl": {lab: {"type": m.type_(), "inputs": [str(getattr(m, n).value()) for n in m.parameterNames_()
                                                      if isinstance(getattr(m, n).value(), str)
                                                      or n in ("tracks", "recHits")],
                        "dump": m.dumpPython()} for lab, m in brgbl.items()},
        "tables": sorted(lab for lab, m in p.producers_().items() if m.type_().endswith("TableProducer")
                         and lab in scheduled),
        "names": sorted({getattr(m, n).value() for lab, m in p.producers_().items() if lab in scheduled
                         for n in ("name", "linkTableName") if isinstance(getattr(m, n, None), cms.string)}),
        "written": sorted(getattr(m, n).value() for lab, m in p.producers_().items()
                          if lab in scheduled and lab.startswith(("l1tSmartPixelsBRGBL", "l1tPh3", "l1tPuppi", "l1tSC"))
                          for n in ("name", "linkTableName") if isinstance(getattr(m, n, None), cms.string)
                          and not (n == "name" and getattr(m, "extension", cms.bool(False)).value())),
        "dangling": sorted({src for lab, m in p.producers_().items() for src in inputLabels(m)
                            if src.startswith(("TTTrackAssociatorFromPixelDigisW", "l1tSmartPixelsBRGBL"))
                            and not hasattr(p, src)}),
        "associators": {lab: sorted(inputLabels(m)) for lab, m in p.producers_().items()
                        if lab.startswith("TTTrackAssociatorFromPixelDigisW")},
        "inputs": {lab: tags(getattr(p, lab)) for lab in p.producers_() if lab.startswith(
            tuple(CONSUMERS + EXT_CONSUMERS + ("l1tSC4JetCandsT", "l1tSC4NGJetCandsT", "l1tPh3SmartPixelsTracksT")))},
        "strings": {lab: {n: getattr(getattr(p, lab), n).value() for n in getattr(p, lab).parameterNames_()
                          if isinstance(getattr(getattr(p, lab), n), cms.string)}
                    for lab in p.producers_() if lab.startswith(("l1tSC4JetCandsT", "l1tSC4NGJetCandsT"))},
        "sets": list(p.smartPixelsBRGBL.sets),
        "emulatorCaps": {c.name.value(): c.capPerSubarea.value() for c in getattr(
            getattr(p, "spixSmartPixelsOutputs", None), "truncfloatCaps", [])},
        "meta": p.nanoMetadata.strings.smartPixelsTrack.value()}))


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
missing = missingPayloads(brgblPayloadManifest(q, a) for q in BRGBL_QUANT_SCENARIOS for a in BRGBL_ANGLE_SCENARIOS)
if missing:
    print(f"RESULT: SKIPPED ({len(missing)} BR-GBL payload set(s) not installed, e.g. {missing[0]})")
    sys.exit(0)
TMP = tempfile.mkdtemp(prefix="brgblcfg_")

NP = "from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNanoFlavours_cff import smartPixelsNanoParams; "
BASE = ["@L1TSPStudyNanoBRGBL", "@SPActiveLayersAAAA"]
SUFFIX = {"notruncfloat": "", "truncfloat": "Truncfloat", "trunc4744": "Trunc4744", "trunc4444": "Trunc4444"}
ANGLE = {"both-angles": "", "both-angles-local": "BothAnglesLocal", "bending-only": "BendingOnly",
         "non-bending-only": "NonBendingOnly", "neither": "Neither"}
default = driver("default", BASE)
if default:
    sets = [f"AAAA{SUFFIX[q]}{ANGLE[a]}" for q in BRGBL_QUANT_SCENARIOS for a in BRGBL_ANGLE_SCENARIOS]
    check(len(default["sets"]) == 20 and len(sets) == 20, f"20 sets by default {default['sets']}")
    labels = [lab for s in sets for lab in (f"l1tSmartPixelsBRGBLTrackProducer{s}", f"l1tSmartPixelsBRGBLTrackMVAProducer{s}",
                                            f"l1tSmartPixelsBRGBLTrack{s}Table", f"l1tSmartPixelsBRGBL{s}Table")]
    check(all(lab in default["scheduled"] for lab in labels), "every set's producers and tables are scheduled")
    check(all(lab.endswith("Table") for lab in default["tables"]), "every scheduled table label ends in Table")
    ot = {lab: b["inputs"] for lab, b in default["brgbl"].items() if b["type"] == "L1SmartPixelsBRGBLTrackProducer"}
    check(len(ot) == 20 and all(OT in v for v in ot.values()), "every BR-GBL track producer reads the prompt OT tracks")
    bad = [lab for lab, b in default["brgbl"].items() if any(w in v for v in b["inputs"] for w in TRUTH_WORDS)]
    check(not bad, f"no BR-GBL module reads a truth product {bad}")
    for q in BRGBL_QUANT_SCENARIOS:
        for a in BRGBL_ANGLE_SCENARIOS:
            s = f"AAAA{SUFFIX[q]}{ANGLE[a]}"
            t = default["brgbl"][f"l1tSmartPixelsBRGBLTrackProducer{s}"]
            m = default["brgbl"][f"l1tSmartPixelsBRGBLTrackMVAProducer{s}"]
            payload = brgblPayloadManifest(q, a)
            recHits = "spixSmartPixelsRecHits" if q == "notruncfloat" else q
            check(payload in t["inputs"] and payload in m["inputs"] and any(recHits in v for v in t["inputs"]),
                  f"the set {s} reads its own payload and rec hits")
            edge = a != "both-angles" and q == "notruncfloat"
            check(f"sentSlopeEdge = cms.bool({edge})" in t["dump"],
                  f"the set {s} applies the edge rule to its rec hits' slopes: {edge}")
    refit = [lab for lab in default["producers"] if lab.startswith("l1tSmartPixelsTrackProducer")]
    refitTables = [n for n in default["names"] if n.startswith(("L1TSmartPixelsExtTrack", "L1TSmartPixelsRefitHit",
                                                                "L1TSmartPixelsExtRefitHit", "L1TSmartPixelsTrackCluster"))]
    check(not refit and not refitTables, f"no refit-v3 producer or table {refit} {refitTables}")
    for q, suffix in SUFFIX.items():
        src = f"l1tSmartPixelsBRGBLTrackProducerAAAA{suffix}:Level1TTTracks"
        reads = {lab: default["inputs"][lab + suffix] for lab in CONSUMERS if lab + suffix in default["inputs"]}
        check({"l1tPFTracksFromL1Tracks", "l1tGTTInputProducer"} <= set(reads)
              and all(src in v.values() for v in reads.values()), f"the {q} chain's prompt consumers read {src}")
        link = default["strings"].get(f"l1tSC4JetCands{suffix}Table", {})
        check(link.get("trackTableName") == f"L1TSmartPixelsTrack{suffix}"
              and link.get("candTableName") == f"L1PuppiCand{suffix}",
              f"the {q} chain's SC4 candidates link into L1PuppiCand{suffix} and L1TSmartPixelsTrack{suffix}")
        tt = default["inputs"].get(f"l1tPh3SmartPixelsTracks{suffix}Table", {})
        check(src in tt.values(), f"L1TSmartPixelsTrack{suffix} is the {q} both-angles set")
    extendedTables = [n for n in default["names"] if n.startswith(EXT_TABLES)]
    check(not extendedTables, f"no extended table {extendedTables}")
    check(all(f"L1GTsc4Jet{s}" in default["names"] for s in SUFFIX.values()), "the GT objects of every chain are kept")
    check("'Trunc4744' <- AAAA:trunc4744" in default["meta"], "the metadata names each chain's set")
    check(len(default["written"]) == len(set(default["written"])), "no SmartPixels or candidate table is written twice")
    check("L1TSmartPixelsTrackTrunc4744Stub" in default["names"], "a copied link table keeps <track table>Stub")
    check(not default["dangling"], f"every SmartPixels InputTag names a module of the job {default['dangling']}")
    check(default["emulatorCaps"] == {}, "no cap scenario by default")
one = driver("one", BASE, NP + "smartPixelsNanoParams(process, brgbl={'quantScenarios': ['trunc4744'], "
             "'angleScenarios': ['both-angles']})")
if one:
    check(one["sets"] == ["AAAA:trunc4744"], f"one set {one['sets']}")
    src = "l1tSmartPixelsBRGBLTrackProducerAAAATrunc4744:Level1TTTracks"
    check(all(src in one["inputs"][lab].values() for lab in CONSUMERS),
          "with one quantization scenario the unsuffixed chain reads its set")
    left = [lab for lab in one["producers"]
            if (lab.startswith("l1tSmartPixelsBRGBL") and "Trunc4744" not in lab)
            or (lab.startswith("l1t") and not lab.startswith("l1tSmartPixelsBRGBL")
                and any(lab.endswith(s) or lab.endswith(s + "Table") for s in ("Truncfloat", "Trunc4744", "Trunc4444")))]
    check(not left, f"no module of the default sets or chains is left {left[:5]}")
    check(not any(n.endswith("Trunc4744") for n in one["names"] if not n.startswith("L1TSmartPixelsBRGBL")),
          "the one chain's tables are unsuffixed")
CAPQ = {"onetruncfloat": "Onetruncfloat", "twotruncfloat": "Twotruncfloat"}
TF = brgblPayloadManifest("truncfloat")
CAPS = ("'quantScenarios': " + repr(list(BRGBL_QUANT_SCENARIOS) + list(CAPQ)) + ", 'payloadManifests': {"
        + ", ".join(f"'AAAA:{q}': '{TF}'" for q in CAPQ) + "}")
for name, extra, chained in (("caps", "", True), ("capsstored", ", 'chainScenarios': " + repr(list(BRGBL_QUANT_SCENARIOS)),
                                                                False)):
    caps = driver(name, BASE, NP + "smartPixelsNanoParams(process, brgbl={" + CAPS + extra + "})")
    if caps:
        check(len(caps["sets"]) == 22 and {f"AAAA:{q}" for q in CAPQ} <= set(caps["sets"])
              and not any(s.startswith(tuple(f"AAAA:{q}:" for q in CAPQ)) for s in caps["sets"]),
              f"{name}: the cap scenarios have their both-angles sets only")
        check(caps["emulatorCaps"] == {"onetruncfloat": 1, "twotruncfloat": 2}, f"{name}: the emulator's caps 1 and 2")
        for q, S in CAPQ.items():
            t = caps["brgbl"][f"l1tSmartPixelsBRGBLTrackProducerAAAA{S}"]
            check(f"spixSmartPixelsOutputs:{q}" in t["inputs"] and f"L1TSmartPixelsBRGBLTrack{S}" in caps["names"],
                  f"{name}: the {q} set reads the emulator's {q} output and writes its tables")
            check((f"l1tPFTracksFromL1Tracks{S}" in caps["inputs"]) == chained,
                  f"{name}: the {q} chain {'exists' if chained else 'is absent'}")
driver("badchain", BASE, NP + "smartPixelsNanoParams(process, brgbl={'chainScenarios': ['onetruncfloat']})",
       expect_fail="chainScenarios")
GIVEN = brgblPayloadManifest("truncfloat")
given = driver("givenpayload", BASE, NP + "smartPixelsNanoParams(process, brgbl={'quantScenarios': ['notruncfloat', "
               f"'trunc4744'], 'angleScenarios': ['both-angles'], 'payloadManifests': {{'AAAA:trunc4744': '{GIVEN}'}}}})")
if given:
    labs = ("l1tSmartPixelsBRGBLTrackProducerAAAATrunc4744", "l1tSmartPixelsBRGBLTrackMVAProducerAAAATrunc4744",
            "l1tSmartPixelsBRGBLAAAATrunc4744Table")
    check(all(given["brgbl"].get(lab) is not None and GIVEN in given["brgbl"][lab]["inputs"] for lab in labs),
          "a payload given through payloadManifests reaches both producers and the table")
extended = driver("extended", BASE, NP + "smartPixelsNanoParams(process, brgbl={'extendedChain': True})")
if extended:
    check(all(f"{t}{s}" in extended["names"] for t in ("L1ExtPuppiCand", "L1SC4NGJetCands", "L1puppiJetSC4NG")
              for s in SUFFIX.values()) and {"L1TExtTrack", "L1DispVertex"} <= set(extended["names"]),
          "extendedChain: the extended tables are back, in every chain")
    for q, suffix in SUFFIX.items():
        ng = extended["strings"].get(f"l1tSC4NGJetCands{suffix}Table", {})
        check(ng.get("trackTableName") == "L1TExtTrack", f"extendedChain: the {q} SC4NG candidates link into L1TExtTrack")
    check(all(OTX in extended["inputs"][lab].values() for lab in EXT_CONSUMERS),
          "extendedChain: the extended consumers read the OT extended tracks")
    check(not extended["dangling"] and len(extended["written"]) == len(set(extended["written"])),
          "extendedChain: no dangling SmartPixels InputTag, no table written twice")
offagain = driver("offagain", BASE, NP + "smartPixelsNanoParams(process, brgbl={'extendedChain': True}); "
                  "smartPixelsNanoParams(process, brgbl={'extendedChain': False})")
if offagain and default:
    check(offagain["names"] == default["names"], "extendedChain on, then off: the tables of the default")
TRUTH = ["@L1PFNanowithGen", "@SPBRGBL", "@SPActiveLayersAAAA"]
ALLQ = "'quantScenarios': " + repr(list(BRGBL_QUANT_SCENARIOS))
SETTINGS = NP + "smartPixelsNanoParams(process, brgbl={'quantScenarios': ['trunc4744'], 'angleScenarios': ['both-angles']})"
for name, custom, sets in (("truthone", SETTINGS, ["trunc4744"]),
                           ("truthtwice", SETTINGS + "; smartPixelsNanoParams(process, brgbl={" + ALLQ + "})",
                            list(BRGBL_QUANT_SCENARIOS))):
    truth = driver(name, TRUTH, custom)
    if truth:
        want = {f"TTTrackAssociatorFromPixelDigisWl1tSmartPixelsBRGBLTrackProducerAAAA{SUFFIX[q]}" for q in sets}
        check(set(truth["associators"]) == want and all(
            [x for x in v if x.startswith("l1tSmartPixels")] == [lab[len("TTTrackAssociatorFromPixelDigisW"):]]
            for lab, v in truth["associators"].items()),
            f"{name}: one associator per chain, each of its own set {truth['associators']}")
        check(not truth["dangling"], f"{name}: every SmartPixels InputTag names a module of the job {truth['dangling']}")
notruth = driver("notruth", ["@Phase2L1DPGwithGen", "@L1PF", "@L1Trk", "@SPTrk", "@SPBRGBL", "@SPActiveLayersAAAA"],
                 NP + "smartPixelsNanoParams(process, brgbl={'mvas': 'six+five'})")
if notruth:
    check(not notruth["associators"] and "L1PuppiCandTrunc4744" in notruth["names"] and not notruth["dangling"],
          "without truth consumers: no associator, the chains copied, every SmartPixels InputTag names a module")
driver("mixed", ["@L1TSPStudyNanoV3", "@SPBRGBL", "@SPActiveLayersAAAA"], expect_fail="two mode tags")
driver("badquant", BASE, NP + "smartPixelsNanoParams(process, brgbl={'quantScenarios': ['trunc9999']})",
       expect_fail="unknown quantization scenario")
driver("badangle", BASE, NP + "smartPixelsNanoParams(process, brgbl={'angleScenarios': ['alpha']})",
       expect_fail="unknown angle scenario")
driver("noboth", BASE, NP + "smartPixelsNanoParams(process, brgbl={'angleScenarios': ['neither']})",
       expect_fail="read the both-angles BR-GBL sets")
driver("badkey", BASE, NP + "smartPixelsNanoParams(process, brgbl={'detectorScenarios': ['AAAI']})",
       expect_fail="unknown brgbl setting")
driver("notinstalled", BASE, NP + "smartPixelsNanoParams(process, brgbl={'payloadTraining': 'nosuchtraining'})",
       expect_fail="20 payload set(s) not installed")
driver("hnpar", BASE, "process.l1tTTTracksFromTrackletEmulation.Hnpar = 4; " + NP + "smartPixelsNanoParams(process)",
       expect_fail="5 expected")

print()
if _failures:
    print(f"RESULT: FAILED ({len(_failures)} failing check(s))")
    for f in _failures:
        print("  - " + f)
    sys.exit(1)
print("RESULT: PASSED (all checks green)")
sys.exit(0)
