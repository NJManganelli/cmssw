"""Configuration checks of BR-GBL as the SmartPixels track (@SPBRGBL, @L1TSPStudyNanoBRGBL), on configurations made by
cmsDriver (--no_exec); without the default payload sets installed, every check runs but the payload acceptance
(the result says so):

 (a) the default: every quantization x angle scenario's set (the cap scenarios onetruncfloat and twotruncfloat
     both-angles only, on the emulator's capped outputs), its producers and tables scheduled, every table label
     ending in Table, the BR-GBL producers reading the prompt OT tracks and no truth product, each set its own payload
     and rec hits; no refit-v3 module or table; the OT track columns that TTTrack holds as doubles stored as doubles
     (also L1TExtTrack's, with the extended chain);
 (b) the downstream chains: the prompt consumers of the first chain read the notruncfloat both-angles set, each copy
     its scenario's set; the candidates link into each chain's L1TSmartPixelsTrack table; no extended table, the GT
     objects kept; with brgbl={'extendedChain': True} (given after the tags) the extended tables are back, their
     consumers on the OT extended tracks;
 (c) one chain (a single quantization scenario): no copy, the unsuffixed chain reads that scenario's set, no module or
     table of the default sets left; settings changed twice, with the candidate truth tables (which read the
     associators): every SmartPixels InputTag names a module of the job, one associator per chain, each of its own set;
 (d) a payload given through payloadManifests reaches both producers and the table; the cap scenarios stored
     without their chains (chainScenarios);
 (e) refusals: refit v3 and BR-GBL in one job, an unknown quantization or angle scenario, no both-angles set, an
     unknown setting, a payload set that is not installed, a prompt OT fit with another parameter count;
 (f) extended sets (extendedSets): the set on the OT extended tracks with its payload, its tables and the extended
     tracks' own (and nothing downstream of them) added to the default's, the metadata; the payload name, mvaAbsent, a
     cap scenario's emulator cap; on then off, with the extended chain on then off; refusals (not a list, an unknown
     scenario, an extended OT fit with another parameter count, extended tracks not rebuilt);
 (g) detector scenarios: the payload names with the detector scenario (the trainings without it bare, AAAA
     only); each producer names its set's detector and quantization scenarios; a job per single-pair-off mask reads
     that scenario's sets; refusals (an earlier training's other scenario, IIII outside the nano, where IIII is the
     passthrough control).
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
    BRGBL_QUANT_SCENARIOS, brgblPayloadManifest, brgblQuantAngles, missingPayloads)

_failures = []
TMP = None
TRUTH_WORDS = ("TrackingParticle", "MCTruth", "simSiPixelDigis", "mix", "TTTrackAssociator", "g4SimHits")
OT, OTX = "l1tTTTracksFromTrackletEmulation:Level1TTTracks", "l1tTTTracksFromExtendedTrackletEmulation:Level1TTTracks"
CONSUMERS = ("l1tPFTracksFromL1Tracks", "l1tGTTInputProducer", "gmtTkMuons", "l1tTkMuonsGmt")
EXT_CONSUMERS = ("l1tPFTracksFromL1TracksExtended", "l1tGTTInputProducerExtended", "DisplacedVertexProducer")
OT_DOUBLES = {"rInv", "phi", "tanL", "z0", "d0", "chi2XYRed", "chi2ZRed", "chi2BendRed", "trkMVA1"}
EXT_TABLES = ("L1TExtTrack", "L1ExtPuppiCand", "L1SC4NGJetCands", "L1puppiJetSC4NG", "L1puppiExtJetSC4", "L1ExtTrack",
              "L1DispVertex", "L1TSmartPixelsExt")


def check(cond, msg):
    print(("  ok:   " if cond else "  FAIL: ") + msg)
    if not cond:
        _failures.append(msg)


def summarize(path, validate):
    import FWCore.ParameterSet.Config as cms
    ns = {}
    exec(open(path).read(), ns)
    p = ns["process"]
    p.dumpPython()
    from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNanoFlavours_cff import _validateComposition
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_brgbl_cff import validateBRGBL
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import inputLabels
    _validateComposition(p.smartPixelsNano)
    if validate:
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
            tuple(CONSUMERS + EXT_CONSUMERS + ("l1tSC4JetCands", "l1tSC4NGJetCands", "l1tPh3SmartPixelsTracks")))},
        "strings": {lab: {n: getattr(getattr(p, lab), n).value() for n in getattr(p, lab).parameterNames_()
                          if isinstance(getattr(getattr(p, lab), n), cms.string)}
                    for lab in p.producers_() if lab.startswith(("l1tSC4JetCands", "l1tSC4NGJetCands")) and lab.endswith("Table")},
        "sets": list(p.smartPixelsBRGBL.sets),
        "emulatorCaps": {c.name.value(): c.capPerSubarea.value() for c in getattr(
            getattr(p, "spixSmartPixelsOutputs", None), "truncfloatCaps", [])},
        "missing": list(p.smartPixelsBRGBL.missing),
        "brgblTables": {lab: {n: getattr(m, n).value() for n in m.parameterNames_() if isinstance(getattr(m, n), cms.string)}
                        for lab, m in p.producers_().items() if lab.startswith("l1tSmartPixelsBRGBL")
                        and lab.endswith("Table") and lab in scheduled},
        "metaSets": p.nanoMetadata.strings.smartPixelsBRGBLSets.value(),
        "otColumns": {m.name.value(): {n: getattr(m.variables, n).type.value() for n in m.variables.parameterNames_()}
                      for lab, m in p.producers_().items() if lab in ("l1tTracksTable", "l1tExtTracksTable")
                      and lab in scheduled},
        "brgblTrackColumns": sorted({getattr(m.variables, n).type.value() for lab, m in p.producers_().items()
                                     if lab.startswith(("l1tSmartPixelsBRGBLTrack", "l1tSmartPixelsBRGBLExtTrack"))
                                     and lab.endswith("Table")
                                     for n in OT_DOUBLES}),
        "meta": p.nanoMetadata.strings.smartPixelsTrack.value()}))


def driver(name, flavours, custom="", expect_fail=None, posture=POSTURE):
    camp = CAMPAIGNS["d121"]
    path = os.path.join(TMP, name + "_cfg.py")
    cmd = ["cmsDriver.py", name, "-s", "NANO:" + "+".join(flavours), "--conditions", "auto:phase2_realistic_T35",
           "--geometry", camp["geometry"], "--era", camp["era"], "--procModifiers", ",".join(camp["modifiers"]),
           "--datatier", "NANOAODSIM", "--eventcontent", "NANOAODSIM", "--filein", "file:placeholder.root",
           "--fileout", "file:" + os.path.join(TMP, name + ".root"), "--python_filename", path, "-n", "1", "--mc",
           "--no_exec", "--customise_commands", posture + "; " + GEN["d121"] + (("; " + custom) if custom else "")]
    r = subprocess.run(cmd, capture_output=True, text=True)
    out = r.stdout + r.stderr
    if r.returncode == 0:
        s = subprocess.run([sys.executable, os.path.abspath(__file__), "--summarize", path]
                           + (["--validate"] if expect_fail is not None else []), capture_output=True, text=True)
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


if len(sys.argv) >= 3 and sys.argv[1] == "--summarize":
    summarize(sys.argv[2], "--validate" in sys.argv[3:])
    sys.exit(0)
missing = missingPayloads(brgblPayloadManifest(q, a) for q, a in brgblQuantAngles())
TMP = tempfile.mkdtemp(prefix="brgblcfg_")

NP = "from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNanoFlavours_cff import smartPixelsNanoParams; "
BASE = ["@L1TSPStudyNanoBRGBL", "@SPActiveLayersAAAA"]
SUFFIX = {"notruncfloat": "", "truncfloat": "Truncfloat", "trunc4744": "Trunc4744", "trunc4444": "Trunc4444",
          "onetruncfloat": "Onetruncfloat", "twotruncfloat": "Twotruncfloat"}
CAPQ = ("onetruncfloat", "twotruncfloat")
ANGLE = {"both-angles": "", "both-angles-local": "BothAnglesLocal", "bending-only": "BendingOnly",
         "non-bending-only": "NonBendingOnly", "neither": "Neither"}
default = driver("default", BASE)
if default:
    sets = [f"AAAA{SUFFIX[q]}{ANGLE[a]}" for q, a in brgblQuantAngles()]
    check(len(default["sets"]) == 22 and len(sets) == 22 and not any(s.startswith(tuple(f"AAAA:{q}:" for q in CAPQ))
                                                                   for s in default["sets"]),
          f"22 sets by default, the cap scenarios both-angles only {default['sets']}")
    labels = [lab for s in sets for lab in (f"l1tSmartPixelsBRGBLTrackProducer{s}", f"l1tSmartPixelsBRGBLTrackMVAProducer{s}",
                                            f"l1tSmartPixelsBRGBLTrack{s}Table", f"l1tSmartPixelsBRGBL{s}Table")]
    check(all(lab in default["scheduled"] for lab in labels), "every set's producers and tables are scheduled")
    check(all(lab.endswith("Table") for lab in default["tables"]), "every scheduled table label ends in Table")
    check(set(default["otColumns"]) == {"L1TTrack"} and all(
        (t == "double") == (n in OT_DOUBLES) for n, t in default["otColumns"]["L1TTrack"].items()),
          f"L1TTrack: {sorted(OT_DOUBLES)} as doubles, every other column as before")
    check(default["brgblTrackColumns"] == ["float"], "the BR-GBL track tables keep those columns as floats")
    ot = {lab: b["inputs"] for lab, b in default["brgbl"].items() if b["type"] == "L1SmartPixelsBRGBLTrackProducer"}
    check(len(ot) == 22 and all(OT in v for v in ot.values()), "every BR-GBL track producer reads the prompt OT tracks")
    bad = [lab for lab, b in default["brgbl"].items() if any(w in v for v in b["inputs"] for w in TRUTH_WORDS)]
    check(not bad, f"no BR-GBL module reads a truth product {bad}")
    for q, a in brgblQuantAngles():
        s = f"AAAA{SUFFIX[q]}{ANGLE[a]}"
        t = default["brgbl"][f"l1tSmartPixelsBRGBLTrackProducer{s}"]
        m = default["brgbl"][f"l1tSmartPixelsBRGBLTrackMVAProducer{s}"]
        payload = brgblPayloadManifest(q, a)
        recHits = "spixSmartPixelsRecHits" if q == "notruncfloat" else f"spixSmartPixelsOutputs:{q}"
        check(payload in t["inputs"] and payload in m["inputs"] and any(recHits in v for v in t["inputs"]),
              f"the set {s} reads its own payload and rec hits")
        check(all("detectorScenario = cms.string('AAAA')" in x["dump"]
                  and f"quantizationScenario = cms.string('{q}')" in x["dump"] for x in (t, m)),
              f"the set {s}'s producers name its detector and quantization scenarios")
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
    check(all(f"'{s}' <- AAAA:{q}" in default["meta"] for q, s in SUFFIX.items()), "the metadata names each chain's set")
    if missing:
        print(f"  acceptance not checked: {len(missing)} default payload set(s) not installed, e.g. {missing[0]}")
    else:
        check(default["missing"] == [], "every default payload set is installed and accepted")
    check(len(default["written"]) == len(set(default["written"])), "no SmartPixels or candidate table is written twice")
    check("L1TSmartPixelsTrackTrunc4744Stub" in default["names"], "a copied link table keeps <track table>Stub")
    check(not default["dangling"], f"every SmartPixels InputTag names a module of the job {default['dangling']}")
    check(default["emulatorCaps"] == {"onetruncfloat": 1, "twotruncfloat": 2}, "the emulator's caps 1 and 2 by default")
    check(not any(lab.startswith("l1tSmartPixelsBRGBLExt") for lab in default["producers"]), "no extended set by default")
    check(default["metaSets"] == ",".join(default["sets"]), "the metadata names the default sets")
    check(default["meta"].endswith("; no extended object; the GT's displaced track jets and HT come from the OT extended "
                                   "tracks with the chain's BR-GBL vertex"), "the metadata: no extended object")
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
                and any(lab.endswith(s) or lab.endswith(s + "Table") for s in SUFFIX.values() if s and s != "Trunc4744"))]
    check(not left, f"no module of the default sets or chains is left {left[:5]}")
    check(not any(n.endswith("Trunc4744") for n in one["names"] if not n.startswith("L1TSmartPixelsBRGBL")),
          "the one chain's tables are unsuffixed")
NOCAP = [q for q in BRGBL_QUANT_SCENARIOS if q not in CAPQ]
stored = driver("capsstored", BASE, NP + "smartPixelsNanoParams(process, brgbl={'chainScenarios': " + repr(NOCAP) + "})")
if stored:
    check(stored["sets"] == default["sets"] if default else len(stored["sets"]) == 22, "capsstored: the default's sets")
    for q in CAPQ:
        check(f"L1TSmartPixelsBRGBLTrack{SUFFIX[q]}" in stored["names"]
              and f"l1tPFTracksFromL1Tracks{SUFFIX[q]}" not in stored["inputs"],
              f"capsstored: the {q} set's tables are written, its chain is absent")
driver("badchain", BASE, NP + f"smartPixelsNanoParams(process, brgbl={{'quantScenarios': {NOCAP!r}, "
       "'chainScenarios': ['onetruncfloat']})",
       expect_fail="chainScenarios")
GIVEN = brgblPayloadManifest("trunc4744", training="canon_v6")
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
    check(set(extended["otColumns"]) == {"L1TTrack", "L1TExtTrack"} and all(
        (t == "double") == (n in OT_DOUBLES) for cols in extended["otColumns"].values() for n, t in cols.items()),
          "extendedChain: L1TExtTrack's OT columns as doubles too")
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
       expect_fail="22 payload set(s) not installed")
driver("canon_v6", BASE, NP + "smartPixelsNanoParams(process, brgbl={'payloadTraining': 'canon_v6'})",
       expect_fail="canon_v6_onetruncfloat")
nocap = driver("canon_v6nocap", BASE, NP + "smartPixelsNanoParams(process, brgbl={'payloadTraining': 'canon_v6', "
               f"'quantScenarios': {NOCAP!r}}})")
if nocap:
    check(len(nocap["sets"]) == 20 and nocap["emulatorCaps"] == {}
          and not any(lab.endswith(("Onetruncfloat", "Twotruncfloat")) for lab in nocap["producers"]),
          "the canon_v6 training without the cap scenarios: 20 sets, no cap module, no emulator cap")
CAPGIVEN = {q: brgblPayloadManifest(q) for q in CAPQ}
capsgiven = driver("capsgiven", BASE, NP + "smartPixelsNanoParams(process, brgbl={'payloadTraining': 'canon_v6', "
                   "'payloadManifests': {" + ", ".join(f"'AAAA:{q}': '{CAPGIVEN[q]}'" for q in CAPQ) + "}})")
if capsgiven:
    check(len(capsgiven["sets"]) == 22 and all(
        CAPGIVEN[q] in capsgiven["brgbl"][f"l1tSmartPixelsBRGBLTrackProducerAAAA{SUFFIX[q]}"]["inputs"] for q in CAPQ),
          "the cap scenarios' payloads given through payloadManifests reach their producers")
EXTGIVEN = brgblPayloadManifest("trunc4744")
EXTSET = NP + "smartPixelsNanoParams(process, brgbl={'extendedSets': ['trunc4744'], " \
    f"'payloadManifests': {{'AAAA:trunc4744:extended': '{EXTGIVEN}'}}}})"
EXTLABELS = ("l1tSmartPixelsBRGBLExtTrackProducerAAAATrunc4744", "l1tSmartPixelsBRGBLExtTrackMVAProducerAAAATrunc4744",
             "l1tSmartPixelsBRGBLExtAAAATrunc4744Table")
ext = driver("extsets", BASE, EXTSET)
if ext:
    t = ext["brgbl"].get(EXTLABELS[0])
    check(t is not None and OTX in t["inputs"] and "spixSmartPixelsOutputs:trunc4744" in t["inputs"]
          and all(EXTGIVEN in ext["brgbl"].get(lab, {"inputs": []})["inputs"] for lab in EXTLABELS),
          "extendedSets: the extended set reads the OT extended tracks and its rec hits, its payload on its three modules")
    check(all(lab in ext["scheduled"] for lab in EXTLABELS + ("l1tSmartPixelsBRGBLExtTrackAAAATrunc4744Table",
                                                               "l1tExtTracksTruthTable")),
          "extendedSets: its producers and tables, and the extended tracks' truth table, scheduled")
    sidecar = ext["brgblTables"].get("l1tSmartPixelsBRGBLExtAAAATrunc4744Table", {})
    check(sidecar.get("otTrackTableName") == "L1TExtTrack"
          and sidecar.get("surfaceTableName") == "L1TSmartPixelsBRGBLExtSurfaceTrunc4744",
          "extendedSets: its surface table, and its tracks link into L1TExtTrack")
    if default:
        added = set(ext["names"]) - set(default["names"])
        check(added == {"L1TSmartPixelsBRGBLExtTrackTrunc4744", "L1TSmartPixelsBRGBLExtTrackTrunc4744Cluster",
                        "L1TExtTrack", "L1TExtTrackStub"} and set(default["names"]) <= set(ext["names"]),
              f"extendedSets: the default's tables, its own and the extended tracks' (nothing downstream) {sorted(added)}")
    check(all((t_ == "double") == (n in OT_DOUBLES) for n, t_ in ext["otColumns"].get("L1TExtTrack", {"": ""}).items())
          and "L1TExtTrack" in ext["otColumns"], "extendedSets: L1TExtTrack's OT columns as doubles")
    check(ext["brgblTrackColumns"] == ["float"], "extendedSets: its track table keeps those columns as floats")
    check("AAAA:trunc4744:extended" in ext["metaSets"].split(","), "extendedSets: the metadata names the extended set")
    check("; of the extended objects only the OT extended tracks and their BR-GBL sets (no chain reads them);"
          in ext["meta"], "extendedSets: the metadata says which extended objects are written")
    check(not ext["dangling"] and len(ext["written"]) == len(set(ext["written"])),
          "extendedSets: no dangling SmartPixels InputTag, no table written twice")
extoff = driver("extoffagain", BASE, EXTSET + "; smartPixelsNanoParams(process, brgbl={'extendedSets': [], "
                "'payloadManifests': {}})")
if extoff and default:
    check(extoff["names"] == default["names"] and extoff["tables"] == default["tables"]
          and extoff["sets"] == default["sets"]
          and not any(lab.startswith("l1tSmartPixelsBRGBLExt") for lab in extoff["producers"])
          and "l1tExtTracksTruthTable" not in extoff["scheduled"],
          "extendedSets on, then off: the tables and sets of the default, no extended module")
extchain = driver("extchain", BASE, EXTSET + "; smartPixelsNanoParams(process, brgbl={'extendedChain': True}); "
                  "smartPixelsNanoParams(process, brgbl={'extendedChain': False})")
if extchain and ext:
    check(extchain["names"] == ext["names"] and extchain["tables"] == ext["tables"],
          "extendedSets with extendedChain on, then off: the tables of extendedSets")
withchain = driver("extwithchain", BASE, EXTSET + "; smartPixelsNanoParams(process, brgbl={'extendedChain': True})")
if withchain and extended:
    check(set(withchain["names"]) == set(extended["names"]) | {"L1TSmartPixelsBRGBLExtTrackTrunc4744",
                                                               "L1TSmartPixelsBRGBLExtTrackTrunc4744Cluster"},
          "extendedSets with extendedChain: the extended chain's tables and the extended set's")
absent = driver("extabsent", BASE, NP + "smartPixelsNanoParams(process, brgbl={'extendedSets': ['trunc4744'], "
                f"'payloadManifests': {{'AAAA:trunc4744:extended': '{EXTGIVEN}'}}, "
                "'mvaAbsent': ['AAAA:trunc4744:extended']})")
if absent:
    check("mvaAbsent = cms.bool(True)" in absent["brgbl"][EXTLABELS[1]]["dump"]
          and "mvaAbsent = cms.bool(False)" in absent["brgbl"]["l1tSmartPixelsBRGBLTrackMVAProducerAAAATrunc4744"]["dump"],
          "extendedSets: an extended key in mvaAbsent reaches the extended set's MVA producer only")
extcap = driver("extcap", BASE, NP + f"smartPixelsNanoParams(process, brgbl={{'quantScenarios': {NOCAP!r}, "
                "'extendedSets': ['onetruncfloat'], "
                f"'payloadManifests': {{'AAAA:onetruncfloat:extended': '{brgblPayloadManifest('onetruncfloat')}'}}}})")
if extcap:
    check(extcap["emulatorCaps"] == {"onetruncfloat": 1}
          and "spixSmartPixelsOutputs:onetruncfloat" in extcap["brgbl"]["l1tSmartPixelsBRGBLExtTrackProducerAAAAOnetruncfloat"]["inputs"],
          "extendedSets: a cap scenario's extended set alone gives the emulator its cap")
named = driver("extname", BASE, NP + "smartPixelsNanoParams(process, brgbl={'extendedSets': ['trunc4744'], "
               "'payloadTraining': 'elements_pre4v4'})")
if named:
    check("L1Trigger/Phase3SmartPixels/data/brgbl_v1_four_surface_integer_elements_pre4v4ext_AAAA_trunc4744/manifest.json"
          in named["brgbl"]["l1tSmartPixelsBRGBLExtTrackProducerAAAATrunc4744"]["inputs"],
          "extendedSets: the extended payload's name is <training>ext")
driver("extstring", BASE, NP + "smartPixelsNanoParams(process, brgbl={'extendedSets': 'trunc4744'})",
       expect_fail="the extended sets")
driver("extunknown", BASE, NP + "smartPixelsNanoParams(process, brgbl={'extendedSets': ['trunc9999']})",
       expect_fail="the extended sets")
DATA = "L1Trigger/Phase3SmartPixels/data/brgbl_v1_four_surface_integer_"
check(brgblPayloadManifest("trunc4444", training="elements_pre4v4", detector="AAAI")
      == DATA + "elements_pre4v4_AAAI_trunc4444/manifest.json"
      and brgblPayloadManifest("notruncfloat", "bending-only", "elements_pre4v4", "AAAA")
      == DATA + "elements_pre4v4_AAAA_angle_bending_only/manifest.json"
      and brgblPayloadManifest("trunc4444", training="canon_v6") == DATA + "canon_v6_trunc4444/manifest.json"
      and brgblPayloadManifest("trunc4444", training="elements", detector="AAAI")
      == DATA + "elements_AAAI_trunc4444/manifest.json"
      and brgblPayloadManifest("trunc4444", training="elements_pre4v4ext", detector="AAAI")
      == DATA + "elements_pre4v4ext_AAAI_trunc4444/manifest.json",
      "payload names: <training>_<det>_<kind>, an extended training's too; the bare trainings' AAAA sets without it")
try:
    import FWCore.ParameterSet.Config as cms
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_brgbl_cff import addSmartPixelsBRGBL
    addSmartPixelsBRGBL(cms.Process("T"), detectorScenarios=("IIII",))
    check(False, "BR-GBL with every surface switched off (IIII) is refused")
except ValueError as e:
    check("not IIII" in str(e), "BR-GBL with every surface switched off (IIII) is refused")
DETSETS = NP + ("smartPixelsNanoParams(process, brgbl={'quantScenarios': ['trunc4444'], 'angleScenarios': "
                "['both-angles'], 'payloadTraining': 'elements_pre4v4'})")
for det in ("IAAA", "AIAA", "AAIA", "AAAI"):
    job = driver("det" + det, ["@L1TSPStudyNanoBRGBL", f"@SPActiveLayers{det}"], DETSETS)
    if job:
        mods = [job["brgbl"].get(f"l1tSmartPixelsBRGBL{kind}Producer{det}Trunc4444", {"inputs": [], "dump": ""})
                for kind in ("Track", "TrackMVA")]
        name = DATA + f"elements_pre4v4_{det}_trunc4444/manifest.json"
        check(job["sets"] == [f"{det}:trunc4444"] and all(
            name in x["inputs"] and f"detectorScenario = cms.string('{det}')" in x["dump"]
            and "quantizationScenario = cms.string('trunc4444')" in x["dump"] for x in mods),
              f"{det}: its trunc4444 set reads {name} and names its scenarios")
        check("L1TSmartPixelsBRGBLTrackTrunc4444" in job["names"] and "L1PuppiCand" in job["names"]
              and not job["dangling"], f"{det}: the set's tables and its chain")
driver("detbare", ["@L1TSPStudyNanoBRGBL", "@SPActiveLayersAAAI"], expect_fail="have AAAA sets only")
driver("hnpar", BASE, "process.l1tTTTracksFromTrackletEmulation.Hnpar = 4; " + NP + "smartPixelsNanoParams(process)",
       expect_fail="5 expected")
driver("exthnpar", BASE, "process.l1tTTTracksFromExtendedTrackletEmulation.Hnpar = 4; " + EXTSET,
       expect_fail="the extended OT tracks are fitted with Hnpar=4")
driver("extnorebuild", BASE, EXTSET, expect_fail="which this job does not rebuild",
       posture=POSTURE.replace("extendedTracks=True", "extendedTracks=False"))
rebuilt = driver("extrebuilt", BASE, NP + "smartPixelsNanoParams(process, extendedTracks=False); " + EXTSET)
if rebuilt:
    check(EXTLABELS[0] in rebuilt["brgbl"], "extendedSets: accepted when the job rebuilds the extended tracks, whatever "
          "a later extendedTracks says")

print()
if _failures:
    print(f"RESULT: FAILED ({len(_failures)} failing check(s))")
    for f in _failures:
        print("  - " + f)
    sys.exit(1)
print("RESULT: PASSED (all checks green" + (f"; payload acceptance not checked, {len(missing)} default payload set(s) "
                                            "not installed)" if missing else ")"))
sys.exit(0)
