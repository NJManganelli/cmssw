#!/usr/bin/env python3
"""Configuration checks of the quantization scenarios stored simultaneously (@SPQuantTrackSetsSlim / Full;
doc-archive/four-variant-embedding/PLAN.md section 4, configuration refusals, and package 5), on configurations made
by cmsDriver (--no_exec) with the canonical posture:

 (a) every tag order gives the same derived variant producers, each equal to its canonical producer except the
     declared keys (QUANT_VARIANT_KEYS), and a later smartPixelsNanoParams setting reaches them;
 (b) every FlatTable producer label ends in Table; the tier with the tag holds every table of the tier without it;
 (c) the slim sets carry no truth column producer input (no clusterTable, no otTruthTable);
 (d) refusals: an unknown quantization scenario, angleSource other than emu, the full-precision cluster table next
     to the emulator, two forms, a malformed headsAbsent entry, a set without heads and without headsAbsent.
Run inside the container with the development area's environment:
  python3 $CMSSW_BASE/src/L1Trigger/Phase3SmartPixels/test/testQuantScenariosConfig.py
"""
import json
import os
import subprocess
import sys
import tempfile

if len(sys.argv) == 3 and sys.argv[1] == "--summarize":
    sys.path.insert(0, os.path.join(os.environ["CMSSW_BASE"], "src/L1Trigger/Phase3SmartPixels/test"))

sys.path.insert(0, os.path.join(os.environ["CMSSW_BASE"], "src/L1Trigger/Phase3SmartPixels/test"))
from makeCrabTaggerTier import POSTURE, GEN  # noqa: E402
from makeSpixConfig import CAMPAIGNS  # noqa: E402

_failures = []
TMP = tempfile.mkdtemp(prefix="quantcfg_")


def check(cond, msg):
    print(("  ok:   " if cond else "  FAIL: ") + msg)
    if not cond:
        _failures.append(msg)


def driver(name, flavours, custom="", expect_fail=None):
    camp = CAMPAIGNS["d121"]
    path = os.path.join(TMP, name + "_cfg.py")
    cmd = ["cmsDriver.py", name, "-s", "NANO:" + "+".join(flavours), "--conditions", "auto:phase2_realistic_T35",
           "--geometry", camp["geometry"], "--era", camp["era"], "--procModifiers", ",".join(camp["modifiers"]),
           "--datatier", "NANOAODSIM", "--eventcontent", "NANOAODSIM", "--filein", "file:placeholder.root",
           "--fileout", "file:" + os.path.join(TMP, name + ".root"), "--python_filename", path, "-n", "1", "--mc",
           "--no_exec", "--customise_commands", POSTURE + "; " + GEN["d121"] + (("; " + custom) if custom else "")]
    r = subprocess.run(cmd, capture_output=True, text=True)
    if expect_fail is not None:
        ok = r.returncode != 0 and expect_fail in (r.stdout + r.stderr)
        if not ok:  # cmsDriver may write the file; the error then shows when the process is loaded
            ok = _load_fails(path, expect_fail)
        check(ok, f"{name}: refused ({expect_fail})")
        return None
    if r.returncode != 0:
        check(False, f"{name}: cmsDriver failed: {(r.stdout + r.stderr)[-600:]}")
        return None
    return _load(path)


def _summary(path):
    """What the checks need from one configuration, from its own interpreter (cff-level objects are shared between
    processes made in one interpreter, so two configurations must not be loaded in the same one)."""
    r = subprocess.run([sys.executable, os.path.abspath(__file__), "--summarize", path], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(r.stdout + r.stderr)
    return json.loads(r.stdout.strip().splitlines()[-1])


def _summarize(path):
    import FWCore.ParameterSet.Config as cms
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import QUANT_TRUNC_SCENARIOS, quantScenarioSuffix, quantVariantDifferences
    ns = {}
    exec(open(path).read(), ns)
    p = ns["process"]
    p.dumpPython()
    from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNanoFlavours_cff import _validateComposition
    _validateComposition(p.smartPixelsNano)  # what cmsRun does when it fills the process description
    canon = "l1tSmartPixelsTrackProducerWseedlessRefitV3AAAA"
    scheduled = set()
    for pth in p.schedule:
        scheduled |= pth.moduleNames()
    out = {"producers": sorted(p.producers_()), "scheduled": sorted(scheduled),
           "output": list(p.NANOAODSIMoutput.outputCommands), "variants": {}, "tables": sorted(
        {m.name.value() for m in p.producers_().values() if isinstance(getattr(m, "name", None), cms.string)}),
        "table_labels": sorted(lab for lab, m in p.producers_().items() if m.type_().endswith("TableProducer"))}
    for q in QUANT_TRUNC_SCENARIOS:
        lab = canon + quantScenarioSuffix(q)
        if hasattr(p, lab):
            m = getattr(p, lab)
            out["variants"][q] = {"diff": quantVariantDifferences(p, canon, lab), "dump": m.dumpPython(),
                                  "recHits": m.smartPixelsRecHitInputTag.value(), "nsig": m.seedlessRefitV3.nsig.value()}
        Q = quantScenarioSuffix(q)
        r = getattr(p, f"l1tPh3SmartPixelsRefit{Q}Table", None)
        lk = getattr(p, f"l1tPh3SmartPixelsOTTrackLink{Q}Table", None)
        out.setdefault("slim", {})[q] = {"clusterTable": getattr(r, "clusterTable", cms.InputTag("")).getModuleLabel() if r is not None else None,
                                         "form": r.form.value() if r is not None else None,
                                         "otTruthTable": lk.otTruthTable.value() if lk is not None and hasattr(lk, "otTruthTable") else ""}
    out["canon_nsig"] = getattr(p, canon).seedlessRefitV3.nsig.value()
    print(json.dumps(out))


def _load(path):
    return _summary(path)


def _load_fails(path, text):
    try:
        _summary(path)
    except Exception as e:  # noqa: BLE001
        return text in str(e)
    return False


HEADS = "quantHeadsDir='/work/quant_dev/heads'"
PARAMS = f"smartPixelsNanoParams(process, quantCollections=['prompt'], {HEADS})"
BASE = ["@L1TSPStudyNanoV3"]

from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import (  # noqa: E402
    QUANT_TRUNC_SCENARIOS, QUANT_VARIANT_KEYS, deriveQuantVariantProducer, quantScenarioSuffix)

if len(sys.argv) == 3 and sys.argv[1] == "--summarize":
    _summarize(sys.argv[2])
    sys.exit(0)

print("[a] tag orders and derived variant producers")
procs = {
    "order1": driver("order1", BASE + ["@SPQuantTrackSetsSlim", "@SPActiveLayersAAAA"], PARAMS),
    "order2": driver("order2", BASE + ["@SPActiveLayersAAAA", "@SPQuantTrackSetsSlim"], PARAMS),
}
for name, p in procs.items():
    if p is None:
        continue
    for q in QUANT_TRUNC_SCENARIOS:
        v = p["variants"].get(q)
        check(v is not None, f"{name}: the {q} producer exists")
        if v is None:
            continue
        check(set(v["diff"]) <= set(QUANT_VARIANT_KEYS), f"{name}: the {q} producer differs only in the declared keys ({v['diff']})")
        check(v["recHits"] == f"spixSmartPixelsOutputs:{q}", f"{name}: the {q} producer reads the emulator's {q} rec hits")
    check(not any("ExtendedWseedlessRefitV3AAAATrunc" in x for x in p["producers"]),
          f"{name}: no extended variant producer (quantCollections prompt)")
if all(procs.values()):
    for q in QUANT_TRUNC_SCENARIOS:
        check(procs["order1"]["variants"][q]["dump"] == procs["order2"]["variants"][q]["dump"],
              f"both tag orders give the same {q} producer")
later = driver("later", BASE + ["@SPQuantTrackSetsSlim", "@SPActiveLayersAAAA"],
               PARAMS + "; smartPixelsNanoParams(process, v3={'nsig': 5.0})")
if later is not None:
    check(all(later["variants"][q]["nsig"] == 5.0 for q in QUANT_TRUNC_SCENARIOS) and later["canon_nsig"] == 5.0,
          "a later smartPixelsNanoParams setting reaches the canonical and the variant producers")

print("[b] labels and table sets")
plain = driver("plain", BASE + ["@SPActiveLayersAAAA"])
p = procs["order1"]
if p is not None and plain is not None:
    bad = [lab for lab in p["table_labels"] if not lab.endswith("Table")]
    bad_new = [lab for lab in bad if lab not in plain["table_labels"]]
    check(not bad_new, f"every table producer label the tag adds ends in Table (new offenders {bad_new}; "
                       f"already in the tier without the tag: {bad})")
    check(set(plain["tables"]) <= set(p["tables"]), "the tier with the tag holds every table of the tier without it")
    for q in QUANT_TRUNC_SCENARIOS:
        Q = quantScenarioSuffix(q)
        check(f"l1tPh3SmartPixelsTracks{Q}Table" in p["producers"] and f"l1tPh3SmartPixelsHeads{Q}Table" in p["producers"],
              f"the {q} track and heads tables exist")
    check("l1tPh3SmartPixelsHeadsNotruncfloatTable" in p["producers"], "the canonical notruncfloat heads table exists")
    unscheduled = sorted(set(p["producers"]) - set(plain["producers"]) - set(p["scheduled"]))
    check(not unscheduled, f"every module the tag adds is scheduled (not: {unscheduled})")

TEST_KEEP = "keep nanoaodFlatTable_spixSmartPixelsOutputs_*_*"
tests = {tier: driver(f"test{tier}", [flav, "@SPQuantTrackSetsSlim", "@SPActiveLayersAAAA"],
                      PARAMS + "; smartPixelsNanoParams(process, quantTestOutputs=True)")
         for tier, flav in (("study", BASE[0]), ("tagger", "@L1TSPTaggerNanoV3"))}
if all(tests.values()):
    check(TEST_KEEP in tests["study"]["output"] and TEST_KEEP not in tests["tagger"]["output"],
          "the TEST-ONLY cluster tables are kept in the study tier of a TEST job and not in its tagger tier")

print("[c] no truth inputs to the slim sets")
if p is not None:
    for q in QUANT_TRUNC_SCENARIOS:
        sl = p["slim"][q]
        check(sl["clusterTable"] == "" and sl["form"] == "slim", f"{q}: slim refit table without the cluster truth ({sl})")
        check(sl["otTruthTable"] in ("", None), f"{q}: OT-link table without the otlink truth copies")

print("[d] refusals")
import FWCore.ParameterSet.Config as cms  # noqa: E402
_pr = cms.Process("T")
try:
    deriveQuantVariantProducer(_pr, "nope", "trunc9999")
    check(False, "an unknown quantization scenario is refused")
except (ValueError, AttributeError) as e:
    check("trunc9999" in str(e) or isinstance(e, AttributeError), "an unknown quantization scenario is refused")
try:
    quantScenarioSuffix("trunc9999")
    check(False, "quantScenarioSuffix refuses an unknown scenario")
except ValueError:
    check(True, "quantScenarioSuffix refuses an unknown scenario")
driver("payloadsrc", BASE + ["@SPQuantTrackSetsSlim", "@SPActiveLayersAAAA"],
       PARAMS.replace("smartPixelsNanoParams(process, ", "smartPixelsNanoParams(process, angleSource='payload', "
                      "pixelavAngleSet='x', "), expect_fail="angleSource")
driver("closureprec", BASE + ["@SPQuantTrackSetsSlim", "@SPActiveLayersAAAA"],
       "process.l1tPh3SmartPixelsClusterTable.closurePrecision = cms.bool(True); " + PARAMS, expect_fail="closurePrecision")
driver("twoforms", BASE + ["@SPQuantTrackSetsSlim", "@SPQuantTrackSetsFull", "@SPActiveLayersAAAA"], PARAMS,
       expect_fail="two track-set forms")
driver("badabsent", BASE + ["@SPQuantTrackSetsSlim", "@SPActiveLayersAAAA"],
       "smartPixelsNanoParams(process, headsAbsent=['prompt:AAAA:trunc9999'])", expect_fail="headsAbsent")
driver("noheads", BASE + ["@SPQuantTrackSetsSlim", "@SPActiveLayersAAAA"],
       "smartPixelsNanoParams(process, quantCollections=['prompt'])", expect_fail="no heads for")

print()
if _failures:
    print(f"RESULT: FAILED ({len(_failures)} failing check(s))")
    for f in _failures:
        print("  - " + f)
    sys.exit(1)
print("RESULT: PASSED (all checks green)")
sys.exit(0)
