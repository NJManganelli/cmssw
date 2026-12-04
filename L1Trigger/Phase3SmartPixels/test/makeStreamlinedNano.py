#!/usr/bin/env python3
"""One cmsRun job that writes one SmartPixels nano file per (detector scenario, tier): the common part runs once and only the modules that depend on a scenario's SmartPixels tracks are cloned.

  python3 makeStreamlinedNano.py --scenarios AAAA AAAI --tiers study tagger --filein file:<input> --events 10 --outdir <dir> -o streamlined_cfg.py

--tiers brgbl (the production tier, BR-GBL as the SmartPixels track) is one scenario alone (default AAAA, any but IIII),
with the BR-GBL set options of makeCrabTaggerTier.py: the job is the production recipe's single configuration, nothing
merged (no --workdir).
"""
import argparse
import json
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from makeSpixConfig import CAMPAIGNS  # noqa: E402
from makeCrabTaggerTier import (  # noqa: E402
    GEN, HEADS, POSTURE, addBRGBLOptions, brgblCustomise, brgblSettings, checkBRGBLOptions, model_files)

TIER_FLAVOURS = {"study": "@L1TSPStudyNanoV3", "tagger": "@L1TSPTaggerNanoV3", "brgbl": "@L1TSPStudyNanoBRGBL"}
OUTPUT = "NANOAODSIMoutput"
SEED = re.compile(r"^l1tSmartPixelsTrackProducer(Extended)?W")
UNSHARED = {"smartPixelsNano", "configurationMetadata", "nanoMetadata"}


def scenario_label(label, scen):
    return f"{label[:-5]}Scen{scen}Table" if label.endswith("Table") else f"{label}Scen{scen}"


def make_config(a, scen, tier, path):
    camp = CAMPAIGNS[a.campaign]
    flavours = [TIER_FLAVOURS[tier]] + (["@PHYS"] if a.phys else []) + [f"@SPActiveLayers{scen}"]
    custom = POSTURE + "; " + GEN[a.campaign] + ("; " + HEADS if a.heads else "")
    if a.refit_v3_payload:
        custom += f"; smartPixelsNanoParams(process, v3={{'payloadManifest': '{a.refit_v3_payload}'}})"
    if a.phys and camp["miniaod"]:
        custom += "; smartPixelsNanoParams(process, inputHasMiniAOD=True)"
    if tier == "brgbl":
        custom += brgblCustomise(a)
    cmd = ["cmsDriver.py", os.path.splitext(os.path.basename(path))[0], "-s", "NANO:" + "+".join(flavours),
           "--conditions", "auto:phase2_realistic_T35", "--geometry", camp["geometry"], "--era", camp["era"]] + \
        (["--procModifiers", ",".join(camp["modifiers"])] if camp["modifiers"] else []) + \
        ["--datatier", "NANOAODSIM", "--eventcontent", "NANOAODSIM", "--filein", a.filein,
         "--fileout", f"file:{os.path.join(a.outdir, f'{a.prefix}_{tier}_{scen}.root')}", "--python_filename", path,
         "-n", str(a.events), "--mc", "--nThreads", str(a.nThreads), "--no_exec", "--customise_commands", custom]
    with open(path + ".log", "w") as log:
        subprocess.run(cmd, check=True, stdout=log, stderr=subprocess.STDOUT)


def input_labels(pset):
    import FWCore.ParameterSet.Config as cms
    out = set()
    for name in pset.parameterNames_():
        p = getattr(pset, name)
        if isinstance(p, cms.InputTag):
            out.add(p.getModuleLabel())
        elif isinstance(p, cms.VInputTag):
            out |= {(t if isinstance(t, cms.InputTag) else cms.InputTag(str(t))).getModuleLabel() for t in p}
        elif isinstance(p, cms.PSet):
            out |= input_labels(p)
        elif isinstance(p, cms.VPSet):
            for sub in p:
                out |= input_labels(sub)
    return out


def path_modules(process, name):
    """The modules a path runs in order, without its associated tasks; refuses anything but a plain module list
    (the GT menu paths are one condition filter each)."""
    import FWCore.ParameterSet.Config as cms
    text = getattr(process, name).dumpPython()
    labels = [label for label in re.findall(r"process\.(\w+)", text) if not isinstance(getattr(process, label), cms.Task)]
    if "~" in text or "cms.ignore" in text or "cms.wait" in text or any(
            not isinstance(getattr(process, label), (cms.EDProducer, cms.EDFilter, cms.EDAnalyzer)) for label in labels):
        raise RuntimeError(f"path {name} is not a plain module list: {text.strip()}")
    return labels


def algo_paths(module):
    return {tok for algo in module.algorithms for tok in re.findall(r"[A-Za-z0-9_]+", algo.expression.value())}


def scheduled_modules(process):
    """The modules the job constructs: those on its scheduled paths and in the tasks associated with them."""
    paths = list(process.schedule) if process.schedule is not None else \
        list(process.paths_().values()) + list(process.endpaths_().values())
    names = set().union(*[set(path.moduleNames()) for path in paths])
    for task in (process.schedule.tasks() if process.schedule is not None else []):
        names |= set(task.moduleNames())
    return names


def dependent_modules(process):
    """The constructed modules that depend on the job's SmartPixels track producers, and the GT menu paths among them
    (a module the configuration defines but never schedules, e.g. a cfi template, is not cloned)."""
    run = scheduled_modules(process)
    mods = {label: m for label, m in {**process.producers_(), **process.filters_(), **process.analyzers_()}.items()
            if label in run}
    ins = {label: input_labels(m) for label, m in mods.items()}
    dep = {label for label, m in mods.items() if m.type_() == "L1SmartPixelsTrackProducer" and SEED.match(label)}
    if len(dep) != 2:
        raise RuntimeError(f"expected one prompt and one extended SmartPixels variant producer, found {sorted(dep)}")
    algos = [label for label, m in mods.items() if m.type_() == "L1GTAlgoBlockProducer"]
    menu = set(process.paths_()) & set().union(*[algo_paths(mods[label]) for label in algos])
    while True:
        new = {label for label in mods if label not in dep and ins[label] & dep}
        depPaths = {name for name in menu if set(path_modules(process, name)) & (dep | new)}
        new |= {label for label in algos if label not in dep and algo_paths(mods[label]) & depPaths}
        if not new:
            return dep, depPaths
        dep |= new


def dump_one(cfg, out_py, out_json):
    import importlib.util
    spec = importlib.util.spec_from_file_location("one_scenario_cfg", cfg)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    process = module.process
    from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNanoFlavours_cff import _validateComposition
    _validateComposition(process.smartPixelsNano)
    dep, paths = dependent_modules(process)
    with open(out_py, "w") as fh:
        fh.write(process.dumpPython())
    with open(out_json, "w") as fh:
        json.dump({"dependent": sorted(dep), "menuPaths": sorted(paths)}, fh, indent=1)


def load_dump(path):
    namespace = {}
    with open(path) as fh:
        exec(compile(fh.read(), path, "exec"), namespace)
    return namespace["process"]


def items(process):
    """Every named object a configuration runs or carries outside its paths, outputs and the unshared content (modules
    it defines but never constructs are left out)."""
    out, run = {}, scheduled_modules(process)
    for kind in ("producers_", "filters_", "analyzers_", "es_producers_", "es_sources_", "es_prefers_",
                 "services_", "psets_", "vpsets_", "looper_"):
        got = getattr(process, kind)()
        if isinstance(got, dict):
            out.update({(kind, k): v for k, v in got.items() if k not in UNSHARED
                        and (kind not in ("producers_", "filters_", "analyzers_") or k in run)})
    for name in ("source", "maxEvents", "options", "maxLuminosityBlocks"):
        if hasattr(process, name):
            out[("top", name)] = getattr(process, name)
    return out


def same(x, y):
    return x.dumpPython() == y.dumpPython()


def table_labels(process, labels):
    """The labels among `labels` whose products a nano output keeps: table producers and the GT bits' converter."""
    return {label for label in labels if label.endswith("Table")
            or getattr(process, label).type_() == "P2GTTriggerResultsConverter"}


def merge(a, confs):
    import FWCore.ParameterSet.Config as cms
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_cff import _mapInputTags
    base_scen, base_tier = a.scenarios[0], a.tiers[0]
    P = load_dump(confs[base_scen, base_tier]["dump"])
    dep0 = set(confs[base_scen, base_tier]["dependent"])
    shared = {k: v for k, v in items(P).items() if k[1] not in dep0}
    procs = {}
    for (scen, tier), c in confs.items():
        Q = P if (scen, tier) == (base_scen, base_tier) else load_dump(c["dump"])
        procs[scen, tier] = Q
        dep = set(c["dependent"])
        qi = items(Q)
        mine = {k: v for k, v in qi.items() if k[1] not in dep}
        if set(mine) != set(shared):
            raise RuntimeError(f"{scen} {tier}: shared content differs from {base_scen} {base_tier}: "
                               f"only here {sorted(k[1] for k in set(mine) - set(shared))}, "
                               f"missing {sorted(k[1] for k in set(shared) - set(mine))}")
        bad = sorted(k[1] for k in mine if not same(mine[k], shared[k]))
        if bad:
            raise RuntimeError(f"{scen} {tier}: shared modules configured differently from {base_scen} {base_tier}: {bad}")
        if tier != a.tiers[0]:
            first = procs[scen, a.tiers[0]]
            diff = sorted(label for label in dep if not same(getattr(Q, label), getattr(first, label)))
            if set(c["dependent"]) != set(confs[scen, a.tiers[0]]["dependent"]) or diff:
                raise RuntimeError(f"{scen}: tier {tier} differs from tier {a.tiers[0]} outside its output: {diff}")

    meta, ownMeta = {}, {}
    for (scen, tier), Q in procs.items():
        ownMeta[scen, tier] = set(Q.nanoMetadata.strings.parameterNames_())
        for key in ownMeta[scen, tier]:
            value = getattr(Q.nanoMetadata.strings, key).value()
            if meta.setdefault(key, value) != value:
                raise RuntimeError(f"nanoMetadata {key}: {meta[key]!r} vs {value!r} ({scen} {tier})")
    for key, value in meta.items():
        setattr(P.nanoMetadata.strings, key, cms.string(value))

    renamed, keptLabels = {base_scen: {label: label for label in dep0}}, {}
    for scen in a.scenarios[1:]:
        Q = procs[scen, a.tiers[0]]
        dep = set(confs[scen, a.tiers[0]]["dependent"])
        rename = {label: scenario_label(label, scen) for label in dep}
        renamed[scen] = rename
        clones = []
        for label in sorted(dep):
            if hasattr(P, rename[label]):
                raise RuntimeError(f"{scen}: the clone label {rename[label]} exists already")
            module = getattr(Q, label).clone()
            _mapInputTags(module, rename)
            setattr(P, rename[label], module)
            clones.append(getattr(P, rename[label]))
        task = cms.Task(*clones)
        setattr(P, f"smartPixelsScen{scen}Task", task)
        menu = confs[scen, a.tiers[0]]["menuPaths"]
        for name in menu:
            labels = path_modules(Q, name)
            path = cms.Path(*[getattr(P, rename.get(label, label)) for label in labels], task)
            setattr(P, f"{name}Scen{scen}", path)
            P.schedule.append(path)
        for label in dep:
            module = getattr(P, rename[label])
            if module.type_() == "L1GTAlgoBlockProducer":
                for algo in module.algorithms:
                    # an algorithm without a name is named after its expression: keep the one-scenario name
                    if not getattr(algo, "name", cms.string("")).value():
                        algo.name = cms.string(algo.expression.value())
                    algo.expression = re.sub(r"[A-Za-z0-9_]+",
                                             lambda m: f"{m.group(0)}Scen{scen}" if m.group(0) in menu else m.group(0),
                                             algo.expression.value())
    for scen in a.scenarios:
        keptLabels[scen] = table_labels(P, renamed[scen].values())

    template = getattr(P, OUTPUT)
    for scen in a.scenarios:
        for tier in a.tiers:
            Q = procs[scen, tier]
            rename = renamed[scen]
            cmds = []
            for cmd in getattr(Q, OUTPUT).outputCommands:
                action, _, product = cmd.partition(" ")
                fields = product.split("_")
                if len(fields) == 4 and fields[1] in rename:
                    fields[1] = rename[fields[1]]
                cmds.append(f"{action} {'_'.join(fields)}")
            cmds += [f"drop *_{label}_*_*" for other in a.scenarios if other != scen for label in sorted(keptLabels[other])]
            cmds += [f"drop nanoaodUniqueString_nanoMetadata_{key}_*" for key in sorted(set(meta) - ownMeta[scen, tier])]
            fileName = getattr(Q, OUTPUT).fileName.value()
            if (scen, tier) == (base_scen, base_tier):
                template.outputCommands = cms.untracked.vstring(*cmds)
                continue
            label = f"nano{tier[0].upper()}{tier[1:]}Scen{scen}Output"
            out = template.clone(fileName=cms.untracked.string(fileName), outputCommands=cms.untracked.vstring(*cmds))
            setattr(P, label, out)
            endpath = cms.EndPath(out, getattr(P, f"smartPixelsScen{scen}Task")) if scen != base_scen else cms.EndPath(out)
            setattr(P, label + "_step", endpath)
            P.schedule.append(endpath)
    return P, renamed


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scenarios", nargs="+", default=None,
                    help="detector scenarios (character k = ILk and IDk; IIII = the OT-only passthrough); the first "
                         "is the base; default: the seven of the refit tiers, AAAA for brgbl")
    ap.add_argument("--tiers", nargs="+", default=["study", "tagger"], choices=sorted(TIER_FLAVOURS))
    ap.add_argument("--phys", action="store_true", help="add the regular nano (@PHYS) to every tier")
    ap.add_argument("--campaign", default="d121", choices=sorted(CAMPAIGNS))
    ap.add_argument("--filein", default="file:placeholder.root")
    ap.add_argument("--events", type=int, default=-1)
    ap.add_argument("--nThreads", type=int, default=4)
    ap.add_argument("--outdir", default=".", help="where the job writes its files")
    ap.add_argument("--prefix", default="nano", help="output file names <prefix>_<tier>_<scenario>.root")
    ap.add_argument("--workdir", default="streamlined_work", help="the per-(scenario, tier) configurations")
    ap.add_argument("--refit-v3-payload", default=None,
                    help="the refit v3 payload manifest (FileInPath form) of every scenario of the job; default: the "
                         "producer's (smartPixelsNanoParams v3)")
    ap.add_argument("--heads", default=None, help="the track heads' model directory (SPEC.md layout): every tier carries "
                    "the heads; default: no heads")
    addBRGBLOptions(ap)
    ap.add_argument("-o", "--output", help="the merged configuration")
    ap.add_argument("--dump-one", nargs=3, metavar=("CFG", "DUMP", "JSON"), help=argparse.SUPPRESS)
    a = ap.parse_args(argv)
    if a.dump_one:
        return dump_one(*a.dump_one)
    if not a.output:
        ap.error("-o/--output is required")
    if "brgbl" in a.tiers:
        a.scenarios = a.scenarios or ["AAAA"]
        if a.tiers != ["brgbl"] or len(a.scenarios) != 1 or a.phys or a.heads or a.refit_v3_payload:
            raise SystemExit("--tiers brgbl: the BR-GBL production tier alone, one scenario, without --phys, --heads "
                             "or --refit-v3-payload (the job is the production recipe's configuration)")
    checkBRGBLOptions(a, a.scenarios or [], "brgbl" in a.tiers)
    if "brgbl" in a.tiers:
        scen = a.scenarios[0]
        make_config(a, scen, "brgbl", a.output)
        with open(a.output) as fh:
            text = fh.read()
        with open(a.output, "w") as fh:
            fh.write(f"# makeStreamlinedNano.py: scenario {scen}, tier brgbl (the production recipe), campaign "
                     f"{a.campaign}, BR-GBL sets {brgblSettings(a) or 'the default'}\n" + text)
        sys.stderr.write(f"wrote {a.output}: the production tier, {scen}\n")
        return 0
    a.scenarios = a.scenarios or ["AAAA", "AAAI", "IAAA", "AAII", "IAAI", "IIAA", "IIII"]
    if len(set(a.scenarios)) != len(a.scenarios) or any(not re.fullmatch("[AI]{4}", s) for s in a.scenarios):
        raise SystemExit(f"--scenarios: distinct four-letter A/I patterns, got {a.scenarios}")
    if a.phys and not CAMPAIGNS[a.campaign]["miniaod"]:
        raise SystemExit(f"--phys reads MINIAOD products; campaign {a.campaign} has none (RECO+PAT in the job is not "
                         "part of this tool)")
    os.makedirs(a.workdir, exist_ok=True)
    staged = []
    if a.heads:
        import shutil
        for scen in a.scenarios:
            for src, flat in model_files(a.heads, scen):
                dst = os.path.join(os.path.dirname(os.path.abspath(a.output)), os.path.basename(flat))
                if dst not in staged:
                    shutil.copyfile(src, dst)
                    staged.append(dst)
    confs = {}
    for scen in a.scenarios:
        for tier in a.tiers:
            stem = os.path.join(a.workdir, f"{a.prefix}_{tier}_{scen}")
            make_config(a, scen, tier, stem + "_cfg.py")
            subprocess.run([sys.executable, os.path.abspath(__file__), "--dump-one", stem + "_cfg.py",
                            stem + "_dump.py", stem + "_dep.json"], check=True)
            with open(stem + "_dep.json") as fh:
                confs[scen, tier] = dict(json.load(fh), dump=stem + "_dump.py")
    P, renamed = merge(a, confs)
    with open(a.output, "w") as fh:
        fh.write(f"# makeStreamlinedNano.py: scenarios {' '.join(a.scenarios)}, tiers {' '.join(a.tiers)}"
                 f"{', with @PHYS' if a.phys else ''}, campaign {a.campaign}\n")
        if staged:
            fh.write(f"# track heads from {a.heads}: {len(staged)} model files beside this file; run cmsRun in its directory\n")
        fh.write(P.dumpPython())
    with open(os.path.splitext(a.output)[0] + "_scenarios.json", "w") as fh:
        json.dump({**{s: {"dependent": len(r), "renamed": r} for s, r in renamed.items()},
                   **({"heads_model_files": [os.path.basename(p) for p in staged]} if staged else {})}, fh, indent=1)
    sys.stderr.write(f"wrote {a.output}: {len(a.scenarios)} scenarios x {len(a.tiers)} tiers\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
