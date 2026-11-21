#!/usr/bin/env python3
"""One cmsRun job, one SmartPixels nano file per (detector scenario, tier): the "streamlined production".

The common, expensive part (input, OT stub -> DTC -> tracklet rebuild and its truth, the SmartPixels cluster and
rec-hit chain, the calorimeter / muon / generator inputs and every table built from them) runs once. Each detector
scenario adds only what depends on its SmartPixels tracks: the two refit producers and their truth associators, the
track-dependent L1 emulation (GTT, vertexing, PF / Puppi, jets and taggers, e/gamma, track muons, sums, GT), and the
tables built from them. Each output file holds exactly the products of that scenario's one-scenario job.

How the job is made (no producer or flavour changes; nothing is written by hand):
  1. one configuration per (scenario, tier) with today's recipe (cmsDriver, NANO:@<tier flavour>+@SPActiveLayers<s>,
     the canonical posture of makeCrabTaggerTier.py), each loaded and dumped in its own interpreter;
  2. per scenario, the modules that depend on its SmartPixels track producers (InputTags followed forward, plus the GT
     algo block, which reads its menu paths by name);
  3. the merge: the first scenario's configuration as it is; for every other scenario its dependent modules cloned
     with a "Scen<s>" suffix (before "Table" for table producers), its GT menu paths cloned with suffixed path names
     and the algo block re-pointed at them (the algorithm names, hence the L1_*_final bits, stay canonical); one
     NanoAODOutputModule per (scenario, tier) with that configuration's output commands mapped to the clones, plus
     drops of every other scenario's tables, GT bits and nanoMetadata strings.
The merge refuses unless every constructed module outside the dependent sets, every ES module, service and top-level
PSet is identical in all configurations, and the tiers of a scenario differ only in their output, nanoMetadata and the
tier-only modules (TIER_ONLY_TYPES: the tagger tier's track heads, --heads), which only that tier's outputs keep.

  python3 makeStreamlinedNano.py --scenarios AAAA AAAI IAAA AAII IAAI IIAA IIII --tiers study tagger \\
      --filein file:<input> --events 10 --outdir <dir> -o streamlined_cfg.py [--phys] [--campaign d121|spring24] \\
      [--heads <models directory>] [--refit-v3-payload <manifest>]

--heads: the tagger tier carries the track heads (addSmartPixelsTrackHeads, as makeCrabTaggerTier.py --heads); the
model files every scenario needs are copied, flat, beside the merged configuration, and cmsRun runs in that directory.

The first scenario is the base. The per-(scenario, tier) configurations stay in --workdir: run alone, they are the
one-scenario jobs the outputs must equal.
"""
import argparse
import json
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from makeSpixConfig import CAMPAIGNS  # noqa: E402
from makeCrabTaggerTier import POSTURE, GEN, HEADS, model_files  # noqa: E402

TIER_FLAVOURS = {"study": "@L1TSPStudyNanoV3", "tagger": "@L1TSPTaggerNanoV3"}
OUTPUT = "NANOAODSIMoutput"
SEED = re.compile(r"^l1tSmartPixelsTrackProducer(Extended)?W")
# per-configuration content that is not shared: the composition record, the cmsDriver annotation, the file metadata
UNSHARED = {"smartPixelsNano", "configurationMetadata", "nanoMetadata"}
# modules allowed in one tier's configuration only (the tagger tier's track heads)
TIER_ONLY_TYPES = {"L1SmartPixelsTrackHeadsTableProducer"}


def scenario_label(label, scen):
    return f"{label[:-5]}Scen{scen}Table" if label.endswith("Table") else f"{label}Scen{scen}"


# ---------------------------------------------------------------------------
# 1. one configuration per (scenario, tier)
# ---------------------------------------------------------------------------
def make_config(a, scen, tier, path):
    camp = CAMPAIGNS[a.campaign]
    flavours = [TIER_FLAVOURS[tier]] + (["@PHYS"] if a.phys else []) + [f"@SPActiveLayers{scen}"]
    custom = POSTURE + "; " + GEN[a.campaign] + ("; " + HEADS if a.heads and tier == "tagger" else "")
    if a.refit_v3_payload:
        custom += f"; smartPixelsNanoParams(process, v3={{'payloadManifest': '{a.refit_v3_payload}'}})"
    if a.phys and camp["miniaod"]:
        custom += "; smartPixelsNanoParams(process, inputHasMiniAOD=True)"
    cmd = ["cmsDriver.py", os.path.splitext(os.path.basename(path))[0], "-s", "NANO:" + "+".join(flavours),
           "--conditions", "auto:phase2_realistic_T35", "--geometry", camp["geometry"], "--era", camp["era"]] + \
        (["--procModifiers", ",".join(camp["modifiers"])] if camp["modifiers"] else []) + \
        ["--datatier", "NANOAODSIM", "--eventcontent", "NANOAODSIM", "--filein", a.filein,
         "--fileout", f"file:{os.path.join(a.outdir, f'{a.prefix}_{tier}_{scen}.root')}", "--python_filename", path,
         "-n", str(a.events), "--mc", "--nThreads", str(a.nThreads), "--no_exec", "--customise_commands", custom]
    with open(path + ".log", "w") as log:
        subprocess.run(cmd, check=True, stdout=log, stderr=subprocess.STDOUT)


# ---------------------------------------------------------------------------
# 2. dump one configuration and its scenario-dependent modules (own interpreter)
# ---------------------------------------------------------------------------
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


# ---------------------------------------------------------------------------
# 3. the merge
# ---------------------------------------------------------------------------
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
    procs = {k: P if k == (base_scen, base_tier) else load_dump(c["dump"]) for k, c in confs.items()}
    # tier-only modules: constructed in one tier's configuration of a scenario and not in its others
    mods = {k: {label for (kind, label) in items(Q) if kind in ("producers_", "filters_", "analyzers_")}
            for k, Q in procs.items()}
    tierOnly = {}
    for (scen, tier) in confs:
        common = set.intersection(*[mods[scen, t] for t in a.tiers])
        tierOnly[scen, tier] = mods[scen, tier] - common
        bad = sorted(label for label in tierOnly[scen, tier] if getattr(procs[scen, tier], label).type_() not in TIER_ONLY_TYPES)
        if bad:
            raise RuntimeError(f"{scen} {tier}: modules only in this tier that are not tier-only types: {bad}")
    depAll = {scen: set().union(*[confs[scen, t]["dependent"] for t in a.tiers]) for scen in a.scenarios}
    dep0 = depAll[base_scen]
    shared = {k: v for k, v in items(P).items() if k[1] not in dep0}
    for (scen, tier), c in confs.items():
        Q = procs[scen, tier]
        dep = set(c["dependent"])
        qi = items(Q)
        mine = {k: v for k, v in qi.items() if k[1] not in dep and k[1] not in tierOnly[scen, tier]}
        if set(mine) != set(shared):
            raise RuntimeError(f"{scen} {tier}: shared content differs from {base_scen} {base_tier}: "
                               f"only here {sorted(k[1] for k in set(mine) - set(shared))}, "
                               f"missing {sorted(k[1] for k in set(shared) - set(mine))}")
        bad = sorted(k[1] for k in mine if not same(mine[k], shared[k]))
        if bad:
            raise RuntimeError(f"{scen} {tier}: shared modules configured differently from {base_scen} {base_tier}: {bad}")
        if tier != a.tiers[0]:
            first = procs[scen, a.tiers[0]]
            dep, dep1 = dep - tierOnly[scen, tier], set(confs[scen, a.tiers[0]]["dependent"]) - tierOnly[scen, a.tiers[0]]
            diff = sorted(label for label in dep if not same(getattr(Q, label), getattr(first, label)))
            if dep != dep1 or diff:
                raise RuntimeError(f"{scen}: tier {tier} differs from tier {a.tiers[0]} outside its output: {diff}")

    tierTask = {}
    for tier in a.tiers:
        added = []
        for scen in a.scenarios:
            for label in sorted(tierOnly[scen, tier]):
                module = getattr(procs[scen, tier], label)
                if label not in depAll[scen]:                     # scenario-independent: one module for all scenarios
                    ref = getattr(procs[base_scen, tier], label, None)
                    if ref is None or not same(module, ref):
                        raise RuntimeError(f"{scen} {tier}: tier-only module {label} differs from {base_scen}'s")
                if scen == base_scen and not hasattr(P, label):
                    setattr(P, label, module.clone())
                    added.append(getattr(P, label))
        if added:
            tierTask[tier] = cms.Task(*added)
            setattr(P, f"smartPixelsTier{tier[0].upper()}{tier[1:]}Task", tierTask[tier])

    # nanoMetadata: one producer, each file keeps the strings of its own configuration
    meta, ownMeta = {}, {}
    for (scen, tier), Q in procs.items():
        ownMeta[scen, tier] = set(Q.nanoMetadata.strings.parameterNames_())
        for key in ownMeta[scen, tier]:
            value = getattr(Q.nanoMetadata.strings, key).value()
            if meta.setdefault(key, value) != value:
                raise RuntimeError(f"nanoMetadata {key}: {meta[key]!r} vs {value!r} ({scen} {tier})")
    for key, value in meta.items():
        setattr(P.nanoMetadata.strings, key, cms.string(value))

    # the dependent modules of every other scenario, cloned
    renamed, keptLabels = {base_scen: {label: label for label in dep0}}, {}
    for scen in a.scenarios[1:]:
        Q = procs[scen, a.tiers[0]]
        dep = depAll[scen]
        rename = {label: scenario_label(label, scen) for label in dep}
        renamed[scen] = rename
        clones = []
        for label in sorted(dep):
            if hasattr(P, rename[label]):
                raise RuntimeError(f"{scen}: the clone label {rename[label]} exists already")
            module = getattr(next(procs[scen, t] for t in a.tiers if label in confs[scen, t]["dependent"]), label).clone()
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
    # the tables of tier-only modules, by the (scenario, tier) whose configuration has them
    ownTierTables = {(scen, tier): table_labels(P, {renamed[scen].get(label, label) for label in tierOnly[scen, tier]})
                     for (scen, tier) in confs}
    allTierTables = set().union(*ownTierTables.values())

    # one output per (scenario, tier)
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
            cmds += [f"drop *_{label}_*_*" for label in sorted(allTierTables - ownTierTables[scen, tier])
                     if f"drop *_{label}_*_*" not in cmds]
            cmds += [f"drop nanoaodUniqueString_nanoMetadata_{key}_*" for key in sorted(set(meta) - ownMeta[scen, tier])]
            fileName = getattr(Q, OUTPUT).fileName.value()
            if (scen, tier) == (base_scen, base_tier):
                template.outputCommands = cms.untracked.vstring(*cmds)
                continue
            label = f"nano{tier[0].upper()}{tier[1:]}Scen{scen}Output"
            out = template.clone(fileName=cms.untracked.string(fileName), outputCommands=cms.untracked.vstring(*cmds))
            setattr(P, label, out)
            tasks = ([getattr(P, f"smartPixelsScen{scen}Task")] if scen != base_scen else []) + \
                ([tierTask[tier]] if tier in tierTask else [])
            endpath = cms.EndPath(out, *tasks)
            setattr(P, label + "_step", endpath)
            P.schedule.append(endpath)
    return P, renamed


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--scenarios", nargs="+", default=["AAAA", "AAAI", "IAAA", "AAII", "IAAI", "IIAA", "IIII"],
                    help="detector scenarios (character k = ILk and IDk; IIII = the OT-only passthrough); the first "
                         "is the base")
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
    ap.add_argument("--heads", default=None, help="the track heads' model directory (SPEC.md layout): the tagger tier "
                    "carries the heads; default: no heads")
    ap.add_argument("-o", "--output", help="the merged configuration")
    ap.add_argument("--dump-one", nargs=3, metavar=("CFG", "DUMP", "JSON"), help=argparse.SUPPRESS)
    a = ap.parse_args(argv)
    if a.dump_one:
        return dump_one(*a.dump_one)
    if not a.output:
        ap.error("-o/--output is required")
    if len(set(a.scenarios)) != len(a.scenarios) or any(not re.fullmatch("[AI]{4}", s) for s in a.scenarios):
        raise SystemExit(f"--scenarios: distinct four-letter A/I patterns, got {a.scenarios}")
    if a.phys and not CAMPAIGNS[a.campaign]["miniaod"]:
        raise SystemExit(f"--phys reads MINIAOD products; campaign {a.campaign} has none (RECO+PAT in the job is not "
                         "part of this tool)")
    if a.heads and "tagger" not in a.tiers:
        raise SystemExit("--heads: the heads are a tagger-tier content; add --tiers tagger")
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
