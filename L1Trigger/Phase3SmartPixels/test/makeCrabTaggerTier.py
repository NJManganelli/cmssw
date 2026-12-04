#!/usr/bin/env python3
"""Generate CRAB tasks, one per detector mask, for a SmartPixels nano tier; nothing is queried or submitted.

  python3 makeCrabTaggerTier.py --inputDataset /PRIMARY/PROCESSED/TIER [--tier tagger|brgbl]
                                [--masks <masks>] [--heads <models directory>] [--campaign d121|spring24]

--tier brgbl (the production tier, BR-GBL as the SmartPixels track) writes one task per mask (any but IIII), each with
the BR-GBL sets of that detector scenario: by default the nano's (every quantization x angle scenario, the cap
scenarios both-angles only, of the training BRGBL_PAYLOAD_TRAINING, whose sets are AAAA only, so another mask needs
--brgblPayloadTraining), or those of --brgblQuantScenarios, --brgblAngleScenarios (keeping both-angles) and
--brgblPayloadTraining; tasks with these options carry them in their names. The payload sets are outside the CRAB sandbox: --payloadTarball (root:// or https://) and
--payloadSha256 name a tarball of them, which each job fetches, checks and unpacks before cmsRun (the wrapper
brgbl_job.sh, which checks the task's own sets). Without them the tool writes the pset and the CRAB config, the config
refuses to be loaded and the tool exits with 3. The area must not hold the payload sets in its external folder, which
the sandbox carries.

The 2024 production (one task per mask):
  makeCrabTaggerTier.py --tier brgbl --campaign spring24 --masks AAAA AAAI IAAA --brgblQuantScenarios trunc4444 \
    --brgblAngleScenarios both-angles --brgblPayloadTraining elements_pre4v4 --payloadTarball <url> \
    --payloadSha256 <sha256> --inputDataset <Phase2Spring24 GEN-SIM-DIGI-RAW-MINIAOD>
"""
import argparse
import hashlib
import os
import re
import shutil
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from makeCrabUnifiedNano import DATASET_UNSET, primary_name, sanitize  # noqa: E402
from makeSpixConfig import CAMPAIGNS  # noqa: E402

POSTURE = ("import DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNano_cff as p3nano; "
           "from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNanoFlavours_cff import smartPixelsNanoParams; "
           "smartPixelsNanoParams(process, trackInputMode='rebuildTracksFromStubs', extendedTracks=True, "
           "promptHnpar=5, angleSource='emu')")
GEN = {"d121": "process = p3nano.produceMiniAODGenInputs(process)",
       "spring24": "process = p3nano.customiseSpring24Inputs(process)"}
HEADS = ("from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNanoFlavours_cff import addSmartPixelsTrackHeads; "
         "addSmartPixelsTrackHeads(process, '.', flat=True)")
PLACEHOLDER = "file:placeholder.root"
# tier: composition, description, default masks
TIERS = {"tagger": ("@L1TSPTaggerNanoV3", "SmartPixels tagger pseudo-nano tier", ["AAAA", "AAAI", "IAAA", "IIII"]),
         "brgbl": ("@L1TSPStudyNanoBRGBL", "SmartPixels production tier, BR-GBL", ["AAAA"])}
EXIT_NO_PAYLOAD_SOURCE = 3
NO_BRGBL_PAYLOAD_SOURCE = ("the BR-GBL payload sets are outside the CRAB sandbox: give --payloadTarball and "
                           "--payloadSha256, or the task cannot be submitted")
PAYLOAD_DATA = "L1Trigger/Phase3SmartPixels/data"
# the wrapper's exits before cmsRun
EXIT_FETCH, EXIT_SHA256, EXIT_MISSING = 82, 80, 81
CAMPAIGN_OF_PROCESSED = {"d121": re.compile(r"_STD_D121_"), "spring24": re.compile(r"^Phase2Spring24")}


def campaign_of(dataset, campaign=None):
    """The campaign of a task from the dataset name alone: MINIAOD presence from the data tier, the campaign from the processed-dataset name; an explicit campaign overrides the inference and is still checked against the tier."""
    if not dataset:
        if campaign is None:
            raise SystemExit("makeCrabTaggerTier: no --inputDataset to infer the campaign from: give --inputDataset "
                             "/PRIMARY/PROCESSED/TIER, or --campaign for a task without a dataset (TODO marker)")
        return campaign
    parts = dataset.split("/")
    if len(parts) != 4 or parts[0] or not all(parts[1:]):
        raise SystemExit(f"makeCrabTaggerTier: malformed --inputDataset {dataset!r}: expected /PRIMARY/PROCESSED/TIER")
    processed, tier = parts[2], parts[3]
    inferred = [c for c, pattern in CAMPAIGN_OF_PROCESSED.items() if pattern.search(processed)]
    if len(inferred) > 1:
        raise SystemExit(f"makeCrabTaggerTier: {dataset} matches several campaigns {inferred}: give --campaign")
    if campaign is None:
        if not inferred:
            raise SystemExit(f"makeCrabTaggerTier: no campaign is known for the processed dataset {processed!r} "
                             f"(known: {sorted(CAMPAIGN_OF_PROCESSED)}): give --campaign")
        campaign = inferred[0]
    miniaod = "MINIAOD" in tier
    if miniaod != CAMPAIGNS[campaign]["miniaod"]:
        expected = "a tier with MINIAOD (GEN-SIM-DIGI-RAW-MINIAOD)" if CAMPAIGNS[campaign]["miniaod"] else \
            "a tier without MINIAOD (GEN-SIM-DIGI-RAW)"
        raise SystemExit(f"makeCrabTaggerTier: campaign {campaign} takes {expected}; {dataset} has the tier {tier}")
    return campaign


def model_files(models, mask):
    """The model files a mask's job reads: the OT heads, and the SmartPixels heads of a refit mask."""
    from DPGAnalysis.Phase3SmartPixelsNanoAOD.l1tPh3SmartPixelsNanoFlavours_cff import (
        TRACK_HEADS, trackHeadModelFile)
    out = []
    for head, _ in TRACK_HEADS:
        out.append(("OT", "IIII", "all", head))
        if mask != "IIII":
            out += [("SmartPixels", mask, w, head) for w in ("prompt", "displaced")]
    return [(trackHeadModelFile(models, *k), trackHeadModelFile(".", *k, flat=True)) for k in out]


def installedPayloadSets(base, arch):
    """The BR-GBL payload folders in an area's external data folder, which sendExternalFolder would ship."""
    d = os.path.join(base, "external", arch, "data", PAYLOAD_DATA)
    return sorted(n for n in os.listdir(d) if n.startswith("brgbl_v1_")) if os.path.isdir(d) else []


def brgblSettings(a):
    """The brgbl={...} settings the BR-GBL set options give (empty: the nano's default sets)."""
    return {k: v for k, v in (("quantScenarios", a.brgblQuantScenarios), ("angleScenarios", a.brgblAngleScenarios),
                              ("payloadTraining", a.brgblPayloadTraining)) if v is not None}


def brgblCustomise(a):
    """The customise command of the BR-GBL set options ('' without them)."""
    return f"; smartPixelsNanoParams(process, brgbl={brgblSettings(a)!r})" if brgblSettings(a) else ""


def brgblTag(a):
    """A name tag of the BR-GBL set options ('' without them), so that tasks of other sets get other names."""
    parts = ([a.brgblPayloadTraining] if a.brgblPayloadTraining else []) + (a.brgblQuantScenarios or []) + \
        (a.brgblAngleScenarios or [])
    tag = "_".join(parts)
    return "" if not parts else "_" + (tag if len(tag) <= 40 else hashlib.sha256(tag.encode()).hexdigest()[:8])


def brgblSets(a):
    """The quantization scenarios, angle scenarios and training of the sets: the options, else the nano's defaults
    (@L1TSPStudyNanoBRGBL sets no BR-GBL setting of its own)."""
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_brgbl_cff import (
        BRGBL_ANGLE_SCENARIOS, BRGBL_PAYLOAD_TRAINING, BRGBL_QUANT_SCENARIOS)
    return (a.brgblQuantScenarios or BRGBL_QUANT_SCENARIOS, a.brgblAngleScenarios or BRGBL_ANGLE_SCENARIOS,
            a.brgblPayloadTraining or BRGBL_PAYLOAD_TRAINING)


def checkBRGBLOptions(a, masks, brgbl):
    """Refuses BR-GBL set options without the brgbl tier and, with it, a mask without a surface, sets the nano
    would refuse, and another mask than AAAA with a training of AAAA sets only."""
    if not brgbl:
        if brgblSettings(a):
            raise SystemExit("--brgblQuantScenarios, --brgblAngleScenarios and --brgblPayloadTraining are for the "
                             "brgbl tier")
        return
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_brgbl_cff import (
        BRGBL_BARE_TRAININGS, BRGBL_DETECTORS, checkBRGBLScenarios)
    bad = [m for m in masks if m not in BRGBL_DETECTORS]
    if bad:
        raise SystemExit(f"the brgbl tier: a mask is four letters A or I with a surface on, not {bad[0]!r}")
    if a.brgblPayloadTraining is not None and not re.fullmatch(r"[A-Za-z0-9_]+", a.brgblPayloadTraining):
        raise SystemExit(f"--brgblPayloadTraining: letters, digits and _, not {a.brgblPayloadTraining!r}")
    quants, angles, training = brgblSets(a)
    try:
        checkBRGBLScenarios(quants, angles)
    except ValueError as e:
        raise SystemExit(str(e))
    if "both-angles" not in angles:
        raise SystemExit("--brgblAngleScenarios: the downstream chains read the both-angles sets; keep 'both-angles'")
    if training in BRGBL_BARE_TRAININGS and any(m != "AAAA" for m in masks):
        raise SystemExit(f"the training {training!r} has AAAA sets only: give --brgblPayloadTraining for "
                         f"{[m for m in masks if m != 'AAAA']}")


def brgblManifests(a, mask):
    """The payload manifests of a mask's BR-GBL sets."""
    from L1Trigger.Phase3SmartPixels.customizeSmartPixels_brgbl_cff import brgblPayloadManifest, brgblQuantAngles
    quants, angles, training = brgblSets(a)
    return [brgblPayloadManifest(q, an, training, mask) for q, an in brgblQuantAngles(quants, angles)]


def addBRGBLOptions(ap):
    ap.add_argument("--brgblQuantScenarios", nargs="+", default=None,
                    help="the brgbl tier: the quantization scenarios of the BR-GBL sets; default: the nano's")
    ap.add_argument("--brgblAngleScenarios", nargs="+", default=None,
                    help="the brgbl tier: the angle scenarios (with both-angles); default: the nano's")
    ap.add_argument("--brgblPayloadTraining", default=None,
                    help="the brgbl tier: the payload training; default: the nano's (BRGBL_PAYLOAD_TRAINING)")


def brgblJobScript(url, sha256, manifests):
    """The job's wrapper: fetch the payload tarball, check its sha256, unpack it into the job area's external data
    folder (on CMSSW_SEARCH_PATH), check every set's manifest, then cmsRun."""
    fetch = (f'xrdcp -f --retry 3 "{url}" brgbl_payloads.tgz' if url.startswith("root://")
             else f'curl -fsSL --retry 3 -o brgbl_payloads.tgz "{url}"')
    need = " ".join(manifests)
    return f"""#!/bin/bash
# BR-GBL payload sets for this job: {url}
D="$CMSSW_BASE/external/$SCRAM_ARCH/data/{PAYLOAD_DATA}"
{fetch} || {{ echo "BR-GBL payload tarball: fetch failed" >&2; exit {EXIT_FETCH}; }}
got=$(sha256sum brgbl_payloads.tgz | cut -d' ' -f1)
[ "$got" = "{sha256}" ] || {{ echo "BR-GBL payload tarball sha256 mismatch: expected {sha256}, got $got" >&2; exit {EXIT_SHA256}; }}
mkdir -p "$D" && tar -xzf brgbl_payloads.tgz -C "$D" && rm -f brgbl_payloads.tgz || {{ echo "BR-GBL payload tarball: unpacking failed" >&2; exit {EXIT_MISSING}; }}
for m in {need}; do
  [ -f "$CMSSW_BASE/external/$SCRAM_ARCH/data/$m" ] || {{ echo "BR-GBL payload set missing after unpacking: $m" >&2; exit {EXIT_MISSING}; }}
done
cmsRun -j FrameworkJobReport.xml -p PSet.py
"""


def task(a, mask):
    """One mask's pset and CRAB config in <workDir>/<mask>/; returns the CRAB config path."""
    wd = os.path.join(a.workDir, mask)
    os.makedirs(wd, exist_ok=True)
    tag = f"SP{mask}"
    stem = f"{a.tier}tier"
    pset = os.path.join(wd, f"{stem}_{tag}_cfg.py")
    custom = POSTURE + "; " + GEN[a.campaign] + ("; " + HEADS if a.heads else "") + brgblCustomise(a)
    camp = CAMPAIGNS[a.campaign]
    composition = f"NANO:{TIERS[a.tier][0]}+@SPActiveLayers{mask}"
    cmd = ["cmsDriver.py", f"{stem}_{tag}_cfg", "-s", composition,
           "--conditions", "auto:phase2_realistic_T35", "--geometry", camp["geometry"], "--era", camp["era"]] + \
        (["--procModifiers", ",".join(camp["modifiers"])] if camp["modifiers"] else []) + \
        ["--datatier", "NANOAODSIM", "--eventcontent", "NANOAODSIM",
         "--filein", PLACEHOLDER, "--fileout", f"file:{stem}.root", "--python_filename", pset,
         "-n", "-1", "--mc", "--nThreads", str(a.numCores), "--no_exec", "--customise_commands", custom]
    subprocess.run(cmd, check=True)

    inputs = []
    if a.heads:
        for src, flat in model_files(a.heads, mask):
            dst = os.path.join(wd, os.path.basename(flat))
            shutil.copyfile(src, dst)
            inputs.append(dst)

    script = None
    if a.payloadTarball:
        script = os.path.join(wd, "brgbl_job.sh")
        with open(script, "w") as fh:
            fh.write(brgblJobScript(a.payloadTarball, a.payloadSha256, brgblManifests(a, mask)))
        os.chmod(script, 0o755)

    primary = primary_name(a.inputDataset)
    payloadTag = f"_p{a.payloadSha256[:12]}" if a.payloadTarball else ""
    request = sanitize(f"{a.requestName or stem}_{a.outLFNDirBase.rstrip('/').split('/')[-1]}_{tag}{brgblTag(a)}"
                       f"{payloadTag}_"
                       f"{primary}")[:100]
    wanted = {"d121": "a post-cms-sw/cmssw#51503 PU200 D121 RelVal (GEN-SIM-DIGI-RAW)",
              "spring24": "a Phase2Spring24 sample (GEN-SIM-DIGI-RAW-MINIAOD)"}[a.campaign]
    lines = ([] if a.inputDataset else
             [f"# TODO: config.Data.inputDataset is EMPTY ({DATASET_UNSET}): fill in {wanted}",
              "#       after a DAS query with the physicist's go.", ""]) + [
        f"# Auto-generated by makeCrabTaggerTier.py -- {TIERS[a.tier][1]}, one mask per task, campaign {a.campaign}",
        f"#   composition: {composition}{'  + track heads' if a.heads else ''}"] + (
        [f"#   BR-GBL sets: {brgblSettings(a) or 'the default'}"] if a.tier == "brgbl" else []) + (
        [f"raise RuntimeError({'makeCrabTaggerTier: ' + NO_BRGBL_PAYLOAD_SOURCE!r})"]
        if a.tier == "brgbl" and not script else []) + [
        "from CRABClient.UserUtilities import config",
        "config = config()",
        "",
        f"config.General.requestName = {request!r}",
        "config.General.workArea = 'crab_projects'",
        "config.General.transferOutputs = True",
        "config.General.transferLogs = True",
        "",
        "config.JobType.pluginName = 'Analysis'",
        f"config.JobType.psetName = {os.path.abspath(pset)!r}"] + (
        [f"config.JobType.scriptExe = {os.path.abspath(script)!r}"] if script else []) + [
        f"config.JobType.numCores = {a.numCores}",
        f"config.JobType.maxMemoryMB = {a.maxMemoryMB}",
        "config.JobType.allowUndistributedCMSSW = True",
        "config.JobType.sendExternalFolder = True",
        f"config.JobType.inputFiles = {[os.path.abspath(f) for f in inputs]!r}",
        "",
        f"config.Data.inputDBS = {a.inputDBS!r}",
        f"config.Data.inputDataset = {a.inputDataset!r}",
        "config.Data.splitting = 'FileBased'",
        f"config.Data.unitsPerJob = {a.unitsPerJob}" + (f"\nconfig.Data.totalUnits = {a.totalUnits}" if a.totalUnits else ""),
        f"config.Data.outLFNDirBase = {a.outLFNDirBase!r}",
        "config.Data.publication = False",
        f"config.Data.outputDatasetTag = {request!r}",
        "",
        f"config.Site.storageSite = {a.storageSite!r}",
        "",
    ]
    crab = os.path.join(wd, f"crab_{request}.py")
    with open(crab, "w") as fh:
        fh.write("\n".join(lines))
    sys.stderr.write(f"{mask}: wrote {pset} and {crab} ({len(inputs)} model files staged)\n")
    return crab


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--campaign", default=None, choices=sorted(CAMPAIGNS),
                    help="d121 (CMSSW_20 RelVals) or spring24 (the old Phase2Spring24 samples, CMSSW_17 area); "
                         "default: inferred from --inputDataset (campaign_of)")
    ap.add_argument("--tier", default="tagger", choices=sorted(TIERS),
                    help="tagger: the refit-v3 tagger tier; brgbl: the production tier (BR-GBL)")
    ap.add_argument("--masks", nargs="+", default=None,
                    help="one task per mask; default: the tier's masks (tagger: AAAA AAAI IAAA and IIII, the "
                         "passthrough control with OT heads only; brgbl: AAAA, any but IIII)")
    addBRGBLOptions(ap)
    ap.add_argument("--heads", default=None, help="the heads' model directory (SPEC.md layout); default: no heads")
    ap.add_argument("--inputDataset", default="", help="DBS dataset; default empty (TODO marker)")
    ap.add_argument("--outLFNDirBase", default=None, help="default: /store/user/lpcsmartpixelscms/<tier>tier/v1")
    ap.add_argument("--storageSite", default="T3_US_FNALLPC")
    ap.add_argument("--inputDBS", default="global")
    ap.add_argument("--unitsPerJob", type=int, default=1)
    ap.add_argument("--totalUnits", type=int, default=0)
    ap.add_argument("--numCores", type=int, default=4)
    ap.add_argument("--maxMemoryMB", type=int, default=10000)
    ap.add_argument("--requestName", default=None, help="request name prefix (default <tier>tier)")
    ap.add_argument("--workDir", default=None, help="where the psets, staged models and configs go (default "
                    "crab_<tier>tier)")
    ap.add_argument("--payloadTarball", default=None, help="--tier brgbl: the payload tarball, root:// or https://")
    ap.add_argument("--payloadSha256", default=None, help="--tier brgbl: the tarball's sha256")
    a = ap.parse_args(argv)
    a.outLFNDirBase = a.outLFNDirBase or f"/store/user/lpcsmartpixelscms/{a.tier}tier/v1"
    a.workDir = a.workDir or f"crab_{a.tier}tier{brgblTag(a)}"
    a.masks = a.masks or TIERS[a.tier][2]
    if a.tier == "brgbl" and a.heads:
        raise SystemExit("makeCrabTaggerTier: --tier brgbl has no track heads")
    if len(set(a.masks)) != len(a.masks):
        raise SystemExit(f"makeCrabTaggerTier: --masks without repeats, not {a.masks}")
    checkBRGBLOptions(a, a.masks, a.tier == "brgbl")
    if (a.payloadTarball or a.payloadSha256) and a.tier != "brgbl":
        raise SystemExit("makeCrabTaggerTier: --payloadTarball and --payloadSha256 are for --tier brgbl")
    if bool(a.payloadTarball) != bool(a.payloadSha256):
        raise SystemExit("makeCrabTaggerTier: --payloadTarball and --payloadSha256 go together")
    if a.payloadTarball:
        if not re.fullmatch(r"(root|https)://[A-Za-z0-9._~:/?=&%+@-]+", a.payloadTarball):
            raise SystemExit(f"makeCrabTaggerTier: --payloadTarball must be a root:// or https:// path of plain "
                             f"characters, not {a.payloadTarball!r}")
        if not re.fullmatch("[0-9a-f]{64}", a.payloadSha256):
            raise SystemExit("makeCrabTaggerTier: --payloadSha256 is 64 lower-case hexadecimal digits")
        if not os.environ.get("CMSSW_BASE") or not os.environ.get("SCRAM_ARCH"):
            raise SystemExit("makeCrabTaggerTier: --payloadTarball needs the CMSSW environment (cmsenv)")
        installed = installedPayloadSets(os.environ["CMSSW_BASE"], os.environ["SCRAM_ARCH"])
        if installed:
            raise SystemExit(f"makeCrabTaggerTier: this area holds {len(installed)} BR-GBL payload sets in its "
                             "external folder, which the CRAB sandbox would carry; submit from an area without them "
                             "(the jobs fetch them from --payloadTarball)")
    a.campaign = campaign_of(a.inputDataset, a.campaign)
    sys.stderr.write(f"campaign {a.campaign}\n")
    for mask in a.masks:
        task(a, mask)
    sys.stderr.write("nothing queried or submitted\n")
    if a.tier == "brgbl" and not a.payloadTarball:
        sys.stderr.write(f"makeCrabTaggerTier: {NO_BRGBL_PAYLOAD_SOURCE}\n")
        return EXIT_NO_PAYLOAD_SOURCE
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
