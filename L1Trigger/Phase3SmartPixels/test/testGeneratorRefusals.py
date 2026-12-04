#!/usr/bin/env python3
"""Unit test of the job generators' tier checks, which refuse before any cmsDriver call: the BR-GBL production tier
(makeCrabTaggerTier.py --tier brgbl, makeStreamlinedNano.py --tiers brgbl) is AAAA alone, without heads, @PHYS, a refit
payload or another tier; its payload tarball source (both options, root:// or https://, a sha256, no payload set in the
area's external folder); and the job wrapper's text."""
import os
import shutil
import subprocess
import sys
import tarfile
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import makeCrabTaggerTier  # noqa: E402
import makeStreamlinedNano  # noqa: E402

failures = []


def refused(tool, argv, words):
    try:
        tool.main(argv)
        msg = None
    except SystemExit as e:
        msg = str(e)
    ok = msg is not None and words in msg
    print(f"[{'ok' if ok else 'FAIL'}] {tool.__name__} {' '.join(argv)} -> {msg!r}")
    if not ok:
        failures.append(argv)


refused(makeCrabTaggerTier, ["--tier", "brgbl", "--campaign", "d121", "--masks", "AAAI"], "AAAA BR-GBL sets only")
refused(makeCrabTaggerTier, ["--tier", "brgbl", "--campaign", "d121", "--masks", "AAAA", "AAAI"], "AAAA BR-GBL sets only")
refused(makeCrabTaggerTier, ["--tier", "brgbl", "--campaign", "d121", "--heads", "models"], "no track heads")
for extra in (["--tiers", "brgbl", "study"], ["--tiers", "brgbl", "--scenarios", "AAAI"],
              ["--tiers", "brgbl", "--phys"], ["--tiers", "brgbl", "--heads", "models"],
              ["--tiers", "brgbl", "--refit-v3-payload", "x/manifest.json"]):
    refused(makeStreamlinedNano, extra + ["-o", "unused_cfg.py"], "--tiers brgbl")
SHA = "0f" * 32
for argv, words in ((["--payloadTarball", "https://x/p.tgz", "--payloadSha256", SHA], "are for --tier brgbl"),
                    (["--tier", "brgbl", "--payloadTarball", "https://x/p.tgz"], "go together"),
                    (["--tier", "brgbl", "--payloadTarball", "file:///p.tgz", "--payloadSha256", SHA], "root:// or https://"),
                    (["--tier", "brgbl", "--payloadTarball", "https://x/p.tgz", "--payloadSha256", "abc"], "64 lower-case")):
    refused(makeCrabTaggerTier, argv + ["--campaign", "d121"], words)
area = tempfile.mkdtemp(prefix="crabguard_")
os.makedirs(os.path.join(area, "external", "arch", "data", makeCrabTaggerTier.PAYLOAD_DATA, "brgbl_v1_x"))
saved = {k: os.environ.get(k) for k in ("CMSSW_BASE", "SCRAM_ARCH")}
os.environ.update(CMSSW_BASE=area, SCRAM_ARCH="arch")
refused(makeCrabTaggerTier, ["--tier", "brgbl", "--campaign", "d121", "--payloadTarball", "root://e/p.tgz",
                             "--payloadSha256", SHA], "external folder")
for k, v in saved.items():
    if v is None:
        os.environ.pop(k)
    else:
        os.environ[k] = v
shutil.rmtree(area)

text = makeCrabTaggerTier.brgblJobScript("root://e//store/p.tgz", SHA, ["a/manifest.json", "b/manifest.json"])
for want in ('xrdcp -f --retry 3 "root://e//store/p.tgz"', f'[ "$got" = "{SHA}" ]', "exit 80", "exit 81", "exit 82",
             "for m in a/manifest.json b/manifest.json", "cmsRun -j FrameworkJobReport.xml -p PSet.py"):
    ok = want in text
    print(f"[{'ok' if ok else 'FAIL'}] the wrapper has {want!r}")
    if not ok:
        failures.append(want)
https = makeCrabTaggerTier.brgblJobScript("https://w/p.tgz", SHA, [])
ok = 'curl -fsSL --retry 3 -o brgbl_payloads.tgz "https://w/p.tgz"' in https
print(f"[{'ok' if ok else 'FAIL'}] an https source is fetched with curl")
if not ok:
    failures.append("curl")
# the wrapper run with stand-ins for xrdcp and cmsRun: each exit, and cmsRun's status passed on
work = tempfile.mkdtemp(prefix="crabwrap_")
os.makedirs(os.path.join(work, "set_a"))
open(os.path.join(work, "set_a", "manifest.json"), "w").write("{}")
tgz = os.path.join(work, "payloads.tgz")
with tarfile.open(tgz, "w:gz") as tf:
    tf.add(os.path.join(work, "set_a"), arcname="set_a")
good = subprocess.run(["sha256sum", tgz], capture_output=True, text=True).stdout.split()[0]
bin_ = os.path.join(work, "bin")
os.makedirs(bin_)
open(os.path.join(bin_, "xrdcp"), "w").write(f'#!/bin/bash\n[ -n "$FAIL_FETCH" ] && exit 1\ncp {tgz} "${{@: -1}}"\n')
open(os.path.join(bin_, "cmsRun"), "w").write("#!/bin/bash\nexit 7\n")
for f in ("xrdcp", "cmsRun"):
    os.chmod(os.path.join(bin_, f), 0o755)
have = [makeCrabTaggerTier.PAYLOAD_DATA + "/set_a/manifest.json"]
for name, sha, need, env, want in (("fetch fails", good, have, {"FAIL_FETCH": "1"}, 82),
                                   ("wrong sha256", "0" * 64, have, {}, 80),
                                   ("a set missing", good, have + [makeCrabTaggerTier.PAYLOAD_DATA + "/set_b/manifest.json"], {}, 81),
                                   ("complete", good, have, {}, 7)):
    run = tempfile.mkdtemp(dir=work)
    script = os.path.join(run, "job.sh")
    open(script, "w").write(makeCrabTaggerTier.brgblJobScript("root://e//p.tgz", sha, need))
    env_ = dict(os.environ, PATH=bin_ + os.pathsep + os.environ["PATH"], CMSSW_BASE=os.path.join(run, "base"),
                SCRAM_ARCH="arch", **env)
    got = subprocess.run(["bash", script], cwd=run, env=env_, capture_output=True).returncode
    ok = got == want
    print(f"[{'ok' if ok else 'FAIL'}] the wrapper, {name}: exit {got} (expected {want})")
    if not ok:
        failures.append(name)
shutil.rmtree(work)
if failures:
    print(f"testGeneratorRefusals: FAILED ({len(failures)})")
    sys.exit(1)
print("testGeneratorRefusals: passed")
