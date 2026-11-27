#!/usr/bin/env python3
"""Install a SmartPixels payload set into the area's external data folder, where edm::FileInPath finds its files as
L1Trigger/Phase3SmartPixels/data/<path>, and check every file's md5 against the set's manifest.json.
  cmsenv; python3 L1Trigger/Phase3SmartPixels/test/installSmartPixelsPayloads.py <payload set folder>
"""
import argparse
import hashlib
import json
import os
import shutil
import sys


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser(description="Install a SmartPixels payload set into the area's external data folder.")
    ap.add_argument("source", help="the payload set folder (holds manifest.json)")
    a = ap.parse_args()
    base, arch = os.environ.get("CMSSW_BASE"), os.environ.get("SCRAM_ARCH")
    if not base or not arch:
        sys.exit("CMSSW_BASE and SCRAM_ARCH are not set: run cmsenv in the area first")
    with open(os.path.join(a.source, "manifest.json")) as f:
        man = json.load(f)
    dst = os.path.join(base, "external", arch, "data", man["target"])
    for rel, entry in man["files"].items():
        out = os.path.join(dst, rel)
        os.makedirs(os.path.dirname(out), exist_ok=True)
        shutil.copyfile(os.path.join(a.source, rel), out)
        if md5(out) != entry["md5"]:
            sys.exit(f"{out}: md5 {md5(out)} differs from the manifest's {entry['md5']}")
    shutil.copyfile(os.path.join(a.source, "manifest.json"), os.path.join(dst, "manifest.json"))
    print(f"{len(man['files'])} files of payload set {man['version']} in {dst}, md5 checked")


if __name__ == "__main__":
    main()
