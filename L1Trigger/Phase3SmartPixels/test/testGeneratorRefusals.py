#!/usr/bin/env python3
"""Unit test of the job generators' tier checks, which refuse before any cmsDriver call: the BR-GBL production tier
(makeCrabTaggerTier.py --tier brgbl, makeStreamlinedNano.py --tiers brgbl) is AAAA alone, without heads, @PHYS, a refit
payload or another tier."""
import os
import sys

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
if failures:
    print(f"testGeneratorRefusals: FAILED ({len(failures)})")
    sys.exit(1)
print("testGeneratorRefusals: passed")
