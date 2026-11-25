#!/usr/bin/env python3
"""Checks on the truth-dump parquet tables (truthDumpToParquet.py output). Prints a report; writes checks.json.

  python3 checkTruthDump.py OUTDIR [--pt-min 2]

1. entry/exit/mid points inside the sensor thickness and the active area, per source;
2. module -> global round trip: global_mid against centre + x*pixelav_x_axis + y*pixelav_y_axis + z*pixelav_z_axis;
3. sim hit against helix for the same crossing, particles above --pt-min GeV, hits made by the particle itself
   (not by an unsaved secondary), one hit in the (particle, module) pair: core width (half of the central 68 %
   interval) and full RMS of helix - sim hit, in the PixelAV cot alpha / cot beta, in the angles [rad] and in
   PixelAV x / y [cm]; also in pT bands at all pT (the helix source is used mostly below 1 GeV in pileup);
4. field direction: |B_pixelav_z| / |B| for barrel modules (field in the sensor plane -> ~0) and discs (-> ~1).
Streams the crossings row group by row group, so memory stays at one row group.
"""
import argparse
import json
import os

import numpy as np
import pyarrow.parquet as pq

TOL = 1e-4  # cm
COLS = (["event", "particle_key", "detId", "source", "pair_entries", "hit_by_secondary", "part", "surface"]
        + [f"pixelav_{w}{c}" for w in ("entry_", "exit_", "") for c in "xyz"] + [f"global_mid_{c}" for c in "xyz"]
        + [f"centre_{c}" for c in "xyz"] + [f"pixelav_{k}_axis_{c}" for k in "xyz" for c in "xyz"] + [f"pixelav_dir_{c}" for c in "xyz"]
        + ["pixelav_cot_alpha", "pixelav_cot_beta", "pixelav_alpha", "pixelav_beta",
           "helix_pixelav_cot_alpha", "helix_pixelav_cot_beta", "helix_pixelav_x", "helix_pixelav_y"])


def widths(d):
    d = np.asarray(d, dtype=np.float64)
    d = d[np.isfinite(d)]
    if len(d) == 0:
        return {"n": 0}
    lo, hi = np.quantile(d, [0.16, 0.84])
    return {"n": int(len(d)), "core_halfwidth_68": float(0.5 * (hi - lo)), "rms": float(np.sqrt(np.mean(d ** 2))),
            "median": float(np.median(d))}


def arr(b, k):
    return b.column(k).to_numpy(zero_copy_only=False)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("outdir")
    ap.add_argument("--pt-min", type=float, default=2.0)
    a = ap.parse_args()
    s = pq.read_table(os.path.join(a.outdir, "sensors.parquet")).to_pandas().set_index("detId")
    pt = pq.read_table(os.path.join(a.outdir, "particles.parquet"), columns=["event", "particle_key", "pt"]).to_pandas()
    pt = pt.set_index(["event", "particle_key"])["pt"]

    cont, rt_n, rt_max, rt, ang = {}, 0, 0.0, [], {}
    keep = {k: [] for k in ("part", "surface", "pt", "d_cota", "d_cotb", "d_a", "d_b", "d_x", "d_y")}
    for b in pq.ParquetFile(os.path.join(a.outdir, "crossings.parquet")).iter_batches(columns=COLS, batch_size=500_000):
        det = arr(b, "detId")
        geo = s.loc[det]
        src = b.column("source").dictionary_decode().to_numpy(zero_copy_only=False)
        half_t = 0.5 * geo["thickness"].to_numpy()
        hw, hl = 0.5 * geo["pixelav_active_x"].to_numpy(), 0.5 * geo["pixelav_active_y"].to_numpy()
        for name in ("sim hit", "helix", "charge only"):
            m = src == name
            if not m.any():
                continue
            r = cont.setdefault(name, {"entries": 0})
            r["entries"] += int(m.sum())
            for w, pre in (("entry", "entry_"), ("exit", "exit_"), ("mid", "")):
                lx, ly, lz = (arr(b, f"pixelav_{pre}{c}")[m] for c in "xyz")
                ok = np.isfinite(lz)
                r[f"{w}_finite"] = r.get(f"{w}_finite", 0) + int(ok.sum())
                r[f"{w}_outside_thickness"] = r.get(f"{w}_outside_thickness", 0) + int(
                    np.sum(np.abs(lz[ok]) > half_t[m][ok] + TOL))
                r[f"{w}_outside_active_area"] = r.get(f"{w}_outside_active_area", 0) + int(
                    np.sum((np.abs(lx[ok]) > hw[m][ok] + TOL) | (np.abs(ly[ok]) > hl[m][ok] + TOL)))
        loc = np.stack([arr(b, f"pixelav_{c}") for c in "xyz"], 1)
        ok = np.all(np.isfinite(loc), 1)
        g = np.stack([arr(b, f"centre_{c}") for c in "xyz"], 1).astype(np.float64)
        for i, k in enumerate("xyz"):
            g += loc[:, i:i + 1] * np.stack([arr(b, f"pixelav_{k}_axis_{c}") for c in "xyz"], 1)
        dev = np.linalg.norm(g - np.stack([arr(b, f"global_mid_{c}") for c in "xyz"], 1), axis=1)[ok]
        rt_n += int(ok.sum())
        rt_max = max(rt_max, float(dev.max()) if len(dev) else 0.0)
        rt.append(np.quantile(dev, 0.99) if len(dev) else 0.0)
        # 5. the angle columns against the direction columns of the same (PixelAV) frame
        dx, dy, dz = (arr(b, f"pixelav_dir_{c}").astype(np.float64) for c in "xyz")
        okd = np.isfinite(dz) & (np.abs(dz) > 1e-3)
        for nm, num in (("cot_alpha", dx), ("cot_beta", dy)):
            d = np.abs(arr(b, f"pixelav_{nm}")[okd] - num[okd] / dz[okd]) / (1.0 + np.abs(num[okd] / dz[okd]))
            ang[nm] = max(ang.get(nm, 0.0), float(d.max()) if len(d) else 0.0)

        own = ~np.asarray(b.column("hit_by_secondary").fill_null(True).to_numpy(zero_copy_only=False), dtype=bool)
        pe = np.asarray(b.column("pair_entries").fill_null(0).to_numpy(zero_copy_only=False))
        hca, ca = arr(b, "helix_pixelav_cot_alpha"), arr(b, "pixelav_cot_alpha")
        m = (src == "sim hit") & own & (pe == 1) & np.isfinite(hca) & np.isfinite(ca)
        if m.any():
            ptv = pt.reindex(list(zip(arr(b, "event")[m], arr(b, "particle_key")[m]))).to_numpy()
            sel = np.where(m)[0][np.isfinite(ptv)]
            keep["pt"].append(ptv[np.isfinite(ptv)])
            hcb, cb = arr(b, "helix_pixelav_cot_beta"), arr(b, "pixelav_cot_beta")
            keep["part"].append(b.column("part").dictionary_decode().to_numpy(zero_copy_only=False)[sel])
            keep["surface"].append(arr(b, "surface")[sel])
            keep["d_cota"].append(hca[sel] - ca[sel])
            keep["d_cotb"].append(hcb[sel] - cb[sel])
            keep["d_a"].append((np.pi / 2 - np.arctan(hca[sel])) - arr(b, "pixelav_alpha")[sel])
            keep["d_b"].append((np.pi / 2 - np.arctan(hcb[sel])) - arr(b, "pixelav_beta")[sel])
            keep["d_x"].append(arr(b, "helix_pixelav_x")[sel] - arr(b, "pixelav_x")[sel])
            keep["d_y"].append(arr(b, "helix_pixelav_y")[sel] - arr(b, "pixelav_y")[sel])
    kk = {k: (np.concatenate(v) if v else np.zeros(0)) for k, v in keep.items()}
    hi = kk["pt"] > a.pt_min
    groups = {"all": hi}
    for part in ("TBPX", "TFPX", "TEPX"):
        groups[part] = hi & (kk["part"] == part)
    for lay in (1, 2, 3, 4):
        groups[f"barrel layer {lay}"] = hi & (kk["surface"] == lay)

    def block(g):
        return {"pixelav_cot_alpha": widths(kk["d_cota"][g]), "pixelav_cot_beta": widths(kk["d_cotb"][g]),
                "pixelav_alpha_rad": widths(kk["d_a"][g]), "pixelav_beta_rad": widths(kk["d_b"][g]),
                "pixelav_x_cm": widths(kk["d_x"][g]), "pixelav_y_cm": widths(kk["d_y"][g])}

    res = {name: block(g) for name, g in groups.items()}
    bands = [0.0, 0.2, 0.5, 1.0, 2.0, 5.0, np.inf]
    res_pt = {f"pT {lo}-{hi_} GeV": block((kk["pt"] > lo) & (kk["pt"] <= hi_)) for lo, hi_ in zip(bands[:-1], bands[1:])}

    sr = s.reset_index()
    bmag = np.sqrt(sum(sr[f"pixelav_b_{c}"] ** 2 for c in "xyz"))
    frac = (np.abs(sr["pixelav_b_z"]) / bmag).to_numpy()
    out = {
        "containment": cont,
        "angles_vs_direction_max_relative_difference": ang,
        "round_trip_cm": {"n": rt_n, "max": rt_max, "max_of_batch_q99": float(max(rt)) if rt else None},
        "simhit_vs_helix": {"pt_min_GeV": a.pt_min, "selection": "sim hit made by the particle itself, one hit in the "
                            "pair, helix found", "groups": res, "pt_bands_all_surfaces": res_pt},
        "field_pixelav_z_fraction": {
            part: {"n": int((sr["part"] == part).sum()),
                   "min_median_max": np.quantile(frac[(sr["part"] == part).to_numpy()], [0, 0.5, 1]).round(4).tolist()}
            for part in ("TBPX", "TFPX", "TEPX")},
    }
    with open(os.path.join(a.outdir, "checks.json"), "w") as fo:
        json.dump(out, fo, indent=1)
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
