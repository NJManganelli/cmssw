#!/usr/bin/env python3
"""SmartPixelsTruthDumper TTrees -> three parquet tables (crossings, particles, sensors) + sizes.json.

  python3 truthDumpToParquet.py OUTDIR truthdump.root [more.root ...] [--events-per-group 4] [--module truthDump]

Needs uproot, pyarrow, numpy (e.g. the pixi env in ~/smartpixels/doc-archive/seedless-refit-slides/).
- events in (run, lumi, event) order over all input files (e.g. one job split with skipEvents); crossings within
  an event by detId (the analyzer's order), particles by key;
- the sensor geometry and field are copied onto every crossing (dictionary encoding keeps them cheap);
- the analyzer's not-applicable markers (NaN, process_type -1, hit_pdgId 0 off sim hits) become parquet nulls;
- every module-frame quantity (positions, directions, angles, field components, module axes, pitches and sizes) is
  written in the PixelAV convention and named pixelav_*; the TTree is in the CMSSW module frame. The relation
  (CONVENTION below, also stored in the parquet metadata): cms_x = -pixelav_y, cms_y = -pixelav_x,
  cms_z = -pixelav_z; cms_cot_alpha = +pixelav_cot_beta, cms_cot_beta = +pixelav_cot_alpha;
- zstd, one row group per --events-per-group events. Column definitions: the schema note README.md.
"""
import argparse
import json
import os

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import uproot

SOURCE_NAMES = ["sim hit", "helix", "charge only"]
KIN_NAMES = ["SimTrack", "TrackingParticle", "none"]
END_NAMES = ["none", "TrackingParticle decay vertex", "SimVertex"]

# copied from sensors onto each crossing, joined on detId
DENORM = (["surface", "part", "subdet", "layer", "disc", "side", "ring"]
          + [f"centre_{c}" for c in "xyz"]
          + [f"pixelav_{a}_axis_{c}" for a in "xyz" for c in "xyz"]
          + [f"b_global_{c}" for c in "xyz"] + [f"pixelav_b_{c}" for c in "xyz"])

# PixelAV frame from the CMSSW module frame: x_pix = -y_cms, y_pix = -x_cms, z_pix = -z_cms (a proper rotation)
PIX_FROM_CMS = {"x": "y", "y": "x", "z": "z"}


def to_pixelav(get):
    """(x, y, z) in the PixelAV frame of a vector whose CMSSW-frame components get('x'|'y'|'z') returns."""
    return {c: -np.asarray(get(PIX_FROM_CMS[c])) for c in "xyz"}


def arrow_col(a):
    """numpy -> arrow; floats to float32 with NaN as null."""
    a = np.asarray(a)
    if a.dtype.kind == "f":
        a = a.astype(np.float32)
        return pa.array(a, mask=np.isnan(a))
    return pa.array(a)


def categorical(codes, names):
    return pa.DictionaryArray.from_arrays(pa.array(np.asarray(codes, dtype=np.int8)), pa.array(names))


def angle_from_cot(cot):
    """angle in (0, pi) whose cotangent is cot; pi/2 at normal incidence (NaN stays NaN)."""
    return np.float32(np.pi / 2) - np.arctan(cot.astype(np.float32))


CONVENTION = (
    "All module-frame columns are in the PixelAV convention and carry 'pixelav' in their name. 'cms' below is the "
    "CMSSW module frame (GeomDet::toLocal, geometry without alignment; cms_x = 25 um pitch, the bending direction in "
    "the barrel; cms_y = 100 um pitch; cms_z = sensor normal). "
    "Frames: cms_x = -pixelav_y; cms_y = -pixelav_x; cms_z = -pixelav_z. This holds for positions relative to the "
    "module centre (pixelav_x/y/z, pixelav_entry_*, pixelav_exit_*, pixelav_charge_x/y, helix_pixelav_x/y), for "
    "directions (pixelav_dir_*), for the field (pixelav_b_*) and for the module axes (the cms local x axis as a "
    "global vector = -pixelav_y_axis, and so on). "
    "Angles: cms_cot_alpha = +pixelav_cot_beta; cms_cot_beta = +pixelav_cot_alpha (pure exchange, no sign change); "
    "cms_alpha = pixelav_beta; cms_beta = pixelav_alpha. pixelav_cot_alpha = pixelav_dir_x / pixelav_dir_z, "
    "pixelav_cot_beta = pixelav_dir_y / pixelav_dir_z (the bending angle in the barrel); pixelav_alpha, pixelav_beta "
    "in (0, pi), pi/2 at normal incidence. "
    "Sizes: cms pitch_x = pixelav_pitch_y (25 um); cms pitch_y = pixelav_pitch_x (100 um); cms rows (along cms_x) = "
    "pixelav_n_y; cms columns (along cms_y) = pixelav_n_x. "
    "Global position = centre + pixelav_x * pixelav_x_axis + pixelav_y * pixelav_y_axis + pixelav_z * pixelav_z_axis. "
    "The exchange and the signs were checked against a PixelAV sample on barrel modules (Lorentz drift); on the discs "
    "they are applied as a definition.")
DESCRIPTIONS = {
    "pixelav_x": "position on the module, PixelAV x [cm] (100 um pitch) = -cms_y; sim hit: midpoint of entry and "
                 "exit; helix: mid-plane crossing; charge only: charge centroid",
    "pixelav_y": "position on the module, PixelAV y [cm] (25 um pitch, bending direction in the barrel) = -cms_x",
    "pixelav_z": "position on the module, PixelAV z [cm] (along the sensor normal) = -cms_z",
    "pixelav_cot_alpha": "PixelAV cot alpha = pixelav_dir_x / pixelav_dir_z; cms_cot_beta = +pixelav_cot_alpha",
    "pixelav_cot_beta": "PixelAV cot beta (bending in the barrel) = pixelav_dir_y / pixelav_dir_z; "
                        "cms_cot_alpha = +pixelav_cot_beta",
    "pixelav_alpha": "PixelAV alpha [rad] = pi/2 - atan(pixelav_cot_alpha), the angle in the PixelAV x-z plane from "
                     "the x axis; cms_beta = pixelav_alpha",
    "pixelav_beta": "PixelAV beta (bending in the barrel) [rad] = pi/2 - atan(pixelav_cot_beta), the angle in the "
                    "PixelAV y-z plane from the y axis; cms_alpha = pixelav_beta",
    "pixelav_charge_x": "charge-weighted centroid of the particle's pixels, PixelAV x [cm] = -cms_y",
    "pixelav_charge_y": "charge-weighted centroid of the particle's pixels, PixelAV y [cm] = -cms_x",
    "helix_pixelav_x": "sim hits only: the particle's helix at this module, PixelAV x [cm] = -cms_y",
    "helix_pixelav_y": "sim hits only: the particle's helix at this module, PixelAV y [cm] = -cms_x",
    "helix_pixelav_cot_alpha": "sim hits only: the particle's helix at this module, PixelAV cot alpha "
                               "(cms_cot_beta = +pixelav_cot_alpha)",
    "helix_pixelav_cot_beta": "sim hits only: the particle's helix at this module, PixelAV cot beta "
                              "(cms_cot_alpha = +pixelav_cot_beta)",
    "pixelav_pitch_x": "pixel pitch along PixelAV x [cm] (= cms pitch_y, 100 um)",
    "pixelav_pitch_y": "pixel pitch along PixelAV y [cm] (= cms pitch_x, 25 um)",
    "pixelav_n_x": "pixels along PixelAV x (= cms columns)",
    "pixelav_n_y": "pixels along PixelAV y (= cms rows)",
    "pixelav_half_x": "half size of the surface bounds along PixelAV x [cm] (= cms half length)",
    "pixelav_half_y": "half size of the surface bounds along PixelAV y [cm] (= cms half width)",
    "pixelav_active_x": "active size along PixelAV x [cm] = pixelav_n_x * pixelav_pitch_x",
    "pixelav_active_y": "active size along PixelAV y [cm] = pixelav_n_y * pixelav_pitch_y",
    "pixelav_z_dot_radial": "PixelAV z axis . radial direction at the module centre (= -cms normal . radial)",
    "pixelav_z_dot_global_z": "PixelAV z axis . global z axis (= -cms normal . global z)",
    "source": "sim hit (Geant4 truth, hard interaction) | helix (TrackingParticle helix, pileup) | charge only "
              "(no kinematics: below the TrackingParticle threshold, neutral, or no TrackingParticle)",
}
for _w, _t in (("entry", "entry point"), ("exit", "exit point")):
    for _c, _m in zip("xyz", ("-cms_y", "-cms_x", "-cms_z")):
        DESCRIPTIONS[f"pixelav_{_w}_{_c}"] = f"{_t} on the module, PixelAV {_c} [cm] = {_m}"
for _c, _m in zip("xyz", ("-cms_y", "-cms_x", "-cms_z")):
    DESCRIPTIONS[f"pixelav_dir_{_c}"] = f"unit direction of motion, PixelAV {_c} component = {_m} component"
    DESCRIPTIONS[f"pixelav_b_{_c}"] = f"magnetic field at the module centre, PixelAV {_c} component [T] = {_m} component"
    for _g in "xyz":
        DESCRIPTIONS[f"pixelav_{_c}_axis_{_g}"] = (f"global {_g} component of the PixelAV {_c} axis (unit vector) = "
                                                   f"minus the cms local {PIX_FROM_CMS[_c]} axis")


def with_descriptions(t):
    fields = [f.with_metadata({"description": DESCRIPTIONS[f.name]}) if f.name in DESCRIPTIONS else f for f in t.schema]
    for f in fields:
        if "local" in f.name or f.name.startswith("smartpixels"):
            raise RuntimeError(f"column {f.name} is not in the PixelAV naming")
    return pa.Table.from_arrays(t.columns, schema=pa.schema(fields, metadata={
        "convention": CONVENTION, "note": "doc-archive/smartpixels-truth-dump/SPEC.md and README.md"}))


def sensors_table(f):
    s = f["sensors"].arrays(library="np")
    disc = s["disc"]
    part = np.where(s["subdet"] == 1, 0, np.where(disc <= 8, 1, 2)).astype(np.int8)
    cols = {}
    cms_frame = ([f"local_{a}_axis_{c}" for a in "xyz" for c in "xyz"] + [f"b_local_{c}" for c in "xyz"]
                 + ["pitch_x", "pitch_y", "n_rows", "n_columns", "half_width", "half_length", "active_width",
                    "active_length", "normal_dot_radial", "normal_dot_z"])
    for k, v in s.items():
        if k not in cms_frame:
            cols[k] = arrow_col(v)
    for g in "xyz":      # the three axes as global vectors, and the field components
        for c, v in to_pixelav(lambda a: s[f"local_{a}_axis_{g}"]).items():
            cols[f"pixelav_{c}_axis_{g}"] = arrow_col(v)
    for c, v in to_pixelav(lambda a: s[f"b_local_{a}"]).items():
        cols[f"pixelav_b_{c}"] = arrow_col(v)
    for new, old in (("pixelav_pitch_x", "pitch_y"), ("pixelav_pitch_y", "pitch_x"), ("pixelav_n_x", "n_columns"),
                     ("pixelav_n_y", "n_rows"), ("pixelav_half_x", "half_length"), ("pixelav_half_y", "half_width"),
                     ("pixelav_active_x", "active_length"), ("pixelav_active_y", "active_width")):
        cols[new] = arrow_col(s[old])
    cols["pixelav_z_dot_radial"] = arrow_col(-s["normal_dot_radial"])
    cols["pixelav_z_dot_global_z"] = arrow_col(-s["normal_dot_z"])
    cols["part"] = categorical(part, ["TBPX", "TFPX", "TEPX"])
    order = ["detId", "part", "subdet", "surface", "layer", "ladder", "module", "disc", "side", "ring", "panel", "is3D"]
    order += [k for k in cols if k not in order]
    t = pa.table({k: cols[k] for k in order})
    return with_descriptions(t.sort_by("detId"))


def crossings_table(x, sensors):
    src = x["source"]
    sim = src == 0
    cols = {k: x[k] for k in ("run", "lumi", "event", "particle_key", "detId")}
    out = {k: arrow_col(v) for k, v in cols.items()}
    out["source"] = categorical(src, SOURCE_NAMES)
    out["pair_index"] = pa.array(x["pair_index"], mask=~sim)
    out["pair_entries"] = pa.array(x["pair_entries"], mask=~sim)
    for w, name in (("entry", "pixelav_entry_"), ("exit", "pixelav_exit_"), ("mid", "pixelav_")):
        for c, v in to_pixelav(lambda a: x[f"local_{w}_{a}"]).items():
            out[name + c] = arrow_col(v)
    for k in [f"global_mid_{c}" for c in "xyz"] + ["p"]:
        out[k] = arrow_col(x[k])
    for c, v in to_pixelav(lambda a: x[f"local_dir_{a}"]).items():
        out[f"pixelav_dir_{c}"] = arrow_col(v)
    for c in "xyz":
        out[f"global_p_{c}"] = arrow_col(x[f"global_p_{c}"])
    # the TTree's cot_alpha, cot_beta are CMSSW's (cms dir x / z, cms dir y / z): exchanged, no sign change
    ca, cb = x["cot_beta"].astype(np.float32), x["cot_alpha"].astype(np.float32)
    out["pixelav_cot_alpha"] = arrow_col(ca)
    out["pixelav_cot_beta"] = arrow_col(cb)
    out["pixelav_alpha"] = arrow_col(angle_from_cot(ca))
    out["pixelav_beta"] = arrow_col(angle_from_cot(cb))
    out["energy_loss"] = arrow_col(x["energy_loss"])
    out["tof"] = arrow_col(x["tof"])
    out["process_type"] = pa.array(x["process_type"].astype(np.int16), mask=~sim)
    out["hit_pdgId"] = pa.array(x["hit_pdgId"].astype(np.int32), mask=~sim)
    out["hit_by_secondary"] = pa.array(x["hit_by_secondary"].astype(bool), mask=~sim)
    out["n_pixels"] = pa.array(x["n_pixels"].astype(np.uint16))
    out["charge_adc"] = arrow_col(x["charge_adc"])
    out["pixelav_charge_x"] = arrow_col(-x["charge_local_y"])
    out["pixelav_charge_y"] = arrow_col(-x["charge_local_x"])
    out["helix_dist"] = arrow_col(x["helix_dist"])
    out["helix_pixelav_x"] = arrow_col(-x["helix_local_y"])
    out["helix_pixelav_y"] = arrow_col(-x["helix_local_x"])
    out["helix_pixelav_cot_alpha"] = arrow_col(x["helix_cot_beta"])
    out["helix_pixelav_cot_beta"] = arrow_col(x["helix_cot_alpha"])
    # denormalised sensor geometry and field
    sdet = sensors.column("detId").to_numpy()
    idx = np.searchsorted(sdet, x["detId"])
    if np.any(idx >= len(sdet)) or np.any(sdet[np.minimum(idx, len(sdet) - 1)] != x["detId"]):
        raise RuntimeError("a crossing's detId is missing from the sensors table")
    take = pa.array(idx)
    for k in DENORM:
        out[k] = sensors.column(k).take(take).combine_chunks()
    return with_descriptions(pa.table(out))


def particles_table(p):
    out = {k: arrow_col(p[k]) for k in ("run", "lumi", "event", "particle_key", "bx", "pileup_index", "g4_track_id", "hard")}
    kin = p["kinematics_source"]
    none = kin == 2
    out["kinematics_source"] = categorical(kin, KIN_NAMES)
    out["pdgId"] = pa.array(p["pdgId"].astype(np.int32), mask=none)
    out["charge"] = pa.array(p["charge"].astype(np.int8), mask=none)
    for k in ("mass", "pt", "eta", "phi", "px", "py", "pz", "vertex_x", "vertex_y", "vertex_z", "vertex_t",
              "end_x", "end_y", "end_z", "end_t"):
        out[k] = arrow_col(p[k])
    out["end_source"] = categorical(p["end_source"], END_NAMES)
    out["gen_index"] = pa.array(p["gen_index"].astype(np.int32), mask=p["gen_index"] < 0)
    out["gen_status"] = pa.array(p["gen_status"].astype(np.int16), mask=p["gen_index"] < 0)
    known = p["vertex_known"].astype(bool)
    out["generator_made"] = pa.array(p["generator_made"].astype(bool), mask=~known)
    out["vertex_known"] = pa.array(known)
    out["parent_pdgId"] = pa.array(p["parent_pdgId"].astype(np.int32), mask=p["parent_pdgId"] == 0)
    out["parent_key"] = pa.array(p["parent_key"].astype(np.uint64), mask=p["parent_key"] == 0)
    out["parent_in_table"] = pa.array(p["parent_in_table"].astype(bool))
    out["tp_index"] = pa.array(p["tp_index"].astype(np.int32), mask=p["tp_index"] < 0)
    out["n_crossings"] = pa.array(p["n_crossings"].astype(np.uint16))
    return pa.Table.from_arrays(list(out.values()), schema=pa.schema(
        [pa.field(k, v.type) for k, v in out.items()],
        metadata={"note": "doc-archive/smartpixels-truth-dump/SPEC.md and README.md; global quantities only"}))


def column_sizes(path):
    md = pq.ParquetFile(path).metadata
    sizes = {}
    for rg in range(md.num_row_groups):
        g = md.row_group(rg)
        for c in range(g.num_columns):
            col = g.column(c)
            sizes[col.path_in_schema] = sizes.get(col.path_in_schema, 0) + col.total_compressed_size
    return sizes, md.num_rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("outdir")
    ap.add_argument("root", nargs="+")
    ap.add_argument("--events-per-group", type=int, default=4)
    ap.add_argument("--module", default="truthDump", help="analyzer label = TFileService directory")
    a = ap.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    tds = [uproot.open(r)[a.module] for r in a.root]
    sensors = sensors_table(tds[0])
    for td in tds[1:]:
        if not sensors_table(td).equals(sensors):
            raise RuntimeError("the input files hold different sensor tables")
    pq.write_table(sensors, os.path.join(a.outdir, "sensors.parquet"), compression="zstd")
    evs = [td["events"].arrays(library="np") for td in tds]
    ev = {k: np.concatenate([e[k] for e in evs]) for k in evs[0]}
    src = np.concatenate([np.full(len(e["event"]), i) for i, e in enumerate(evs)])
    order = np.lexsort((ev["event"], ev["lumi"], ev["run"]))
    ids = np.stack([ev["run"], ev["lumi"], ev["event"]], 1)[order]
    if len(ids) > 1 and np.any(np.all(ids[1:] == ids[:-1], axis=1)):
        raise RuntimeError("an event appears twice in the inputs")
    writers = {}
    n_events = len(order)
    for g0 in range(0, n_events, a.events_per_group):
        xs, ps = [], []
        for i in order[g0:g0 + a.events_per_group]:
            td = tds[src[i]]
            x0, nx = int(ev["first_crossing"][i]), int(ev["n_crossings"][i])
            p0, npart = int(ev["first_particle"][i]), int(ev["n_particles"][i])
            xs.append(crossings_table(td["crossings"].arrays(library="np", entry_start=x0, entry_stop=x0 + nx), sensors))
            ps.append(particles_table(td["particles"].arrays(library="np", entry_start=p0, entry_stop=p0 + npart)))
        for name, parts in (("crossings", xs), ("particles", ps)):
            t = pa.concat_tables(parts).unify_dictionaries() if len(parts) > 1 else parts[0]
            if name not in writers:
                writers[name] = pq.ParquetWriter(os.path.join(a.outdir, f"{name}.parquet"), t.schema, compression="zstd")
            writers[name].write_table(t, row_group_size=t.num_rows)
        print(f"events {min(g0 + a.events_per_group, n_events)}/{n_events}", flush=True)
    for w in writers.values():
        w.close()

    report = {"n_events": n_events, "events_tree": {k: (int(v.sum()) if v.dtype.kind in "iub" else None)
                                                    for k, v in ev.items() if k.startswith("n_")}}
    for name in ("crossings", "particles", "sensors"):
        path = os.path.join(a.outdir, f"{name}.parquet")
        sizes, rows = column_sizes(path)
        entry = {"entries": rows, "file_bytes": os.path.getsize(path), "column_bytes": sizes}
        if name != "sensors":
            entry["entries_per_event"] = rows / n_events
            entry["bytes_per_event"] = os.path.getsize(path) / n_events
        if name == "crossings":
            entry["denormalised_bytes"] = sum(sizes[k] for k in DENORM)
            entry["denormalised_bytes_per_event"] = entry["denormalised_bytes"] / n_events
            entry["by_source_entries"] = {SOURCE_NAMES[k]: int(ev[("n_simhit", "n_helix", "n_charge_only")[k]].sum())
                                          for k in range(3)}
        report[name] = entry
    with open(os.path.join(a.outdir, "sizes.json"), "w") as fo:
        json.dump(report, fo, indent=1)
    for name in ("crossings", "particles", "sensors"):
        r = report[name]
        print(f"{name}: {r['entries']} entries, {r['file_bytes'] / 1e6:.2f} MB"
              + (f", {r['entries_per_event']:.0f}/event, {r['bytes_per_event'] / 1e3:.1f} kB/event" if name != "sensors" else ""))
    print(f"denormalised geometry/field on crossings: {report['crossings']['denormalised_bytes_per_event'] / 1e3:.1f} kB/event")


if __name__ == "__main__":
    main()
