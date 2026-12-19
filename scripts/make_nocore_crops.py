#!/usr/bin/env python3
r"""E3 dark-core ablation, step 1: core-free copies of the dev (12) and test (52) greyscale crops (GT never read).

Per crop, with the specimen mask and grain class of the frozen BA-TOS v3 scale stage (batos_v3.scale.estimate):
  specimen = scale's specimen mask; grain class fg = (robust_u8 on specimen > Otsu on specimen) & specimen;
  dark cores = 6-connected components of fill_holes(fg) & ~fg & specimen (the low-intensity class strictly enclosed by grain
               voxels; holes touching a crop face are not enclosed) with volume < 0.1 V_grain, V_grain = 4/3 pi r_granulo^3
               (r_granulo = the same GT-free scale estimate);
  fill     = the core plus its partial-volume rim (grain-class voxels within Euclidean distance RIM = 2 of the core and closer
             to it than to the pore space) set to the median original grey of the shell: grain-class voxels at distance
             (RIM, RIM + 3] from the core (3-voxel ring outside the filled region). Everything else is copied unchanged.
             --rim 0 = the literal definition (core voxels only); it leaves a dark rim (crop04: ring at distance 1 median 38.7 k,
             distance 2 45.5 k, grain 48.1 k), i.e. a dark annulus around the filled core, so RIM = 2 is the default.
Outputs: C:\BA_TOS_DATA\crops_nocore\<crop>\gray.tif (dev), C:\BA_TOS_DATA\crops_test_nocore\<crop>\gray.tif (test), each with
nocore.json (counts, filled voxels, fill values, r_granulo, threshold); manifests data/metadata/crops_nocore.json,
crops_test_nocore.json (copies of crops_sibgrapi / crops_test with gray_crop_path replaced) and crops_manifest_nocore.csv
(crop_id, gray_path, set; for scripts/run_cellpose.py --manifest). Resume-safe (nocore.json = done).
Batos env: python -I scripts\make_nocore_crops.py --set dev test --workers 3
"""
from __future__ import annotations

import argparse
import csv
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import scipy.ndimage as ndi
import tifffile

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
META = {"dev": REPO / "data/metadata/crops_sibgrapi.json", "test": REPO / "data/metadata/crops_test.json"}
DST = {"dev": Path(r"C:\BA_TOS_DATA\crops_nocore"), "test": Path(r"C:\BA_TOS_DATA\crops_test_nocore")}
OUT_META = {"dev": REPO / "data/metadata/crops_nocore.json", "test": REPO / "data/metadata/crops_test_nocore.json"}
CONN6 = ndi.generate_binary_structure(3, 1)
CORE_MAX_VG, SHELL, RIM = 0.1, 3.0, 2.0


def core_free(gray: np.ndarray, rim: float = RIM) -> tuple[np.ndarray, np.ndarray, dict]:
    from batos_v3.scale import estimate, robust_u8
    res, spec = estimate(gray)
    r = float(res["r_granulo"])
    v_max = CORE_MAX_VG * 4.0 / 3.0 * np.pi * r ** 3
    fg = (robust_u8(gray, gray[spec]) > res["otsu_u8_specimen"]) & spec
    holes = ndi.binary_fill_holes(fg) & ~fg & spec
    dpore = ndi.distance_transform_edt(fg | holes)  # distance to the pore space (non-grain, cores excluded)
    lab, n = ndi.label(holes, structure=CONN6)
    sizes = np.bincount(lab.ravel(), minlength=n + 1)
    out = gray.copy()
    filled = np.zeros(gray.shape, dtype=bool)
    vals, ring_before, n_large, n_noshell, rim_vox = [], [], 0, 0, 0
    pad = int(np.ceil(SHELL + rim)) + 1
    for i, sl in enumerate(ndi.find_objects(lab), start=1):
        if sl is None:
            continue
        if sizes[i] >= v_max:
            n_large += 1
            continue
        box = tuple(slice(max(s.start - pad, 0), min(s.stop + pad, dim)) for s, dim in zip(sl, gray.shape))
        m = lab[box] == i
        dm = ndi.distance_transform_edt(~m)
        region = m | ((dm <= rim) & fg[box] & (dm < dpore[box]))
        shell = (dm > rim) & (dm <= rim + SHELL) & fg[box]
        if not shell.any():
            n_noshell += 1
            continue
        v = np.median(gray[box][shell])
        ring1 = ndi.binary_dilation(m, CONN6) & ~m
        ring_before.append(float(np.median(gray[box][ring1])))
        out[box][region] = np.round(v).astype(gray.dtype)
        filled[box] |= region
        rim_vox += int(region.sum() - m.sum())
        vals.append(float(v))
    after_ring = (ndi.distance_transform_edt(~filled) <= 1) & ~filled & fg if vals else None
    info = {"r_granulo": r, "v_core_max": v_max, "otsu_u8_specimen": res["otsu_u8_specimen"],
            "specimen_fraction": res["specimen_fraction"], "n_enclosed_dark": int(n), "n_filled": len(vals),
            "n_too_large": n_large, "n_no_shell": n_noshell, "filled_voxels": int(filled.sum()), "rim": rim,
            "core_voxels": int(sizes[1:][sizes[1:] < v_max].sum()), "rim_voxels_filled": rim_vox,
            "filled_fraction_of_specimen": float(filled.sum() / max(1, spec.sum())),
            "core_size_median": float(np.median(sizes[1:][sizes[1:] < v_max])) if len(vals) else None,
            "fill_value_median": float(np.median(vals)) if vals else None,
            "grain_median": float(np.median(gray[fg])), "pore_median": float(np.median(gray[spec & ~fg & ~holes])),
            "core_median_before": float(np.median(gray[filled])) if vals else None,
            "ring1_median_before": float(np.median(ring_before)) if vals else None,
            "ring1_outside_fill_median_after": float(np.median(out[after_ring])) if vals else None, "gt_used": False}
    return out, filled, info


def one(job: tuple[str, dict, float, Path | None]) -> str:
    s, c, rim, dst = job
    d = (dst or DST[s]) / c["crop_id"]
    if (d / "nocore.json").exists():
        return "kept"
    t = time.time()
    gray = tifffile.imread(c["gray_crop_path"])
    out, filled, info = core_free(gray, rim)
    d.mkdir(parents=True, exist_ok=True)
    tifffile.imwrite(d / "gray.tif", out, compression="zlib")
    tifffile.imwrite(d / "filled.tif", filled.astype(np.uint8), compression="zlib")
    info |= {"crop_id": c["crop_id"], "set": s, "gray_original": c["gray_crop_path"], "gray_nocore": str(d / "gray.tif"),
             "seconds": round(time.time() - t, 1), "params": {"core_max_vgrain": CORE_MAX_VG, "shell_radius": SHELL, "rim": rim}}
    (d / "nocore.json").write_text(json.dumps(info, indent=1), encoding="utf-8")
    print(f"{c['crop_id']}: {info['n_filled']} cores filled ({info['filled_voxels']} voxels), {info['n_too_large']} too large, "
          f"{info['seconds']} s", flush=True)
    return "ok"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--set", nargs="+", default=["dev", "test"], dest="sets", choices=["dev", "test"])
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--rim", type=float, default=RIM, help="fill the core plus grain voxels within this distance (0 = literal)")
    ap.add_argument("--only", nargs="*", help="crop ids (no manifests written)")
    ap.add_argument("--out-root", type=Path, help="write here instead of the default folders (no manifests written)")
    a = ap.parse_args(argv)
    metas = {s: json.loads(META[s].read_text(encoding="utf-8")) for s in a.sets}
    jobs = [(s, c, a.rim, a.out_root) for s in a.sets for c in metas[s]["crops"] if not a.only or c["crop_id"] in a.only]
    with ProcessPoolExecutor(a.workers) as ex:
        res = list(ex.map(one, jobs))
    if res.count("ok") + res.count("kept") != len(jobs):
        raise SystemExit(f"failed: {res}")
    if a.only or a.out_root or a.rim != RIM:
        return 0
    rows = []
    for s in a.sets:
        m = dict(metas[s])
        m["crops"] = [dict(c, gray_crop_path=str(DST[s] / c["crop_id"] / "gray.tif"), gray_original_path=c["gray_crop_path"])
                      for c in m["crops"]]
        m["nocore"] = "E3 dark-core ablation: gray_crop_path = core-free copy (scripts/make_nocore_crops.py)"
        OUT_META[s].write_text(json.dumps(m, indent=1), encoding="utf-8")
        rows += [{"crop_id": c["crop_id"], "gray_path": c["gray_crop_path"], "set": s} for c in m["crops"]]
    with open(REPO / "data/metadata/crops_manifest_nocore.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["crop_id", "gray_path", "set"])
        w.writeheader()
        w.writerows(rows)
    print(f"{len(jobs)} crops: {res.count('ok')} made, {res.count('kept')} kept")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
