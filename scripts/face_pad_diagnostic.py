#!/usr/bin/env python3
r"""Face-merge diagnostic (no fix): run 6c on dev crops padded with real neighbouring data, crop back, re-evaluate.

For each of the 12 dev crops (200^3): cut the crop plus a halo of --pad voxels (default 20) of the real greyscale from the
full volume (memory-mapped, zyx; the inner 200^3 is checked bit-identical to the stored crop gray.tif), rebuild the openrec
prep with batos_v4.prep using the SAME scale.json as the unpadded crop (r_granulo unchanged, GT-free), run 6c with the
given selector arguments on the padded volume, cut labels_all and cores back to the original 200^3, and evaluate against
the crop GT exactly as the unpadded run: evaluate_v2 no-marker (fraction 0.50) + face merges (batos_v2.face_merge) +
seed-ignore with the cut-back cores. Mode 'owned' also removes the instances whose core lies in the halo (a
tiling-with-halo ownership rule: those belong to the neighbouring tile); raw cut-back slivers of halo grains are FPs otherwise. The unpadded reference is the same variant's dev run in runs\edt_shapes\fixes.
Outputs: results/edt_shapes/fixes/face_pad_per_crop.csv, face_pad_summary.csv.
Runs: C:\BA_TOS_DATA\crops_padded<pad>\<crop>\gray.tif, runs\edt_shapes\pad<pad>\{prep,6c}\<variant>\. One crop at a time
(a 240^3 6c run peaks near 10 GB).
Batos env: python -I scripts\face_pad_diagnostic.py --variant a0.1_b8_s0.93_m382
"""
from __future__ import annotations

import argparse
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "scripts"), str(REPO / "src")]
from run_6c_fixes import ROOT, min_instance_of, parse_variant  # noqa: E402
from run_phase6c import PY, RUNS, crops, log  # noqa: E402

GREY = Path(r"C:\Users\USER\Downloads\PhDUpload\PhDUpload\EFR\Greyscale")
OUT = REPO / "results" / "edt_shapes" / "fixes"


def padded_gray(c: dict, meta: dict, pad: int, dst: Path) -> Path:
    f = dst / c["crop_id"] / "gray.tif"
    if f.exists():
        return f
    vol = tifffile.memmap(GREY / f"{meta['scan']}.tif")
    z, y, x, n = meta["z"], meta["y"], meta["x"], meta["size"]
    lo = np.array([z, y, x]) - pad
    hi = np.array([z, y, x]) + n + pad
    if (lo < 0).any() or (hi > np.array(vol.shape)).any():
        raise SystemExit(f"{c['crop_id']}: padded box {lo}-{hi} leaves the volume {vol.shape}")
    block = np.asarray(vol[lo[0]:hi[0], lo[1]:hi[1], lo[2]:hi[2]])
    ref = tifffile.imread(c["gray"])
    if not np.array_equal(block[pad:pad + n, pad:pad + n, pad:pad + n], ref):
        raise SystemExit(f"{c['crop_id']}: inner block differs from the stored crop gray.tif")
    f.parent.mkdir(parents=True, exist_ok=True)
    tifffile.imwrite(f, block, compression="zlib")
    return f


def run(cmd: list, logf: Path) -> None:
    logf.parent.mkdir(parents=True, exist_ok=True)
    with open(logf, "w", encoding="utf-8") as fh:
        subprocess.run([PY, "-I", "-m", *map(str, cmd)], check=True, cwd=str(REPO / "src"), stdout=fh, stderr=subprocess.STDOUT)


def evaluate(pred, cores, gt) -> dict:
    from batos_v2.evaluate_v2 import evaluate as ev
    from batos_v2.face_merge import evaluate_with_face_merges
    m, _, _ = evaluate_with_face_merges(pred, gt, None, morph_iou=None, rule="fraction", ignore_overlap_threshold=0.50)
    s, _, _ = ev(pred, gt, cores, rule="dominant", morph_iou=None)
    keep = ("tp_iou050", "fp_iou050", "fn_iou050", "f1_iou050", "mean_matched_iou050", "face_merge")
    return {k: v for k, v in m.items() if k.startswith(keep)} | {f"seedignore_{k}": s[k] for k in ("tp_iou050", "fp_iou050", "fn_iou050")}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--variant", required=True)
    ap.add_argument("--pad", type=int, default=20)
    a = ap.parse_args(argv)
    alpha, beta, conv = parse_variant(a.variant)
    if alpha is None:
        raise SystemExit("diagnostic expects a height-selector variant")
    meta = {m["crop_id"]: m for m in json.loads((REPO / "data/metadata/crops_sibgrapi.json").read_text(encoding="utf-8"))["crops"]}
    gdir = Path(rf"C:\BA_TOS_DATA\crops_padded{a.pad}")
    root = RUNS / "edt_shapes" / f"pad{a.pad}"
    rows = []
    for c in crops(["dev"]):
        cid, p, n = c["crop_id"], a.pad, meta[c["crop_id"]]["size"]
        g = padded_gray(c, meta[cid], a.pad, gdir)
        prep = root / "prep"
        if not (prep / cid / "prep.json").exists():
            run(["batos_v4.prep", "--crop-id", cid, "--gray", g, "--scale-json", c["sf"] / "00_scale" / "scale.json", "--out", prep],
                root / "logs" / f"{cid}_prep.log")
        r = json.loads((prep / cid / "prep.json").read_text(encoding="utf-8"))["r_granulo"]
        out = root / "6c" / a.variant
        if not (out / cid / "run.json").exists():
            args = ["batos_v4.edt_shapes", "--crop-id", cid, "--openrec", prep / cid / "openrec_flat.tif", "--gray", g, "--r-granulo", r,
                    "--out", out, "--no-baselines", "--face-rule", "flag", "--selector", "height", "--alpha", alpha]
            args += (["--beta", beta] if beta is not None else []) + (["--convexity", conv] if conv is not None else [])
            args += ["--min-instance", min_instance_of(a.variant)] if min_instance_of(a.variant) else []
            run(args, root / "logs" / f"{a.variant}_{cid}.log")
        rec = json.loads((out / cid / "run.json").read_text(encoding="utf-8"))
        sl = (slice(p, p + n),) * 3
        pred = tifffile.imread(out / cid / "labels_all.tif").astype(np.int64)[sl]
        cores = tifffile.imread(out / cid / "cores.tif").astype(np.int64)[sl]
        gt = tifffile.imread(c["gt"]).astype(np.int64)
        row = {"crop_id": cid, "mode": f"padded {a.pad}", "variant": a.variant, "r_granulo": r, "seconds": rec["seconds_method"],
               "peak_memory_mb": rec.get("peak_memory_mb")} | evaluate(pred, cores, gt)
        # tiling ownership: an instance whose core lies in the halo belongs to the neighbouring tile -> removed
        own = np.unique(cores)
        po = np.where(np.isin(pred, own[own > 0]), pred, 0)
        rows.append({"crop_id": cid, "mode": f"padded {a.pad}, owned", "variant": a.variant, "r_granulo": r,
                     "instances_removed_halo": int(len(np.unique(pred)) - len(np.unique(po)))} | evaluate(po, cores, gt))
        d0 = ROOT / a.variant / cid
        p0 = tifffile.imread(d0 / "labels_all.tif").astype(np.int64)
        c0 = tifffile.imread(d0 / "cores.tif").astype(np.int64)
        rows += [row, {"crop_id": cid, "mode": "unpadded", "variant": a.variant, "r_granulo": r} | evaluate(p0, c0, gt)]
        log(f"{cid} padded fm {row['face_merge_instances']} vol {row['face_merge_gt_volume_fraction']:.3f} | unpadded fm "
            f"{rows[-1]['face_merge_instances']} vol {rows[-1]['face_merge_gt_volume_fraction']:.3f}")
    d = pd.DataFrame(rows)
    gtv = pd.read_csv(OUT / "face_merges_per_crop.csv").query("split == 'dev' and method == 'v3'")[["crop_id", "gt_voxels"]]
    d = d.merge(gtv, on="crop_id", validate="many_to_one")
    d.to_csv(OUT / "face_pad_per_crop.csv", index=False)
    s = d.assign(av=d.face_merge_gt_volume_fraction * d.gt_voxels).groupby("mode").agg(
        crops=("crop_id", "size"), tp=("tp_iou050", "sum"), fp=("fp_iou050", "sum"), fn=("fn_iou050", "sum"),
        si_tp=("seedignore_tp_iou050", "sum"), si_fp=("seedignore_fp_iou050", "sum"), si_fn=("seedignore_fn_iou050", "sum"),
        face_merge_instances=("face_merge_instances", "sum"), face_merge_excluded=("face_merge_instances_excluded", "sum"),
        face_merge_gt_valid=("face_merge_gt_valid", "sum"), av=("av", "sum"), gtv=("gt_voxels", "sum"),
        vol_macro=("face_merge_gt_volume_fraction", "mean")).reset_index()
    s["volume_fraction_pooled"] = s.av / s.gtv
    s = s.drop(columns=["av", "gtv"])
    s.to_csv(OUT / "face_pad_summary.csv", index=False)
    pd.set_option("display.width", 220)
    print(s.round(4).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
