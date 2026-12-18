#!/usr/bin/env python3
r"""Phase 6c fix F3: face-merge metric (batos_v2.face_merge) for 6c (frozen, keep-face run), BA-TOS-SF (v3) and
Cellpose-SAM (cpsam_v2) on the 12 dev and 52 test crops. An extra column next to evaluate_v2; no F1 is recomputed or changed.

Predictions: 6c labels_all.tif of the keep-face / 2026-12-03 runs (scripts/run_phase6c.result_dir; before any face
rule, as scored in E1), SF = v3 batos_selective_distance_c1.tif (dev: runs/v3_scale_test/runs/v3/x1, test:
runs/test_protocol/v3), Cellpose = runs/cellpose/<crop>/labels.tif (paths from scripts/shape_contacts_cellpose_v3.py).
Outputs: results/edt_shapes/fixes/face_merges_per_crop.csv, face_merges_summary.csv (per split and method: total
face-merge instances, those involving an excluded grain, GT grains affected, pooled and crop-macro GT volume fraction).
Batos env: python -I scripts\face_merge_real.py --workers 3
"""
from __future__ import annotations

import argparse
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "scripts"), str(REPO / "src")]
from evaluate_phase6c import load_6c  # noqa: E402
from run_phase6c import crops, result_dir  # noqa: E402
from shape_contacts_cellpose_v3 import CP, V3_DEV, V3_SEG, V3_TEST  # noqa: E402

OUT = REPO / "results" / "edt_shapes" / "fixes"
METHODS = {"6c_frozen": "6c (frozen, d17a969)", "v3": "BA-TOS-SF (v3)", "cellpose:cpsam_v2": "Cellpose-SAM (cpsam_v2)"}


def preds(c: dict) -> dict:
    d = result_dir(c)
    if d is None:
        raise FileNotFoundError(f"{c['crop_id']}: no 6c run")
    sf = (V3_DEV if c["set"] == "dev" else V3_TEST) / c["crop_id"] / V3_SEG
    cp = CP / c["crop_id"] / "labels.tif"
    for p in (sf, cp):
        if not p.exists():
            raise FileNotFoundError(p)
    return {"6c_frozen": load_6c(d)[0], "v3": tifffile.imread(sf), "cellpose:cpsam_v2": tifffile.imread(cp)}


def one(c: dict) -> list[dict]:
    from batos_v2.face_merge import face_merges
    gt = tifffile.imread(c["gt"]).astype(np.int64)
    tot = int((gt > 0).sum())
    return [{"crop_id": c["crop_id"], "split": c["set"], "specimen": c["scan"][:3], "method": m, "gt_voxels": tot}
            | face_merges(p.astype(np.int64), gt) for m, p in preds(c).items()]


def summary(d: pd.DataFrame) -> pd.DataFrame:
    d = d.assign(affected_voxels=d.face_merge_gt_volume_fraction * d.gt_voxels)
    out = []
    for (s, m), x in d.groupby(["split", "method"], sort=False):
        out.append({"split": s, "method": m, "crops": len(x), "face_merge_instances": int(x.face_merge_instances.sum()),
                    "face_merge_instances_excluded": int(x.face_merge_instances_excluded.sum()),
                    "face_merge_gt_grains": int(x.face_merge_gt_grains.sum()), "face_merge_gt_valid": int(x.face_merge_gt_valid.sum()),
                    "volume_fraction_pooled": x.affected_voxels.sum() / x.gt_voxels.sum(),
                    "volume_fraction_macro_mean": x.face_merge_gt_volume_fraction.mean(),
                    "volume_fraction_macro_sd": x.face_merge_gt_volume_fraction.std(ddof=1)})
    return pd.DataFrame(out)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--workers", type=int, default=3)
    a = ap.parse_args(argv)
    cs = crops(["dev", "test"])
    with ProcessPoolExecutor(a.workers) as ex:
        d = pd.DataFrame([r for rows in ex.map(one, cs) for r in rows])
    OUT.mkdir(parents=True, exist_ok=True)
    d.to_csv(OUT / "face_merges_per_crop.csv", index=False)
    s = summary(d)
    s.to_csv(OUT / "face_merges_summary.csv", index=False)
    pd.set_option("display.width", 220)
    print(s.round(4).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
