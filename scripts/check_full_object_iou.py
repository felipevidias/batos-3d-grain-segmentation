#!/usr/bin/env python3
r"""Phase 6c check: how much of the F1 depends on masking the excluded GT out of the IoU.

evaluate_v2 computes IoU on the domain outside the excluded GT (face-cut or < 1000 voxels), so a prediction that swallows an
excluded neighbour keeps a high IoU with its valid grain. Here IoU is computed on whole objects: a valid GT grain is found
if an instance has IoU >= t with it over all voxels. Only grains are counted (recall at t), because whether an unmatched
prediction is an error is the ignore question itself. Also reported: valid grains whose best instance also covers >= 50 % of
another GT label (merged), split by whether that other label is valid or excluded.
Output: results/edt_shapes/real/full_object_{per_crop,pooled}.csv. Batos env: python -I scripts\check_full_object_iou.py --workers 2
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
sys.path.insert(0, str(REPO / "src"))
sys.path.insert(0, str(REPO / "scripts"))
from evaluate_phase6c import NAMES, OUT, load_6c  # noqa: E402
from run_phase6c import crops, result_dir  # noqa: E402
from shape_contacts_cellpose_v3 import CP, V3_DEV, V3_SEG, V3_TEST, valid_labels  # noqa: E402


def one(c: dict) -> list[dict]:
    gt = tifffile.imread(c["gt"]).astype(np.int64)
    valid = valid_labels(gt)
    ng = np.bincount(gt.ravel())
    preds = {"6c": load_6c(result_dir(c))[0],
             "v3": tifffile.imread((V3_DEV if c["set"] == "dev" else V3_TEST) / c["crop_id"] / V3_SEG),
             "cellpose:cpsam_v2": tifffile.imread(CP / c["crop_id"] / "labels.tif")}
    rows = []
    for m, p in preds.items():
        p = p.astype(np.int64)
        np_ = np.bincount(p.ravel())
        k = (p > 0) & (gt > 0)
        u, n = np.unique(p[k] * len(ng) + gt[k], return_counts=True)
        d = pd.DataFrame({"p": u // len(ng), "g": u % len(ng), "n": n})
        d["iou"] = d.n / (np_[d.p] + ng[d.g] - d.n)
        d["cov"] = d.n / ng[d.g]
        d["valid"] = d.g.isin(list(valid))
        best = d[d.valid].sort_values("iou", ascending=False).drop_duplicates("g")
        big = d[d["cov"] >= 0.5].merge(best[["p", "g"]].rename(columns={"g": "host"}), on="p")
        big = big[big.g != big.host]
        rows.append({"crop_id": c["crop_id"], "split": c["set"], "specimen": c["scan"][:3], "method": m, "valid_gt": len(valid),
                     "found_050": int((best.iou >= 0.5).sum()), "found_075": int((best.iou >= 0.75).sum()),
                     "iou_sum": float(best.iou.sum()), "merged_with_valid": big[big.valid].host.nunique(),
                     "merged_with_excluded": big[~big.valid].host.nunique(),
                     "merged_with_excluded_ge1000": big[~big.valid & (ng[big.g] >= 1000)].host.nunique()})
    return rows


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args(argv)
    with ProcessPoolExecutor(a.workers) as ex:
        d = pd.DataFrame([r for x in ex.map(one, crops(["dev", "test"])) for r in x])
    d.to_csv(OUT / "full_object_per_crop.csv", index=False)
    out = []
    for sc, x in [("dev (12)", d[d.split == "dev"]), ("test (all 52)", d[d.split == "test"]),
                  *[(f"test {s}", g) for s, g in d[d.split == "test"].groupby("specimen")]]:
        s = x.groupby("method")[["valid_gt", "found_050", "found_075", "iou_sum", "merged_with_valid", "merged_with_excluded",
                                 "merged_with_excluded_ge1000"]].sum()
        for m in NAMES:
            r = s.loc[m]
            out.append({"scope": sc, "method": NAMES[m], "valid_gt": int(r.valid_gt), "recall_full_050": r.found_050 / r.valid_gt,
                        "recall_full_075": r.found_075 / r.valid_gt, "mean_full_iou": r.iou_sum / r.valid_gt,
                        **{k: int(r[k]) for k in s.columns if k.startswith("merged")}})
    o = pd.DataFrame(out)
    o.to_csv(OUT / "full_object_pooled.csv", index=False)
    print(o.round(3).to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
