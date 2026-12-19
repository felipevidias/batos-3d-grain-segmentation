#!/usr/bin/env python3
r"""E3 step 3b: BA-TOS-SF route per crop, original vs core-free (e23c/route/route_summary.csv: gate, marker region median/Q75,
selected source and marker count), joined with the per-crop F1 and FN typing of results/nocore/per_crop.csv.
Output: results/nocore/sf_routes.csv and a summary on stdout. Batos env: python -I scripts\nocore_sf_routes.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "scripts"), str(REPO / "src")]
from evaluate_nocore import RUNS, SF_ORIG  # noqa: E402
from run_nocore import crops  # noqa: E402


def route(d: Path) -> dict:
    f = d / "e23c/route/route_summary.csv"
    if not f.exists():
        raise SystemExit(f"missing {f}")
    r = pd.read_csv(f).iloc[0]
    return {"gate": bool(r.gate_triggered), "mv": r.region_voxels_median, "qv": r.region_voxels_q75,
            "source": r.selected_source, "markers": int(r.selected_marker_count)}


def main() -> int:
    pc = pd.read_csv(REPO / "results/nocore/per_crop.csv").query("method == 'sf'")
    rows = []
    for c in crops(["dev", "test"]):
        cid = c["crop_id"]
        o, n = route(SF_ORIG[c["set"]] / cid), route(RUNS / "nocore/sf" / cid)
        r = {"crop_id": cid, "set": c["set"]} | {f"{k}_orig": v for k, v in o.items()} | {f"{k}_nc": v for k, v in n.items()}
        for cond, s in (("original", "orig"), ("core-free", "nc")):
            x = pc[(pc.crop_id == cid) & (pc.condition == cond)].iloc[0]
            r |= {f"{k}_{s}": x[k] for k in ("f1_iou050", "tp_iou050", "fp_iou050", "fn_iou050", "fn_missed", "fn_merge",
                                             "fn_split", "merged_grains", "split_grains", "valid_gt_count")}
        rows.append(r)
    d = pd.DataFrame(rows)
    d.to_csv(REPO / "results/nocore/sf_routes.csv", index=False)
    print("gate fired: original", int(d.gate_orig.sum()), "core-free", int(d.gate_nc.sum()), "of", len(d))
    print("markers per valid GT grain: original median %.2f, core-free median %.2f" % (
        (d.markers_orig / d.valid_gt_count_orig).median(), (d.markers_nc / d.valid_gt_count_nc).median()))
    for g, x in d.groupby("gate_nc"):
        print(f"core-free gate {g}: n {len(x)}, F1 orig {x.f1_iou050_orig.mean():.3f} -> nc {x.f1_iou050_nc.mean():.3f}, "
              f"markers nc median {x.markers_nc.median():.0f} (orig {x.markers_orig.median():.0f}), "
              f"mv/qv nc median {x.mv_nc.median():.1f}/{x.qv_nc.median():.1f}, dFN missed/merge/split "
              f"{int((x.fn_missed_nc - x.fn_missed_orig).sum())}/{int((x.fn_merge_nc - x.fn_merge_orig).sum())}/"
              f"{int((x.fn_split_nc - x.fn_split_orig).sum())}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
