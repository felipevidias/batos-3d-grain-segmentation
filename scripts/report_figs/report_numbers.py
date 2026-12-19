#!/usr/bin/env python3
"""Main results table of the technical report (52 test crops, pooled), BA-TOS / distance-tree / Cellpose-SAM.

Sources (nothing re-run): results/contribution_map/final_table.csv (TP/FP/FN, F1@0.50/0.75, mIoU, signed surface distance,
within +-5 %, contacts, core-free F1, parameters), results/edt_shapes/lite/test_pooled.csv and test_grain_level.csv
(HD95, face merges, volume ratio, membrane FPs of the distance-tree and Cellpose-SAM), results/report/cost_per_crop.csv
(runtime, memory), results/report/f08_numbers.json (volume ratio of BA-TOS). Computed here for BA-TOS only, with the same
functions as for the other two: HD95 of matched pairs (evaluate_phase6c.hd95_pairs) and face merges
(batos_v2.face_merge.evaluate_with_face_merges, evaluate_v2 no-marker fraction 0.50); membrane FPs of BA-TOS from
results/nocore/four_methods/per_crop.csv. Cache: runs\\report_numbers\\<crop>.json.
Outputs: results/report/main_table.csv, main_table.md.  Batos env: python -I scripts/report_figs/report_numbers.py --workers 2
"""
from __future__ import annotations

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402

from common import NUM, REPO, RUNS, all_crops, labels, np  # noqa: E402

CACHE = RUNS / "report_numbers"
FRAC = dict(rule="fraction", ignore_overlap_threshold=0.50)


def sf_one(cid: str) -> dict:
    f = CACHE / f"{cid}.json"
    if f.exists():
        return json.loads(f.read_text(encoding="utf-8"))
    from batos_v2.face_merge import evaluate_with_face_merges
    from evaluate_phase6c import hd95_pairs
    c = all_crops(["test"])[cid]
    gt, pred = labels("gt", c), labels("bt", c)
    m, _, morph = evaluate_with_face_merges(pred, gt, None, morph_iou=0.50, **FRAC)
    pairs = list(zip(morph.prediction_label.astype(int), morph.gt_label.astype(int))) if len(morph) else []
    hd = hd95_pairs(pred, gt, pairs) if pairs else []
    row = {"crop_id": cid, "gt_voxels": int((gt > 0).sum()), "hd95_sum": float(np.sum(hd)), "hd95_n": len(hd),
           **{k: (float(v) if v is not None else None) for k, v in m.items()
              if k.startswith(("face_merge", "tp_iou050", "fp_iou050", "fn_iou050", "mean_matched_iou050"))}}
    CACHE.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(row, indent=1), encoding="utf-8")
    return row


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workers", type=int, default=2)
    a = ap.parse_args(argv)
    cids = sorted(all_crops(["test"]))
    with ProcessPoolExecutor(a.workers) as ex:
        sf = pd.DataFrame(list(ex.map(sf_one, cids)))
    ft = pd.read_csv(REPO / "results/contribution_map/final_table.csv").set_index("method")
    tp = pd.read_csv(REPO / "results/edt_shapes/lite/test_pooled.csv").set_index("method")
    gl = pd.read_csv(REPO / "results/edt_shapes/lite/test_grain_level.csv").set_index("method")
    pc = pd.read_csv(REPO / "results/nocore/four_methods/per_crop.csv")
    cost = pd.read_csv(NUM / "cost_per_crop.csv")
    f08 = json.loads((NUM / "f08_numbers.json").read_text(encoding="utf-8"))
    pcs = pc[(pc.method == "sf") & (pc.condition == "original") & (pc.set == "test")]
    assert int(sf.tp_iou050.sum()) == 7437 and int(sf.fn_iou050.sum()) == 1177, "BA-TOS TP/FN differ from the table of record"
    keys = {"bt": "BA-TOS-SF (v3)", "dt": "BA-TOS-D (6c-v3)", "cp": "Cellpose-SAM (cpsam_v2)"}
    lite = {"dt": "6c-v3 candidate prep-lite", "cp": "Cellpose-SAM (cpsam_v2)"}
    rows = []
    for m, k in keys.items():
        r = ft.loc[k]
        c = cost[cost.method == m]
        row = {"method": {"bt": "BA-TOS", "dt": "distance-tree", "cp": "Cellpose-SAM"}[m], "TP / FP / FN": r["TP / FP / FN"],
               "F1@0.50": float(r["F1@0.50"]), "F1@0.75": float(r["F1@0.75"]), "mIoU": float(r["mIoU (matched grains)"]),
               "median signed surface distance": float(r["median signed surface dist. [vox]"]),
               "within 5 %": float(r["grains within ±5 % volume"]), "contacts P": float(r["contacts P"]),
               "contacts R": float(r["contacts R"]), "F1@0.50 core-free": float(r["F1@0.50 core-free"]),
               "median s per crop": float(c.seconds.median()), "median peak GB": float(c.peak_gb.median())}
        if m == "bt":
            row |= {"HD95": sf.hd95_sum.sum() / sf.hd95_n.sum(),
                    "volume ratio": f"{f08['volume']['bt']['mean']:.3f} ± {f08['volume']['bt']['sd']:.3f}",
                    "face-merge instances": int(sf.face_merge_instances.sum()),
                    "face-merge GT volume fraction": float((sf.face_merge_gt_volume_fraction * sf.gt_voxels).sum() / sf.gt_voxels.sum()),
                    "membrane FPs": int(pcs.membrane_fp.sum())}
        else:
            t, g = tp.loc[lite[m]], gl.loc[lite[m]]
            row |= {"HD95": float(t["HD95 (matched pairs)"]), "volume ratio": g["volume ratio mean ± SD"],
                    "face-merge instances": int(str(t["face-merge instances (with excluded)"]).split()[0]),
                    "face-merge GT volume fraction": float(t["face-merge GT volume fraction"]),
                    "membrane FPs": int(g["membrane FPs (≥ 50 % membrane)"])}
        rows.append(row)
    d = pd.DataFrame(rows)
    d.to_csv(NUM / "main_table.csv", index=False)
    t = d.set_index("method").T
    md = ["| metric | " + " | ".join(t.columns) + " |", "|---" * (len(t.columns) + 1) + "|"]
    md += ["| " + str(k) + " | " + " | ".join(f"{v:.4g}" if isinstance(v, float) else str(v) for v in r) + " |" for k, r in t.iterrows()]
    (NUM / "main_table.md").write_text("Pooled over the 52 test crops (8,614 valid GT grains); scripts/report_figs/report_numbers.py\n\n"
                                       + "\n".join(md) + "\n", encoding="utf-8")
    print(d.T.to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
