#!/usr/bin/env python3
r"""Phase 6c fix F4: 52 test crops, 6c with the fixed selector (alpha = 0.2, beta = 8) next to the previous 6c run (frozen
d17a969), BA-TOS-SF (v3) and Cellpose-SAM (cpsam_v2).

Inputs: results/edt_shapes/fixes/grid_f4.csv (new 6c, scripts/run_6c_fixes.py eval), results/edt_shapes/real/per_crop.csv
(previous 6c, SF, Cellpose: E1, scripts/evaluate_phase6c.py), results/edt_shapes/fixes/face_merges_per_crop.csv (F3 face
merges of the previous three). All with evaluate_v2 no-marker (fraction 0.50) unless labelled seed-ignore.
Outputs: results/edt_shapes/fixes/f4_per_crop.csv, f4_crop_macro.csv, f4_pooled.csv, f4_tables.md. Crop-macro and pooled
tables are separate (CLAUDE.md rule 5).
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
FX = REPO / "results" / "edt_shapes" / "fixes"
NAMES = {"6c_fixed": "6c fixed (α 0.2, β 8)", "6c": "6c previous (frozen d17a969)", "v3": "BA-TOS-SF (v3)",
         "cellpose:cpsam_v2": "Cellpose-SAM (cpsam_v2)"}
COLS = ["crop_id", "method", "f1_iou050", "f1_iou075", "tp_iou050", "fp_iou050", "fn_iou050", "seedignore_f1_iou050",
        "seedignore_tp_iou050", "seedignore_fp_iou050", "seedignore_fn_iou050", "mean_matched_iou050", "hd95_sum", "hd95_n",
        "hd95_mean", "authors_n_ref", "authors_tp_rec", "authors_n_cand", "authors_tp_prec", "gt6_n_ref", "gt6_tp_rec",
        "gt6_n_cand", "gt6_tp_prec", "face_merge_instances", "face_merge_instances_excluded", "face_merge_gt_grains",
        "face_merge_gt_valid", "face_merge_gt_volume_fraction", "gt_voxels"]


def load() -> pd.DataFrame:
    new = pd.read_csv(FX / "grid_f4.csv")
    if new.variant.nunique() != 1 or new.variant.iloc[0] != "a0.2_b8" or len(new) != 52:
        raise SystemExit(f"grid_f4.csv must hold the 52 test crops of a0.2_b8, got {new.variant.unique()} x {len(new)}")
    new = new.assign(method="6c_fixed")
    old = pd.read_csv(REPO / "results" / "edt_shapes" / "real" / "per_crop.csv")
    old = old[old.split == "test"]
    fm = pd.read_csv(FX / "face_merges_per_crop.csv")
    fm = fm[fm.split == "test"].replace({"method": {"6c_frozen": "6c"}})
    old = old.merge(fm.drop(columns=["split", "specimen"]), on=["crop_id", "method"], how="left", validate="one_to_one")
    new = new.merge(fm[fm.method == "6c"][["crop_id", "gt_voxels"]], on="crop_id", how="left", validate="one_to_one")
    d = pd.concat([new[[c for c in COLS if c in new]], old[[c for c in COLS if c in old]]], ignore_index=True)
    n = d.groupby("method").crop_id.nunique()
    if (n != 52).any():
        raise SystemExit(f"not 52 test crops per method: {n.to_dict()}")
    if d.face_merge_instances.isna().any() or d.gt_voxels.isna().any():
        raise SystemExit("face-merge columns missing for some rows")
    return d


def ratio(a, b):
    return a / b if b else np.nan


def tables(d: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    macro, pooled = [], []
    for m in NAMES:
        x = d[d.method == m]
        si = x.seedignore_f1_iou050.dropna()
        macro.append({"method": NAMES[m], "crops": len(x), "F1@0.50": f"{x.f1_iou050.mean():.3f} ± {x.f1_iou050.std(ddof=1):.3f}",
                      "min F1@0.50": f"{x.f1_iou050.min():.3f}", "F1@0.75": f"{x.f1_iou075.mean():.3f}",
                      "F1@0.50 seed-ignore": f"{si.mean():.3f}" if len(si) else "n/a",
                      "mIoU": f"{x.mean_matched_iou050.mean():.3f}", "HD95": f"{x.hd95_mean.mean():.2f}",
                      "face-merge GT volume fraction": f"{x.face_merge_gt_volume_fraction.mean():.3f} ± {x.face_merge_gt_volume_fraction.std(ddof=1):.3f}"})
        tp, fp, fn = (int(x[c].sum()) for c in ("tp_iou050", "fp_iou050", "fn_iou050"))
        pooled.append({"method": NAMES[m], "TP / FP / FN": f"{tp} / {fp} / {fn}", "F1@0.50": f"{2 * tp / (2 * tp + fp + fn):.4f}",
                       "seed-ignore TP / FP / FN": (f"{int(x.seedignore_tp_iou050.sum())} / {int(x.seedignore_fp_iou050.sum())} / "
                                                    f"{int(x.seedignore_fn_iou050.sum())}") if x.seedignore_tp_iou050.notna().all() else "n/a",
                       "HD95 (matched pairs)": f"{ratio(x.hd95_sum.sum(), x.hd95_n.sum()):.2f}",
                       "contacts vs authors P / R": f"{ratio(x.authors_tp_prec.sum(), x.authors_n_cand.sum()):.3f} / {ratio(x.authors_tp_rec.sum(), x.authors_n_ref.sum()):.3f}",
                       "contacts vs GT 6-adj. P / R": f"{ratio(x.gt6_tp_prec.sum(), x.gt6_n_cand.sum()):.3f} / {ratio(x.gt6_tp_rec.sum(), x.gt6_n_ref.sum()):.3f}",
                       "face-merge instances (with excluded)": f"{int(x.face_merge_instances.sum())} ({int(x.face_merge_instances_excluded.sum())})",
                       "valid grains in face-merges": int(x.face_merge_gt_valid.sum()),
                       "face-merge GT volume fraction": f"{(x.face_merge_gt_volume_fraction * x.gt_voxels).sum() / x.gt_voxels.sum():.3f}"})
    return pd.DataFrame(macro), pd.DataFrame(pooled)


def md(t: pd.DataFrame) -> str:
    return "\n".join(["| " + " | ".join(t.columns) + " |", "|" + "---|" * len(t.columns)]
                     + ["| " + " | ".join(str(v) for v in r) + " |" for r in t.itertuples(index=False)])


def main() -> int:
    d = load()
    d.to_csv(FX / "f4_per_crop.csv", index=False)
    macro, pooled = tables(d)
    macro.to_csv(FX / "f4_crop_macro.csv", index=False)
    pooled.to_csv(FX / "f4_pooled.csv", index=False)
    a = d[d.method == "6c_fixed"].set_index("crop_id")
    b = d[d.method == "6c"].set_index("crop_id")
    delta = (a.f1_iou050 - b.f1_iou050).sort_values()
    txt = ("### Crop-macro (mean ± sample SD over 52 crops)\n\n" + md(macro) + "\n\n### Pooled over 52 crops\n\n" + md(pooled)
           + f"\n\nPer crop, fixed − previous 6c F1@0.50: {int((delta > 1e-12).sum())} better, {int((delta < -1e-12).sum())} worse, "
           f"{int((delta.abs() <= 1e-12).sum())} equal; largest drop {delta.min():+.4f} ({delta.idxmin()}), largest gain "
           f"{delta.max():+.4f} ({delta.idxmax()}).\n")
    (FX / "f4_tables.md").write_text(txt, encoding="utf-8")
    print(txt)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
