#!/usr/bin/env python3
r"""Phase 6c-v2: 52 test crops, 6c-v2 (alpha 0.1, beta 8, convexity s, instance floor V_min) next to F4 (alpha 0.2, beta 8),
the frozen 6c (d17a969), BA-TOS-SF (v3) and Cellpose-SAM (cpsam_v2).

Inputs: results/edt_shapes/fixes/grid_6cv2.csv (scripts/run_6c_fixes.py eval --tag 6cv2, one variant x 52 test crops),
grid_f4.csv, results/edt_shapes/real/per_crop.csv and face_merges_per_crop.csv (as report_6c_fixes_f4.py). evaluate_v2
no-marker (fraction 0.50) unless labelled seed-ignore. Crop-macro and pooled tables are separate (CLAUDE.md rule 5).
Outputs: results/edt_shapes/fixes/6cv2_{per_crop,crop_macro,pooled}.csv, 6cv2_tables.md.
Batos env: python -I scripts\report_6c_v2.py
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
import report_6c_fixes_f4 as f4  # noqa: E402

FX = f4.FX


def main() -> int:
    v2 = pd.read_csv(FX / "grid_6cv2.csv")
    if v2.variant.nunique() != 1 or len(v2) != 52 or set(v2.set) != {"test"}:
        raise SystemExit(f"grid_6cv2.csv must hold 52 test crops of one variant, got {v2.variant.unique()} x {len(v2)}")
    variant = v2.variant.iloc[0]
    base = f4.load()
    v2 = v2.merge(base[base.method == "6c"][["crop_id", "gt_voxels"]], on="crop_id", how="left", validate="one_to_one")
    v2 = v2.assign(method="6c_v2")
    d = pd.concat([v2[[c for c in f4.COLS if c in v2]], base], ignore_index=True)
    if d.groupby("method").crop_id.nunique().ne(52).any() or d.gt_voxels.isna().any():
        raise SystemExit("incomplete per-crop table")
    f4.NAMES = {"6c_v2": f"6c-v2 ({variant})", "6c_fixed": "6c F4 (α 0.2, β 8)", **{k: v for k, v in f4.NAMES.items() if k != "6c_fixed"}}
    d.to_csv(FX / "6cv2_per_crop.csv", index=False)
    macro, pooled = f4.tables(d)
    macro.to_csv(FX / "6cv2_crop_macro.csv", index=False)
    pooled.to_csv(FX / "6cv2_pooled.csv", index=False)
    a, b = (d[d.method == m].set_index("crop_id").f1_iou050 for m in ("6c_v2", "6c"))
    delta = (a - b).sort_values()
    txt = ("### Crop-macro (mean ± sample SD over 52 test crops)\n\n" + f4.md(macro) + "\n\n### Pooled over 52 test crops\n\n"
           + f4.md(pooled) + f"\n\nPer crop, 6c-v2 − frozen 6c F1@0.50: {int((delta > 1e-12).sum())} better, "
           f"{int((delta < -1e-12).sum())} worse, {int((delta.abs() <= 1e-12).sum())} equal; largest drop {delta.min():+.4f} "
           f"({delta.idxmin()}), largest gain {delta.max():+.4f} ({delta.idxmax()}). Instances dropped by the floor on test: "
           f"{int(pd.read_csv(FX / 'grid_6cv2.csv').n_dropped_small.sum())}.\n")
    (FX / "6cv2_tables.md").write_text(txt, encoding="utf-8")
    print(txt)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
