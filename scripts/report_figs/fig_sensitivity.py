#!/usr/bin/env python3
"""F13 (technical report): one-at-a-time sensitivity of the distance-tree selector on the 12 dev crops (2,808 valid GT grains).
Input: results/report/sensitivity_dev.csv (scripts/report_figs/sweep_dev.py eval). Each panel: one parameter swept, the others
frozen; the frozen value (production run) is marked. Top row: pooled F1@0.50 (sums of TP/FP/FN over the 12 crops); bottom row:
mean IoU of matched grains, pooled over grains (TP-weighted). Also writes results/report/f13_numbers.csv (one row per setting).
Output: paper/figs/report/f13_sensitivity.png.  Batos env: python -I scripts/report_figs/fig_sensitivity.py
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402

from common import DT, INK, NUM, np, plt, save, style  # noqa: E402

FROZEN = {"alpha": 0.1, "beta": 8.0, "s": 0.93, "vmin": 0.1, "rg": 1.0}
LABEL = {"alpha": "alpha [r_g]", "beta": "beta [V_g]", "s": "solidity s", "vmin": "V_min [V_g]", "rg": "r_g factor (selector)"}
S_OFF = 1.0  # x position of "tie-break off"


def pooled(g: pd.DataFrame) -> pd.Series:
    tp, fp, fn = g.tp_iou050.sum(), g.fp_iou050.sum(), g.fn_iou050.sum()
    return pd.Series({"crops": len(g), "tp": tp, "fp": fp, "fn": fn, "f1": 2 * tp / (2 * tp + fp + fn),
                      "miou": (g.mean_matched_iou050 * g.tp_iou050).sum() / tp, "face_merge": g.face_merge_instances.sum()})


def main() -> int:
    d = pd.read_csv(NUM / "sensitivity_dev.csv")
    n = d.groupby("variant").size()
    if (n != 12).any():
        raise SystemExit(f"variants without 12 crops: {n[n != 12].to_dict()}")
    agg = d.groupby(["variant", "param", "value"], dropna=False).apply(pooled, include_groups=False).reset_index()
    fr = agg[agg.variant == "frozen"].iloc[0]
    v01 = agg[agg.variant == "vmin_0.1"].iloc[0]
    if (v01.tp, v01.fp, v01.fn) != (fr.tp, fr.fp, fr.fn):
        raise SystemExit("V_min 0.1 applied after the fact differs from the production run")
    rows = []
    for p in FROZEN:
        a = agg[agg.param == p].copy()
        if p == "s":
            a["value"] = a.value.fillna(S_OFF)
        a = pd.concat([a, fr.to_frame().T.assign(param=p, value=FROZEN[p])]) if p != "vmin" else a
        rows.append(a.assign(param=p).astype({"value": float}).sort_values("value"))
    t = pd.concat(rows)
    t.to_csv(NUM / "f13_numbers.csv", index=False)
    fig, axs = plt.subplots(2, 5, figsize=(7.2, 3.1), sharey="row")
    for k, p in enumerate(FROZEN):
        a = t[t.param == p]
        for r, col in enumerate(("f1", "miou")):
            ax = axs[r, k]
            ax.plot(a.value, a[col], "-o", color=DT, ms=3, lw=1.2)
            f = a[np.isclose(a.value, FROZEN[p])]
            ax.plot(f.value, f[col], "o", ms=6, mfc="none", mec=INK, mew=1)
            if p == "s":
                ax.set_xticks([0.85, 0.9, 0.93, 0.97, S_OFF], ["0.85", "0.90", "0.93", "0.97", "off"], fontsize=5.5)
            if p in ("beta",):
                ax.set_xscale("log", base=2)
            style(ax, "y")
            if r == 1:
                ax.set_xlabel(LABEL[p], fontsize=6.5)
    axs[0, 0].set_ylabel("pooled F1@0.50", fontsize=6.5)
    axs[1, 0].set_ylabel("mIoU (matched)", fontsize=6.5)
    fig.tight_layout(w_pad=0.4, h_pad=0.6)
    save(fig, "f13_sensitivity")
    pd.set_option("display.width", 200)
    print(t[["param", "value", "tp", "fp", "fn", "f1", "miou", "face_merge"]].round(4).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
