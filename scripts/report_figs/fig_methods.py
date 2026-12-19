#!/usr/bin/env python3
"""F5 and F10 (technical report): the same slice segmented by every method.
F5: GT | BA-TOS | distance-tree | Cellpose-SAM contours on z = 100 of three test crops (EFR, EMS, EOS), one grey window.
F10: dark-core ablation, EFRGP01_00_test01 z = 100: rows original / core-free (dark cores < 0.1 V_g filled with the grey
level of their shell, results/nocore), columns raw grey, BA-TOS, distance-tree, Cellpose-SAM.
F1@0.50 in the titles: results/nocore/four_methods/per_crop.csv (evaluate_v2 no-marker, fraction 0.50, IoU 0.50).
Outputs: paper/figs/report/f05_methods_slices.png, f10_darkcore.png.  Batos env: python -I scripts/report_figs/fig_methods.py
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402

from common import (COLOR, NAME, REPO, all_crops, contour, fill, gray, labels, plt, random_cmap, save, show_gray)  # noqa: E402

LO, HI = 13000.0, 54000.0
KEY = {"bt": "sf", "dt": "6c-v3", "cp": "cpsam"}
PC = pd.read_csv(REPO / "results/nocore/four_methods/per_crop.csv")


def f1(m: str, cid: str, cond="original") -> float:
    r = PC[(PC.method == KEY[m]) & (PC.crop_id == cid) & (PC.condition == cond)]
    return float(r.f1_iou050.iloc[0])


def f05(C) -> None:
    rows = ["EFRGP01_00_test01", "EMSGP01_00_test01", "EOSGP01_01_test05"]
    fig, axs = plt.subplots(3, 4, figsize=(7.2, 5.9))
    for i, cid in enumerate(rows):
        c = C[cid]
        g = gray(c)[100]
        for j, m in enumerate(["gt", "bt", "dt", "cp"]):
            ax = axs[i, j]
            show_gray(ax, g, LO, HI)
            contour(ax, labels(m, c)[100], COLOR[m])
            t = NAME[m] if m == "gt" else f"{NAME[m]}  F1 {f1(m, cid):.3f}"
            ax.set_title(t, fontsize=7, color="#191919")
            if j == 0:
                ax.set_ylabel(cid, fontsize=7)
    fig.tight_layout(h_pad=1.0, w_pad=0.3)
    save(fig, "f05_methods_slices")


def f10(C) -> None:
    cid = "EFRGP01_00_test01"
    c = C[cid]
    fig, axs = plt.subplots(2, 4, figsize=(7.2, 4.1))
    for i, cond in enumerate(["original", "core-free"]):
        g = gray(c, cond)[100]
        show_gray(axs[i, 0], g, LO, HI)
        axs[i, 0].set_title("raw grey", fontsize=7)
        axs[i, 0].set_ylabel(cond, fontsize=8)
        for j, m in enumerate(["bt", "dt", "cp"], 1):
            lab = labels(m, c, cond)[100]
            fill(axs[i, j], lab, random_cmap(int(lab.max()) if lab.max() else 1, 3), 0.6, g, LO, HI)
            contour(axs[i, j], lab, COLOR[m])
            axs[i, j].set_title(f"{NAME[m]}  F1 {f1(m, cid, cond):.3f}", fontsize=7)
    fig.suptitle(f"{cid}, z = 100: one colour per predicted instance; dark cores filled in the bottom row", fontsize=8)
    fig.tight_layout(h_pad=1.0, w_pad=0.3)
    save(fig, "f10_darkcore")


if __name__ == "__main__":
    C = all_crops(["test"])
    f05(C)
    f10(C)
