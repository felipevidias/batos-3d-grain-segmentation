#!/usr/bin/env python3
"""F1 dataset figures (technical report): one raw greyscale slice per specimen family, all in the same grey window, and the
authors' Label over one boundary crop, plus the cross-section of a full scan with the crops that cut it.
Inputs: test crops gray.tif / labels.tif (interior crop of each family, slice z = 100), EFRGP01_00 full greyscale (one page).
Outputs: paper/figs/report/f01a_families.png, f01b_scan_label.png.  Batos env: python -I scripts/report_figs/fig_dataset.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from matplotlib.patches import Rectangle  # noqa: E402

from common import (GREY, REPO, all_crops, edges, fill, gray, labels, np, plt, random_cmap, save, show_gray, tifffile)

LO, HI = 13000.0, 54000.0  # one raw grey window for all six specimens (their p1-p99 lie in 13 000-54 000)
FAM = ["EFR", "EFS", "EMR", "EMS", "EOR", "EOS"]


def families(C) -> None:
    fig, axs = plt.subplots(2, 3, figsize=(7.2, 5.1))
    for ax, f in zip(axs.ravel(), FAM):
        cid = next(k for k, c in C.items() if k.startswith(f) and c["test_class"] == "interior")
        g = gray(C[cid])[100]
        show_gray(ax, g, LO, HI)
        ax.set_title(f"{f}  ({cid}, z = 100)", fontsize=7.5)
        # zoom inset on the darkest enclosed spots: dark cores inside grains
        ins = ax.inset_axes([0.62, 0.62, 0.38, 0.38])
        y0, x0 = 20, 20
        show_gray(ins, g[y0:y0 + 50, x0:x0 + 50], LO, HI)
        for s in ins.spines.values():
            s.set_visible(True), s.set_color("#f2a600"), s.set_linewidth(1.2)
        ax.add_patch(Rectangle((x0 - 0.5, y0 - 0.5), 50, 50, fill=False, ec="#f2a600", lw=1.0))
    fig.suptitle("Raw greyscale, one interior test crop per specimen family, same grey window (13 000 - 54 000); "
                 "insets: 50 x 50 voxel zoom", fontsize=8)
    fig.tight_layout()
    save(fig, "f01a_families")


def scan_and_label(C) -> None:
    z = 350
    page = tifffile.TiffFile(GREY / "EFR" / "Greyscale" / "EFRGP01_00.tif").pages[z].asarray().astype(np.float32)
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.75), gridspec_kw={"width_ratios": [1.25, 1, 1]})
    ys, xs = np.nonzero(page > 20000)
    y0, y1, x0, x1 = ys.min() - 15, ys.max() + 15, xs.min() - 15, xs.max() + 15
    axs[0].imshow(page, cmap="gray", vmin=LO, vmax=HI, interpolation="nearest")
    axs[0].set_xlim(x0, x1), axs[0].set_ylim(y1, y0)
    axs[0].set_xticks([]), axs[0].set_yticks([])
    dev = {c["crop_id"]: c for c in json.loads((REPO / "data/metadata/crops_sibgrapi.json").read_text(encoding="utf-8"))["crops"]}
    for cid, c in list(C.items()) + list(dev.items()):
        if c.get("scan") == "EFRGP01_00" and c["z"] <= z < c["z"] + 200:
            col = "#257de0" if "test" in cid else "#f47230"
            axs[0].add_patch(Rectangle((c["x"], c["y"]), 200, 200, fill=False, ec=col, lw=1.0))
    axs[0].set_title(f"EFRGP01_00, cross-section z = {z}\ntest (blue) / development (orange) crops", fontsize=7)
    cid = "EFRGP01_00_test02"
    c = C[cid]
    g, gt = gray(c)[100], labels("gt", c)[100]
    show_gray(axs[1], g, LO, HI)
    axs[1].set_title(f"{cid}, boundary crop, z = 100\nmembrane and exterior air at lower left", fontsize=7)
    fill(axs[2], gt, random_cmap(int(gt.max()), 1), 0.55, g, LO, HI)
    e = edges(gt)
    rgba = np.zeros(e.shape + (4,))
    rgba[e] = (1, 1, 1, 0.9)
    axs[2].imshow(rgba, interpolation="nearest")
    axs[2].set_title("same slice, authors' Label\n(one colour per grain)", fontsize=7)
    fig.tight_layout()
    save(fig, "f01b_scan_label")


if __name__ == "__main__":
    C = all_crops(["test"])
    families(C)
    scan_and_label(C)
