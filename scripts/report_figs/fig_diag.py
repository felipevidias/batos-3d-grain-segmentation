#!/usr/bin/env python3
"""Diagnosis figure of BA-TOS (technical report section 3).
  (a) grain scale on the 52 test crops: BA-TOS's estimate (median of the 1,500 highest EDT maxima) and the pattern-spectrum
      argmax r_g against the GT median inscribed radius (results/test_v3/scale.csv; GT used for the comparison only)
  (b, c) the intensity Tree of Shapes as an instance structure, EFRGP01_00_crop04 z = 100: the opening-by-reconstruction image
      that BA-TOS reads, with GT boundaries, and the best non-overlapping selection of its shapes (runs\\tos_shapes\\v4_openrec;
      docs/TOS_SHAPES.md: about 10 % of the dev grains exist as a shape at IoU >= 0.5)
Output: paper/figs/report/f15_diagnosis.png
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402

from common import (BT, DT, GTC, INK, REPO, contour, fill, load, np, plt, random_cmap, save, show_gray, style)  # noqa: E402

R = Path(r"C:\BA_TOS_DATA\runs\tos_shapes")
CID = "EFRGP01_00_crop04"


def main() -> None:
    s = pd.read_csv(REPO / "results/test_v3/scale.csv")
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.55), gridspec_kw={"width_ratios": [1.05, 1, 1]})
    ax = axs[0]
    ax.plot([4, 17], [4, 17], color=INK, lw=0.6)
    ax.fill_between([4, 17], [3.6, 15.3], [4.4, 18.7], color="#eeeeee", zorder=0)
    ax.scatter(s.gt_inscribed_r_median, s.r_est_e13, s=9, color=BT, label="BA-TOS estimate (EDT maxima)", zorder=3)
    ax.scatter(s.gt_inscribed_r_median, s.v3_r_granulo, s=9, color=DT, marker="s", label="pattern-spectrum argmax r_g", zorder=3)
    ax.set_xlim(4, 17), ax.set_ylim(4, 17), ax.set_aspect("equal")
    ax.set_xlabel("GT median inscribed radius [voxel]"), ax.set_ylabel("estimated radius [voxel]")
    ax.legend(fontsize=5.8, frameon=False, loc="upper left")
    ax.set_title("(a) grain scale, 52 test crops\n(grey: +-10 %)", fontsize=6.5)
    style(ax)
    img = load(R / "prep" / CID / "openrec_flat.tif")[100]
    gt = load(rf"C:\BA_TOS_DATA\crops\{CID}\labels.tif")[100].astype(np.int64)
    lab = load(R / "v4_openrec" / CID / "labels.tif")[100].astype(np.int64)
    show_gray(axs[1], img, 0, 255)
    contour(axs[1], gt, GTC)
    axs[1].set_title("(b) opening-by-reconstruction image\nwith GT boundaries", fontsize=6.5)
    fill(axs[2], lab, random_cmap(int(lab.max()), 2), 0.6, img, 0, 255)
    contour(axs[2], gt, GTC)
    axs[2].set_title("(c) best selection of intensity\nTree-of-Shapes nodes", fontsize=6.5)
    fig.tight_layout(w_pad=0.6)
    save(fig, "f15_diagnosis")


if __name__ == "__main__":
    main()
