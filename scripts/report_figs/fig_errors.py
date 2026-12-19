#!/usr/bin/env python3
"""F7 (technical report): error gallery on the 52 test crops, three orthogonal planes through each error.
  f07a  every distance-tree error: FN GT 261 (EORGP01_00_test01) with its two FP halves, the FP face cap on EORGP01_01_test08,
        the FP sliver on EMRGP01_01_test06 (5 errors: 1 FN + 4 FP, at IoU 0.50, evaluate_v2 no-marker fraction 0.50)
  f07b  six of Cellpose-SAM's 32 FPs, two per frequent class and one per rare class, from results/compare_6c_cellpose/data/errors.csv
        (class_final, reviewed one by one)
Panels: grey (one window), GT contours magenta, the method's contours in its colour, the error instance filled.
Error lists: runs\\edt_shapes\\lite\\grains\\<crop>.json (method "lite" = distance-tree) and errors.csv for Cellpose-SAM.
Outputs: paper/figs/report/f07a_errors_distance_tree.png, f07b_errors_cellpose.png
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import matplotlib  # noqa: E402
import pandas as pd  # noqa: E402

from common import (CP, DT, GTC, REPO, RUNS, all_crops, contour, gray, labels, ndi, np, plt, save, show_gray)  # noqa: E402

LO, HI = 13000.0, 54000.0
HW = 28  # half window


def planes(vol: np.ndarray, ctr) -> list[np.ndarray]:
    z, y, x = [int(round(v)) for v in ctr]
    out = []
    for ax in range(3):
        sl = [slice(None)] * 3
        sl[ax] = [z, y, x][ax]
        out.append(vol[tuple(sl)])
    return out


def win(shape2, c2):
    """Window of 2*HW around c2 clamped inside the slice."""
    lo = [int(min(max(round(c) - HW, 0), n - 2 * HW)) for c, n in zip(c2, shape2)]
    return tuple(slice(a, a + 2 * HW) for a in lo)


def panel_row(axs, c, ctr, method: str, focus: dict, title: str) -> None:
    g = gray(c)
    gt = labels("gt", c)
    pr = labels(method, c)
    col = DT if method == "dt" else CP
    z, y, x = ctr
    centres2 = [(y, x), (z, x), (z, y)]
    names = ["xy (z = {})", "xz (y = {})", "yz (x = {})"]
    for k, (ax, gs, gts, ps) in enumerate(zip(axs, planes(g, ctr), planes(gt, ctr), planes(pr, ctr))):
        w = win(gs.shape, centres2[k])
        show_gray(ax, gs[w], LO, HI)
        for lab, fc in focus.get("pred", []):
            m = (ps[w] == lab)
            rgba = np.zeros(m.shape + (4,))
            rgba[m] = matplotlib.colors.to_rgba(fc, 0.45)
            ax.imshow(rgba, interpolation="nearest")
        for lab in focus.get("gt", []):
            m = (gts[w] == lab)
            rgba = np.zeros(m.shape + (4,))
            rgba[m] = matplotlib.colors.to_rgba(GTC, 0.35)
            ax.imshow(rgba, interpolation="nearest")
        contour(ax, gts[w], GTC)
        contour(ax, ps[w], col)
        ax.set_title(names[k].format(int(round([z, y, x][k]))), fontsize=6)
    axs[0].set_ylabel(title, fontsize=6.5)


def centroid(lab: np.ndarray, ids) -> tuple:
    return tuple(float(v) for v in ndi.center_of_mass(np.isin(lab, ids)))


def distance_tree(C) -> None:
    errs = []
    for cid in C:
        r = json.loads((RUNS / "edt_shapes/lite/grains" / f"{cid}.json").read_text(encoding="utf-8"))["methods"]["lite"]
        if r["fp"] or r["fn"]:
            errs.append((cid, r))
    assert sum(r["fp"] + r["fn"] for _, r in errs) == 5, "expected 5 distance-tree errors (1 FN + 4 FP)"
    rows = []
    for cid, r in errs:
        fps = [f["pred"] for f in r["fps"]]
        if r["fn"]:
            gt = labels("gt", C[cid])
            matched = {g["gt"] for g in r["grains"]}
            from batos_v2.evaluate_v2 import reference_protocol
            valid = set(int(v) for v in reference_protocol(gt)["valid_ids"])
            fn = sorted(valid - matched)
            rows.append((cid, {"gt": fn, "pred": [(p, DT) for p in fps]}, centroid(gt, fn),
                         f"{cid}\nFN GT {fn[0]} + FP {', '.join(map(str, fps))}"))
        else:
            pr = labels("dt", C[cid])
            for p, f in zip(fps, r["fps"]):
                rows.append((cid, {"pred": [(p, DT)]}, centroid(pr, [p]), f"{cid}\nFP {p} ({f['voxels']} voxels)"))
    fig, axs = plt.subplots(len(rows), 3, figsize=(4.6, 1.62 * len(rows)))
    for i, (cid, focus, ctr, t) in enumerate(rows):
        panel_row(axs[i], C[cid], ctr, "dt", focus, t)
    fig.tight_layout(h_pad=0.3, w_pad=0.2)
    save(fig, "f07a_errors_distance_tree")


def cellpose(C) -> None:
    e = pd.read_csv(REPO / "results/compare_6c_cellpose/data/errors.csv")
    e = e[(e.method == "cp") & (e.type == "FP")]
    picks = ["cp-FP-12", "cp-FP-16", "cp-FP-24", "cp-FP-29", "cp-FP-15", "cp-FP-27"]
    fig, axs = plt.subplots(3, 6, figsize=(7.2, 4.15))
    for k, eid in enumerate(picks):
        r = e[e.error_id == eid].iloc[0]
        i, j = k // 2, 3 * (k % 2)
        panel_row(axs[i, j:j + 3], C[r.crop_id], (r.cz, r.cy, r.cx), "cp", {"pred": [(int(r.label), CP)]},
                  f"{r.crop_id}\n{r.class_final}, {int(r.voxels)} vox")
    fig.tight_layout(h_pad=0.3, w_pad=0.2)
    save(fig, "f07b_errors_cellpose")


if __name__ == "__main__":
    C = all_crops(["test"])
    distance_tree(C)
    cellpose(C)
