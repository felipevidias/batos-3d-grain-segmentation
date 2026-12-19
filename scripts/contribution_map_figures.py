#!/usr/bin/env python3
r"""Figures for docs/CONTRIBUTION_MAP.tex and the meeting slides: the per-grain IoU scatter and the volume-ratio histogram of
results/compare_6c_cellpose/ (same design), redrawn for the final method BA-TOS-D (6c-v3) vs Cellpose-SAM (cpsam_v2).

Data: runs\edt_shapes\lite\grains\<crop>.json (scripts/run_6c_lite.py grains; evaluate_v2 no-marker matching at IoU 0.50,
evaluation domain) for the 52 test crops. Grains matched by both methods are plotted; their numbers are printed on the figure.
Colours: categorical slots 1-2 of the validated default palette (dataviz skill), light surface.
Output: paper/figs/journal/cmap_iou_scatter_6cv3.png, cmap_volume_ratio_6cv3.png
Batos env: python -I scripts\contribution_map_figures.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "scripts"), str(REPO / "src")]
from run_phase6c import RUNS, crops  # noqa: E402

FIG = REPO / "paper" / "figs" / "journal"
D, CP, INK, MUTED = "#257de0", "#f47230", "#222222", "#666666"


def load() -> pd.DataFrame:
    rows = []
    for c in crops(["test"]):
        r = json.loads((RUNS / "edt_shapes/lite/grains" / f"{c['crop_id']}.json").read_text(encoding="utf-8"))["methods"]
        for m, k in (("lite", "d"), ("cp", "cp")):
            rows += [{"crop_id": c["crop_id"], "gt": g["gt"], "method": k, "iou": g["iou"], "vr": g["vol_ratio_domain"]}
                     for g in r[m]["grains"]]
    g = pd.DataFrame(rows).pivot_table(index=["crop_id", "gt"], columns="method", values=["iou", "vr"])
    g.columns = [f"{a}_{b}" for a, b in g.columns]
    return g.dropna().reset_index()


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(MUTED)
    ax.tick_params(colors=MUTED, labelsize=8)
    ax.xaxis.label.set_color(INK), ax.yaxis.label.set_color(INK)


def scatter(g: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(4.6, 4.4))
    ax.scatter(g.iou_cp, g.iou_d, s=4, c=D, alpha=0.25, lw=0)
    ax.plot([0.5, 1], [0.5, 1], color=INK, lw=0.8)
    ax.set_xlim(0.5, 1), ax.set_ylim(0.5, 1), ax.set_aspect("equal")
    ax.set_xlabel("IoU Cellpose-SAM", fontsize=9), ax.set_ylabel("IoU BA-TOS-D (6c-v3)", fontsize=9)
    above, below = (g.iou_d > g.iou_cp).mean(), (g.iou_d < g.iou_cp).mean()
    ax.set_title(f"{len(g):,} grains matched by both (line: identity), 52 test crops\nBA-TOS-D higher on {above:.1%}, lower on {below:.1%}; "
                 f"median {g.iou_d.median():.3f} vs {g.iou_cp.median():.3f}", fontsize=8.5, color=INK)
    ins = ax.inset_axes([0.56, 0.10, 0.40, 0.28])
    ins.hist((g.iou_d - g.iou_cp).clip(-0.3, 0.3), bins=60, color=D)
    ins.axvline(0, color=INK, lw=0.6)
    ins.set_title("IoU difference (clipped ±0.3)", fontsize=6.5, color=INK)
    ins.tick_params(labelsize=6, colors=MUTED), ins.set_yticks([])
    style(ax)
    fig.tight_layout()
    fig.savefig(FIG / "cmap_iou_scatter_6cv3.png", dpi=150)
    plt.close(fig)


def volume(g: pd.DataFrame) -> None:
    fig, ax = plt.subplots(figsize=(6.0, 3.3))
    bins = np.linspace(0.85, 1.25, 81)
    ax.axvspan(0.95, 1.05, color="#eeeeee", zorder=0)
    ax.axvline(1, color=INK, lw=0.7)
    for k, col, name in (("d", D, "BA-TOS-D (6c-v3)"), ("cp", CP, "Cellpose-SAM")):
        v = g[f"vr_{k}"]
        ax.hist(v.clip(0.85, 1.25), bins=bins, histtype="stepfilled", alpha=0.6, color=col, ec="white", lw=0.4,
                label=f"{name}: {v.mean():.3f} ± {v.std():.3f}, within ±5 %: {((v - 1).abs() <= 0.05).mean():.1%}")
    ax.set_xlabel("predicted / GT volume (evaluation domain; clipped to 0.85–1.25)", fontsize=8.5)
    ax.set_ylabel("grains", fontsize=8.5)
    ax.legend(fontsize=7.5, frameon=False, loc="lower left", bbox_to_anchor=(0, 1.0), labelcolor=INK,
              title="mean ± SD per method; grey band: ±5 % of GT volume", title_fontsize=7.5)
    style(ax)
    fig.tight_layout()
    fig.savefig(FIG / "cmap_volume_ratio_6cv3.png", dpi=150)
    plt.close(fig)


def main() -> int:
    g = load()
    scatter(g)
    volume(g)
    print(f"{len(g)} grains matched by both; median IoU D {g.iou_d.median():.3f} CP {g.iou_cp.median():.3f}; "
          f"D > CP {(g.iou_d > g.iou_cp).mean():.3f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
