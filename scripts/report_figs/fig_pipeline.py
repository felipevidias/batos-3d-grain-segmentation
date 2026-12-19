#!/usr/bin/env python3
"""F3 and F4 (technical report): the distance-tree method on the development crop EFRGP01_00_crop04.
  f03  slice z = 100: raw grey -> specimen mask -> EDT -> node of each pixel's level coloured by grainness g -> selected
       (representative) cores -> watershed labels -> contact graph (instances adjacent on this slice and in contacts.csv)
  f04  selector attributes: (a) every internal node, branch height vs volume, alpha and beta lines; (b) regional maxima of g,
       inscribed radius vs extinction, coloured by the solidity of the merge node of their branch; (c) solidity of the tested
       merge nodes with s; (d) grown instance volumes with V_min (from the V_min = 1 voxel run of scripts/report_figs/sweep_dev.py)
Data: results/report/tree_EFRGP01_00_crop04.npz (extract_tree.py: frozen functions, identical to the production tree) and the
production outputs runs\\edt_shapes\\lite\\a0.1_b8_s0.93_m0.1vg\\EFRGP01_00_crop04 (mask, cores, labels_all, contacts.csv).
Outputs: paper/figs/report/f03_pipeline.png, f04_selector.png
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import matplotlib  # noqa: E402
import pandas as pd  # noqa: E402

from common import (DT, INK, MUTED, NUM, RUNS, LITE, VARIANT, all_crops, fill, gray, load, ndi, np, plt, random_cmap,  # noqa: E402
                    save, show_gray, style)

CID = "EFRGP01_00_crop04"


def f03(T, c) -> None:
    z = int(T["slice_z"])
    d = LITE / VARIANT / CID
    g = gray(c)[z]
    lo, hi = 13000, 54000
    mask = load(LITE / "masks" / CID / "mask_lite.tif")[z] > 0
    nl = int(T["nl"])
    gmap = np.full(T["slice_node"].shape, np.nan)
    node = T["slice_node"]
    inside = node != int(T["root"])
    gmap[inside] = T["g_all"][node[inside] - nl]
    cores = load(d / "cores.tif")[z].astype(np.int64)
    lab = load(d / "labels_all.tif")[z].astype(np.int64)
    con = pd.read_csv(d / "contacts.csv")
    fig, axs = plt.subplots(1, 7, figsize=(7.2, 1.55))
    show_gray(axs[0], g, lo, hi)
    axs[0].set_title("1 raw grey", fontsize=6.5)
    axs[1].imshow(mask, cmap="gray", interpolation="nearest")
    axs[1].set_title("2 specimen mask", fontsize=6.5)
    axs[2].imshow(T["slice_edt"], cmap="Blues", interpolation="nearest")
    axs[2].set_title("3 EDT", fontsize=6.5)
    axs[3].imshow(np.where(mask, 0, 1), cmap="gray", vmin=0, vmax=1, interpolation="nearest")
    im = axs[3].imshow(gmap, cmap="viridis", vmin=0, vmax=np.nanpercentile(gmap, 99), interpolation="nearest")
    axs[3].set_title("4 nodes by g", fontsize=6.5)
    fill(axs[4], cores, random_cmap(int(cores.max()), 7), 0.95, g, lo, hi)
    axs[4].set_title("5 selected cores", fontsize=6.5)
    fill(axs[5], lab, random_cmap(int(lab.max()), 7), 0.8, g, lo, hi)
    axs[5].set_title("6 watershed labels", fontsize=6.5)
    fill(axs[6], lab, random_cmap(int(lab.max()), 7), 0.35, g, lo, hi)
    ids = [i for i in np.unique(lab) if i > 0]
    cm = dict(zip(ids, ndi.center_of_mass(np.ones_like(lab), lab, ids)))
    adj2 = set()
    for a_, b_ in ((lab[:-1], lab[1:]), (lab[:, :-1], lab[:, 1:])):
        k = (a_ > 0) & (b_ > 0) & (a_ != b_)
        adj2 |= {tuple(sorted(p)) for p in zip(a_[k].tolist(), b_[k].tolist())}
    pairs = {(int(r.a), int(r.b)) for r in con.itertuples()}
    n = 0
    for a_, b_ in adj2 & pairs:
        (ya, xa), (yb, xb) = cm[a_], cm[b_]
        axs[6].plot([xa, xb], [ya, yb], color=INK, lw=0.6)
        n += 1
    axs[6].scatter([v[1] for v in cm.values()], [v[0] for v in cm.values()], s=2, c=INK, zorder=3)
    axs[6].set_title("7 contact graph", fontsize=6.5)
    for ax in axs:
        ax.set_xticks([]), ax.set_yticks([])
    fig.tight_layout(w_pad=0.25)
    save(fig, "f03_pipeline")
    print(f"f03: z={z}, {len(ids)} instances on the slice, {n} contacts drawn")


def f04(T) -> None:
    r_g, vg, nl = float(T["r_g"]), float(T["v_grain"]), int(T["nl"])
    fig, axs = plt.subplots(1, 4, figsize=(7.2, 2.4))
    ok = T["level"] > 0
    h, V = T["height"][ok] / r_g, T["V"][ok] / vg
    ax = axs[0]
    ax.scatter(np.clip(h, 1e-3, None), V, s=0.6, c=np.where(T["cand_final"][ok], DT, "#bbbbbb"), lw=0, rasterized=True)
    rep_i = np.asarray(T["rep"]) - nl
    ax.scatter(T["height"][rep_i] / r_g, T["V"][rep_i] / vg, s=5, facecolors="none", edgecolors=INK, lw=0.4)
    ax.axvline(0.1, color=INK, lw=0.8, ls=":"), ax.axhline(8, color=INK, lw=0.8, ls="--")
    ax.set_xscale("log"), ax.set_yscale("log")
    ax.set_xlabel("branch height / r_g"), ax.set_ylabel("node volume / V_g")
    ax.set_title("(a) candidates (blue)", fontsize=6.5)
    style(ax)
    ax = axs[1]
    rm = np.asarray(T["rmax_nodes"]) - nl
    sol = dict(zip(T["merge_node"].tolist(), T["merge_solidity"].tolist()))
    s_of = np.array([sol.get(int(m), np.nan) for m in T["rmax_merge"]])
    selset = set(np.asarray(T["sel"]).tolist())
    is_sel = np.array([int(n) in selset for n in T["rmax_nodes"]])
    x, y = T["r_max"][rm] / r_g, np.asarray(T["rmax_ext"]) / vg
    ax.scatter(x[np.isnan(s_of)], y[np.isnan(s_of)], s=1.2, c="#cccccc", lw=0, rasterized=True)
    sc = ax.scatter(x[~np.isnan(s_of)], y[~np.isnan(s_of)], s=4, c=s_of[~np.isnan(s_of)], cmap="viridis", vmin=0.2, vmax=1.0, lw=0)
    ax.scatter(x[is_sel], y[is_sel], s=6, facecolors="none", edgecolors=INK, lw=0.4)
    ax.set_yscale("log")
    ax.set_xlabel("inscribed radius r_max / r_g"), ax.set_ylabel("extinction / V_g")
    ax.set_title("(b) regional maxima of g", fontsize=6.5)
    cb = fig.colorbar(sc, ax=ax, fraction=0.05, pad=0.02)
    cb.ax.tick_params(labelsize=5.5)
    style(ax)
    ax = axs[2]
    sv = T["merge_solidity"][T["merge_tested"].astype(bool)]
    ax.hist(sv, bins=np.linspace(0, 1, 41), color=DT)
    ax.axvline(0.93, color=INK, lw=0.8, ls=":")
    ax.set_xlabel("digital solidity"), ax.set_ylabel("merge nodes")
    ax.set_title(f"(c) {len(sv)} tested merge nodes", fontsize=6.5)
    style(ax, "y")
    ax = axs[3]
    f = RUNS / "report_sweep" / "vmin_1vox" / CID / "labels_all.tif"
    if f.exists():
        v = np.bincount(load(f).ravel().astype(np.int64))[1:]
        v = v[v > 0] / vg
        ax.hist(np.log10(v), bins=40, color=DT)
        ax.axvline(np.log10(0.1), color=INK, lw=0.8, ls=":")
        ax.set_xlabel("log10(instance volume / V_g)"), ax.set_ylabel("instances")
        ax.set_title(f"(d) {int((v < 0.1).sum())} of {len(v)} below V_min", fontsize=6.5)
    else:
        ax.text(0.5, 0.5, "V_min = 1 voxel run\nnot finished", ha="center", va="center", transform=ax.transAxes)
    style(ax, "y")
    fig.tight_layout(w_pad=0.4)
    save(fig, "f04_selector")


if __name__ == "__main__":
    T = dict(np.load(NUM / f"tree_{CID}.npz"))
    c = all_crops(["dev"])[CID]
    f03(T, c)
    f04(T)
