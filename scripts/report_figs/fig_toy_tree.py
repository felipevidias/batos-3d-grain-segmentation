#!/usr/bin/env python3
"""F2 (technical report): the distance tree on a 2-D toy. Two touching discs and one separate disc; the Euclidean distance
transform (EDT) of the mask as a height map; the max-tree of the EDT (Higra, 4-adjacency) reduced to its branches, with the
d values (EDT levels) of the leaves, the merge node and the root read from the computed tree, not drawn by hand.
Output: paper/figs/report/f02_toy_tree.png.  Batos env: python -I scripts/report_figs/fig_toy_tree.py
"""
from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import higra as hg  # noqa: E402

from common import DT, INK, MUTED, np, ndi, plt, save  # noqa: E402

H, W = 100, 190
DISCS = [("A", 50, 45, 20.0), ("B", 50, 80, 17.0), ("C", 50, 145, 15.0)]  # name, row, col, radius


def toy():
    yy, xx = np.mgrid[:H, :W]
    mask = np.zeros((H, W), bool)
    for _, r0, c0, r in DISCS:
        mask |= (yy - r0) ** 2 + (xx - c0) ** 2 <= r * r
    edt = ndi.distance_transform_edt(mask)
    g = hg.get_4_adjacency_graph((H, W))
    tree, alt = hg.component_tree_max_tree(g, edt.ravel())
    nl = tree.num_leaves()
    lca = hg.make_lca_fast(tree)
    peak = {n: np.unravel_index(np.argmax(np.where((yy - r0) ** 2 + (xx - c0) ** 2 <= r * r, edt, -1)), (H, W))
            for n, r0, c0, r in DISCS}
    pix = {n: p[0] * W + p[1] for n, p in peak.items()}
    d = {n: float(edt[p]) for n, p in peak.items()}
    ab = int(lca.lca(pix["A"], pix["B"]))
    root = int(tree.root())
    d["AB"], d["root"] = float(alt[ab]), float(alt[root])
    d["ABC"] = float(alt[int(lca.lca(pix["A"], pix["C"]))])
    return mask, edt, d, peak, tree.num_vertices() - nl


def main() -> None:
    mask, edt, d, peak, n_internal = toy()
    fig = plt.figure(figsize=(7.2, 2.6))
    ax1 = fig.add_subplot(1, 3, 1)
    ax1.imshow(edt, cmap="Blues", interpolation="nearest")
    ax1.contour(mask, levels=[0.5], colors=INK, linewidths=0.6)
    ax1.contour(edt, levels=[d["AB"]], colors="#f47230", linewidths=0.9)
    for n, (r, c) in peak.items():
        ax1.plot(c, r, "o", ms=3, color=INK)
        ax1.text(c, r - 4, n, ha="center", va="bottom", fontsize=8, color=INK)
    ax1.set_xticks([]), ax1.set_yticks([])
    ax1.set_title(f"mask and EDT; orange: level d = {d['AB']:.1f}\n(the neck: A and B join here)", fontsize=7)
    ax2 = fig.add_subplot(1, 3, 2, projection="3d")
    yy, xx = np.mgrid[:mask.shape[0], :mask.shape[1]]
    ax2.plot_surface(xx, yy, edt, cmap="Blues", linewidth=0, antialiased=False, vmin=-5, rcount=100, ccount=190)
    ax2.view_init(elev=28, azim=-62)
    ax2.set_box_aspect((1.9, 1.0, 0.8))
    for a in (ax2.xaxis, ax2.yaxis, ax2.zaxis):
        a.pane.set_visible(False)
    ax2.set_zticks([])
    ax2.set_zlabel("")
    ax2.set_xticks([]), ax2.set_yticks([])
    ax2.tick_params(labelsize=6, pad=0)
    ax2.set_title("EDT as a height map (height = d):\none peak per disc, A and B joined by a saddle", fontsize=7)
    ax3 = fig.add_subplot(1, 3, 3)
    xs = {"A": 0.0, "B": 1.0, "C": 2.3}
    xab = 0.5
    xr = (xab + xs["C"]) / 2
    seg = lambda x0, y0, x1, y1: ax3.plot([x0, x1], [y0, y1], color=DT, lw=2, solid_capstyle="round")  # noqa: E731
    seg(xs["A"], d["A"], xs["A"], d["AB"]), seg(xs["B"], d["B"], xs["B"], d["AB"]), seg(xs["A"], d["AB"], xs["B"], d["AB"])
    seg(xab, d["AB"], xab, d["root"]), seg(xs["C"], d["C"], xs["C"], d["root"]), seg(xab, d["root"], xs["C"], d["root"])
    for n in "ABC":
        ax3.plot(xs[n], d[n], "o", ms=6, color=DT, mec="white", mew=1.5, zorder=3)
        ax3.text(xs[n] + 0.08, d[n], f"leaf {n}\nd = {d[n]:.1f}", fontsize=7, va="center")
    ax3.plot(xab, d["AB"], "s", ms=6, color="#f47230", mec="white", mew=1.5, zorder=3)
    ax3.text(xab - 0.1, d["AB"] - 2.6, f"merge node\nd = {d['AB']:.1f}", fontsize=7, ha="right")
    ax3.plot(xr, d["root"], "D", ms=6, color=INK, mec="white", mew=1.5, zorder=3)
    ax3.text(xr + 0.08, d["root"] + 0.5, f"root d = {d['root']:.0f}\n(whole image)", fontsize=7)
    ax3.annotate("", xy=(xs["B"] + 0.25, d["AB"]), xytext=(xs["B"] + 0.25, d["B"]),
                 arrowprops=dict(arrowstyle="<->", color=MUTED, lw=0.8))
    ax3.text(xs["B"] + 0.32, (d["AB"] + d["B"]) / 2 - 1, f"branch\nheight\nh_B = {d['B'] - d['AB']:.1f}", fontsize=6.5, ha="left", color=MUTED)
    ax3.set_xlim(-0.3, 3.1), ax3.set_ylim(-1.5, 22.5)
    ax3.set_xticks([])
    ax3.set_ylabel("d = EDT level of the node")
    for s in ("top", "right", "bottom"):
        ax3.spines[s].set_visible(False)
    ax3.set_title(f"max-tree of the EDT, reduced to branches\n({n_internal} internal nodes before reduction)", fontsize=7)
    fig.tight_layout(w_pad=0.6)
    save(fig, "f02_toy_tree")
    print({k: round(v, 2) for k, v in d.items()})


if __name__ == "__main__":
    main()
