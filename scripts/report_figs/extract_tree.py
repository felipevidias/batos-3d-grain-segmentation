#!/usr/bin/env python3
r"""Node attributes of the distance tree for one crop (technical report F3 and F4), recomputed with the FROZEN functions of the
tag batos-6c-v3 (imported read-only from the worktree C:\BA_TOS_DATA\worktrees\batos-6c-v3\src; nothing is modified or run as a
method). Same inputs as the production run: the frozen prep-lite mask and r_granulo of the crop, selector alpha 0.1, beta 8,
s 0.93. The recomputed tree is checked against the stored production tree.npz (parents, levels, selected and representative
nodes must be identical), so the attributes shown are those of the run that produced the reported labels. GT is not read.

Output: results/report/tree_<crop>.npz with, per internal node: parent, level, V, r_max, branch height, compactness, g, candidate
flags (after height + cap, after convexity), regional-maximum flag and extinction, merge node of its branch; the tested merge
nodes (node, solidity); selected and representative nodes; and for slice z = 100 the node of each pixel's own level and the EDT.
Batos env: python -I scripts\report_figs\extract_tree.py --crop EFRGP01_00_crop04 --set dev
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np
import scipy.ndimage as ndi
import tifffile

WT = Path(r"C:\BA_TOS_DATA\worktrees\batos-6c-v3")
sys.path.insert(0, str(WT / "src"))
import higra as hg  # noqa: E402

import batos_v4.edt_shapes as es  # noqa: E402

assert Path(es.__file__).resolve().is_relative_to(WT), es.__file__
REPO = Path(__file__).resolve().parents[2]
RUNS = Path(r"C:\BA_TOS_DATA\runs")
LITE = RUNS / "edt_shapes" / "lite"
VARIANT = "a0.1_b8_s0.93_m0.1vg"
PREP = {"dev": RUNS / "tos_shapes" / "prep", "test": RUNS / "edt_shapes" / "prep_test"}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--crop", default="EFRGP01_00_crop04")
    ap.add_argument("--set", default="dev", choices=["dev", "test"])
    ap.add_argument("--z", type=int, default=100)
    a = ap.parse_args(argv)
    cid = a.crop
    r_g = json.loads((PREP[a.set] / cid / "prep.json").read_text(encoding="utf-8"))["r_granulo"]
    alpha, beta, s_thr = 0.1, 8.0, 0.93
    mask = np.squeeze(tifffile.imread(LITE / "masks" / cid / "mask_lite.tif")) > 0
    edt = ndi.distance_transform_edt(mask).astype(np.float64)
    v_grain = 4.0 / 3.0 * math.pi * r_g ** 3
    graph = hg.get_6_adjacency_graph(mask.shape)
    tree, alt = hg.component_tree_max_tree(graph, edt.ravel())
    alt = np.asarray(alt, dtype=np.float64)
    par = tree.parents()
    nl, nv, root = tree.num_leaves(), tree.num_vertices(), tree.root()
    stored = np.load(LITE / VARIANT / cid / "tree.npz")
    assert np.array_equal(stored["parents"], par.astype(np.int32)), "tree differs from the production run"
    V = np.asarray(hg.attribute_area(tree), dtype=np.float64)
    S = np.asarray(hg.attribute_contour_length(tree, leaf_graph=graph), dtype=np.float64)
    r_max = np.asarray(hg.accumulate_sequential(tree, edt.ravel(), hg.Accumulators.max), dtype=np.float64)
    if r_max.size == nv - nl:
        r_max = np.concatenate([edt.ravel(), r_max])
    del graph
    cand = np.zeros(nv, dtype=bool)
    cand[nl:] = True
    cand[root] = False
    cand &= alt > 0
    height = es.branch_height(par, alt, r_max, nl, root)
    cand &= height >= alpha * r_g
    cand &= V <= beta * v_grain
    cand0 = cand.copy()
    cand, merge_tab = es.convexity_tiebreak(par, alt, r_max, V, cand, edt, nl, root, s_thr, beta * v_grain)
    with np.errstate(divide="ignore", invalid="ignore"):
        comp = np.where(S > 0, 36.0 * math.pi * V ** 2 / S ** 3, 0.0)
        g_all = np.where(r_max > 0, np.exp(-np.abs(np.log(r_max / r_g))) * comp, 0.0)
    g = np.where(cand & (r_max > 0), g_all, 0.0)
    keep = cand.copy()
    keep[root] = True
    cpar = es.contract(tree, keep)
    nodes = np.flatnonzero(cand)
    is_max, ext = es.extinction(nodes, cpar, g, V, root)
    rmax_nodes, ext_r = nodes[is_max], ext[is_max]
    sel0, sext = rmax_nodes, ext_r
    prio = np.lexsort((sel0, -g[sel0], -sext))
    acc, _ = es.resolve_nesting(sel0, prio, cpar, root)
    sel = np.sort(sel0[acc])
    assert np.array_equal(sel, np.sort(stored["sel"])), "selected nodes differ from the production run"
    # merge node of each regional maximum's branch (where the branch stops being its parent's winning child)
    winner = es.branch_winner(par, r_max, nl, root)
    merge_of = np.full(len(rmax_nodes), -1, dtype=np.int64)
    for i, x in enumerate(rmax_nodes):
        while par[x] != x and winner[par[x]] == x:
            x = par[x]
        merge_of[i] = par[x]
    internal = np.arange(nl, nv)
    # slice: the node of each pixel's own level (the leaf's parent), and the EDT
    z = a.z
    pix = np.ravel_multi_index(np.nonzero(np.ones(mask.shape[1:], bool)), mask.shape[1:]) + z * mask.shape[1] * mask.shape[2]
    out = REPO / "results" / "report" / f"tree_{cid}.npz"
    out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out, r_g=r_g, v_grain=v_grain, nl=nl, root=root, internal=internal, par=par[internal], level=alt[internal],
                        V=V[internal], r_max=r_max[internal], height=height[internal], comp=comp[internal], g_all=g_all[internal],
                        cand_height_cap=cand0[internal], cand_final=cand[internal], rmax_nodes=rmax_nodes, rmax_ext=ext_r,
                        rmax_merge=merge_of, merge_node=merge_tab.node.values, merge_solidity=merge_tab.solidity.values,
                        merge_tested=merge_tab.tested.values, sel=sel, rep=stored["rep"], slice_z=z,
                        slice_node=par[pix].reshape(mask.shape[1:]), slice_edt=edt[z])
    print(f"{cid}: {nv - nl} internal nodes, {int(cand0.sum())} candidates (height + cap), {int(cand.sum())} after convexity, "
          f"{len(rmax_nodes)} regional maxima of g, {len(sel)} selected (= production), {len(merge_tab)} merge nodes "
          f"({int(merge_tab.tested.sum())} tested, max solidity {np.nanmax(merge_tab.solidity.values):.3f}) -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
