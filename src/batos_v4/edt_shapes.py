"""Phase 6c: grains and contacts as shapes of the distance function (geometric hierarchy). GT-free.
Definitions and results: docs/EDT_SHAPES.md.

Inputs (per crop): the openrec-flattened image and r_granulo (batos_v4.prep; frozen v3 calls), the v3 specimen mask
(batos_v3.scale.estimate, recomputed), and the frozen SF ToS-MIN markers (attribute only, never used for selection).

 1. Mask = SF's clean_bright_otsu_mask (imported from the frozen-patched E11 watershed script: Otsu on the p1-p99
    normalised openrec image, 6-conn closing, fill holes, components >= 500 s^3; closing iterations from v3
    constants) intersected with the specimen. SF additionally unions its marker voxels into the mask (561 of
    5.04 M voxels on crop04); that union is not used here, so the geometry does not depend on the ToS stage.
    EDT = scipy distance_transform_edt(mask) (the crop outside is not background).
 2. Geometric hierarchy: Higra max-tree of the EDT on the 6-adjacency grid. Internal non-root nodes are distance
    cores {EDT >= t} components. Attributes: r_max = max EDT in the core (inscribed radius), V = voxels,
    S = contour length (6-adjacency faces), compactness = 36 pi V^2 / S^3; recorded only (not used in g):
    boundary contrast = mean |I(u)-I(v)| on the core contour in the openrec image, dark-core voxels = SF ToS-MIN
    marker voxels inside the core.
 3. g = exp(-|log(r_max / r_granulo)|) * compactness (inscribed prior only, no volume prior, nothing tuned).
    Shape space (default 'pruned'): cores with V >= V_ball(r_granulo / 2) only (the selection volume below; an
    anti-extensive filter, so ancestors of kept cores are kept). Reason (design iteration 1, crop04): a 1-voxel core
    has the maximal face-count compactness 36 pi / 216 = 0.524 while eroded-grain cores have 0.12-0.17, so with all
    nodes ('all', kept as an option) every 1-voxel EDT top along a grain ridge became a regional maximum and, by
    absorbing the larger cores below it before dying, passed the extinction test (1,518 instances, 160 grains split
    2-14 times). No new constant: the pruning volume is the selection volume.
    Extinction in the shape space exactly as Phase 6b (batos_v4.tos_shapes.extinction: max-tree of g on the tree,
    attribute of a node set = V of its top core). Selection: regional maxima with ext >= V_ball(r_granulo / 2),
    i.e. the maximum must own a core at least as large as a ball of half the inscribed radius. (6b used half the
    grain VOLUME; in the distance hierarchy a grain's own core is the grain eroded by its neck radius, so the
    half-grain criterion is stated in radius.) Nesting resolved by higher extinction (as 6b).
    Representative core of a selected maximum = its largest ancestor that contains no other selected maximum
    (the grain's core just above its neck); representative cores are pairwise disjoint.
 4. Instances = marker-controlled flooding of -EDT inside the mask (skimage watershed, connectivity 1) from ALL
    representative cores; then instances that reach a crop face are removed (rejecting them before the flooding
    would let neighbours overgrow into the face grains). SF's mask is empty on the outermost layer (scipy
    binary_closing erodes against a zero border), so the faces act as EDT background and cores never touch them.
    The face rule is applied to the core's reconstruction (union of balls B(x, EDT(x)), x in the core): face-cut if
    it reaches a face, min over the core of (distance to face - EDT) < 1, and the layer-0 voxel below the touching
    point is Otsu foreground (before closing), i.e. the grain continues across the face. Raw cores are written too.
    --face-rule flag (default since 2026-12-17): face-cut instances are KEPT and only flagged (shapes.csv `face`).
    Whether one is scored is an evaluation decision, taken as evaluate_v2 seed-ignore takes it (an instance whose
    core lies in an excluded GT grain is ignored, every other instance is scored); GT never enters this module.
    --face-rule reject: the earlier behaviour (runs of 2026-12-03), which dropped 22 valid grains of crop04.
    Contacts = 6-adjacent instance pairs; neck radius = EDT level of LCA(core_a, core_b); contact area = number of
    adjacent voxel faces.
 5. Baselines on the same mask and EDT: h-maxima watershed (h = 0.5 r_granulo, markers = 26-connected components
    of skimage h_maxima), and the watershed hierarchy by dynamics of -EDT (Higra) cut at
    N = round(|mask| / V_grain) regions, V_grain = 4/3 pi r_granulo^3.
Selector fixes (2026-12-17, branch journal-extension; the tree is unchanged): --selector height --alpha A replaces the
volume floor of step 3 (node pruning and extinction test) by a branch-height floor: a core is a candidate if the EDT
height of its branch above the node where it merges into a branch with a higher maximum is >= A * r_granulo; every
regional maximum of g is then kept (nesting still resolved by extinction, then g). --beta B caps candidate volume at
B * V_grain. --convexity S (F1b): at a merge node where two branches pass the height test, the node's digital solidity
(voxels / lattice points in the convex hull of its voxel centres) is computed; if >= S, no split below it (candidates
outside its winning chain removed). Merge nodes above B * V_grain (8 V_grain without --beta) are not tested.
--min-instance V: grown instances smaller than V voxels (or V = '<f>vg', f * V_grain) are dropped after the flooding.
The default (--selector volume, no beta) is the frozen 6c of commit d17a969.
Outputs <out>/<crop_id>/: labels.tif, labels_all.tif (no face rule), cores.tif, mask.tif, shapes.csv, contacts.csv,
tree.npz, run.json; labels_hmax.tif and labels_dyncut.tif unless --no-baselines.
--mask M --face-fg F (2026-12-18, 6c-v3 candidate): use the precomputed mask M (batos_v4.prep_lite) instead of step 1, and F as
the face rule's Otsu foreground; --openrec then only feeds the recorded contrast attribute. Without them nothing changes.
"""

from __future__ import annotations

import argparse
import datetime as dt
import importlib.util
import json
import math
import time
from pathlib import Path

import higra as hg
import numpy as np
import pandas as pd
import scipy.ndimage as ndi
import tifffile
from skimage.morphology import h_maxima
from skimage.segmentation import watershed

from batos_v3 import constants
from batos_v3.scale import estimate
from batos_v4.tos_shapes import adjacent_pairs, contract, extinction, resolve_nesting

PATCHED_WS = Path(__file__).resolve().parents[1] / "batos_v3" / "patched" / "e11_run_fixed_mask_watershed_v3.py"
SIX = ndi.generate_binary_structure(3, 1)
FULL = ndi.generate_binary_structure(3, 3)


def _ws_module():
    spec = importlib.util.spec_from_file_location("e11_ws_v3", PATCHED_WS)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def sf_mask(openrec: np.ndarray, s: float, specimen: np.ndarray) -> tuple[np.ndarray, dict]:
    ws = _ws_module()
    fl = constants.stage_flags(s)["ws_tos"]
    get = lambda k: int(float(fl[fl.index(k) + 1]))  # noqa: E731
    mn, cl = get("--v3-min-component"), get("--v3-closing-iterations")
    m, thr = ws.clean_bright_otsu_mask(ws.normalize_image(openrec), mn, cl)
    m &= specimen
    return m, {"otsu_threshold": thr, "min_component": mn, "closing_iterations": cl, "mask_fraction": float(m.mean())}


def flood(edt: np.ndarray, markers: np.ndarray, mask: np.ndarray) -> np.ndarray:
    return watershed(-edt, markers=markers, mask=mask, connectivity=1).astype(np.int64)


def relabel(lab: np.ndarray) -> np.ndarray:
    u, inv = np.unique(lab, return_inverse=True)
    out = inv.reshape(lab.shape)
    if u[0] != 0:
        out = out + 1
    return out.astype(np.int64)


def baseline_hmax(edt, mask, r):
    hm = h_maxima(edt.astype(np.float64), 0.5 * r)
    mk, n = ndi.label(hm > 0, structure=FULL)
    return flood(edt, mk, mask), int(n)


def baseline_dyncut(edt, mask, v_grain):
    graph = hg.get_6_adjacency_graph(edt.shape)
    f = np.where(mask, -edt, 1.0).astype(np.float64).ravel()
    w = hg.weight_graph(graph, f, hg.WeightFunction.max)
    tree, alt = hg.watershed_hierarchy_by_dynamics(graph, w)
    n = max(1, int(round(mask.sum() / v_grain)))
    cut = hg.HorizontalCutExplorer(tree, alt).horizontal_cut_from_num_regions(n)
    lab = np.asarray(cut.labelisation_leaves(tree), dtype=np.int64).reshape(edt.shape) + 1
    lab[~mask] = 0
    return relabel(lab), n


def branch_height(par: np.ndarray, alt: np.ndarray, r_max: np.ndarray, nl: int, root: int) -> np.ndarray:
    """EDT height of each internal node's branch: r_max(n) - alt(m), m = the ancestor where n's branch merges into a
    branch with a higher maximum (ties: smaller node id wins); the root's branch merges at 0. Every node of a branch
    (the chain of winning children down to its top) gets the same value. Leaves get 0 (never candidates). In a max-tree
    the leaves attached to a node lie at its own level, so only internal children can carry a higher maximum."""
    nv = len(par)
    h = np.zeros(nv)
    internal = np.arange(nl, nv)
    kids = internal[internal != root]
    p = par[kids]
    o = np.lexsort((kids, -r_max[kids], p))               # per parent: highest r_max first, then smaller id
    first = np.ones(len(o), dtype=bool)
    first[1:] = p[o][1:] != p[o][:-1]
    winner = np.full(nv, -1, dtype=np.int64)
    winner[p[o][first]] = kids[o][first]
    h[root] = r_max[root]
    for n in range(root - 1, nl - 1, -1):                 # parents have larger ids than their children
        q = par[n]
        h[n] = h[q] if winner[q] == n else r_max[n] - alt[q]
    return h


def branch_winner(par: np.ndarray, r_max: np.ndarray, nl: int, root: int) -> np.ndarray:
    """Per internal node, the internal child carrying the highest maximum (ties: smaller id); -1 if none."""
    nv = len(par)
    internal = np.arange(nl, nv)
    kids = internal[internal != root]
    p = par[kids]
    o = np.lexsort((kids, -r_max[kids], p))
    first = np.ones(len(o), dtype=bool)
    first[1:] = p[o][1:] != p[o][:-1]
    winner = np.full(nv, -1, dtype=np.int64)
    winner[p[o][first]] = kids[o][first]
    return winner


def digital_solidity(sub: np.ndarray) -> float:
    """|X| / #lattice points inside the convex hull of X's voxel centres (= 1 for a digitally convex set). X = True voxels
    of `sub`. Degenerate hulls (fewer than 4 non-coplanar points) count as convex (1.0)."""
    from scipy.spatial import ConvexHull, QhullError
    surf = sub & ~ndi.binary_erosion(sub, SIX)
    pts = np.argwhere(surf).astype(np.float64)
    if len(pts) < 4:
        return 1.0
    try:
        hull = ConvexHull(pts)
    except QhullError:
        return 1.0
    lo, hi = pts.min(0).astype(int), pts.max(0).astype(int)
    grid = np.stack(np.meshgrid(*[np.arange(a, b + 1) for a, b in zip(lo, hi)], indexing="ij"), -1).reshape(-1, 3)
    A, b = hull.equations[:, :3], hull.equations[:, 3]
    inside = 0
    for k in range(0, len(grid), 200000):
        g = grid[k:k + 200000]
        inside += int((g @ A.T + b <= 1e-9).all(1).sum())
    return float(sub.sum()) / max(inside, 1)


def convexity_tiebreak(par, alt, r_max, V, cand, edt, nl, root, s_thr, v_test_max):
    """Phase 6c fix F1b: at every merge node whose winning child and at least one other child are candidates (both branches
    pass the height test), compute the digital solidity of the node (its voxels = the component of {EDT >= alt} holding
    it); if solidity >= s_thr the node is one convex grain and every candidate below it outside its winning chain is
    removed (no split there); otherwise the selector decides as before. Merge nodes larger than v_test_max are not tested
    (left splittable). Returns (new cand, table of tested merge nodes)."""
    nv = len(par)
    winner = branch_winner(par, r_max, nl, root)
    internal = np.arange(nl, nv)
    kids = internal[(internal != root) & cand[internal]]
    losers = kids[winner[par[kids]] != kids]
    m_nodes = np.unique(par[losers])
    m_nodes = m_nodes[(winner[m_nodes] >= 0) & cand[winner[m_nodes]]]
    tree = hg.Tree(par)
    shape = edt.shape
    first_leaf = np.asarray(hg.accumulate_sequential(tree, np.arange(nl, dtype=np.float64), hg.Accumulators.min))
    if first_leaf.size == nv - nl:
        first_leaf = np.concatenate([np.arange(nl, dtype=np.float64), first_leaf])
    coords = np.unravel_index(np.arange(nl), shape)
    lo = [np.asarray(hg.accumulate_sequential(tree, c.astype(np.float64), hg.Accumulators.min)) for c in coords]
    hi = [np.asarray(hg.accumulate_sequential(tree, c.astype(np.float64), hg.Accumulators.max)) for c in coords]
    off = 0 if lo[0].size == nv else nl
    rows, convex = [], set()
    for m in m_nodes:
        loser_kids = [int(c) for c in losers[par[losers] == m]]
        rec = {"node": int(m), "level": float(alt[m]), "V": float(V[m]), "r_max": float(r_max[m]),
               "winner_leaf": int(first_leaf[winner[m]]), "loser_leaf": int(first_leaf[loser_kids[0]]),
               "n_passing_losers": len(loser_kids), "tested": bool(V[m] <= v_test_max), "solidity": np.nan, "convex": False}
        if rec["tested"]:
            sl = tuple(slice(int(l[m - off]), int(h[m - off]) + 1) for l, h in zip(lo, hi))
            sub = edt[sl] >= alt[m]
            lab, _ = ndi.label(sub, SIX)
            seed = np.unravel_index(int(first_leaf[m]), shape)
            k = lab[tuple(int(a) - x.start for a, x in zip(seed, sl))]
            rec["solidity"] = digital_solidity(lab == k)
            rec["convex"] = rec["solidity"] >= s_thr
            if rec["convex"]:
                convex.add(int(m))
        rows.append(rec)
    # top-down: a node is suppressed if it lies below a convex merge node outside that node's winning chain
    sup = np.zeros(nv, dtype=bool)
    for n in range(root - 1, nl - 1, -1):
        q = par[n]
        sup[n] = sup[q] or (q in convex and winner[q] != n)
    new = cand & ~sup
    return new, pd.DataFrame(rows)


def run(crop_id: str, openrec_path: Path, gray: Path, r_granulo: float, sf_markers: Path | None, out: Path,
        shape_space: str = "pruned", face_rule: str = "flag", baselines: bool = True, selector: str = "volume",
        alpha: float | None = None, beta: float | None = None, convexity: float | None = None,
        min_instance: str | None = None, mask_path: Path | None = None, face_fg_path: Path | None = None) -> dict:
    if face_rule not in ("flag", "reject"):
        raise ValueError(face_rule)
    if selector not in ("volume", "height"):
        raise ValueError(selector)
    if selector == "height" and (alpha is None or alpha <= 0):
        raise ValueError("--selector height needs --alpha > 0")
    if selector == "volume" and alpha is not None:
        raise ValueError("--alpha only applies to --selector height")
    if beta is not None and beta <= 0:
        raise ValueError("--beta must be > 0")
    if convexity is not None and (selector != "height" or not 0 < convexity <= 1):
        raise ValueError("--convexity S needs --selector height and 0 < S <= 1")
    t0 = time.time()
    d = out / crop_id
    d.mkdir(parents=True, exist_ok=True)
    img = np.squeeze(tifffile.imread(openrec_path))
    s = r_granulo / constants.R_REF
    sc, specimen = estimate(tifffile.imread(gray))
    if mask_path is None:
        mask, minfo = sf_mask(img, s, specimen)
    else:
        # 6c-v3 candidate (prep-lite, batos_v4.prep_lite): precomputed GT-free mask used as it is (not intersected with
        # the v3 specimen, which contains the latex membrane); the face rule's foreground comes from the same builder
        if face_fg_path is None:
            raise ValueError("--mask needs --face-fg")
        mask = np.squeeze(tifffile.imread(mask_path)) > 0
        if mask.shape != img.shape:
            raise ValueError(f"mask shape {mask.shape} != image shape {img.shape}")
        minfo = {"mask_source": str(mask_path), "face_fg_source": str(face_fg_path), "otsu_threshold": None,
                 "min_component": None, "closing_iterations": None, "mask_fraction": float(mask.mean())}
    tifffile.imwrite(d / "mask.tif", mask.astype(np.uint8), compression="zlib")
    edt = ndi.distance_transform_edt(mask).astype(np.float64)
    v_grain = 4.0 / 3.0 * math.pi * r_granulo ** 3
    ext_thr = 4.0 / 3.0 * math.pi * (r_granulo / 2.0) ** 3
    # geometric hierarchy
    graph = hg.get_6_adjacency_graph(mask.shape)
    tree, alt = hg.component_tree_max_tree(graph, edt.ravel())
    alt = np.asarray(alt, dtype=np.float64)
    par = tree.parents()
    nl, nv, root = tree.num_leaves(), tree.num_vertices(), tree.root()
    V = np.asarray(hg.attribute_area(tree), dtype=np.float64)
    S = np.asarray(hg.attribute_contour_length(tree, leaf_graph=graph), dtype=np.float64)
    r_max = np.asarray(hg.accumulate_sequential(tree, edt.ravel(), hg.Accumulators.max), dtype=np.float64)
    if r_max.size == nv - nl:
        r_max = np.concatenate([edt.ravel(), r_max])
    src, dst = graph.edge_list()
    fi = img.ravel().astype(np.float64)
    contrast = np.asarray(hg.attribute_contour_strength(tree, np.abs(fi[src] - fi[dst]), leaf_graph=graph))
    dark = np.zeros(nv)
    if sf_markers is not None and sf_markers.exists():
        mk = (tifffile.imread(sf_markers) > 0).ravel().astype(np.float64)
        dk = np.asarray(hg.accumulate_sequential(tree, mk, hg.Accumulators.sum), dtype=np.float64)
        dark = np.concatenate([mk, dk]) if dk.size == nv - nl else dk
    # SF's mask is empty on the outermost layer (scipy binary_closing erodes against a zero border); core-level
    # face flag (first two layers) kept for the record, the rule is applied to the grown instance below.
    face_leaf = np.zeros(mask.shape)
    for k in (0, 1, -1, -2):
        face_leaf[k] = face_leaf[:, k] = face_leaf[:, :, k] = 1.0
    fc = np.asarray(hg.accumulate_sequential(tree, face_leaf.ravel(), hg.Accumulators.max))
    face = (np.concatenate([face_leaf.ravel(), fc]) if fc.size == nv - nl else fc) > 0
    cand = np.zeros(nv, dtype=bool)
    cand[nl:] = True
    cand[root] = False
    cand &= alt > 0
    height = branch_height(par, alt, r_max, nl, root)
    if selector == "height":
        # Phase 6c fix F1 (2026-12-17): the volume floor V >= V_ball(r_granulo/2) pruned the own core of a grain joined
        # to its neighbour by a wide neck (above the neck it is smaller than the floor). Instead keep a core when the
        # EDT height of its branch above the node where the branch merges into one with a higher maximum is
        # >= alpha * r_granulo. All cores of one branch share that height, so spurious EDT tops along a ridge (low
        # height) are removed while a wide-necked grain keeps its whole chain. Replaces both uses of the floor (node
        # pruning and the extinction test).
        cand &= height >= alpha * r_granulo
    elif shape_space == "pruned":
        cand &= V >= ext_thr
    elif shape_space != "all":
        raise ValueError(shape_space)
    v_max = None
    if beta is not None:
        # Phase 6c fix F2: upper cap on candidate volume, against percolating low-g nodes accepted by extinction first
        v_max = beta * v_grain
        cand &= V <= v_max
    merge_tab, n_cand_before_convexity = None, int(cand.sum())
    if convexity is not None:
        cand, merge_tab = convexity_tiebreak(par, alt, r_max, V, cand, edt, nl, root, convexity,
                                             (beta if beta is not None else 8.0) * v_grain)
        merge_tab.to_csv(d / "merge_nodes.csv", index=False)
    with np.errstate(divide="ignore", invalid="ignore"):
        comp = np.where(S > 0, 36.0 * math.pi * V ** 2 / S ** 3, 0.0)
        g = np.where(cand & (r_max > 0), np.exp(-np.abs(np.log(r_max / r_granulo))) * comp, 0.0)
    keep = cand.copy()
    keep[root] = True
    cpar = contract(tree, keep)
    nodes = np.flatnonzero(cand)
    t1 = time.time()
    is_max, ext = extinction(nodes, cpar, g, V, root)
    t_ext = time.time() - t1
    rmax_nodes, ext_r = nodes[is_max], ext[is_max]
    passed = ext_r >= ext_thr if selector == "volume" else np.ones(len(ext_r), dtype=bool)
    sel0, sext = rmax_nodes[passed], ext_r[passed]
    prio = np.lexsort((sel0, -g[sel0], -sext))
    acc, conflicts = resolve_nesting(sel0, prio, cpar, root)
    sel, sel_ext = sel0[acc], sext[acc]
    o = np.argsort(sel)
    sel, sel_ext = sel[o], sel_ext[o]
    # representative cores: largest ancestor holding exactly one selected maximum
    ind = np.zeros(nv)
    ind[sel] = 1.0
    cnt = np.asarray(hg.accumulate_and_add_sequential(tree, ind, np.zeros(nl), hg.Accumulators.sum))
    rep = sel.copy()
    for i in range(len(rep)):
        x = rep[i]
        while par[x] != x and cnt[par[x]] == 1 and par[x] != root:
            x = par[x]
        rep[i] = x
    # label cores and flood
    lab_node = np.zeros(nv, dtype=np.int64)
    lab_node[rep] = np.arange(1, len(rep) + 1)
    is_rep = np.zeros(nv, dtype=bool)
    is_rep[rep] = True
    lab_node = np.asarray(hg.propagate_sequential(tree, lab_node, ~is_rep), dtype=np.int64)
    cores = lab_node[:nl].reshape(mask.shape)
    inst = flood(edt, cores, mask)
    # face rule on the core's reconstruction (union of its inscribed balls B(x, EDT(x))): the core is face-cut when
    # that reconstruction reaches a crop face, i.e. min over the core of (distance to the face - EDT) < 1 (the face,
    # not a pore, bounds the grain's inscribed radius). SF's mask is empty on the outer layer, so the faces are EDT
    # background and the cores themselves never touch them. GT-free.
    zz, yy, xx = np.indices(mask.shape, sparse=True)
    nmax = np.array(mask.shape) - 1
    dface = np.minimum(np.minimum(np.minimum(zz, nmax[0] - zz), np.minimum(yy, nmax[1] - yy)),
                       np.minimum(xx, nmax[2] - xx)).astype(np.float64)
    idx = np.arange(1, len(rep) + 1)
    slack = np.asarray(ndi.minimum(dface - edt, cores, idx), dtype=np.float64)
    # the empty outer layer also makes grains that only approach the face (reach layer 1, not layer 0) look cut;
    # tie-break: project the touching core voxel onto its nearest face and require Otsu foreground (same threshold,
    # before closing) at that layer-0 voxel, i.e. the grain continues across the face
    if face_fg_path is None:
        fg = _ws_module().normalize_image(img) > minfo["otsu_threshold"]
    else:
        fg = np.squeeze(tifffile.imread(face_fg_path)) > 0
    face_rep = np.zeros(len(rep), dtype=bool)
    for i, pos in enumerate(ndi.minimum_position(dface - edt, cores, idx)):
        if slack[i] >= 1.0:
            continue
        pos = list(pos)
        dists = [pos[0], nmax[0] - pos[0], pos[1], nmax[1] - pos[1], pos[2], nmax[2] - pos[2]]
        j = int(np.argmin(dists))
        pos[j // 2] = 0 if j % 2 == 0 else nmax[j // 2]
        face_rep[i] = bool(fg[tuple(pos)])
    # Phase 6c fix (instance floor, 2026-12-18): drop grown instances smaller than v_min (voxels, or a fraction of V_grain
    # given as '<f>vg'); their voxels become background and their cores are removed. Applied before the face rule output.
    small = np.zeros(len(rep) + 1, dtype=bool)
    v_min = None
    if min_instance is not None:
        v_min = float(min_instance[:-2]) * v_grain if str(min_instance).endswith("vg") else float(min_instance)
        if v_min <= 0:
            raise ValueError("--min-instance must be > 0")
        sizes = np.bincount(inst.ravel(), minlength=len(rep) + 1)
        small[1:] = sizes[1:] < v_min
        inst[small[inst]] = 0
        cores[small[cores]] = 0
        face_rep = face_rep & ~small[1:]
    tifffile.imwrite(d / "labels_all.tif", inst.astype(np.uint16), compression="zlib")  # before the face rule
    drop = np.zeros(len(rep) + 1, dtype=bool)
    drop[1:] = face_rep if face_rule == "reject" else False
    inst[drop[inst]] = 0
    cores_k = cores.copy()
    cores_k[drop[cores_k]] = 0
    tifffile.imwrite(d / "labels.tif", inst.astype(np.uint16), compression="zlib")
    tifffile.imwrite(d / "cores.tif", cores_k.astype(np.uint16), compression="zlib")
    shapes = pd.DataFrame({"label": np.arange(1, len(rep) + 1), "max_node": sel, "rep_node": rep,
                           "rep_level": alt[rep], "r_max": r_max[rep], "V_core": V[rep], "S_core": S[rep],
                           "compactness_max": comp[sel], "compactness_core": comp[rep], "g": g[sel],
                           "extinction": sel_ext, "contrast_core": contrast[rep], "dark_core_voxels": dark[rep],
                           "face": face_rep, "dropped_small": small[1:],
                           "instance_voxels": np.bincount(inst.ravel(), minlength=len(rep) + 1)[1:]})
    shapes.to_csv(d / "shapes.csv", index=False)
    # contacts
    adj = adjacent_pairs(inst)
    rows = []
    if adj:
        lca = hg.make_lca_fast(tree)
        pa = np.array([p[0] for p in adj], np.int64)
        pb = np.array([p[1] for p in adj], np.int64)
        P = np.asarray(lca.lca(rep[pa - 1], rep[pb - 1]), dtype=np.int64)
        rows = pd.DataFrame({"a": pa, "b": pb, "lca": P, "neck_radius": alt[P],
                             "contact_area": [adj[(a, b)] for a, b in zip(pa, pb)]})
    else:
        rows = pd.DataFrame(columns=["a", "b", "lca", "neck_radius", "contact_area"])
    rows.to_csv(d / "contacts.csv", index=False)
    np.savez_compressed(d / "tree.npz", parents=par.astype(np.int32), alt=alt.astype(np.float32),
                        rep=rep, sel=sel, face_rep=face_rep)
    t2 = time.time()
    n_hmax = n_dyn = None
    t3 = t2
    if baselines:
        hmx, n_hmax = baseline_hmax(edt, mask, r_granulo)
        tifffile.imwrite(d / "labels_hmax.tif", hmx.astype(np.uint16), compression="zlib")
        t3 = time.time()
        dyn, n_dyn = baseline_dyncut(edt, mask, v_grain)
        tifffile.imwrite(d / "labels_dyncut.tif", dyn.astype(np.uint16), compression="zlib")
    t4 = time.time()
    rec = {"crop_id": crop_id, "shape_space": shape_space if selector == "volume" else "height",
           "selector": selector, "alpha": alpha, "beta": beta, "height_threshold": None if alpha is None else alpha * r_granulo,
           "v_max": v_max, "convexity": convexity,
           "n_merge_nodes": None if merge_tab is None else int(len(merge_tab)),
           "n_merge_nodes_tested": None if merge_tab is None else int(merge_tab.tested.sum()) if len(merge_tab) else 0,
           "n_merge_nodes_convex": None if merge_tab is None else int(merge_tab.convex.sum()) if len(merge_tab) else 0,
           "n_candidates_before_convexity": n_cand_before_convexity, "openrec": str(openrec_path), "gray": str(gray), "r_granulo": r_granulo, "s": s,
           "specimen_fraction": float(specimen.mean()), **minfo, "v_grain": v_grain, "ext_threshold": ext_thr,
           "gt_used": False, "face_rule": face_rule, "n_nodes": int(nv), "n_internal_nodes": int(nv - nl), "n_candidates": int(cand.sum()),
           "n_regional_maxima": int(is_max.sum()), "n_ext_passed": int(passed.sum()),
           "n_nesting_conflicts_dropped": int(conflicts), "n_selected": int(len(sel)),
           "n_face_flagged": int(face_rep.sum()), "n_face_rejected": int(drop.sum()),
           "n_instances": int(len(rep) - drop.sum() - small.sum()), "min_instance": min_instance, "v_min": v_min,
           "n_dropped_small": int(small.sum()),
           "n_contacts": int(len(rows)), "hmax_markers": n_hmax, "dyncut_regions": n_dyn,
           "seconds_extinction": round(t_ext, 1), "seconds_method": round(t2 - t0, 1),
           "seconds_hmax": round(t3 - t2, 1), "seconds_dyncut": round(t4 - t3, 1), "seconds_total": round(t4 - t0, 1),
           "timestamp": dt.datetime.now().astimezone().isoformat(timespec="seconds")}
    try:
        import psutil
        info = psutil.Process().memory_info()
        rec["peak_memory_mb"] = round(float(getattr(info, "peak_wset", info.rss)) / 2 ** 20, 1)
    except Exception:
        pass
    (d / "run.json").write_text(json.dumps(rec, indent=1), encoding="utf-8")
    return rec


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--crop-id", required=True)
    ap.add_argument("--openrec", type=Path, required=True)
    ap.add_argument("--gray", type=Path, required=True)
    ap.add_argument("--r-granulo", type=float, required=True)
    ap.add_argument("--sf-markers", type=Path)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--shape-space", choices=["pruned", "all"], default="pruned")
    ap.add_argument("--face-rule", choices=["flag", "reject"], default="flag")
    ap.add_argument("--no-baselines", action="store_true")
    ap.add_argument("--selector", choices=["volume", "height"], default="volume",
                    help="volume: frozen 6c (V >= V_ball(r/2) floor); height: fix F1, branch height >= alpha * r_granulo")
    ap.add_argument("--alpha", type=float, help="height selector threshold, in units of r_granulo")
    ap.add_argument("--beta", type=float, help="fix F2: candidate volume cap beta * 4/3 pi r_granulo^3 (off if omitted)")
    ap.add_argument("--convexity", type=float, help="fix F1b: no split below a merge node with digital solidity >= S")
    ap.add_argument("--min-instance", help="drop grown instances smaller than this: voxels (e.g. 382) or '<f>vg' = f * V_grain")
    ap.add_argument("--mask", type=Path, help="precomputed mask (6c-v3 candidate prep-lite); default: the SF mask from --openrec")
    ap.add_argument("--face-fg", type=Path, help="face-rule foreground matching --mask (required with it)")
    a = ap.parse_args(argv)
    rec = run(a.crop_id, a.openrec, a.gray, a.r_granulo, a.sf_markers, a.out, a.shape_space, a.face_rule,
              not a.no_baselines, a.selector, a.alpha, a.beta, a.convexity, a.min_instance, a.mask, a.face_fg)
    print(json.dumps(rec))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
