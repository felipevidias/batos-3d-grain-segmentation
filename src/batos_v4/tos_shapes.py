"""Phase 6b: grains and contacts as shapes of the Tree of Shapes (GT-free). Definitions: docs/TOS_SHAPES.md.

Input: the specimen-only flattened selector of BA-TOS-SF (fixflat image, batos_v4.prep) and r_granulo (v3 scale).
No parameter is tuned; every constant below is fixed by the Phase 6b specification.

 1. ToS: hg.component_tree_tree_of_shapes_image3d(selector) (Higra defaults, as the frozen selector). Leaves = voxels.
    MAX-like node: alt(n) > alt(parent(n)). Only MAX-like internal nodes are candidates; the shape space is the ToS
    contracted to MAX-like nodes (parent = nearest MAX-like strict ancestor).
    Per node: V = area (voxels); S = contour length on the 6-adjacency voxel graph (voxel faces);
    compactness = 36 pi V^2 / S^3; contrast = mean |I(u) - I(v)| over the contour edges (contrast of the shape to the
    part of its parent that surrounds it; Higra attribute_contour_strength), contrast_norm = contrast / 255;
    face = the shape contains a voxel on one of the 6 crop faces; scale = V / V_grain, V_grain = 4/3 pi r_granulo^3.
 2. g = compactness * exp(-|log(V / V_grain)|) * contrast_norm. Positive constants do not change any ordering of g.
    Extinction in the shape space (Xu, Geraud, Najman): max-tree of g on the contracted tree (union-find in
    decreasing g); attribute of a connected set of nodes = V of its top shape (= max V, the set is a subtree);
    a regional maximum dies when its component meets one with a higher maximum, ext = attribute before the merge;
    the global maximum gets the volume of the whole contracted tree.
    Selection: regional maxima with ext >= V_grain / 2. Regional maxima of g on a tree can be nested (separated by
    a dip in g); nesting is resolved greedily in decreasing ext (ties: higher g, then smaller node id), so the kept
    shapes are pairwise disjoint. Then shapes touching a crop face are rejected.
 3. Instances = selected shapes (ToS shapes are hole-filled). Contacts: for selected a, b with P = LCA(a, b), the
    contact region = voxels x in shape(P), outside every selected shape, with d(x, a) <= 2 and d(x, b) <= 2
    (Euclidean, i.e. inside the 2-voxel band of both); a and b are in contact if that region is non-empty or a and b
    are 6-adjacent. Recorded: merge grey level alt(P), contact area (region voxels), adjacent face count.
    A region voxel inside a third selected shape is excluded, so a contact through another grain is not a contact.
Outputs (<out>/<crop_id>/): labels.tif (uint16), shapes.csv, contacts.csv, run.json; tree.npz (parents, altitudes)
for the GT diagnostics (scripts/evaluate_tos_shapes.py).
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import math
import time
from pathlib import Path

import higra as hg
import numpy as np
import pandas as pd
import scipy.ndimage as ndi
import tifffile

BAND = 2  # voxels (specification)
CONTRAST_NORM = 255.0
SIX = ndi.generate_binary_structure(3, 1)


def ball(r: int) -> np.ndarray:
    z, y, x = np.mgrid[-r:r + 1, -r:r + 1, -r:r + 1]
    return (z * z + y * y + x * x) <= r * r


def build_tree(img: np.ndarray):
    tree, alt = hg.component_tree_tree_of_shapes_image3d(img)
    alt = np.asarray(alt, dtype=np.float64)
    return tree, alt


def node_attributes(tree, alt: np.ndarray, img: np.ndarray) -> dict[str, np.ndarray]:
    graph = hg.get_6_adjacency_graph(img.shape)
    src, dst = graph.edge_list()
    f = img.ravel().astype(np.float64)
    V = np.asarray(hg.attribute_area(tree), dtype=np.float64)
    S = np.asarray(hg.attribute_contour_length(tree, leaf_graph=graph), dtype=np.float64)
    C = np.asarray(hg.attribute_contour_strength(tree, np.abs(f[src] - f[dst]), leaf_graph=graph), dtype=np.float64)
    face_leaf = np.zeros(img.shape, dtype=np.float64)
    for sl in [(0,), (-1,), (slice(None), 0), (slice(None), -1), (slice(None), slice(None), 0),
               (slice(None), slice(None), -1)]:
        face_leaf[sl] = 1.0
    face = np.asarray(hg.accumulate_sequential(tree, face_leaf.ravel(), hg.Accumulators.max), dtype=np.float64)
    nl = tree.num_leaves()
    face = np.concatenate([face_leaf.ravel(), face[nl:]]) if face.size == tree.num_vertices() else \
        np.concatenate([face_leaf.ravel(), face])
    return {"V": V, "S": S, "contrast": C, "face": face > 0}


def contract(tree, keep: np.ndarray) -> np.ndarray:
    """cparent[n] = nearest strict ancestor of n with keep=True (root if none); defined for every node."""
    par = tree.parents()
    root = tree.root()
    anc_or_self = np.where(keep, np.arange(len(par)), -1).astype(np.int64)
    anc_or_self[root] = root
    anc_or_self = np.asarray(hg.propagate_sequential(tree, anc_or_self, ~keep), dtype=np.int64)
    anc_or_self[root] = root
    cpar = anc_or_self[par]
    cpar[root] = root
    return cpar


def extinction(nodes: np.ndarray, cpar: np.ndarray, g: np.ndarray, V: np.ndarray, root: int):
    """Max-tree of g on the contracted tree restricted to `nodes`; returns (is_regional_max, ext) per node of `nodes`."""
    n = len(nodes)
    pos = np.full(len(cpar), -1, dtype=np.int64)
    pos[nodes] = np.arange(n)
    cp = pos[cpar[nodes]]                     # contracted parent as position, -1 for the root / outside
    cp[nodes == root] = -1
    order = np.lexsort((nodes, -g[nodes]))    # decreasing g, ties smaller node id
    # children lists (CSR) on positions
    has_p = cp >= 0
    ch_par = cp[has_p]
    ch = np.flatnonzero(has_p)
    o = np.argsort(ch_par, kind="stable")
    ch, ch_par = ch[o], ch_par[o]
    start = np.searchsorted(ch_par, np.arange(n + 1))
    uf = np.arange(n, dtype=np.int64)
    done = np.zeros(n, dtype=bool)
    comp_max = np.arange(n, dtype=np.int64)   # position of the component's regional maximum (valid at roots of uf)
    comp_attr = V[nodes].astype(np.float64).copy()
    gv = g[nodes]
    is_max = np.zeros(n, dtype=bool)
    ext = np.full(n, np.nan)

    def find(x):
        r = x
        while uf[r] != r:
            r = uf[r]
        while uf[x] != r:
            uf[x], x = r, uf[x]
        return r

    for x in order:
        x = int(x)
        neigh = []
        p = cp[x]
        if p >= 0 and done[p]:
            neigh.append(find(p))
        for c in ch[start[x]:start[x + 1]]:
            if done[c]:
                neigh.append(find(int(c)))
        neigh = list(dict.fromkeys(neigh))
        done[x] = True
        if not neigh:
            is_max[x] = True
            continue
        # winner: highest regional maximum (ties: earlier in processing order = smaller node id at equal g)
        best = max(neigh, key=lambda r: (gv[comp_max[r]], -nodes[comp_max[r]]))
        for r in neigh:
            if r != best:
                ext[comp_max[r]] = comp_attr[r]
        a = max(comp_attr[r] for r in neigh)
        a = max(a, V[nodes[x]])
        for r in neigh:
            uf[r] = best
        uf[x] = best
        comp_attr[best] = a
    for r in np.unique([find(i) for i in np.flatnonzero(is_max)]):
        if np.isnan(ext[comp_max[r]]):
            ext[comp_max[r]] = comp_attr[r]
    return is_max, ext


def resolve_nesting(cand: np.ndarray, priority_order: np.ndarray, cpar: np.ndarray, root: int):
    """Greedy: accept candidates in priority order if no accepted candidate is an ancestor or descendant."""
    accepted, conflicts = [], 0
    acc = set()
    below = set()   # contracted ancestors of accepted nodes (nodes with an accepted descendant)
    for i in priority_order:
        n = int(cand[i])
        if n in below:
            conflicts += 1
            continue
        a, clash, path = cpar[n], False, []
        while True:
            if a in acc:
                clash = True
                break
            path.append(a)
            if a == root:
                break
            a = cpar[a]
        if clash:
            conflicts += 1
            continue
        accepted.append(i)
        acc.add(n)
        below.update(int(p) for p in path)
    return np.array(accepted, dtype=np.int64), conflicts


def label_volume(tree, selected: np.ndarray, shape) -> np.ndarray:
    nv = tree.num_vertices()
    lab = np.zeros(nv, dtype=np.int64)
    lab[selected] = np.arange(1, len(selected) + 1)
    sel = np.zeros(nv, dtype=bool)
    sel[selected] = True
    lab = np.asarray(hg.propagate_sequential(tree, lab, ~sel), dtype=np.int64)
    return lab[:tree.num_leaves()].reshape(shape)


def adjacent_pairs(lab: np.ndarray) -> dict[tuple[int, int], int]:
    out: dict[tuple[int, int], int] = {}
    for ax in range(3):
        a = np.moveaxis(lab, ax, 0)
        u, v = a[:-1], a[1:]
        m = (u > 0) & (v > 0) & (u != v)
        if m.any():
            p = np.stack([np.minimum(u[m], v[m]), np.maximum(u[m], v[m])], 1)
            k, c = np.unique(p, axis=0, return_counts=True)
            for (i, j), n in zip(k.tolist(), c.tolist()):
                out[(i, j)] = out.get((i, j), 0) + n
    return out


def contacts(tree, lab: np.ndarray, selected: np.ndarray, alt: np.ndarray) -> pd.DataFrame:
    shape = lab.shape
    fp = ball(BAND)
    vox, own = [], []
    for i, sl in enumerate(ndi.find_objects(lab), start=1):
        if sl is None:
            continue
        lo = [max(0, s.start - BAND) for s in sl]
        hi = [min(n, s.stop + BAND) for s, n in zip(sl, shape)]
        box = tuple(slice(a, b) for a, b in zip(lo, hi))
        sub = lab[box]
        d = ndi.binary_dilation(sub == i, structure=fp) & (sub == 0)
        zz, yy, xx = np.nonzero(d)
        vox.append(np.ravel_multi_index((zz + lo[0], yy + lo[1], xx + lo[2]), shape))
        own.append(np.full(zz.size, i, dtype=np.int64))
    adj = adjacent_pairs(lab)
    rows: dict[tuple[int, int], list] = {}
    if vox:
        vox, own = np.concatenate(vox), np.concatenate(own)
        o = np.lexsort((own, vox))
        vox, own = vox[o], own[o]
        cnt = np.bincount(np.searchsorted(np.unique(vox), vox))
        multi_v = np.unique(vox)[cnt >= 2]
        m = np.isin(vox, multi_v)
        vox, own = vox[m], own[m]
        bounds = np.flatnonzero(np.r_[True, vox[1:] != vox[:-1], True])
        pv, pa, pb = [], [], []
        for s, e in zip(bounds[:-1], bounds[1:]):
            ls = own[s:e]
            for x in range(len(ls)):
                for y in range(x + 1, len(ls)):
                    pv.append(vox[s]); pa.append(ls[x]); pb.append(ls[y])
        pv, pa, pb = np.array(pv, np.int64), np.array(pa, np.int64), np.array(pb, np.int64)
        if pv.size:
            lca = hg.make_lca_fast(tree)
            node_a, node_b = selected[pa - 1], selected[pb - 1]
            P = np.asarray(lca.lca(node_a, node_b), dtype=np.int64)
            inside = np.asarray(lca.lca(pv, P), dtype=np.int64) == P
            key = pa * (lab.max() + 1) + pb
            for k, ins in zip(key, inside):
                r = rows.setdefault((int(k // (lab.max() + 1)), int(k % (lab.max() + 1))), [0, 0])
                r[0] += 1
                r[1] += int(ins)
    pairs = set(rows) | set(adj)
    if not pairs:
        return pd.DataFrame(columns=["a", "b", "node_a", "node_b", "lca", "merge_level", "band_voxels",
                                     "contact_area", "adjacent_faces", "contact"])
    pa = np.array([p[0] for p in sorted(pairs)], np.int64)
    pb = np.array([p[1] for p in sorted(pairs)], np.int64)
    lca = hg.make_lca_fast(tree)
    P = np.asarray(lca.lca(selected[pa - 1], selected[pb - 1]), dtype=np.int64)
    df = pd.DataFrame({"a": pa, "b": pb, "node_a": selected[pa - 1], "node_b": selected[pb - 1], "lca": P,
                       "merge_level": alt[P],
                       "band_voxels": [rows.get((a, b), [0, 0])[0] for a, b in zip(pa, pb)],
                       "contact_area": [rows.get((a, b), [0, 0])[1] for a, b in zip(pa, pb)],
                       "adjacent_faces": [adj.get((a, b), 0) for a, b in zip(pa, pb)]})
    df["contact"] = (df.contact_area > 0) | (df.adjacent_faces > 0)
    return df


def run(crop_id: str, selector: Path, r_granulo: float, out: Path) -> dict:
    t0 = time.time()
    d = out / crop_id
    d.mkdir(parents=True, exist_ok=True)
    img = np.squeeze(tifffile.imread(selector))
    if img.dtype != np.uint8:
        raise ValueError(f"selector must be uint8, got {img.dtype}")
    tree, alt = build_tree(img)
    t_tree = time.time() - t0
    par = tree.parents()
    nl, nv, root = tree.num_leaves(), tree.num_vertices(), tree.root()
    at = node_attributes(tree, alt, img)
    V, S, contrast, face = at["V"], at["S"], at["contrast"], at["face"]
    internal = np.zeros(nv, dtype=bool)
    internal[nl:] = True
    maxlike = internal & (alt > alt[par])
    maxlike[root] = False
    v_grain = 4.0 / 3.0 * math.pi * r_granulo ** 3
    with np.errstate(divide="ignore", invalid="ignore"):
        comp = np.where(S > 0, 36.0 * math.pi * V ** 2 / S ** 3, 0.0)
        g = comp * np.exp(-np.abs(np.log(V / v_grain))) * (contrast / CONTRAST_NORM)
    g = np.where(maxlike, g, 0.0)
    keep = maxlike.copy()
    keep[root] = True
    cpar = contract(tree, keep)
    nodes = np.flatnonzero(maxlike)
    is_max, ext = extinction(nodes, cpar, g, V, root)
    rmax = nodes[is_max]
    ext_r = ext[is_max]
    passed = ext_r >= v_grain / 2.0
    cand, cext = rmax[passed], ext_r[passed]
    prio = np.lexsort((cand, -g[cand], -cext))
    acc, conflicts = resolve_nesting(cand, prio, cpar, root)
    chosen, chosen_ext = cand[acc], cext[acc]
    nonface = ~face[chosen]
    selected, sel_ext = chosen[nonface], chosen_ext[nonface]
    o = np.argsort(selected)
    selected, sel_ext = selected[o], sel_ext[o]
    lab = label_volume(tree, selected, img.shape)
    if lab.max() > 65535:
        raise RuntimeError("more than 65535 instances")
    tifffile.imwrite(d / "labels.tif", lab.astype(np.uint16), compression="zlib")
    shapes = pd.DataFrame({"label": np.arange(1, len(selected) + 1), "node": selected, "alt": alt[selected],
                           "parent_alt": alt[par[selected]], "V": V[selected], "S": S[selected],
                           "compactness": comp[selected], "contrast": contrast[selected],
                           "scale": V[selected] / v_grain, "g": g[selected], "extinction": sel_ext})
    shapes.to_csv(d / "shapes.csv", index=False)
    cdf = contacts(tree, lab, selected, alt)
    cdf.to_csv(d / "contacts.csv", index=False)
    np.savez_compressed(d / "tree.npz", parents=par.astype(np.int32), alt=alt.astype(np.float32),
                        selected=selected, maxlike=np.flatnonzero(maxlike).astype(np.int32))
    rec = {"crop_id": crop_id, "selector": str(selector), "r_granulo": r_granulo, "v_grain": v_grain,
           "ext_threshold": v_grain / 2.0, "band": BAND, "gt_used": False,
           "n_nodes": int(nv), "n_leaves": int(nl), "n_maxlike": int(maxlike.sum()),
           "n_regional_maxima": int(is_max.sum()), "n_ext_passed": int(passed.sum()),
           "n_nesting_conflicts_dropped": int(conflicts), "n_after_nesting": int(len(chosen)),
           "n_face_rejected": int((~nonface).sum()), "n_instances": int(len(selected)),
           "n_contacts": int(cdf.contact.sum()) if len(cdf) else 0,
           "median_V": float(np.median(V[selected])) if len(selected) else None,
           "seconds_tree": round(t_tree, 1), "seconds_total": round(time.time() - t0, 1),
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
    ap.add_argument("--selector", type=Path, required=True)
    ap.add_argument("--r-granulo", type=float, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    print(json.dumps(run(a.crop_id, a.selector, a.r_granulo, a.out)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
