#!/usr/bin/env python3
"""F11 and F12 (technical report): synthetic packs (110 packs of 128^3, scripts/make_synth_shapes.py; 5 seeds per condition,
each rendered with and without a dark core).
  f11a  one slice (z = 64, seed 0, with dark core) per condition: spheres, ellipsoids a/b 2.5, bimodal r 7 / 14, pairs w/r 0.8;
        GT contours magenta, distance-tree contours blue
  f11b  F1@0.50 vs aspect ratio and vs neck width (results/synth_shapes/6cv3_by_condition.csv): distance-tree, BA-TOS,
        Cellpose-SAM, and the first max-tree selector (volume floor) of the distance-tree method; filled = with dark core,
        open = without
  f11c  EDT ambiguity: ridge profile (max EDT on each cross-section along the principal axis, isolated object, both axes in
        units of r_g) of one w/r 0.8 pair and one a/b 2.5 ellipsoid; branch heights above the merge node
        (results/edt_shapes/fixes/alpha_window_heights.csv); digital solidity of the tested merge nodes
        (results/edt_shapes/fixes/solidity_a0.1_b8_s0.95.csv, same selector, earlier mask; solidity does not depend on s)
  f12   bimodal pack bimodal_s0_core: GT | distance-tree | Cellpose-SAM coloured by size class, 3-D render of the
        distance-tree labels; per-class recall / mean IoU over the 10 bimodal packs -> results/report/f12_bimodal_classes.csv
Outputs in paper/figs/report/.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402
import tifffile  # noqa: E402

from common import (BT, CP, DT, GTC, INK, MUTED, NUM, REPO, RUNS, contour, crops, match_iou, ndi, np, plt, save,  # noqa: E402
                    show_gray, style)
from shape_contacts_cellpose_v3 import valid_labels  # noqa: E402

SYN = Path(r"C:\BA_TOS_DATA\crops_synth_shapes")
D6 = RUNS / "synth_shapes" / "6cv3" / "a0.1_b8_s0.93_m0.1vg"
CPS = RUNS / "cellpose" / "synth_shapes_cpsam_v2"
SEG = Path("e23c") / "watershed" / "segmentations" / "batos_selective_distance_c1.tif"
SMALL, LARGE = "#9dc8f7", "#1757ac"  # size classes: one hue, light / dark


def rd(p) -> np.ndarray:
    return np.squeeze(tifffile.imread(p)).astype(np.int64)


def pred(m: str, pack: str) -> np.ndarray:
    if m == "dt":
        return rd(D6 / pack / "labels_all.tif")
    if m == "cp":
        return rd(CPS / pack / "labels.tif")
    p = RUNS / "synth_shapes" / "sf" / pack / SEG
    return rd(p) if p.exists() else np.zeros((128, 128, 128), np.int64)


def slices() -> None:
    packs = [("spheres_s0_core", "spheres r = 10"), ("ellipsoid_ar2p5_s0_core", "ellipsoids a/b = 2.5"),
             ("bimodal_s0_core", "bimodal r = 7 / 14"), ("pairs_w0p8_s0_core", "pairs, neck w/r = 0.8")]
    fig, axs = plt.subplots(1, 4, figsize=(7.2, 2.1))
    for ax, (p, t) in zip(axs, packs):
        g = rd(SYN / p / "gray.tif").astype(np.float32)[64]
        lo, hi = np.percentile(g, [1, 99.5])
        show_gray(ax, g, lo, hi)
        contour(ax, rd(SYN / p / "labels.tif")[64], GTC)
        contour(ax, pred("dt", p)[64], DT)
        ax.set_title(t, fontsize=7)
    fig.tight_layout(w_pad=0.3)
    save(fig, "f11a_synth_slices")


def curves() -> None:
    t = pd.read_csv(REPO / "results/synth_shapes/6cv3_by_condition.csv")
    ar = {"ellipsoid_ar1": 1.0, "ellipsoid_ar1p3": 1.3, "ellipsoid_ar1p6": 1.6, "ellipsoid_ar2": 2.0, "ellipsoid_ar2p5": 2.5}
    nk = {"pairs_w0p2": 0.2, "pairs_w0p4": 0.4, "pairs_w0p6": 0.6, "pairs_w0p8": 0.8}
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.6), sharey=True)
    series = [("6cv3_f1", DT, "distance-tree", "o"), ("6c_f1", MUTED, "distance tree, first selector (volume floor)", "D"),
              ("sf_f1", BT, "BA-TOS", "s"), ("cellpose_f1", CP, "Cellpose-SAM", "^")]
    for ax, mp, xl in ((axs[0], ar, "ellipsoid aspect ratio a/b"), (axs[1], nk, "pair neck radius w/r")):
        for col, c, name, mk in series:
            for core, fc in ((True, c), (False, "white")):
                s = t[t.condition.isin(mp) & (t.dark_core == core)].assign(x=lambda d: d.condition.map(mp)).sort_values("x")
                ax.plot(s.x, s[col], color=c, lw=1.2, marker=mk, ms=4.5, mfc=fc, mec=c,
                        ls="-" if core else ":", label=f"{name}" if core else None, zorder=4 if c == DT else 2)
        ax.set_xlabel(xl)
        ax.set_xticks(list(mp.values()))
        ax.set_ylim(-0.03, 1.05)
        style(ax, "y")
    axs[0].set_ylabel("F1@0.50 (mean of 5 packs)")
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=4, frameon=False, fontsize=6.5)
    fig.text(0.99, 0.02, "filled / solid: with dark core; open / dotted: without", ha="right", fontsize=6, color=MUTED)
    fig.tight_layout(rect=(0, 0.03, 1, 0.92))
    save(fig, "f11b_synth_curves")


def ridge(mask: np.ndarray, r_g: float) -> tuple[np.ndarray, np.ndarray]:
    m = np.pad(mask, 4)
    edt = ndi.distance_transform_edt(m)
    pts = np.argwhere(m).astype(float)
    ctr = pts.mean(0)
    u = np.linalg.svd(pts - ctr, full_matrices=False)[2][0]
    t = (pts - ctr) @ u
    b = np.round(t).astype(int)
    vals = edt[m]
    out = pd.Series(vals).groupby(b).max()
    return out.index.values / r_g, out.values / r_g


def ambiguity() -> dict:
    res = {}
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.5))
    # ridge profiles
    pk = "pairs_w0p8_s0_nocore"
    gt = rd(SYN / pk / "labels.tif")
    con = pd.read_csv(SYN / pk / "contacts.csv")
    valid = set(int(v) for v in valid_labels(gt))
    a, b = next((int(r.a), int(r.b)) for r in con.itertuples() if r.a in valid and r.b in valid)
    rg_pair = json.loads((RUNS / "synth_shapes/prep" / pk / "prep.json").read_text(encoding="utf-8"))["r_granulo"]
    sl = ndi.find_objects(np.isin(gt, [a, b]).astype(np.int32))[0]
    x1, y1 = ridge(np.isin(gt[sl], [a, b]), rg_pair)
    ek = "ellipsoid_ar2p5_s0_nocore"
    ge = rd(SYN / ek / "labels.tif")
    ve = sorted(int(v) for v in valid_labels(ge))
    vols = np.bincount(ge.ravel())
    e = ve[int(np.argsort([vols[v] for v in ve])[len(ve) // 2])]
    rg_ell = json.loads((RUNS / "synth_shapes/prep" / ek / "prep.json").read_text(encoding="utf-8"))["r_granulo"]
    sl = ndi.find_objects((ge == e).astype(np.int32))[0]
    x2, y2 = ridge(ge[sl] == e, rg_ell)
    ax = axs[0]
    ax.plot(x1, y1, color=DT, lw=1.4, label=f"pair w/r 0.8 (r_g = {rg_pair:g})")
    ax.plot(x2, y2, color=INK, lw=1.4, ls="--", label=f"ellipsoid a/b 2.5 (r_g = {rg_ell:g})")
    ax.set_xlabel("position along the main axis / r_g"), ax.set_ylabel("max EDT on the cross-section / r_g")
    ax.legend(fontsize=6, frameon=False, loc="lower center")
    style(ax, "y")
    ax.set_title("ridge of the EDT (one isolated object each)", fontsize=7)
    res["profiles"] = {"pair": [pk, a, b], "ellipsoid": [ek, e]}
    # branch heights
    h = pd.read_csv(REPO / "results/edt_shapes/fixes/alpha_window_heights.csv")
    ax = axs[1]
    bins = np.linspace(0.1, 0.35, 26)
    for kind, col, name in (("pair_sphere_h", DT, "pair spheres (w/r 0.8)"),
                            ("split_grain_secondary_h", INK, "second branch inside one ellipsoid")):
        v = h.loc[h.kind == kind, "h_over_rg"]
        ax.hist(v[v <= 0.35], bins=bins, histtype="step", lw=1.4, color=col, label=f"{name}: {int((v <= 0.35).sum())} of {len(v)}")
        res[kind] = {"n": int(len(v)), "min": float(v.min()), "max": float(v.max())}
    ax.axvline(0.1, color=MUTED, lw=0.8, ls=":")
    ax.set_ylim(0, ax.get_ylim()[1] * 1.4)
    ax.set_xlabel("branch height above its merge node / r_g\n(branches <= 0.35 r_g; dotted: alpha = 0.1)"), ax.set_ylabel("branches")
    ax.legend(fontsize=5.5, frameon=False, loc="upper right")
    style(ax, "y")
    ax.set_title("heights overlap: no alpha separates them", fontsize=7)
    # solidity
    s = pd.read_csv(REPO / "results/edt_shapes/fixes/solidity_a0.1_b8_s0.95.csv")
    groups = [("pair necks", (s.family == "pairs") & (s.kind == "different_grains"), DT),
              ("contacts, ellipsoid packs", (s.family == "ellipsoid") & (s.kind == "different_grains"), MUTED),
              ("contacts, real dev crops", (s.family == "real") & (s.kind == "different_grains"), BT),
              ("inside one ellipsoid, a/b 2.0-2.5", s.condition.isin(["ellipsoid_ar2", "ellipsoid_ar2p5"]) & (s.kind == "same_grain"), INK)]
    ax = axs[2]
    bins = np.linspace(0, 1, 51)
    for name, sel, col in groups:
        v = s.loc[sel, "solidity"].dropna()
        ax.hist(v, bins=bins, histtype="step", lw=1.3, color=col, density=True, label=f"{name} ({len(v)})")
        res[name] = {"n": int(len(v)), "max": float(v.max()), "n_ge_0.95": int((v >= 0.95).sum())}
    ax.set_ylim(0, ax.get_ylim()[1] * 1.45)
    ax.axvspan(0.81, 0.95, color="#eeeeee", zorder=0)
    ax.axvline(0.93, color=INK, lw=0.8, ls=":")
    ax.text(0.925, ax.get_ylim()[1] * 0.95, "s = 0.93", fontsize=6, ha="right", va="top")
    ax.set_xlabel("digital solidity of the merge node"), ax.set_ylabel("density")
    ax.legend(fontsize=5.5, frameon=False, loc="upper left")
    style(ax, "y")
    ax.set_title("convexity separates them (grey: gap)", fontsize=7)
    fig.tight_layout()
    save(fig, "f11c_edt_ambiguity")
    return res


def size_class(lab: np.ndarray, thr: float) -> np.ndarray:
    v = np.bincount(lab.ravel())
    cls = np.where(v >= thr, 2, 1)
    cls[0] = 0
    return cls[lab]


def bimodal() -> pd.DataFrame:
    packs = [c["crop_id"] for c in crops(["synth_shapes"]) if c["condition"] == "bimodal"]
    thr = 4 / 3 * np.pi * (7 * 14) ** 1.5  # volume of the geometric-mean radius sqrt(7 * 14): between the two classes
    rows = []
    for p in packs:
        gt = rd(SYN / p / "labels.tif")
        valid = set(int(v) for v in valid_labels(gt))
        gv = np.bincount(gt.ravel())
        for m in ("bt", "dt", "cp"):
            mt = match_iou(pred(m, p), gt, valid)
            for g in valid:
                pi, iou = mt.get(g, (0, 0.0))
                rows.append({"pack": p, "method": m, "gt": g, "cls": "large r = 14" if gv[g] >= thr else "small r = 7",
                             "tp": iou > 0.5, "iou": iou if iou > 0.5 else np.nan})
    d = pd.DataFrame(rows)
    tab = d.groupby(["cls", "method"]).agg(grains=("tp", "size"), tp=("tp", "sum"), mean_iou=("iou", "mean")).reset_index()
    tab["recall"] = tab.tp / tab.grains
    NUM.mkdir(parents=True, exist_ok=True)
    tab.to_csv(NUM / "f12_bimodal_classes.csv", index=False)
    # figure
    pk = "bimodal_s0_core"
    g = rd(SYN / pk / "gray.tif").astype(np.float32)
    lo, hi = np.percentile(g[64], [1, 99.5])
    fig = plt.figure(figsize=(7.2, 2.35))
    labs = {"GT": rd(SYN / pk / "labels.tif"), "distance-tree": pred("dt", pk), "Cellpose-SAM": pred("cp", pk)}
    cols = np.array([[0, 0, 0, 0], list(plt.matplotlib.colors.to_rgba(SMALL, 0.75)), list(plt.matplotlib.colors.to_rgba(LARGE, 0.7))])
    for k, (name, lab) in enumerate(labs.items()):
        ax = fig.add_subplot(1, 4, k + 1)
        show_gray(ax, g[64], lo, hi)
        ax.imshow(cols[size_class(lab, thr)[64]], interpolation="nearest")
        contour(ax, lab[64], "white", 0.8)
        ax.set_title(name, fontsize=7)
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    from skimage.measure import marching_cubes
    ax = fig.add_subplot(1, 4, 4, projection="3d")
    lab = labs["distance-tree"]
    cls = size_class(lab, thr)
    polys, fcs = [], []
    light = np.array([0.4, -0.5, 0.75]) / np.linalg.norm([0.4, -0.5, 0.75])
    for l, sl in enumerate(ndi.find_objects(lab), 1):
        if sl is None:
            continue
        m = np.pad(lab[sl] == l, 1)
        if m.sum() < 30:
            continue
        v, f, _, _ = marching_cubes(m.astype(np.float32), 0.5, step_size=2)
        v += np.array([s.start - 1 for s in sl])
        tri = v[f][:, :, ::-1]
        nrm = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
        nrm /= np.linalg.norm(nrm, axis=1, keepdims=True) + 1e-9
        base = np.array(plt.matplotlib.colors.to_rgb(LARGE if cls[sl][lab[sl] == l][0] == 2 else SMALL))
        polys.append(tri)
        fcs.append(np.clip(base[None] * (0.4 + 0.6 * np.abs(nrm @ light))[:, None], 0, 1))
    ax.add_collection3d(Poly3DCollection(np.concatenate(polys), facecolors=np.concatenate(fcs), edgecolors="none"))
    ax.set_xlim(0, 128), ax.set_ylim(0, 128), ax.set_zlim(0, 128), ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev=24, azim=-55)
    ax.set_xticks([]), ax.set_yticks([]), ax.set_zticks([])
    for a in (ax.xaxis, ax.yaxis, ax.zaxis):
        a.pane.set_visible(False)
    ax.set_title("distance-tree, 3-D", fontsize=7)
    fig.suptitle(f"{pk}, z = 64: light = small class (r = 7), dark = large class (r = 14), by instance volume", fontsize=7.5)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    save(fig, "f12_bimodal")
    return tab


if __name__ == "__main__":
    slices()
    curves()
    r = ambiguity()
    tab = bimodal()
    (NUM / "f11_numbers.json").write_text(json.dumps(r, indent=1), encoding="utf-8")
    print(json.dumps(r, indent=1))
    print(tab.to_string())
