r"""Diagnosis of two boundary effects of 6c-v2 on the 52 test crops. Analysis only: the frozen code and its outputs are
read, never changed; reruns write to C:\BA_TOS_DATA\runs\compare_6c_cellpose\boundary\ only.

  python -I scripts\diagnose_6cv2_boundary.py otsu  [--workers 6]   # §1a: threshold vs modes, shell below threshold, 52 crops
  python -I scripts\diagnose_6cv2_boundary.py rerun                 # §1b: midpoint-threshold mask, flood with frozen cores
  python -I scripts\diagnose_6cv2_boundary.py bleed                 # §2: 20 largest outward deviations, profiles, classes
Needs results/compare_6c_cellpose/data/grains.csv (scripts/compare_6c_cellpose.py extract).

6c-v2 mask (batos_v4.edt_shapes.sf_mask): img = normalize_image(openrec_flat) (p1-p99 of the WHOLE crop, clipped to [0, 1]);
thr = threshold_otsu(img) over the whole crop; mask = img > thr, 6-conn closing x closing_iterations, fill holes, 6-conn
components >= min_component, & specimen (batos_v3.scale.estimate). Instances = watershed(-EDT(mask), cores, mask, conn. 1),
then instances < v_min dropped. The rerun rebuilds the cores from tree.npz (rep nodes) exactly as edt_shapes.run does, checks
that the Otsu mask equals mask.tif and the flood equals labels_all.tif, then floods the same cores in the midpoint mask.
Intensity modes are GT-free: peaks of the smoothed whole-crop histogram of img below / above thr (end bins excluded:
the p1/p99 clipping piles 1 % of the voxels at 0 and 1). GT-based reference levels are reported next to them.
"""

from __future__ import annotations

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from scipy import ndimage as ndi

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "scripts"), str(REPO / "src")]
from compare_6c_cellpose import (CACHE, METHODS, OUT, PREP, V2, box, load, match, save, signed_surface,  # noqa: E402
                                 test_crops)
from batos_v2.evaluate_v2 import reference_protocol  # noqa: E402

WORK = CACHE.parent / "boundary"
DOUT = OUT / "boundary"
SIX = ndi.generate_binary_structure(3, 1)
TARGET = "EFSGP01_01_test05"


def ws_mod():
    from batos_v4.edt_shapes import _ws_module
    return _ws_module()


def norm_img(cid: str) -> np.ndarray:
    return ws_mod().normalize_image(np.squeeze(tifffile.imread(PREP / cid / "openrec_flat.tif")))


def run_json(cid: str) -> dict:
    return json.loads((V2 / cid / "run.json").read_text(encoding="utf-8"))


def modes(img: np.ndarray, thr: float) -> tuple[float, float]:
    h, e = np.histogram(img, bins=256, range=(0, 1))
    c = (e[:-1] + e[1:]) / 2
    h = ndi.gaussian_filter1d(h.astype(float), 2)
    ok = (c > 2 / 256) & (c < 1 - 2 / 256)
    lo, hi = ok & (c <= thr), ok & (c > thr)
    return float(c[lo][np.argmax(h[lo])]), float(c[hi][np.argmax(h[hi])])


# --------------------------------------------------------------------------- §1a
def otsu_one(c: dict) -> dict:
    from skimage.filters import threshold_otsu
    cid = c["crop_id"]
    img = norm_img(cid)
    rj = run_json(cid)
    thr = rj["otsu_threshold"]
    if abs(float(threshold_otsu(img)) - thr) > 1e-9:
        raise SystemExit(f"{cid}: recomputed Otsu != run.json")
    air, grain = modes(img, thr)
    gt = load(c["gt_path"])
    mask = tifffile.imread(V2 / cid / "mask.tif") > 0
    fg = gt > 0
    shell = fg & ~ndi.binary_erosion(fg, SIX, border_value=1)  # grain voxels 6-adjacent to GT background (pore surface)
    outer = ~fg & ndi.binary_dilation(fg, SIX)  # first pore layer
    core = ndi.binary_erosion(fg, SIX, iterations=2)
    pore = ~ndi.binary_dilation(fg, SIX, iterations=2)
    # mean intensity vs signed distance to the GT grain surface (+ outside, half-voxel convention, 0 = GT surface)
    sdf = np.where(fg, -(ndi.distance_transform_edt(fg) - 0.5), ndi.distance_transform_edt(~fg) - 0.5)
    band = np.abs(sdf) <= 4.5
    k = np.round(sdf[band] * 2) / 2
    prof = pd.Series(img[band]).groupby(k).mean()
    prof = prof[prof.index.isin(np.arange(-4.5, 4.51, 0.5))]
    x, y = prof.index.to_numpy(), prof.to_numpy()
    def cross(level):  # outermost crossing of the (decreasing) profile through level
        i = np.flatnonzero((y[:-1] > level) & (y[1:] <= level))
        if not len(i):
            return np.nan
        i = i[-1]
        return float(x[i] + (y[i] - level) / (y[i] - y[i + 1]) * (x[i + 1] - x[i]))
    raw = tifffile.imread(c["gray_crop_path"]).astype(np.float32)
    p1, p99 = np.percentile(raw, [1, 99])
    extra = {"edge_at_otsu": cross(thr), "edge_at_midpoint": cross((air + grain) / 2),
             "edge_at_half_gt": cross((float(np.median(img[ndi.binary_erosion(fg, SIX, iterations=2)])) + float(np.median(img[~ndi.binary_dilation(fg, SIX, iterations=2)]))) / 2),
             "raw_p1": float(p1), "raw_p99": float(p99), "raw_grain_median": float(np.median(raw[ndi.binary_erosion(fg, SIX, iterations=2)])),
             "raw_pore_median": float(np.median(raw[~ndi.binary_dilation(fg, SIX, iterations=2)])),
             "raw_frac_above_grain_p99": float((raw > np.percentile(raw[fg], 99)).mean()),
             "profile": json.dumps({f"{a:+.1f}": round(float(v), 4) for a, v in zip(x, y)})}
    return extra | {"crop_id": cid, "otsu": thr, "air_mode": air, "grain_mode": grain, "midpoint": (air + grain) / 2,
            "otsu_position": (thr - air) / (grain - air), "mask_fraction": rj["mask_fraction"], "r_g": rj["r_granulo"],
            "gt_grain_median": float(np.median(img[core])), "gt_pore_median": float(np.median(img[pore])) if pore.any() else np.nan,
            "shell_voxels": int(shell.sum()), "shell_below_otsu": float((img[shell] <= thr).mean()),
            "shell_outside_mask": float((~mask[shell]).mean()), "shell_median": float(np.median(img[shell])),
            "outer_above_otsu": float((img[outer] > thr).mean()), "outer_in_mask": float(mask[outer].mean()),
            "shell_below_mid": float((img[shell] <= (air + grain) / 2).mean())}


def step_otsu(workers: int) -> int:
    with ProcessPoolExecutor(workers) as ex:
        t = pd.DataFrame(list(ex.map(otsu_one, test_crops())))
    g = pd.read_csv(OUT / "data" / "grains.csv")
    med = g.groupby("crop_id").agg(sd_6c=("6c_sd_mean_domain", "median"), sd_cp=("cp_sd_mean_domain", "median"),
                                   iou_6c=("6c_best_iou", "median"))
    t = t.merge(med, left_on="crop_id", right_index=True)
    DOUT.mkdir(parents=True, exist_ok=True)
    t.to_csv(DOUT / "otsu_52.csv", index=False)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 3, figsize=(14, 4.3))
    is_t = t.crop_id == TARGET
    for ax, (x, xl) in zip(axs, (("otsu_position", "Otsu position (thr - air mode) / (grain mode - air mode)"),
                                 ("shell_below_otsu", "fraction of GT shell voxels <= Otsu"))):
        ax.scatter(t[x][~is_t], t.sd_6c[~is_t], s=14, c="#4477aa", label="other 51 crops")
        ax.scatter(t[x][is_t], t.sd_6c[is_t], s=40, c="#cc3311", label=TARGET)
        ax.set_xlabel(xl, fontsize=8.5), ax.set_ylabel("crop median signed surface distance, 6c-v2 [vox]", fontsize=8.5)
        ax.axhline(0, color="k", lw=0.5)
        ax.legend(fontsize=7.5)
    img = norm_img(TARGET)
    ctrl = t.loc[~is_t].iloc[(t.loc[~is_t].sd_6c.abs()).argsort().iloc[0]]
    for cid, col in ((TARGET, "#cc3311"), (ctrl.crop_id, "#4477aa")):
        im = img if cid == TARGET else norm_img(cid)
        h, e = np.histogram(im, bins=256, range=(0, 1))
        r = t[t.crop_id == cid].iloc[0]
        axs[2].plot((e[:-1] + e[1:]) / 2, h / h[2:-2].sum(), color=col, lw=1, label=f"{cid}: Otsu {r.otsu:.3f}, modes {r.air_mode:.2f} / {r.grain_mode:.2f}")
        axs[2].axvline(r.otsu, color=col, lw=0.8, ls="--")
        axs[2].axvline(r.midpoint, color=col, lw=0.8, ls=":")
    axs[2].set_ylim(0, None), axs[2].set_xlim(0, 1)
    axs[2].set_xlabel("normalised openrec intensity (dashed Otsu, dotted midpoint)", fontsize=8.5)
    axs[2].legend(fontsize=6.5)
    fig.tight_layout()
    save(fig, DOUT / "otsu_modes.png", dpi=120)
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    for _, r in t.iterrows():
        pr = json.loads(r.profile)
        xs = np.array([float(k) for k in pr]); ys = np.array(list(pr.values()))
        tg = r.crop_id == TARGET
        ax.plot(xs, ys / r.grain_mode, color="#cc3311" if tg else ("#4477aa" if r.crop_id[1] == "F" else "#999999"),
                lw=2 if tg else 0.6, zorder=3 if tg else 1, label=TARGET if tg else None)
        ax.plot([r.edge_at_otsu], [r.otsu / r.grain_mode], "o", ms=3 if not tg else 6, color="#cc3311" if tg else "k")
    ax.axvline(0, color="k", lw=0.6)
    ax.set_xlabel("signed distance to the GT grain surface [vox] (+ = pore side)")
    ax.set_ylabel("mean normalised openrec / grain mode")
    ax.set_title("edge profiles, 52 crops (blue: EF* specimens, grey: EM*/EO*); dots: Otsu crossing", fontsize=8.5)
    ax.legend(fontsize=7.5)
    fig.tight_layout()
    save(fig, DOUT / "edge_profiles.png", dpi=120)
    cols = ["crop_id", "edge_at_otsu", "edge_at_midpoint", "edge_at_half_gt", "raw_p99", "raw_grain_median", "raw_pore_median", "raw_frac_above_grain_p99", "otsu", "air_mode", "grain_mode", "midpoint", "otsu_position", "shell_below_otsu", "shell_outside_mask",
            "outer_above_otsu", "gt_grain_median", "gt_pore_median", "shell_median", "sd_6c", "iou_6c"]
    print(t.sort_values("otsu_position")[cols].round(3).to_string())
    print(t[cols[1:]].describe().round(3).to_string())
    return 0


# --------------------------------------------------------------------------- §1b
def mask_at(img, thr, mn, cl, specimen) -> np.ndarray:
    m = img > thr
    m = ndi.binary_closing(m, structure=SIX, iterations=int(cl))
    m = ndi.binary_fill_holes(m)
    lab, n = ndi.label(m, structure=SIX)
    sizes = np.bincount(lab.ravel())
    keep = sizes >= int(mn)
    keep[0] = False
    return keep[lab] & specimen


def frozen_cores(cid: str) -> np.ndarray:
    import higra as hg
    z = np.load(V2 / cid / "tree.npz")
    tree = hg.Tree(z["parents"].astype(np.int64))
    nv, nl = tree.num_vertices(), tree.num_leaves()
    rep = z["rep"].astype(np.int64)
    lab = np.zeros(nv, dtype=np.int64)
    lab[rep] = np.arange(1, len(rep) + 1)
    is_rep = np.zeros(nv, dtype=bool)
    is_rep[rep] = True
    lab = np.asarray(hg.propagate_sequential(tree, lab, ~is_rep), dtype=np.int64)
    return lab[:nl].reshape(200, 200, 200)


def flood_floor(mask, cores, v_min):
    from skimage.segmentation import watershed
    inst = watershed(-ndi.distance_transform_edt(mask), markers=cores * mask, mask=mask, connectivity=1).astype(np.int64)
    sizes = np.bincount(inst.ravel())
    small = sizes < v_min
    small[0] = False
    inst[small[inst]] = 0
    return inst


def surface_stats(pred, gt, prot) -> pd.DataFrame:
    ev, _, (mp, mg, miou), _ = match(pred, prot)
    rows = []
    psl, gsl = ndi.find_objects(pred), ndi.find_objects(gt)
    for q, g, v in zip(mp.tolist(), mg.tolist(), miou.tolist()):
        sl = box(tuple(slice(min(a.start, b.start), max(a.stop, b.stop)) for a, b in zip(psl[q - 1], gsl[g - 1])), gt.shape)
        pd_ = (pred[sl] == q) & ~prot["ignore_mask"][sl]
        d = signed_surface(pd_, gt[sl] == g)
        rows.append({"gt_label": g, "iou": v, "sd_mean": float(d.mean()), "vol_ratio": pd_.sum() / (gt[sl] == g).sum()})
    r = pd.DataFrame(rows)
    r.attrs["tp_fp_fn"] = (len(mp), len(ev) - len(mp), len(prot["valid_ids"]) - len(mp))
    return r


def rerun_one(cid: str) -> dict:
    from batos_v3 import constants
    from batos_v3.scale import estimate
    by = {c["crop_id"]: c for c in test_crops()}
    c = by[cid]
    rj = run_json(cid)
    img = norm_img(cid)
    _, specimen = estimate(tifffile.imread(c["gray_crop_path"]))
    fl = constants.stage_flags(rj["s"])["ws_tos"]
    mn = int(float(fl[fl.index("--v3-min-component") + 1]))
    cl = int(float(fl[fl.index("--v3-closing-iterations") + 1]))
    m0 = mask_at(img, rj["otsu_threshold"], mn, cl, specimen)
    saved = tifffile.imread(V2 / cid / "mask.tif") > 0
    if not np.array_equal(m0, saved):
        raise SystemExit(f"{cid}: rebuilt Otsu mask != mask.tif ({int((m0 != saved).sum())} voxels)")
    cores = frozen_cores(cid)
    l0 = flood_floor(m0, cores, rj["v_min"])
    ref = load(V2 / cid / "labels_all.tif")
    if not np.array_equal(l0, ref):
        raise SystemExit(f"{cid}: rebuilt flood != labels_all.tif ({int((l0 != ref).sum())} voxels)")
    air, grain = modes(img, rj["otsu_threshold"])
    mid = (air + grain) / 2
    m1 = mask_at(img, mid, mn, cl, specimen)
    lost = int(len(np.unique(cores[cores > 0])) - len(np.unique(cores[(cores > 0) & m1])))
    l1 = flood_floor(m1, cores, rj["v_min"])
    WORK.mkdir(parents=True, exist_ok=True)
    tifffile.imwrite(WORK / f"{cid}_labels_midpoint.tif", l1.astype(np.uint16), compression="zlib")
    gt = load(c["gt_path"])
    prot = reference_protocol(gt)
    s0, s1 = surface_stats(l0, gt, prot), surface_stats(l1, gt, prot)
    s0.assign(crop_id=cid, mask="otsu").to_csv(WORK / f"{cid}_sd_otsu.csv", index=False)
    s1.assign(crop_id=cid, mask="midpoint").to_csv(WORK / f"{cid}_sd_midpoint.csv", index=False)
    both = s0.merge(s1, on="gt_label", suffixes=("_0", "_1"))
    out = {"crop_id": cid, "otsu": rj["otsu_threshold"], "midpoint": mid, "air_mode": air, "grain_mode": grain,
           "mask_fraction_otsu": float(m0.mean()), "mask_fraction_mid": float(m1.mean()), "cores_lost": lost,
           "instances_otsu": int(len(np.unique(l0)) - 1), "instances_mid": int(len(np.unique(l1)) - 1),
           "check_mask_identical": True, "check_labels_identical": True}
    for k, s in (("otsu", s0), ("mid", s1)):
        tp, fp, fn = s.attrs["tp_fp_fn"]
        out |= {f"tp_{k}": tp, f"fp_{k}": fp, f"fn_{k}": fn, f"sd_median_{k}": float(s.sd_mean.median()),
                f"sd_mean_{k}": float(s.sd_mean.mean()), f"iou_median_{k}": float(s.iou.median()),
                f"vol_ratio_median_{k}": float(s.vol_ratio.median()), f"frac_sd_within_025_{k}": float((s.sd_mean.abs() <= 0.25).mean())}
    out["paired_n"] = len(both)
    out["paired_sd_shift_median"] = float((both.sd_mean_1 - both.sd_mean_0).median())
    return out


def step_rerun_orig(crops: list[str]) -> int:
    """Counterfactual (diagnosis only): the same mask procedure (Otsu, closing, fill, components, specimen) and the same
    frozen cores, but on the openrec stage's ORIGINAL 8-bit image (before '- opened + median'), regenerated with the frozen
    openrec script into WORK/openrec_<crop>. Isolates the background subtraction as the cause of the inward edge."""
    from skimage.filters import threshold_otsu
    from batos_v3 import constants
    from batos_v3.scale import estimate
    by = {c["crop_id"]: c for c in test_crops()}
    rows = []
    for cid in crops:
        rj = run_json(cid)
        orig = ws_mod().normalize_image(tifffile.imread(next((WORK / f"openrec_{cid}").glob("*original*8u.tif"))))
        _, specimen = estimate(tifffile.imread(by[cid]["gray_crop_path"]))
        fl = constants.stage_flags(rj["s"])["ws_tos"]
        mn = int(float(fl[fl.index("--v3-min-component") + 1]))
        cl = int(float(fl[fl.index("--v3-closing-iterations") + 1]))
        thr = float(threshold_otsu(orig))
        m = mask_at(orig, thr, mn, cl, specimen)
        lab = flood_floor(m, frozen_cores(cid), rj["v_min"])
        gt = load(by[cid]["gt_path"])
        st = surface_stats(lab, gt, reference_protocol(gt))
        tp, fp, fn = st.attrs["tp_fp_fn"]
        rows.append({"crop_id": cid, "image": "openrec original_8u (before background subtraction)", "otsu": thr,
                     "mask_fraction": float(m.mean()), "tp": tp, "fp": fp, "fn": fn, "sd_median": float(st.sd_mean.median()),
                     "sd_mean": float(st.sd_mean.mean()), "iou_median": float(st.iou.median()),
                     "vol_ratio_median": float(st.vol_ratio.median()), "frac_sd_within_025": float((st.sd_mean.abs() <= 0.25).mean())})
        print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(DOUT / "rerun_original8u.csv", index=False)
    return 0


def step_rerun(controls: list[str]) -> int:
    rows = []
    for cid in [TARGET] + controls:
        print("rerun", cid, flush=True)
        rows.append(rerun_one(cid))
    t = pd.DataFrame(rows)
    t.to_csv(DOUT / "rerun_midpoint.csv", index=False)
    print(t.T.to_string())
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 4, figsize=(15, 7.2), gridspec_kw={"height_ratios": [1, 1.25]})
    bins = np.linspace(-1.5, 1.5, 61)
    by = {c["crop_id"]: c for c in test_crops()}
    from compare_6c_cellpose import edges2d
    for k, r in enumerate(rows):
        cid = r["crop_id"]
        s0 = pd.read_csv(WORK / f"{cid}_sd_otsu.csv")
        s1 = pd.read_csv(WORK / f"{cid}_sd_midpoint.csv")
        ax = axs[0, k]
        ax.hist(s0.sd_mean.clip(-1.5, 1.5), bins=bins, alpha=0.5, color="#cc3311", label=f"Otsu {r['otsu']:.3f}: median {r['sd_median_otsu']:+.2f}")
        ax.hist(s1.sd_mean.clip(-1.5, 1.5), bins=bins, alpha=0.5, color="#228833", label=f"midpoint {r['midpoint']:.3f}: median {r['sd_median_mid']:+.2f}")
        ax.axvline(0, color="k", lw=0.6)
        ax.set_title(f"{cid}{' (target)' if cid == TARGET else ' (control)'}\nTP/FP/FN {r['tp_otsu']}/{r['fp_otsu']}/{r['fn_otsu']} -> "
                     f"{r['tp_mid']}/{r['fp_mid']}/{r['fn_mid']}", fontsize=8.5)
        ax.set_xlabel("per-grain mean signed surface distance to GT [vox]", fontsize=8)
        ax.legend(fontsize=6.8)
        gt = load(by[cid]["gt_path"])
        gray = norm_img(cid)
        l0 = load(V2 / cid / "labels_all.tif")
        l1 = load(WORK / f"{cid}_labels_midpoint.tif")
        z = 100
        win = (slice(60, 140), slice(60, 140))
        ax = axs[1, k]
        ax.imshow(gray[z][win], cmap="gray", vmin=0, vmax=1, interpolation="nearest")
        rgba = np.zeros((80, 80, 4))
        for lab, col in ((gt, (1, 0.85, 0)), (l0, (1, 0.15, 0.15)), (l1, (0.2, 1, 0.3))):
            rgba[edges2d(lab[z][win])] = (*col, 1)
        ax.imshow(rgba, interpolation="nearest")
        ax.set_xticks([]), ax.set_yticks([])
        ax.set_title("z=100, y,x 60-140: GT yellow, Otsu mask red, midpoint green", fontsize=7.5)
    fig.tight_layout()
    save(fig, DOUT / "rerun_midpoint.png", dpi=110)
    return 0


# --------------------------------------------------------------------------- §2
MEMBRANE_MIN = 10_000  # bright GT background: the membrane is one component of 1.7-2.3e5 voxels, every other one <= 429


def membrane_mask(gt, img, thr) -> np.ndarray:
    lab, _ = ndi.label((gt == 0) & (img > thr), SIX)
    big = np.bincount(lab.ravel()) >= MEMBRANE_MIN
    big[0] = False
    return big[lab]


def outward_all(cid: str) -> list[dict]:
    """Every matched, non-face-merged 6c-v2 grain: max signed surface distance (domain) overall and outside the membrane,
    the bleeding point (argmax outside the membrane) and what lies there."""
    g = pd.read_csv(OUT / "data" / "grains.csv")
    rows = g[(g.crop_id == cid) & g["6c_matched"] & ~g["6c_face_merged"].fillna(False).astype(bool)]
    by = {c["crop_id"]: c for c in test_crops()}
    gt = load(by[cid]["gt_path"])
    pred = load(V2 / cid / "labels_all.tif")
    img = norm_img(cid)
    thr = run_json(cid)["otsu_threshold"]
    prot = reference_protocol(gt)
    mem = membrane_mask(gt, img, thr)
    psl, gsl = ndi.find_objects(pred), ndi.find_objects(gt)
    out = []
    for _, r in rows.iterrows():
        q, gl = int(r["6c_pred"]), int(r.gt_label)
        sl = box(tuple(slice(min(a.start, b.start), max(a.stop, b.stop)) for a, b in zip(psl[q - 1], gsl[gl - 1])), gt.shape)
        pm = (pred[sl] == q) & ~prot["ignore_mask"][sl]
        gm = gt[sl] == gl
        sdf = np.where(gm, -(ndi.distance_transform_edt(gm) - 0.5), ndi.distance_transform_edt(~gm) - 0.5)
        surf = pm & ~ndi.binary_erosion(pm, SIX)
        d = np.where(surf, sdf + 0.5, -np.inf)
        m = mem[sl]
        d_nm = np.where(m, -np.inf, d)
        ka = np.unravel_index(np.argmax(d), d.shape)
        k = np.unravel_index(np.argmax(d_nm), d.shape)
        bz, by_, bx = (k[0] + sl[0].start, k[1] + sl[1].start, k[2] + sl[2].start)
        outw = pm & ~gm
        gb, ib = int(gt[bz, by_, bx]), float(img[bz, by_, bx])
        if gb == 0:
            cls = "gap below Otsu" if ib <= thr else "gap above Otsu"
        else:
            cls = "neighbour GT grain"
        o_nm = outw & ~m
        out.append({"crop_id": cid, "gt_label": gl, "pred": q, "sd_max_all": float(d.max()), "sd_max": float(d_nm[k]),
                    "membrane_voxels": int((outw & m).sum()), "mz": ka[0] + sl[0].start, "my": ka[1] + sl[1].start, "mx": ka[2] + sl[2].start, "bz": bz, "by": by_, "bx": bx, "gt_at_point": gb,
                    "img_at_point": ib, "otsu": thr, "class": cls,
                    "out_vox": int(o_nm.sum()), "out_bg_below": int((o_nm & (gt[sl] == 0) & (img[sl] <= thr)).sum()),
                    "out_bg_above": int((o_nm & (gt[sl] == 0) & (img[sl] > thr)).sum()),
                    "out_neighbour": int((o_nm & (gt[sl] > 0)).sum())})
    return out


def step_bleed(workers: int) -> int:
    g = pd.read_csv(OUT / "data" / "grains.csv")
    g = g[g["6c_matched"] & ~g["6c_face_merged"].fillna(False).astype(bool)]
    with ProcessPoolExecutor(workers) as ex:
        allg = pd.DataFrame([r for x in ex.map(outward_all, sorted(g.crop_id.unique())) for r in x])
    allg.to_csv(DOUT / "bleed_all_grains.csv", index=False)
    # membrane exists only in crops that touch the specimen boundary (manifest flag, GT-free); the inter-grain ranking uses the
    # 26 interior crops, the boundary crops are summarised separately (membrane leaks)
    inter = {c["crop_id"] for c in test_crops() if not c["touches_specimen_boundary"]}
    allg["interior_crop"] = allg.crop_id.isin(inter)
    allg.to_csv(DOUT / "bleed_all_grains.csv", index=False)
    top = allg[allg.interior_crop].sort_values("sd_max", ascending=False).head(20).reset_index(drop=True)
    top = top.merge(g[["crop_id", "gt_label", "cz", "cy", "cx", "6c_iou", "r_g"]], on=["crop_id", "gt_label"])
    by = {c["crop_id"]: c for c in test_crops()}
    recs, prof = [], {}
    for i, r in top.iterrows():
        cid = r.crop_id
        img = norm_img(cid)
        gray = tifffile.imread(by[cid]["gray_crop_path"]).astype(np.float32)
        lo, hi = np.percentile(gray[::4, ::4, ::4], [1, 99])
        gt = load(by[cid]["gt_path"])
        pred = load(V2 / cid / "labels_all.tif")
        mask = tifffile.imread(V2 / cid / "mask.tif") > 0
        thr = run_json(cid)["otsu_threshold"]
        c = np.array([r.cz, r.cy, r.cx])
        b = np.array([r.bz, r.by, r.bx], float)
        L = np.linalg.norm(b - c)
        u = (b - c) / L
        t = np.arange(0, L + 6, 0.25)
        pts = c[:, None] + u[:, None] * t[None]
        inside = np.all((pts >= 0) & (pts <= 199), axis=0)
        t, pts = t[inside], pts[:, inside]
        near = np.clip(np.round(pts).astype(int), 0, 199)
        I = ndi.map_coordinates(img, pts, order=1)
        G = ndi.map_coordinates((gray - lo) / (hi - lo), pts, order=1)
        gl, pl, ml = gt[tuple(near)], pred[tuple(near)], mask[tuple(near)]
        own = gl == r.gt_label
        t_gt = t[np.argmin(own)] if not own.all() else t[-1]  # first sample leaving the GT grain
        t_pred = t[np.argmin(pl == r.pred)] if not (pl == r.pred).all() else t[-1]
        t_mask = t[np.argmin(ml)] if not ml.all() else np.nan
        seg = (t >= t_gt) & (t <= L)  # between GT edge and the bleeding point: voxels the prediction owns outside its GT grain
        gseg, iseg = gl[seg], I[seg]
        gap = gseg == 0
        # voxel-level check: the outward part of the instance around the bleeding point (pred outside GT grain, within 3 vox)
        sl = tuple(slice(max(0, int(v) - 4), int(v) + 5) for v in b)
        vox = (pred[sl] == r.pred) & (gt[sl] != r.gt_label)
        vg = gt[sl][vox]
        vi = img[sl][vox]
        v_gap = vg == 0
        seg_min = float(iseg.min()) if len(iseg) else np.nan
        # requested classes, from the profile between the GT edge and the bleeding point
        cls = ("gap below Otsu (dark gap bridged by the mask: prep)" if seg_min <= thr
               else "gap above Otsu (no dark gap: watershed/selector cut)")
        if v_gap.any():
            vcls = "gap below Otsu" if (vi[v_gap] <= thr).mean() >= 0.5 else "gap above Otsu"
        else:
            vcls = "no gap (into neighbour GT grain)"
        others = [int(x) for x in np.unique(gseg) if x not in (0, r.gt_label)]
        recs.append({**r.to_dict(), "L": L, "t_gt_edge": t_gt, "t_pred_edge": t_pred, "t_mask_edge": t_mask, "otsu": thr,
                     "line_gap_samples": int(gap.sum()), "line_gap_min_intensity": float(iseg[gap].min()) if gap.any() else np.nan,
                     "line_neighbour_labels": " ".join(map(str, others)), "class_line": cls,
                     "line_samples_below_otsu_before_point": int((iseg <= thr).sum()), "line_min_segment": seg_min,
                     "class_point": r["class"],
                     "vox_outward": int(vox.sum()), "vox_gap_fraction": float(v_gap.mean()) if vox.any() else np.nan,
                     "vox_gap_below_otsu": float((vi[v_gap] <= thr).mean()) if v_gap.any() else np.nan,
                     "vox_gap_in_mask": 1.0, "class_voxel": vcls})
        prof[i] = (t, I, G, gl, pl, ml, own)
    rec = pd.DataFrame(recs)
    rec.to_csv(DOUT / "bleed_top20.csv", index=False)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(5, 4, figsize=(16, 16))
    for i, ax in zip(range(len(rec)), axs.ravel()):
        r = rec.iloc[i]
        t, I, G, gl, pl, ml, own = prof[i]
        ax.plot(t, I, color="k", lw=1.2, label="normalised openrec (mask input)")
        ax.plot(t, G, color="0.6", lw=0.8, label="raw grey (p1-p99)")
        ax.axhline(r.otsu, color="#cc3311", ls="--", lw=0.9, label=f"Otsu {r.otsu:.3f}")
        ax.axvline(r.t_gt_edge, color="#ddaa00", lw=1.2, label="GT edge")
        ax.axvline(r.L, color="#cc3311", lw=1.2, label="bleeding point (6c-v2 surface)")
        if np.isfinite(r.t_mask_edge):
            ax.axvline(r.t_mask_edge, color="#0077bb", lw=1.2, ls=":", label="mask edge")
        y = np.full_like(t, -0.06)
        ax.scatter(t[gl == 0], y[gl == 0], s=4, c="#0077bb", marker="s")
        ax.scatter(t[(gl > 0) & ~own], y[(gl > 0) & ~own], s=4, c="#aa3377", marker="s")
        ax.set_ylim(-0.1, 1.05)
        ax.set_title(f"{r.crop_id} GT {r.gt_label}: max d {r.sd_max:.1f} vox, IoU {r['6c_iou']:.2f}, at point: {r.class_point}\n[{r.class_line.split(' (')[0]}] "
                     f"outward voxels: {r.out_bg_below} gap<=Otsu, {r.out_bg_above} gap>Otsu, {r.out_neighbour} neighbour", fontsize=7)
        ax.tick_params(labelsize=7)
        if i == 0:
            ax.legend(fontsize=6, loc="upper right")
    fig.text(0.5, 0.005, "x: distance from the GT centroid along the line through the bleeding point [vox]. Bottom strip: GT along the line "
             "(blue = GT background / gap, purple = other GT grain).", ha="center", fontsize=9)
    fig.tight_layout(rect=(0, 0.012, 1, 1))
    save(fig, DOUT / "bleed_profiles.png", dpi=85)
    # slices at the bleeding point
    slices_fig(rec, DOUT / "bleed_slices.png", "26 interior crops, 20 largest outward deviations: z slice through the bleeding point (+); "
               "GT grain yellow, 6c-v2 instance red, mask edge blue; normalised openrec", lambda r: f"{r.class_line.split(' (')[0]}; point: {r.class_point}")
    mem = allg[~allg.interior_crop].sort_values("sd_max_all", ascending=False).head(20).reset_index(drop=True)
    mem[["bz", "by", "bx"]] = mem[["mz", "my", "mx"]].to_numpy()
    mem = mem.merge(g[["crop_id", "gt_label", "6c_iou"]], on=["crop_id", "gt_label"])
    mem.to_csv(DOUT / "bleed_top20_boundary_crops.csv", index=False)
    slices_fig(mem, DOUT / "bleed_slices_boundary_crops.png", "26 boundary crops, 20 largest outward deviations (any voxel): z slice through "
               "the farthest surface voxel (+); GT grain yellow, 6c-v2 instance red, mask edge blue", lambda r: f"membrane voxels {r.membrane_voxels}")
    print(rec[["crop_id", "gt_label", "sd_max", "sd_max_all", "membrane_voxels", "6c_iou", "L", "t_gt_edge", "t_mask_edge", "gt_at_point", "img_at_point",
               "out_vox", "out_bg_below", "out_bg_above", "out_neighbour", "otsu", "line_min_segment", "class_point", "class_line"]].round(3).to_string())
    print(pd.crosstab(rec.class_point, rec.class_line))
    print("top 20:", rec.class_line.value_counts().to_dict())
    bleed_summary()
    return 0


def slices_fig(rec, path, title, sub):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from compare_6c_cellpose import edges2d, window
    by = {c["crop_id"]: c for c in test_crops()}
    fig, axs = plt.subplots(4, 5, figsize=(15, 12.5))
    for i, ax in zip(range(len(rec)), axs.ravel()):
        r = rec.iloc[i]
        cid = r.crop_id
        img = norm_img(cid)
        gt = load(by[cid]["gt_path"])
        pred = load(V2 / cid / "labels_all.tif")
        mask = (tifffile.imread(V2 / cid / "mask.tif") > 0).astype(np.int64)
        ctr = (r.bz, r.by, r.bx)
        ax.imshow(window(img, ctr, 0, fill=0.0), cmap="gray", vmin=0, vmax=1, interpolation="nearest")
        rgba = np.zeros((80, 80, 4))
        rgba[edges2d(window(mask, ctr, 0))] = (0.3, 0.6, 1, 0.9)
        rgba[edges2d((window(gt, ctr, 0) == r.gt_label).astype(int))] = (1, 0.85, 0, 1)
        rgba[edges2d((window(pred, ctr, 0) == r.pred).astype(int))] = (1, 0.15, 0.15, 1)
        ax.imshow(rgba, interpolation="nearest")
        ax.plot([40], [40], "c+", ms=10)
        ax.set_xlim(15, 65), ax.set_ylim(65, 15)
        ax.set_xticks([]), ax.set_yticks([])
        ax.set_title(f"{cid} {r.gt_label} z={int(r.bz)} d={max(r.sd_max, r.get('sd_max_all', r.sd_max)):.1f}\n{sub(r)}", fontsize=7)
    fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    save(fig, path, dpi=95)


def bleed_summary() -> None:
    al = pd.read_csv(DOUT / "bleed_all_grains.csv")
    print("grains analysed", len(al), "| touching membrane", int((al.membrane_voxels > 0).sum()),
          "| sd_max_all > 8:", int((al.sd_max_all > 8).sum()), "of which membrane-driven (sd_max <= 8):", int(((al.sd_max_all > 8) & (al.sd_max <= 8)).sum()))
    for k, sa in al.groupby("interior_crop"):
        print("interior" if k else "boundary", len(sa), {f">={lo}": int((sa.sd_max_all >= lo).sum()) for lo in (3, 5, 6, 8)},
              "max", round(sa.sd_max_all.max(), 1), "p99", round(sa.sd_max_all.quantile(0.99), 2))
    for lo in (3, 4, 5):
        sub = al[al.interior_crop & (al.sd_max >= lo)]
        print(f"non-membrane bleeding >= {lo} vox: {len(sub)} grains:", sub["class"].value_counts().to_dict())
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["otsu", "rerun", "rerun-orig", "bleed"])
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--controls", nargs="*", default=[])
    a = ap.parse_args(argv)
    DOUT.mkdir(parents=True, exist_ok=True)
    return {"otsu": lambda: step_otsu(a.workers), "rerun": lambda: step_rerun(a.controls),
            "rerun-orig": lambda: step_rerun_orig(a.controls), "bleed": lambda: step_bleed(a.workers)}[a.step]()


if __name__ == "__main__":
    raise SystemExit(main())
