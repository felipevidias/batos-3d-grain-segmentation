#!/usr/bin/env python3
r"""Two checks on 6c-v3 (batos-6c-v3), analysis only. Outputs in results/edt_shapes/lite/checks/.

  fp       the one test FP that 6c-v2 does not have (EORGP01_01_test08, lite pred 158): gallery-style figure (rows z / y / x planes
           through its centroid, columns GT / 6c-v2 / 6c-v3, 80^3 window, as compare_6c_cellpose.gallery), plus the facts used to
           classify it: overlap with GT, face contact, grey level vs the lite threshold, and what the full-volume GT holds on the
           other side of the crop face.
  contacts GT contacts (valid pairs, GT 6-adjacency; as evaluate_phase6c.contact_counts) recovered by 6c-v2 but not by 6c-v3 on
           the 52 test crops. For each: the minimum Euclidean distance between the voxel centres of the two 6c-v3 instances
           matched to the pair (1 = 6-adjacent), the grey level at the GT contact (mean over the voxels of both GT grains on
           6-adjacent faces, in the lite u1 scale) relative to the lite Otsu t1, and the same for all recovered contacts. Then
           the contact metric with a 1-voxel tolerance (two instances also count as touching when an axis-aligned pair of
           their voxels is 2 apart with one background voxel between them, 'tol1'), and two alternatives: 26-adjacency ('adj26',
           centre distance <= sqrt 3) and a 1-voxel 6-dilation ('dil1', L1 distance <= 2); recall and precision, against 6c-v2.
Matching (prediction <-> GT) is the no-marker IoU-0.50 matching cached by scripts/run_6c_lite.py grains.
Batos env: python -I scripts\check_6cv3.py fp | contacts --workers 3
"""
from __future__ import annotations

import argparse
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.ndimage as ndi
import tifffile

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "scripts"), str(REPO / "src")]
import run_6c_lite as L  # noqa: E402

OUT = REPO / "results" / "edt_shapes" / "lite" / "checks"
FP_CROP, FP_PRED = "EORGP01_01_test08", 158


def crop_by_id() -> dict:
    return {c["crop_id"]: c for c in L.all_crops()}


def lite_scale(cid: str, gray: np.ndarray) -> tuple[np.ndarray, int]:
    from batos_v3.scale import robust_u8
    core = tifffile.imread(L.LITE / "masks" / cid / "specimen_core.tif") > 0
    t1 = json.loads((L.LITE / "masks" / cid / "prep_lite.json").read_text(encoding="utf-8"))["otsu_u8_core"]
    return robust_u8(gray, gray[core]), int(t1)


def step_fp() -> int:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import compare_6c_cellpose as C
    from batos_v2.evaluate_v2 import reference_protocol
    c = crop_by_id()[FP_CROP]
    gt = tifffile.imread(c["gt"]).astype(np.int64)
    gray = tifffile.imread(c["gray"]).astype(np.float32)
    preds = {"v2": tifffile.imread(L.V2 / FP_CROP / "labels_all.tif").astype(np.int64),
             "lite": tifffile.imread(L.LITE / L.VARIANT / FP_CROP / "labels_all.tif").astype(np.int64)}
    m = preds["lite"] == FP_PRED
    if not m.any():
        raise SystemExit(f"pred {FP_PRED} not in lite labels of {FP_CROP}")
    prot = reference_protocol(gt)
    u1, t1 = lite_scale(FP_CROP, gray)
    zz, yy, xx = np.nonzero(m)
    ctr = tuple(float(v) for v in ndi.center_of_mass(m))
    gu, gn = np.unique(gt[m], return_counts=True)
    v2u, v2n = np.unique(preds["v2"][m], return_counts=True)
    # what the full-volume GT and greyscale hold across the crop face nearest to the FP
    man = pd.read_csv(REPO / "data/metadata/crops_manifest_test.csv").set_index("crop_id").loc[FP_CROP]
    faces = {"z0": zz.min(), "z199": 199 - zz.max(), "y0": yy.min(), "y199": 199 - yy.max(), "x0": xx.min(), "x199": 199 - xx.max()}
    face = min(faces, key=faces.get)
    info = {"crop_id": FP_CROP, "pred": FP_PRED, "voxels": int(m.sum()), "centroid_zyx": [round(v, 1) for v in ctr],
            "bbox_zyx": [[int(zz.min()), int(zz.max())], [int(yy.min()), int(yy.max())], [int(xx.min()), int(xx.max())]],
            "nearest_face": face, "distance_to_face": int(faces[face]), "voxels_on_face_layer": None,
            "gt_overlap": {int(k): int(n) for k, n in zip(gu, gn)},
            "gt_valid_overlap": {int(k): int(n) for k, n in zip(gu, gn) if k in set(prot["valid_ids"].tolist())},
            "v2_labels_on_it": {int(k): int(n) for k, n in zip(v2u, v2n)},
            "u1_median": float(np.median(u1[m])), "u1_p10": float(np.percentile(u1[m], 10)), "lite_otsu_u1": t1,
            "u1_grain_median": float(np.median(u1[gt > 0])), "u1_pore_median": float(np.median(u1[gt == 0]))}
    ax_i, side = {"z": 0, "y": 1, "x": 2}[face[0]], face[1:]
    info["voxels_on_face_layer"] = int(np.take(m, 0 if side == "0" else -1, axis=ax_i).sum())
    if face == "z0" and int(man.z) >= 3:
        full = man.labels_source
        # read the 3 slices of the full GT just below the crop (pages = z)
        below = tifffile.imread(full, key=range(int(man.z) - 3, int(man.z)))[:, int(man.y):int(man.y) + 200, int(man.x):int(man.x) + 200]
        foot = np.take(m, 0, axis=0) if info["voxels_on_face_layer"] else m[zz.min()]
        bu, bn = np.unique(below[:, foot], return_counts=True)
        info["full_gt_below_face_under_fp"] = {int(k): int(n) for k, n in zip(bu, bn)}
    hl = {"gt": [int(k) for k in gu if k][:3], "v2": [int(k) for k in v2u if k][:3], "lite": [FP_PRED]}
    lo, hi = np.percentile(gray[::4, ::4, ::4], [1, 99.5])
    fig, axs = plt.subplots(3, 3, figsize=(7.2, 7.9))
    for r, (a, name) in enumerate(((0, "z"), (1, "y"), (2, "x"))):
        g2 = C.window(gray, ctr, a, fill=lo)
        for k, (key, lab, title) in enumerate((("gt", gt, "GT"), ("v2", preds["v2"], "6c-v2"), ("lite", preds["lite"], "6c-v3"))):
            ax = axs[r, k]
            C.overlay(ax, g2, C.window(lab, ctr, a), hl[key], lo, hi, C.RED if key == "lite" else None)
            if r == 0:
                ax.set_title(title, fontsize=10)
            if k == 0:
                ax.set_ylabel(f"{name} = {int(round(ctr[a]))}", fontsize=9)
    fig.suptitle(f"{FP_CROP}  6c-v3 FP pred {FP_PRED} ({info['voxels']} vox)\nGT overlap {info['gt_overlap']}; nearest face {face} "
                 f"at {info['distance_to_face']} vox\ngrey (u1) median {info['u1_median']:.0f} vs lite Otsu {t1} (grain {info['u1_grain_median']:.0f}, "
                 f"pore {info['u1_pore_median']:.0f})", fontsize=8)
    fig.text(0.5, 0.005, "red: the FP instance; other colours: instances / GT grains overlapping it; faint blue: all other instances. 80^3 window.",
             ha="center", fontsize=6.5)
    fig.tight_layout(rect=(0, 0.015, 1, 0.92))
    OUT.mkdir(parents=True, exist_ok=True)
    C.save(fig, OUT / f"fp_{FP_CROP}_{FP_PRED}.png", dpi=100)
    (OUT / f"fp_{FP_CROP}_{FP_PRED}.json").write_text(json.dumps(info, indent=1), encoding="utf-8")
    print(json.dumps(info, indent=1))
    return 0


# --------------------------------------------------------------------------- contacts
def pairs_gap1(lab: np.ndarray) -> set[tuple[int, int]]:
    """Pairs of labels with an axis-aligned voxel pair 2 apart and background between them (6-adjacency through one voxel)."""
    out = []
    for ax in range(3):
        a = np.moveaxis(lab, ax, 0)
        u, mid, v = a[:-2], a[1:-1], a[2:]
        m = (u > 0) & (v > 0) & (u != v) & (mid == 0)
        if m.any():
            out.append(np.unique(np.stack([np.minimum(u[m], v[m]), np.maximum(u[m], v[m])], 1), axis=0))
    return set(map(tuple, np.unique(np.concatenate(out), axis=0).tolist())) if out else set()


def pairs_offsets(lab: np.ndarray, offs) -> set[tuple[int, int]]:
    """Pairs of distinct labels with voxels x, x + o for an offset o (no condition on the voxels between)."""
    out = []
    n = lab.shape
    for o in offs:
        a = lab[tuple(slice(max(0, -k), n[i] - max(0, k)) for i, k in enumerate(o))]
        b = lab[tuple(slice(max(0, k), n[i] - max(0, -k)) for i, k in enumerate(o))]
        m = (a > 0) & (b > 0) & (a != b)
        if m.any():
            out.append(np.unique(np.stack([np.minimum(a[m], b[m]), np.maximum(a[m], b[m])], 1), axis=0))
    return set(map(tuple, np.unique(np.concatenate(out), axis=0).tolist())) if out else set()


def half_offsets(keep) -> list[tuple[int, int, int]]:
    r = range(-2, 3)
    offs = [(i, j, k) for i in r for j in r for k in r if (i, j, k) > (0, 0, 0) and keep(i, j, k)]
    return offs


ADJ26 = half_offsets(lambda i, j, k: max(abs(i), abs(j), abs(k)) == 1)          # min centre distance <= sqrt 3
DIL1 = half_offsets(lambda i, j, k: abs(i) + abs(j) + abs(k) <= 2)              # 6-dilation by 1 voxel touches: L1 <= 2


def contact_faces(gt: np.ndarray, a: int, b: int) -> np.ndarray:
    """Boolean mask: voxels of GT a or b on a 6-adjacent a|b face."""
    m = np.zeros(gt.shape, dtype=bool)
    for ax in range(3):
        g = np.moveaxis(gt, ax, 0)
        mm = np.moveaxis(m, ax, 0)
        u, v = g[:-1], g[1:]
        f = ((u == a) & (v == b)) | ((u == b) & (v == a))
        mm[:-1] |= f
        mm[1:] |= f
    return m


def min_dist(lab: np.ndarray, p: int, q: int) -> float:
    sl = ndi.find_objects(lab)
    s = tuple(slice(max(0, min(x.start, y.start) - 2), max(x.stop, y.stop) + 2) for x, y in zip(sl[p - 1], sl[q - 1]))
    sub = lab[s]
    d = ndi.distance_transform_edt(sub != p)
    return float(d[sub == q].min())


def contacts_one(c: dict) -> dict:
    from shape_contacts_cellpose_v3 import adjacency, valid_labels
    cid = c["crop_id"]
    gt = tifffile.imread(c["gt"]).astype(np.int64)
    gray = tifffile.imread(c["gray"]).astype(np.float32)
    u1, t1 = lite_scale(cid, gray)
    valid = valid_labels(gt)
    ref = {p for p in adjacency(gt) if p[0] in valid and p[1] in valid}
    gr = json.loads((L.LITE / "grains" / f"{cid}.json").read_text(encoding="utf-8"))["methods"]
    res = {"crop_id": cid, "n_ref": len(ref)}
    rec_sets, labs = {}, {}
    for m in ("v2", "lite"):
        lab = tifffile.imread(L.METHODS[m][0] / cid / L.METHODS[m][1]).astype(np.int64)
        labs[m] = lab
        p2g = {g["pred"]: g["gt"] for g in gr[m]["grains"]}
        g2p = {g: p for p, g in p2g.items()}
        strict = adjacency(lab)
        tol = strict | pairs_gap1(lab)
        a26, dil = pairs_offsets(lab, ADJ26), pairs_offsets(lab, DIL1)
        for name, adj in (("strict", strict), ("tol1", tol), ("adj26", a26), ("dil1", dil)):
            rec = {(a, b) for a, b in ref if a in g2p and b in g2p and (min(g2p[a], g2p[b]), max(g2p[a], g2p[b])) in adj}
            cand = [(p2g[a], p2g[b]) for a, b in adj if a in p2g and b in p2g]
            res[f"{m}_{name}_tp_rec"] = len(rec)
            res[f"{m}_{name}_n_cand"] = len(cand)
            res[f"{m}_{name}_tp_prec"] = sum(1 for a, b in cand if (min(a, b), max(a, b)) in ref)
            rec_sets[(m, name)] = rec
        res[f"{m}_g2p"] = g2p
    lost = sorted(rec_sets[("v2", "strict")] - rec_sets[("lite", "strict")])
    gained = sorted(rec_sets[("lite", "strict")] - rec_sets[("v2", "strict")])
    g2p = res.pop("lite_g2p")
    res.pop("v2_g2p")
    rows = []
    gsl = ndi.find_objects(gt)

    def contact_row(a, b, kind):
        s = tuple(slice(min(x.start, y.start), max(x.stop, y.stop)) for x, y in zip(gsl[a - 1], gsl[b - 1]))
        f = contact_faces(gt[s], a, b)
        r = {"crop_id": cid, "gt_a": a, "gt_b": b, "kind": kind, "contact_voxels": int(f.sum()),
             "grey_u1_contact": float(u1[s][f].mean()), "grey_u1_contact_min": float(u1[s][f].min()), "otsu_u1": t1}
        pa, pb = g2p.get(a), g2p.get(b)
        r["lite_matched_both"] = pa is not None and pb is not None
        r["lite_min_dist"] = min_dist(labs["lite"], pa, pb) if r["lite_matched_both"] else np.nan
        for n in ("tol1", "adj26", "dil1"):
            r[f"lite_{n}_recovered"] = (a, b) in rec_sets[("lite", n)]
        return r

    rows += [contact_row(a, b, "lost (v2 yes, v3 no)") for a, b in lost]
    rows += [contact_row(a, b, "gained (v3 yes, v2 no)") for a, b in gained]
    # reference: a sample of contacts recovered by both (grey at contact), at most 40 per crop
    both = sorted(rec_sets[("v2", "strict")] & rec_sets[("lite", "strict")])
    rng = np.random.default_rng(0)
    for i in rng.choice(len(both), size=min(40, len(both)), replace=False) if both else []:
        rows.append(contact_row(*both[i], "kept (both)"))
    res["rows"] = rows
    return res


def step_contacts(workers: int) -> int:
    cs = [c for c in L.all_crops() if c["set"] == "test"]
    with ProcessPoolExecutor(workers) as ex:
        res = list(ex.map(contacts_one, cs))
    rows = pd.DataFrame([r for x in res for r in x.pop("rows")])
    per = pd.DataFrame(res)
    OUT.mkdir(parents=True, exist_ok=True)
    rows.to_csv(OUT / "contacts_lost_gained.csv", index=False)
    per.to_csv(OUT / "contacts_per_crop.csv", index=False)
    tot = per.drop(columns="crop_id").sum()
    pr = lambda m, n: (tot[f"{m}_{n}_tp_prec"] / tot[f"{m}_{n}_n_cand"], tot[f"{m}_{n}_tp_rec"] / tot["n_ref"])  # noqa: E731
    pd.set_option("display.width", 220)
    print("GT contacts (valid pairs):", int(tot.n_ref))
    for m in ("v2", "lite"):
        for n in ("strict", "tol1", "adj26", "dil1"):
            p, r = pr(m, n)
            print(f"{m:5s} {n:6s}: P {p:.4f}  R {r:.4f}  (rec {int(tot[f'{m}_{n}_tp_rec'])}, cand {int(tot[f'{m}_{n}_n_cand'])}, "
                  f"false {int(tot[f'{m}_{n}_n_cand'] - tot[f'{m}_{n}_tp_prec'])})")
    rows["grey_rel_otsu"] = rows.grey_u1_contact / rows.otsu_u1
    for k, x in rows.groupby("kind"):
        print(f"\n{k}: n = {len(x)}")
        if "lost" in k or "gained" in k:
            print("  lite min centre distance:", x.lite_min_dist.round(2).value_counts().sort_index().to_dict())
            print("  recovered: gap-1", int(x.lite_tol1_recovered.sum()), "| 26-adj", int(x.lite_adj26_recovered.sum()),
                  "| dilation-1", int(x.lite_dil1_recovered.sum()), "of", len(x))
        print("  grey at contact / Otsu: quartiles", x.grey_rel_otsu.quantile([0, 0.25, 0.5, 0.75, 1]).round(3).tolist(),
              "| below Otsu:", int((x.grey_u1_contact <= x.otsu_u1).sum()))
        print("  contact voxels: median", x.contact_voxels.median())
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cmd", choices=["fp", "contacts"])
    ap.add_argument("--workers", type=int, default=3)
    a = ap.parse_args(argv)
    return step_fp() if a.cmd == "fp" else step_contacts(a.workers)


if __name__ == "__main__":
    raise SystemExit(main())
