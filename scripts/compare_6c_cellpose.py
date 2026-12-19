r"""Grain-level comparison 6c-v2 vs Cellpose-SAM (cpsam_v2) vs GT on the 52 test crops. Analysis only: no method changes.

Inputs (read-only):
  6c-v2    C:\BA_TOS_DATA\runs\edt_shapes\fixes\a0.1_b8_s0.93_m0.1vg\<crop>\labels_all.tif   (tag batos-6c-v2)
  Cellpose C:\BA_TOS_DATA\runs\cellpose\cpsam_v2\<crop>\labels.tif
  GT/gray  data/metadata/crops_test.json (dev crop EFRGP01_01_crop03 for the 3D render: crops_sibgrapi.json)
  r_g      C:\BA_TOS_DATA\runs\edt_shapes\prep_test\<crop>\prep.json (r_granulo, GT-free)
Matching = batos_v2.evaluate_v2 no-marker protocol (fraction rule 0.50, maximum-cardinality matching at IoU 0.50, IoU on the
domain ~ignore_mask), using the evaluator's own functions. The pooled TP/FP/FN must equal the reported 6c-v2 8611/6/3 and
cpsam_v2 8613/32/1, else the script stops.

  python -I scripts\compare_6c_cellpose.py extract --workers 6     # per-crop cache + data/*.csv
  python -I scripts\compare_6c_cellpose.py figures                  # PNGs, summary.json
Output: results/compare_6c_cellpose/ (REPORT.md written by hand from summary.json and the figures).
"""

from __future__ import annotations

import argparse
import io
import textwrap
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
from batos_v2.evaluate_v2 import _iou_edges, _max_card_matching, classify_predictions, reference_protocol  # noqa: E402

RUNS = Path(r"C:\BA_TOS_DATA\runs")
V2 = RUNS / "edt_shapes" / "fixes" / "a0.1_b8_s0.93_m0.1vg"
CP = RUNS / "cellpose" / "cpsam_v2"
PREP = RUNS / "edt_shapes" / "prep_test"
CACHE = RUNS / "compare_6c_cellpose" / "cache"
OUT = REPO / "results" / "compare_6c_cellpose"
METHODS = {"6c": ("6c-v2", V2, "labels_all.tif"), "cp": ("Cellpose-SAM", CP, "labels.tif")}
EXPECTED = {"6c": (8611, 6, 3), "cp": (8613, 32, 1)}
SIX = ndi.generate_binary_structure(3, 1)
WIN = 80


def test_crops() -> list[dict]:
    return json.loads((REPO / "data/metadata/crops_test.json").read_text(encoding="utf-8"))["crops"]


def r_granulo(cid: str) -> float:
    return float(json.loads((PREP / cid / "prep.json").read_text(encoding="utf-8"))["r_granulo"])


def load(path) -> np.ndarray:
    return tifffile.imread(path).astype(np.int64)


def pred_path(m: str, cid: str) -> Path:
    p = METHODS[m][1] / cid / METHODS[m][2]
    if not p.exists():
        raise SystemExit(f"missing prediction {p}")
    return p


# --------------------------------------------------------------------------- extraction
def match(pred: np.ndarray, prot: dict):
    """The evaluator's no-marker protocol. Returns eval labels, edges and the IoU-0.50 matching."""
    table = classify_predictions(pred, prot, None, "fraction", 0.50)
    ev = np.sort(table.loc[~table["ignored"], "prediction_label"].to_numpy().astype(np.int64))
    ev = ev[np.isin(ev, np.unique(pred[~prot["ignore_mask"]]))]
    pp, gg, iou, n_pred, n_gt = _iou_edges(pred, prot, ev)
    rp, cg, miou = _max_card_matching(pp, gg, iou, n_pred, n_gt, 0.50)
    return ev, (pp, gg, iou), (ev[rp], prot["valid_ids"][cg], miou), table


def signed_surface(pm: np.ndarray, gm: np.ndarray) -> np.ndarray:
    """Signed distance (voxels) of each surface voxel of pm to the GT surface: + outside GT, 0 if identical surfaces.
    Surface face of a boundary voxel is taken at +0.5 voxel; GT SDF uses the half-voxel convention."""
    sdf = np.where(gm, -(ndi.distance_transform_edt(gm) - 0.5), ndi.distance_transform_edt(~gm) - 0.5)
    surf = pm & ~ndi.binary_erosion(pm, SIX)
    return sdf[surf] + 0.5


def overlaps(a: np.ndarray, la: int, b: np.ndarray, sl) -> dict[int, int]:
    m = a[sl] == la
    u, n = np.unique(b[sl][m], return_counts=True)
    return dict(zip(u.tolist(), n.tolist()))


def box(slc, shape, pad=3):
    return tuple(slice(max(0, s.start - pad), min(n, s.stop + pad)) for s, n in zip(slc, shape))


def classify_fn(g: int, gt, pred, gsl, gsize, gvox, excluded) -> tuple[str, str]:
    ov = {q: n for q, n in overlaps(gt, g, pred, gsl).items() if q > 0}
    pieces = sorted(((n / gvox, q) for q, n in ov.items()), reverse=True)
    if not pieces or pieces[0][0] < 0.2:
        return "true miss", f"best cover {pieces[0][0] if pieces else 0:.2f}"
    big = [q for f, q in pieces if f >= 0.2]
    q = pieces[0][1]
    psl = box(ndi.find_objects((pred == q).astype(np.uint8))[0], pred.shape, 0)
    partners = [h for h, n in overlaps(pred, q, gt, psl).items() if h > 0 and h != g and n >= 0.5 * gsize[h]]
    if len(big) >= 2:
        return "split", f"{len(big)} pieces >= 20 % (cover {', '.join(f'{f:.2f}' for f, _ in pieces[:3])})"
    if partners:
        tag = "with face-cut grain" if any(h in excluded for h in partners) else "with valid grain"
        return "merge", f"pred {q} also covers {len(partners)} GT grain(s) {tag}"
    return "other", f"single pred cover {pieces[0][0]:.2f}"


def classify_fp(p: int, pred, gt, pred_other, gsize, excluded, valid, shape, gray_mean, otsu) -> tuple[str, str, int]:
    psl = box(ndi.find_objects((pred == p).astype(np.uint8))[0], shape, 0)
    ov = overlaps(pred, p, gt, psl)
    tot = sum(ov.values())
    bg = ov.get(0, 0) / tot
    exc = sum(n for h, n in ov.items() if h in excluded) / tot
    cov = sorted(((n, h) for h, n in ov.items() if h > 0), reverse=True)
    dom = cov[0][1] if cov else 0
    covered = [h for h, n in ov.items() if h > 0 and n >= 0.5 * gsize[h]]
    on_face = any(s.start == 0 or s.stop == n for s, n in zip(psl, shape))
    info = f"vox {tot}, bg {bg:.2f}, excluded {exc:.2f}, covers>=50% {len(covered)}, face {on_face}, grey {gray_mean:.0f}/otsu {otsu:.0f}"
    if on_face and (exc >= 0.2 or bg >= 0.5):
        return "face fragment", info, dom
    if len(covered) >= 2:
        return "merge", info, dom
    if dom in valid and ov[dom] < 0.5 * gsize[dom]:
        return "split", info, dom
    if bg >= 0.5:
        return "GT doubtful", info, dom
    return "other", info, dom


def extract_one(c: dict) -> str:
    cid = c["crop_id"]
    f = CACHE / f"{cid}.json"
    if f.exists():
        return cid
    gt = load(c["gt_path"])
    gray = tifffile.imread(c["gray_crop_path"]).astype(np.float32)
    rg = r_granulo(cid)
    prot = reference_protocol(gt)
    valid = set(prot["valid_ids"].tolist())
    excluded = set(prot["excluded_ids"].tolist())
    gsize = np.bincount(gt.ravel())
    gsl = ndi.find_objects(gt)
    com = ndi.center_of_mass(np.ones_like(gt, dtype=np.uint8), gt, prot["valid_ids"]) if valid else []
    from skimage.filters import threshold_otsu
    otsu = float(threshold_otsu(gray[::2, ::2, ::2]))
    shape = gt.shape
    preds = {m: load(pred_path(m, cid)) for m in METHODS}
    rows = {int(g): {"crop_id": cid, "gt_label": int(g), "gt_voxels": int(gsize[g]), "r_g": rg,
                     "cz": z, "cy": y, "cx": x, "face_dist": float(min(min(v, n - 1 - v) for v, n in zip((z, y, x), shape)))}
            for g, (z, y, x) in zip(prot["valid_ids"].tolist(), com)}
    errors, counts, p2g_all = [], {}, {}
    for m, pred in preds.items():
        ev, (pp, gg, iou), (mp, mg, miou), _ = match(pred, prot)
        counts[m] = (len(miou), len(ev) - len(miou), len(prot["valid_ids"]) - len(miou))
        best = pd.DataFrame({"g": prot["valid_ids"][gg], "p": ev[pp], "iou": iou}).sort_values("iou").drop_duplicates("g", keep="last")
        bi = dict(zip(best.g.tolist(), zip(best.p.tolist(), best.iou.tolist())))
        p2g = dict(zip(mp.tolist(), mg.tolist()))
        p2g_all[m] = p2g
        psize = np.bincount(pred.ravel())
        psl = ndi.find_objects(pred)
        for g, r in rows.items():
            q, v = bi.get(g, (0, 0.0))
            r[f"{m}_best_iou"] = float(v)
            r[f"{m}_best_pred"] = int(q)
            r[f"{m}_matched"] = False
        for q, g, v in zip(mp.tolist(), mg.tolist(), miou.tolist()):
            r = rows[g]
            r[f"{m}_matched"] = True
            r[f"{m}_pred"] = q
            r[f"{m}_iou"] = float(v)
            r[f"{m}_pred_voxels"] = int(psize[q])
            r[f"{m}_vol_ratio"] = psize[q] / gsize[g]
            sl = box(tuple(slice(min(a.start, b.start), max(a.stop, b.stop)) for a, b in zip(psl[q - 1], gsl[g - 1])), shape)
            d = signed_surface(pred[sl] == q, gt[sl] == g)
            r[f"{m}_sd_mean"] = float(d.mean())
            r[f"{m}_sd_absmax"] = float(np.abs(d).max())
            r[f"{m}_sd_p95"] = float(np.percentile(np.abs(d), 95))
            # same on the evaluation domain (voxels of excluded = face-cut / small GT grains removed, as the evaluator's IoU)
            pd_ = (pred[sl] == q) & ~prot["ignore_mask"][sl]
            r[f"{m}_vol_ratio_domain"] = pd_.sum() / gsize[g]
            d = signed_surface(pd_, gt[sl] == g)
            r[f"{m}_sd_mean_domain"] = float(d.mean())
            r[f"{m}_sd_absmax_domain"] = float(np.abs(d).max())
            r[f"{m}_face_merged"] = bool(pd_.sum() < 0.98 * psize[q])
        other = preds["cp" if m == "6c" else "6c"]
        for q in sorted(set(ev.tolist()) - set(mp.tolist())):  # FP
            m_ = (pred == q)
            cz, cy, cx = ndi.center_of_mass(m_)
            cls, info, dom = classify_fp(q, pred, gt, other, gsize, excluded, valid, shape, float(gray[m_].mean()), otsu)
            own = overlaps(pred, q, gt, box(psl[q - 1], shape, 0)).get(dom, 0) if dom else 0
            iou_own = own / (psize[q] + gsize[dom] - own) if dom else 0.0
            errors.append({"crop_id": cid, "method": m, "type": "FP", "label": int(q), "voxels": int(psize[q]),
                           "cz": cz, "cy": cy, "cx": cx, "ref_gt": int(dom), "ref_gt_valid": dom in valid,
                           "iou_self": float(iou_own), "class_auto": cls, "auto_info": info})
        for g in sorted(valid - set(mg.tolist())):  # FN
            cls, info = classify_fn(g, gt, pred, gsl[g - 1], gsize, gsize[g], excluded)
            r = rows[g]
            errors.append({"crop_id": cid, "method": m, "type": "FN", "label": int(g), "voxels": int(gsize[g]),
                           "cz": r["cz"], "cy": r["cy"], "cx": r["cx"], "ref_gt": int(g), "ref_gt_valid": True,
                           "iou_self": r[f"{m}_best_iou"], "class_auto": cls, "auto_info": info})
    # IoU of both methods with each error's reference GT grain (full objects; = evaluator IoU when no excluded GT is involved)
    for e in errors:
        e["face_dist"] = float(min(min(v, n - 1 - v) for v, n in zip((e["cz"], e["cy"], e["cx"]), shape)))
        e["r_g"] = rg
        g = e["ref_gt"]
        for m, pred in preds.items():
            if g == 0:
                e[f"iou_{m}"] = np.nan
                continue
            if g in rows:
                e[f"iou_{m}"] = rows[g][f"{m}_best_iou"]
                continue
            sl = gsl[g - 1]
            ov = overlaps(gt, g, pred, sl)
            ov.pop(0, None)
            psize = np.bincount(pred.ravel())
            e[f"iou_{m}"] = max((n / (psize[q] + gsize[g] - n) for q, n in ov.items()), default=0.0)
    # contacts vs GT 6-adjacency of valid grains (as evaluate_phase6c.contact_counts)
    from shape_contacts_cellpose_v3 import adjacency
    ref = {p for p in adjacency(gt) if p[0] in valid and p[1] in valid}
    cont = {"ref": sorted(map(list, ref))}
    for m, pred in preds.items():
        p2g = p2g_all[m]
        padj = adjacency(pred)
        g2p = {g: p for p, g in p2g.items()}
        rec = [list(e) for e in ref if e[0] in g2p and e[1] in g2p and (min(g2p[e[0]], g2p[e[1]]), max(g2p[e[0]], g2p[e[1]])) in padj]
        cand = {(min(p2g[a], p2g[b]), max(p2g[a], p2g[b])) for a, b in padj if a in p2g and b in p2g}
        cont[m] = {"recovered": rec, "false": [list(e) for e in cand if e not in ref], "n_cand": len([1 for a, b in padj if a in p2g and b in p2g]),
                   "tp_prec": sum(1 for a, b in padj if a in p2g and b in p2g and (min(p2g[a], p2g[b]), max(p2g[a], p2g[b])) in ref)}
    CACHE.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps({"crop_id": cid, "counts": counts, "grains": list(rows.values()), "errors": errors,
                             "contacts": cont}, default=lambda x: x.item() if hasattr(x, "item") else str(x)), encoding="utf-8")
    return cid


def extract(workers: int) -> int:
    cs = test_crops()
    if len(cs) != 52:
        raise SystemExit(f"expected 52 test crops, got {len(cs)}")
    with ProcessPoolExecutor(workers) as ex:
        for cid in ex.map(extract_one, cs):
            print("done", cid, flush=True)
    data = [json.loads((CACHE / f"{c['crop_id']}.json").read_text(encoding="utf-8")) for c in cs]
    for m, exp in EXPECTED.items():
        got = tuple(int(sum(d["counts"][m][i] for d in data)) for i in range(3))
        print(m, "pooled TP/FP/FN", got, "expected", exp)
        if got != exp:
            raise SystemExit(f"{m}: pooled TP/FP/FN {got} != reported {exp}; stopping")
    g = pd.DataFrame([r for d in data for r in d["grains"]])
    e = pd.DataFrame([r for d in data for r in d["errors"]])
    e.insert(0, "error_id", "")
    e["error_id"] = e.groupby(["method", "type"]).cumcount().add(1).map("{:02d}".format).radd(e.method + "-" + e.type + "-")
    rows = []
    for d in data:
        c = d["contacts"]
        for m in METHODS:
            n_ref, rec, n_cand, tpp = len(c["ref"]), len(c[m]["recovered"]), c[m]["n_cand"], c[m]["tp_prec"]
            rows.append({"crop_id": d["crop_id"], "method": m, "n_ref": n_ref, "tp_rec": rec, "n_cand": n_cand, "tp_prec": tpp,
                         "precision": tpp / n_cand if n_cand else np.nan, "recall": rec / n_ref if n_ref else np.nan})
    OUT.joinpath("data").mkdir(parents=True, exist_ok=True)
    g.to_csv(OUT / "data" / "grains.csv", index=False)
    e.to_csv(OUT / "data" / "errors.csv", index=False)
    pd.DataFrame(rows).to_csv(OUT / "data" / "contacts_per_crop.csv", index=False)
    print(f"wrote {len(g)} grains, {len(e)} errors")
    return 0


# --------------------------------------------------------------------------- figures
def save(fig, path: Path, dpi=110, limit=1_000_000):
    import matplotlib.pyplot as plt
    from PIL import Image
    path.parent.mkdir(parents=True, exist_ok=True)
    buf = io.BytesIO()
    fig.savefig(buf, dpi=dpi, format="png")
    plt.close(fig)
    data = buf.getvalue()
    if len(data) > limit:  # palette-quantise, then shrink if still too large
        im = Image.open(io.BytesIO(data)).convert("RGB")
        while True:
            b = io.BytesIO()
            im.quantize(256, method=Image.Quantize.MEDIANCUT).save(b, "PNG", optimize=True)
            data = b.getvalue()
            if len(data) <= limit:
                break
            im = im.resize((int(im.width * 0.85), int(im.height * 0.85)), Image.LANCZOS)
    path.write_bytes(data)
    return len(data)


def window(vol: np.ndarray, c, axis: int, fill=0):
    """80x80 slice through centre c, normal to axis, centred (padded with fill at crop edges)."""
    i = int(round(c[axis]))
    sl = np.take(vol, i, axis=axis)
    cc = [int(round(v)) for k, v in enumerate(c) if k != axis]
    out = np.full((WIN, WIN), fill, dtype=vol.dtype)
    h = WIN // 2
    a0, a1 = cc[0] - h, cc[0] + h
    b0, b1 = cc[1] - h, cc[1] + h
    sa, sb = slice(max(a0, 0), min(a1, sl.shape[0])), slice(max(b0, 0), min(b1, sl.shape[1]))
    out[sa.start - a0:sa.stop - a0, sb.start - b0:sb.stop - b0] = sl[sa, sb]
    return out


def edges2d(lab: np.ndarray) -> np.ndarray:
    e = np.zeros(lab.shape, bool)
    e[:-1] |= lab[:-1] != lab[1:]
    e[1:] |= lab[:-1] != lab[1:]
    e[:, :-1] |= lab[:, :-1] != lab[:, 1:]
    e[:, 1:] |= lab[:, :-1] != lab[:, 1:]
    return e & (lab > 0)


YELLOW, RED = (1.0, 0.85, 0.0), (1.0, 0.15, 0.15)
HL = [(0.2, 1.0, 0.3), (1.0, 0.4, 1.0), (1.0, 0.6, 0.2), (0.3, 0.85, 1.0), (0.7, 0.5, 1.0)]  # other involved instances


def overlay(ax, g2, lab, highlight: list[int], lo, hi, first=None, faded=(0.55, 0.75, 1.0)):
    """first: colour of highlight[0] (GT reference grain yellow, FP red); the rest take HL colours."""
    ax.imshow(g2, cmap="gray", vmin=lo, vmax=hi, interpolation="nearest")
    rgba = make_rgba(lab, highlight, first, faded)
    ax.imshow(rgba, interpolation="nearest")
    ax.set_xticks([]), ax.set_yticks([])
    return rgba


def make_rgba(lab, highlight, first=None, faded=(0.55, 0.75, 1.0), thick=False):
    rgba = np.zeros(lab.shape + (4,))
    e = edges2d(lab)
    rgba[e] = (*faded, 0.45)
    for k, l in enumerate(highlight):
        m = lab == l
        if not m.any():
            continue
        b = edges2d(np.where(m, 1, 0))
        if thick:
            b = ndi.binary_dilation(b)
        rgba[b] = (*(first if (k == 0 and first is not None) else HL[(k - (first is not None)) % len(HL)]), 1.0)
    return rgba


def involved(e: dict, gt, preds) -> dict[str, list[int]]:
    """Labels to highlight per panel: the reference GT grain(s) and every prediction covering >= 10 % of it (or the FP)."""
    ref = []
    if e["ref_gt"]:
        ref.append(int(e["ref_gt"]))
    hl = {}
    for m, pred in preds.items():
        labs = []
        if e["type"] == "FP" and e["method"] == m:
            labs.append(int(e["label"]))
        for g in ref:
            mg = gt == g
            u, n = np.unique(pred[mg], return_counts=True)
            labs += [int(q) for q, k in sorted(zip(u, n), key=lambda t: -t[1]) if q > 0 and k >= 0.1 * mg.sum() and q not in labs]
        hl[m] = labs[:6]
    if e["type"] == "FP":  # GT grains the FP covers
        p = preds[e["method"]] == e["label"]
        u, n = np.unique(gt[p], return_counts=True)
        ref += [int(g) for g, k in sorted(zip(u, n), key=lambda t: -t[1]) if g > 0 and g not in ref and k >= 0.1 * p.sum()]
    hl["gt"] = ref[:6]
    return hl


def gallery(errs: pd.DataFrame) -> dict[str, int]:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    sizes = {}
    global SHEET
    SHEET = {}
    by = {c["crop_id"]: c for c in test_crops()}
    for cid, sub in errs.groupby("crop_id"):
        c = by[cid]
        gt = load(c["gt_path"])
        gray = tifffile.imread(c["gray_crop_path"]).astype(np.float32)
        lo, hi = np.percentile(gray[::4, ::4, ::4], [1, 99.5])
        preds = {m: load(pred_path(m, cid)) for m in METHODS}
        excluded = set(reference_protocol(gt)["excluded_ids"].tolist())
        for _, e in sub.iterrows():
            hl = involved(e, gt, preds)
            ctr = (e.cz, e.cy, e.cx)
            fig, axs = plt.subplots(3, 3, figsize=(7.2, 7.9))
            for r, (ax_i, name) in enumerate(((0, "z"), (1, "y"), (2, "x"))):
                g2 = window(gray, ctr, ax_i, fill=lo)
                for k, (key, lab, title) in enumerate((("gt", gt, "GT"), ("6c", preds["6c"], "6c-v2"),
                                                       ("cp", preds["cp"], "Cellpose-SAM"))):
                    ax = axs[r, k]
                    first = YELLOW if key == "gt" else (RED if (e.type == "FP" and e.method == key) else None)
                    overlay(ax, g2, window(lab, ctr, ax_i), hl[key], lo, hi, first)
                    if r == 0:
                        up = lambda a: np.kron(a, np.ones((3, 3) + a.shape[2:], dtype=a.dtype)) if a.ndim == 2 else np.repeat(np.repeat(a, 3, 0), 3, 1)  # noqa: E731
                        SHEET.setdefault(e.error_id, {"title": f"{e.error_id} [{e.class_final}]", "panels": []})["panels"].append(
                            ((up(g2) - lo) / (hi - lo), make_rgba(up(window(lab, ctr, ax_i)), hl[key], first, thick=True)))
                    if r == 0:
                        ax.set_title(title, fontsize=10)
                    if k == 0:
                        ax.set_ylabel(f"{name} = {int(round(ctr[ax_i]))}", fontsize=9)
            refx = " (excluded GT)" if e.ref_gt in excluded else ("" if e.ref_gt else " (GT background)")
            what = f"GT grain {e.label}" if e.type == "FN" else f"pred {e.label} ({e.voxels} vox), ref GT {e.ref_gt}{refx}"
            fig.suptitle(f"{e.error_id}  {METHODS[e.method][0]} {e.type}  [{e.class_final}]\n{cid}  {what}\n"
                         f"IoU vs ref GT: 6c-v2 {e.iou_6c:.2f} | Cellpose {e.iou_cp:.2f}"
                         f"{'' if e.type == 'FN' else f' | this FP {e.iou_self:.2f}'}   face dist {e.face_dist:.0f} vox (r_g {e.r_g:g})"
                         + (f"\n{textwrap.shorten(str(e.review_note), 150)}" if isinstance(e.review_note, str) and e.review_note else ""),
                         fontsize=8)
            fig.text(0.5, 0.005, "yellow: GT reference grain; red: the FP instance; green/magenta/orange: other instances covering >= 10 % of the reference;"
                     " faint blue: all other instances. 80^3 window.", ha="center", fontsize=6.5)
            fig.tight_layout(rect=(0, 0.015, 1, 0.92))
            sizes[e.error_id] = save(fig, OUT / "gallery" / f"{e.error_id}_{cid}.png", dpi=100)
    return sizes


def contact_sheet(errs: pd.DataFrame) -> int:
    """z-row (GT | 6c-v2 | Cellpose) of every error, 3x upsampled with thickened highlight contours."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ids = list(errs.error_id)
    cols, rows = 5, -(-len(ids) // 5)
    fig, axs = plt.subplots(rows, cols * 3, figsize=(cols * 3 * 1.25, rows * 1.5))
    for ax in axs.ravel():
        ax.axis("off")
    for n, eid in enumerate(ids):
        r, c = divmod(n, cols)
        for k, (g2, rgba) in enumerate(SHEET[eid]["panels"]):
            ax = axs[r, c * 3 + k]
            ax.imshow(np.clip(g2, 0, 1), cmap="gray", vmin=0, vmax=1, interpolation="nearest")
            ax.imshow(rgba, interpolation="nearest")
            if k == 1:
                ax.set_title(SHEET[eid]["title"], fontsize=6.5)
    fig.suptitle("6c-v2 vs Cellpose-SAM, all 42 test-set errors (52 crops): central z slice, 80^3 window; each triplet = GT | 6c-v2 | Cellpose-SAM. "
                 "Yellow = GT reference grain, red = FP instance, green/magenta/orange = other instances covering it. Full 3-plane PNGs in gallery/.",
                 fontsize=7.5)
    fig.subplots_adjust(left=0.005, right=0.995, top=0.95, bottom=0.005, wspace=0.03, hspace=0.25)
    return save(fig, OUT / "contact_sheet.png", dpi=110)


def scatter(g: pd.DataFrame) -> dict:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    near = g.face_dist < g.r_g  # requested split; empty on test (valid grains never touch a face)
    band = (g.face_dist >= g.r_g) & (g.face_dist < 2 * g.r_g)  # added split
    far = g.face_dist >= 2 * g.r_g
    fig, ax = plt.subplots(figsize=(6.4, 6.2))
    for sel, col, lab in ((far, "#4477aa", f"centroid face distance >= 2 r_g (n={int(far.sum())})"),
                          (band, "#ee7733", f"r_g <= face distance < 2 r_g (n={int(band.sum())})"),
                          (near, "#cc3311", f"face distance < r_g (n={int(near.sum())})")):
        ax.scatter(g.cp_best_iou[sel], g["6c_best_iou"][sel], s=3, alpha=0.35, c=col, label=lab, lw=0)
    ax.plot([0, 1], [0, 1], "k-", lw=0.8, label="identity")
    ax.axhline(0.5, color="0.6", lw=0.5, ls=":"), ax.axvline(0.5, color="0.6", lw=0.5, ls=":")
    ax.set_xlabel("IoU Cellpose-SAM (cpsam_v2)"), ax.set_ylabel("IoU 6c-v2")
    ax.set_xlim(0, 1), ax.set_ylim(0, 1), ax.set_aspect("equal")
    both = g["6c_matched"] & g.cp_matched
    above = (g["6c_best_iou"] > g.cp_best_iou).mean()
    below = (g["6c_best_iou"] < g.cp_best_iou).mean()
    ax.set_title(f"{len(g)} valid GT grains, 52 test crops\n6c-v2 > Cellpose: {above:.1%}, < : {below:.1%}; "
                 f"median IoU 6c-v2 {g['6c_best_iou'].median():.3f}, Cellpose {g.cp_best_iou.median():.3f}", fontsize=9)
    ax.legend(loc="lower left", fontsize=7.5, markerscale=3)
    ins = ax.inset_axes([0.58, 0.08, 0.38, 0.30])
    d = g["6c_best_iou"] - g.cp_best_iou
    ins.hist(d.clip(-0.3, 0.3), bins=60, color="0.4")
    ins.axvline(0, color="k", lw=0.6)
    ins.set_title("IoU 6c-v2 - Cellpose (clipped ±0.3)", fontsize=6.5)
    ins.tick_params(labelsize=6)
    fig.tight_layout()
    size = save(fig, OUT / "iou_scatter.png", dpi=130)

    def stats(s):
        return {"n": int(s.sum()), "frac_above": float((g["6c_best_iou"][s] > g.cp_best_iou[s]).mean()),
                "frac_below": float((g["6c_best_iou"][s] < g.cp_best_iou[s]).mean()),
                "frac_equal": float((g["6c_best_iou"][s] == g.cp_best_iou[s]).mean()),
                "median_iou_6c": float(g["6c_best_iou"][s].median()), "median_iou_cp": float(g.cp_best_iou[s].median()),
                "mean_iou_6c": float(g["6c_best_iou"][s].mean()), "mean_iou_cp": float(g.cp_best_iou[s].mean())}
    return {"png_bytes": size, "all": stats(pd.Series(True, index=g.index)), "matched_by_both": stats(both),
            "lt_rg": stats(near), "ge_rg": stats(~near), "rg_to_2rg": stats(band), "ge_2rg": stats(far),
            "face_dist_min": float(g.face_dist.min()), "frac_face_dist_lt_2rg": float((g.face_dist < 2 * g.r_g).mean())}


def radial(mask2d: np.ndarray, c, angles) -> np.ndarray:
    out = np.full(len(angles), np.nan)
    for i, t in enumerate(angles):
        r = np.arange(0, 60, 0.25)
        y = np.round(c[0] + r * np.sin(t)).astype(int)
        x = np.round(c[1] + r * np.cos(t)).astype(int)
        ok = (y >= 0) & (y < mask2d.shape[0]) & (x >= 0) & (x < mask2d.shape[1])
        inside = np.zeros(len(r), bool)
        inside[ok] = mask2d[y[ok], x[ok]]
        if inside[0]:
            k = np.argmin(inside) if not inside.all() else len(r)
            out[i] = r[k - 1] + 0.5
    return out


def boundary_figure(g: pd.DataFrame) -> list[dict]:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    both = g[g["6c_matched"] & g.cp_matched].sort_values("6c_iou").reset_index(drop=True)
    picks = []
    for p in (5, 25, 50, 75, 95, 100):
        k = int(round(p / 100 * (len(both) - 1)))
        picks.append((p, both.iloc[k]))
    by = {c["crop_id"]: c for c in test_crops()}
    fig, axs = plt.subplots(6, 2, figsize=(8.6, 17.5), gridspec_kw={"width_ratios": [1, 1.5]})
    ang = np.deg2rad(np.arange(0, 360, 2))
    out = []
    for row, (p, r) in enumerate(picks):
        c = by[r.crop_id]
        gt = load(c["gt_path"])
        gray = tifffile.imread(c["gray_crop_path"]).astype(np.float32)
        lo, hi = np.percentile(gray[::4, ::4, ::4], [1, 99.5])
        preds = {m: load(pred_path(m, r.crop_id)) for m in METHODS}
        ctr = (r.cz, r.cy, r.cx)
        g2 = window(gray, ctr, 0, fill=lo)
        masks = {"gt": window(gt, ctr, 0) == r.gt_label, "6c": window(preds["6c"], ctr, 0) == r["6c_pred"],
                 "cp": window(preds["cp"], ctr, 0) == r.cp_pred}
        ax = axs[row, 0]
        ax.imshow(g2, cmap="gray", vmin=lo, vmax=hi, interpolation="nearest")
        rgba = np.zeros((WIN, WIN, 4))
        for key, col in (("gt", (1, 0.85, 0)), ("6c", (1, 0.25, 0.2)), ("cp", (0.2, 0.8, 1.0))):
            rgba[edges2d(masks[key].astype(int))] = (*col, 1)
        ax.imshow(rgba, interpolation="nearest")
        h = WIN // 2
        ax.set_xlim(h - 30, h + 30), ax.set_ylim(h + 30, h - 30)
        ax.set_xticks([]), ax.set_yticks([])
        ax.set_title(f"P{p} of 6c-v2 IoU: {r.crop_id} GT {r.gt_label}, z={int(round(r.cz))}\n"
                     f"IoU 6c-v2 {r['6c_iou']:.3f}, Cellpose {r.cp_iou:.3f}", fontsize=8)
        rad = {k: radial(m_, (h, h), ang) for k, m_ in masks.items()}
        ax = axs[row, 1]
        for key, col, name in (("6c", "#cc3311", "6c-v2"), ("cp", "#0077bb", "Cellpose-SAM")):
            ax.plot(np.rad2deg(ang), rad[key] - rad["gt"], color=col, lw=1.2,
                    label=f"{name}: 3D signed dist mean {r[f'{key}_sd_mean']:+.2f}, max |d| {r[f'{key}_sd_absmax']:.1f}"
                          f" (eval. domain {r[f'{key}_sd_mean_domain']:+.2f} / {r[f'{key}_sd_absmax_domain']:.1f})")
        ax.axhline(0, color="k", lw=0.6)
        ax.set_xlim(0, 360), ax.set_xticks(range(0, 361, 90))
        ax.set_ylabel("r(method) - r(GT) [voxels]", fontsize=8)
        ax.legend(fontsize=6.8, loc="upper right")
        ax.tick_params(labelsize=7)
        out.append({"percentile": p, "crop_id": r.crop_id, "gt_label": int(r.gt_label), "iou_6c": r["6c_iou"], "iou_cp": r.cp_iou,
                    **{f"{k}_radial_mean": float(np.nanmean(rad[k] - rad["gt"])) for k in ("6c", "cp")},
                    **{f"{k}_radial_absmax": float(np.nanmax(np.abs(rad[k] - rad["gt"]))) for k in ("6c", "cp")},
                    **{f"{k}_sd_mean": r[f"{k}_sd_mean"] for k in ("6c", "cp")},
                    **{f"{k}_sd_absmax": r[f"{k}_sd_absmax"] for k in ("6c", "cp")},
                    **{f"{k}_sd_mean_domain": r[f"{k}_sd_mean_domain"] for k in ("6c", "cp")},
                    **{f"{k}_sd_absmax_domain": r[f"{k}_sd_absmax_domain"] for k in ("6c", "cp")}})
    axs[-1, 1].set_xlabel("polar angle on the z slice [deg]", fontsize=8)
    fig.suptitle("Boundaries on the central z slice: GT (yellow), 6c-v2 (red), Cellpose-SAM (blue)\n"
                 "right: radial difference to the GT contour along rays from the GT window centre; legend: 3D signed surface distance "
                 "(+ = outside GT)", fontsize=8.5)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    save(fig, OUT / "boundary_overlay.png", dpi=95)
    return out


def volume_hist(g: pd.DataFrame) -> dict:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    res = {}
    fig, (ax, ax2) = plt.subplots(2, 1, figsize=(7.4, 7.4), sharex=True)
    bins = np.linspace(0.6, 1.5, 91)
    for key, col, name in (("6c", "#cc3311", "6c-v2"), ("cp", "#0077bb", "Cellpose-SAM")):
        v = g.loc[g[f"{key}_matched"], f"{key}_vol_ratio"]
        vb = g.loc[g["6c_matched"] & g.cp_matched, f"{key}_vol_ratio"]
        res[key] = {"n": int(len(v)), "mean": float(v.mean()), "std": float(v.std()), "median": float(v.median()),
                    "within_5pct": float((v.sub(1).abs() <= 0.05).mean()), "within_10pct": float((v.sub(1).abs() <= 0.10).mean()),
                    "both_n": int(len(vb)), "both_mean": float(vb.mean()), "both_std": float(vb.std()),
                    "both_within_5pct": float((vb.sub(1).abs() <= 0.05).mean()),
                    "sd_mean_of_means": float(g.loc[g[f"{key}_matched"], f"{key}_sd_mean"].mean()),
                    "sd_absmax_median": float(g.loc[g[f"{key}_matched"], f"{key}_sd_absmax"].median()),
                    "sd_p95_median": float(g.loc[g[f"{key}_matched"], f"{key}_sd_p95"].median()),
                    "sd_mean_of_means_domain": float(g.loc[g[f"{key}_matched"], f"{key}_sd_mean_domain"].mean()),
                    "sd_absmax_median_domain": float(g.loc[g[f"{key}_matched"], f"{key}_sd_absmax_domain"].median()),
                    "face_merged_frac": float(g.loc[g[f"{key}_matched"], f"{key}_face_merged"].astype(bool).mean())}
        vd = g.loc[g[f"{key}_matched"], f"{key}_vol_ratio_domain"]
        res[key] |= {"domain_mean": float(vd.mean()), "domain_std": float(vd.std()), "domain_median": float(vd.median()),
                     "domain_within_5pct": float((vd.sub(1).abs() <= 0.05).mean())}
        ax.hist(v.clip(0.6, 1.5), bins=bins, histtype="stepfilled", alpha=0.45, color=col,
                label=f"{name}: mean {v.mean():.3f} ± {v.std():.3f}, within ±5 % {res[key]['within_5pct']:.1%} (n={len(v)})")
        vd = g.loc[g[f"{key}_matched"], f"{key}_vol_ratio_domain"]
        ax2.hist(vd.clip(0.6, 1.5), bins=bins, histtype="stepfilled", alpha=0.45, color=col,
                 label=f"{name}: mean {vd.mean():.3f} ± {vd.std():.3f}, within ±5 % {(vd.sub(1).abs() <= 0.05).mean():.1%}")
    for a, t in ((ax, "full objects"), (ax2, "evaluation domain (voxels in excluded = face-cut / small GT grains removed)")):
        a.axvline(1, color="k", lw=0.7)
        a.axvspan(0.95, 1.05, color="0.85", zorder=0)
        a.set_ylabel("grains")
        a.set_title(t, fontsize=9)
        a.legend(fontsize=7.5)
    ax2.set_xlabel("predicted / GT volume (matched pairs at IoU 0.50; clipped to 0.6–1.5)")
    fig.tight_layout()
    save(fig, OUT / "volume_ratio.png", dpi=130)
    return res


def contacts_fig(cont: pd.DataFrame) -> list[dict]:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    c6 = cont[cont.method == "6c"].copy()
    c6["f1"] = 2 * c6.precision * c6.recall / (c6.precision + c6.recall)
    c6 = c6.sort_values(["f1", "crop_id"]).reset_index(drop=True)
    pick = [c6.iloc[0].crop_id, c6.iloc[len(c6) // 2].crop_id, c6.iloc[-1].crop_id]
    fig = plt.figure(figsize=(15, 5.6))
    out = []
    for k, cid in enumerate(pick):
        d = json.loads((CACHE / f"{cid}.json").read_text(encoding="utf-8"))
        cen = {r["gt_label"]: (r["cx"], r["cy"], r["cz"]) for r in d["grains"]}
        ax = fig.add_subplot(1, 3, k + 1, projection="3d")
        xyz = np.array(list(cen.values()))
        ax.scatter(*xyz.T, s=3, c="0.3", depthshade=False)
        rec = {tuple(e) for e in d["contacts"]["6c"]["recovered"]}
        for a, b in map(tuple, d["contacts"]["ref"]):
            ax.plot(*zip(cen[a], cen[b]), color="0.75", lw=0.5)
        for a, b in map(tuple, d["contacts"]["ref"]):
            ax.plot(*zip(cen[a], cen[b]), color="#228833" if (a, b) in rec else "#0044ff", lw=0.8 if (a, b) in rec else 2.0)
        for a, b in map(tuple, d["contacts"]["6c"]["false"]):
            ax.plot(*zip(cen[a], cen[b]), color="#ee2222", lw=2.0)
        r6 = cont[(cont.crop_id == cid) & (cont.method == "6c")].iloc[0]
        rc = cont[(cont.crop_id == cid) & (cont.method == "cp")].iloc[0]
        nf, nm = len(d["contacts"]["6c"]["false"]), len(d["contacts"]["ref"]) - len(rec)
        ax.set_title(f"{cid}  ({len(cen)} grains, {len(d['contacts']['ref'])} GT contacts)\n6c-v2 P/R {r6.precision:.3f}/{r6.recall:.3f}"
                     f" ({nf} false, {nm} missed) | Cellpose {rc.precision:.3f}/{rc.recall:.3f}", fontsize=8.5)
        ax.view_init(elev=22, azim=-58)
        ax.set_box_aspect((1, 1, 1))
        ax.tick_params(labelsize=6)
        out.append({"crop_id": cid, "rank": ["lowest 6c-v2 contact F1", "median", "highest"][k], "n_gt_contacts": len(d["contacts"]["ref"]),
                    "6c_precision": r6.precision, "6c_recall": r6.recall, "6c_false": nf, "6c_missed": nm,
                    "cp_precision": rc.precision, "cp_recall": rc.recall})
    fig.text(0.5, 0.02, "GT 6-adjacency contacts between valid grains at GT centroids: grey = all GT edges; 6c-v2: green = recovered, "
             "red = false (predicted contact absent in GT), blue = missed", ha="center", fontsize=9)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.86, bottom=0.07, wspace=0.05)
    save(fig, OUT / "contacts_3d.png", dpi=110)
    return out


def render_crop03() -> dict:
    """3D surface render of EFRGP01_01_crop03 (dev): GT, 6c-v2, Cellpose with one camera. Colour = GT grain id; a prediction takes
    the colour of the GT grain it overlaps most (grey if none), so the same grain has the same colour in all panels."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    from skimage.measure import marching_cubes
    cid = "EFRGP01_01_crop03"
    c = {d["crop_id"]: d for d in json.loads((REPO / "data/metadata/crops_sibgrapi.json").read_text(encoding="utf-8"))["crops"]}[cid]
    gt = load(c["gt_path"])
    labs = {"GT": gt, "6c-v2": load(pred_path("6c", cid)), "Cellpose-SAM": load(pred_path("cp", cid))}
    rng = np.random.default_rng(0)
    cmap = rng.uniform(0.15, 0.95, size=(int(gt.max()) + 1, 3))
    light = np.array([0.4, -0.5, 0.75])
    light /= np.linalg.norm(light)
    info = {}
    for name, lab in labs.items():
        k = lab > 0
        if name == "GT":
            colour = {int(l): cmap[l] for l in np.unique(lab[k])}
        else:
            pairs = pd.DataFrame({"p": lab[k], "g": gt[k]}).value_counts().reset_index().sort_values("count", ascending=False)
            dom = pairs.drop_duplicates("p").set_index("p")["g"]
            colour = {int(p): (cmap[g] if g > 0 else np.array([0.5, 0.5, 0.5])) for p, g in dom.items()}
        fig = plt.figure(figsize=(6.4, 6.4))
        ax = fig.add_subplot(projection="3d")
        polys, cols = [], []
        sls = ndi.find_objects(lab)
        for l, sl in enumerate(sls, 1):
            if sl is None:
                continue
            m = np.pad(lab[sl] == l, 1)
            if m.sum() < 30:
                continue
            try:
                v, f, n, _ = marching_cubes(m.astype(np.float32), 0.5, step_size=2)
            except RuntimeError:  # thin object: no surface at step 2
                v, f, n, _ = marching_cubes(m.astype(np.float32), 0.5, step_size=1)
            v += np.array([s.start - 1 for s in sl])
            tri = v[f][:, :, ::-1]  # (x, y, z)
            nrm = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
            nrm /= np.linalg.norm(nrm, axis=1, keepdims=True) + 1e-9
            shade = 0.35 + 0.65 * np.abs(nrm @ light)
            polys.append(tri)
            cols.append(np.clip(colour.get(l, np.array([0.5, 0.5, 0.5]))[None] * shade[:, None], 0, 1))
        pc = Poly3DCollection(np.concatenate(polys), facecolors=np.concatenate(cols), edgecolors="none", linewidths=0)
        ax.add_collection3d(pc)
        ax.set_xlim(0, 200), ax.set_ylim(0, 200), ax.set_zlim(0, 200)
        ax.set_box_aspect((1, 1, 1))
        ax.view_init(elev=24, azim=-55)
        ax.set_xlabel("x"), ax.set_ylabel("y"), ax.set_zlabel("z")
        ax.tick_params(labelsize=6)
        n = len([s for s in sls if s is not None])
        ax.set_title(f"{cid} — {name} ({n} instances)", fontsize=10)
        fig.tight_layout()
        info[name] = {"instances": n, "png_bytes": save(fig, OUT / "render_crop03" / f"{cid}_{name.replace('-', '').replace(' ', '')}.png", dpi=120)}
    from PIL import Image
    ims = [Image.open(OUT / "render_crop03" / f"{cid}_{n.replace('-', '').replace(' ', '')}.png").convert("RGB") for n in labs]
    row = Image.new("RGB", (sum(i.width for i in ims), max(i.height for i in ims)), "white")
    x = 0
    for i in ims:
        row.paste(i, (x, 0))
        x += i.width
    b = io.BytesIO()
    row.quantize(256, method=Image.Quantize.MEDIANCUT).save(b, "PNG", optimize=True)
    (OUT / "render_crop03" / f"{cid}_side_by_side.png").write_bytes(b.getvalue())
    return info


def figures() -> int:
    g = pd.read_csv(OUT / "data" / "grains.csv")
    e = pd.read_csv(OUT / "data" / "errors.csv")
    rev = OUT / "data" / "error_review.csv"
    if rev.exists():
        r = pd.read_csv(rev).set_index("error_id")
        e["class_final"] = e.error_id.map(r["class_final"]).fillna(e.class_auto)
        e["review_note"] = e.error_id.map(r["note"]).fillna("")
    else:
        e["class_final"], e["review_note"] = e.class_auto, ""
    e.to_csv(OUT / "data" / "errors.csv", index=False)
    summary = {"gallery_png_bytes": gallery(e)}
    summary["contact_sheet_bytes"] = contact_sheet(e)
    summary["scatter"] = scatter(g)
    summary["boundary"] = boundary_figure(g)
    summary["volume"] = volume_hist(g)
    cont = pd.read_csv(OUT / "data" / "contacts_per_crop.csv")
    summary["contacts_pooled"] = {m: {"precision": float(s.tp_prec.sum() / s.n_cand.sum()), "recall": float(s.tp_rec.sum() / s.n_ref.sum())}
                                  for m, s in cont.groupby("method")}
    summary["contacts_3crops"] = contacts_fig(cont)
    summary["render_crop03"] = render_crop03()
    summary["errors_by_class"] = e.groupby(["method", "type", "class_final"]).size().reset_index(name="n").to_dict("records")
    (OUT / "data" / "summary.json").write_text(json.dumps(summary, indent=1, default=float), encoding="utf-8")
    print(json.dumps({k: v for k, v in summary.items() if k != "gallery_png_bytes"}, indent=1, default=float))
    print("largest gallery PNG", max(summary["gallery_png_bytes"].values()))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("step", choices=["extract", "figures"])
    ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args(argv)
    return extract(a.workers) if a.step == "extract" else figures()


if __name__ == "__main__":
    raise SystemExit(main())
