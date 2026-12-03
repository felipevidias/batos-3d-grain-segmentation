#!/usr/bin/env python3
"""Phase 6b evaluation (GT used here only): ToS-shape instances (batos_v4.tos_shapes) vs BA-TOS-SF (v3, frozen) vs GT.

Per crop (dev 12, synthetic 36), size filter off:
 1. Instance F1@0.25/0.50/0.75: evaluate_v2 no-marker mode (rule fraction, ignore 0.50) for v4 and SF (same protocol
    as the Cellpose comparison; v4 has no seeds). SF is also scored in its own seed-ignore mode (markers/dominant).
    v4 vs SF agreement: evaluate_v2(v4, SF as reference) in the same mode.
 2. Grains seeded / split: each instance is assigned to the GT label holding most of its voxels; a valid GT grain is
    seeded if >= 1 instance is assigned to it, split if >= 2.
 3. Contacts. Reference = 6-adjacent pairs of two valid GT grains; authors = ContactPoint/<scan>.txt pairs of two
    valid GT grains (label ids preserved by the crops and the nearest-neighbour synthetic resampling). A predicted
    contact (v4: contacts.csv `contact`; SF: 6-adjacency of its labels) counts if both instances are matched
    (IoU > 0.5, unique) to valid GT; precision = counted predicted contacts whose GT pair is a reference contact /
    counted predicted contacts; recall = reference contacts whose two grains are matched and whose instances are a
    predicted contact / reference contacts.
 4. ToS diagnostics (oracle, GT-based, not a method): per valid GT grain, the ToS nodes with IoU >= t form a chain;
    representable@t if non-empty (all internal nodes; MAX-like nodes only). Per reference contact pair: "split" if
    the smallest nodes of the two chains (t = 0.5) are disjoint, "no neck" if they are nested, "no shape" if one
    grain has no node at IoU >= 0.5. Centre neck test (primary): see tos_diagnostics.
Outputs: <runs>/eval_<variant>/<crop>.json, results/tos_shapes/<variant>/{per_crop.csv, crop_macro.csv, pooled.csv, contacts.csv,
necks.csv, tables.md}; rows in results/all_runs.csv (phase6b_tos_shapes_<variant>/<crop>).
"""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
RUNS = Path(r"C:\BA_TOS_DATA\runs\tos_shapes")
SF = Path(r"C:\BA_TOS_DATA\runs\v3_scale_test\runs\v3")
SF_SEG = Path("e23c/watershed/segmentations/batos_selective_distance_c1.tif")
SF_MRK = Path("e23c/watershed/normalized_markers/batos_selective.tif")
CONTACTS = Path(r"C:\Users\USER\Downloads\PhDUpload\PhDUpload")
OUT = REPO / "results" / "tos_shapes"
FRACTION = dict(rule="fraction", ignore_overlap_threshold=0.50)


def crops(sets=("dev", "synth")) -> list[dict]:
    out = []
    if "dev" in sets:
        dev = json.loads((REPO / "data/metadata/crops_sibgrapi.json").read_text(encoding="utf-8"))
        out += [{"crop_id": c["crop_id"], "scan": c["scan"], "factor": 1.0, "gray": c["gray_crop_path"],
                 "gt": c["gt_path"], "min_gt_voxels": 1000} for c in dev["crops"]]
    if "synth" in sets:
        syn = json.loads((REPO / "data/metadata/crops_synth_scale.json").read_text(encoding="utf-8"))
        out += [{"crop_id": c["crop_id"], "scan": c["scan"], "factor": float(c["factor"]), "gray": c["gray_crop_path"],
                 "gt": c["gt_path"], "min_gt_voxels": int(c["min_gt_voxels"])} for c in syn["crops"]]
    return out


def sf_dir(c: dict) -> Path:
    return SF / f"x{c['factor']:g}" / c["crop_id"]


def valid_labels(gt: np.ndarray, min_vox: int) -> set[int]:
    ids, n = np.unique(gt[gt > 0], return_counts=True)
    face = set()
    for sl in (gt[0], gt[-1], gt[:, 0], gt[:, -1], gt[:, :, 0], gt[:, :, -1]):
        face |= set(np.unique(sl).tolist())
    return {int(i) for i, k in zip(ids, n) if k >= min_vox and int(i) not in face}


def adjacency(lab: np.ndarray) -> set[tuple[int, int]]:
    pairs = []
    for ax in range(3):
        a = np.moveaxis(lab, ax, 0)
        u, v = a[:-1], a[1:]
        m = (u > 0) & (v > 0) & (u != v)
        if m.any():
            pairs.append(np.unique(np.stack([np.minimum(u[m], v[m]), np.maximum(u[m], v[m])], 1), axis=0))
    if not pairs:
        return set()
    return set(map(tuple, np.unique(np.concatenate(pairs), axis=0).tolist()))


def overlap(pred: np.ndarray, gt: np.ndarray):
    """pred_id, gt_id, intersection; and voxel counts."""
    m = (pred > 0) & (gt > 0)
    k = pred[m].astype(np.int64) * (int(gt.max()) + 1) + gt[m].astype(np.int64)
    u, c = np.unique(k, return_counts=True)
    p, g = u // (int(gt.max()) + 1), u % (int(gt.max()) + 1)
    return p, g, c, np.bincount(pred.ravel()), np.bincount(gt.ravel())


def match_and_seed(pred: np.ndarray, gt: np.ndarray, valid: set[int]) -> dict:
    p, g, c, np_, ng = overlap(pred, gt)
    iou = c / (np_[p] + ng[g] - c)
    match = {int(a): int(b) for a, b, v in zip(p, g, iou) if v > 0.5 and int(b) in valid}
    # dominant GT label of each instance (background counts as a label 0 competitor)
    dom = {}
    if len(p):
        o = np.lexsort((-c, p))
        p2, g2, c2 = p[o], g[o], c[o]
        first = np.r_[True, p2[1:] != p2[:-1]]
        for a, b, n in zip(p2[first], g2[first], c2[first]):
            bg = np_[a] - c[p == a].sum()
            if n >= bg:
                dom[int(a)] = int(b)
    per = pd.Series(list(dom.values()), dtype=np.int64)
    per = per[per.isin(list(valid))].value_counts()
    return {"match": match, "seeded": int((per >= 1).sum()), "split": int((per >= 2).sum()),
            "instances_in_valid": int(per.sum())}


def contact_scores(pred_pairs: set[tuple[int, int]], match: dict, ref: set, label: str) -> dict:
    counted = {(match[a], match[b]) for a, b in pred_pairs if a in match and b in match}
    counted = {(min(x), max(x)) for x in counted}
    inv = {v: k for k, v in match.items()}
    pp = {(min(a, b), max(a, b)) for a, b in pred_pairs}
    rec_hit = sum(1 for a, b in ref if a in inv and b in inv and (min(inv[a], inv[b]), max(inv[a], inv[b])) in pp)
    tp = len(counted & ref)
    return {f"{label}_n_ref": len(ref), f"{label}_n_pred_counted": len(counted), f"{label}_tp": tp,
            f"{label}_precision": tp / len(counted) if counted else np.nan,
            f"{label}_recall": rec_hit / len(ref) if ref else np.nan}


def author_pairs(scan: str, valid: set[int]) -> set[tuple[int, int]] | None:
    p = CONTACTS / scan[:3] / "Contacts" / "ContactPoint" / f"{scan}.txt"
    if not p.exists():
        return None
    d = pd.read_csv(p, sep=r"\s+", comment="#", header=None, names=["a", "b", "z", "y", "x"])
    d = d[d.a.isin(valid) & d.b.isin(valid)]
    return {(int(min(a, b)), int(max(a, b))) for a, b in zip(d.a, d.b)}


def grain_centers(gt: np.ndarray, ids: list[int]) -> dict[int, int]:
    """Deepest voxel of each GT grain (max distance to its own label boundary), as a flat index."""
    from scipy import ndimage as ndi
    six = ndi.generate_binary_structure(3, 1)
    inner = (ndi.maximum_filter(gt, footprint=six) == gt) & (ndi.minimum_filter(gt, footprint=six) == gt) & (gt > 0)
    edt = ndi.distance_transform_edt(inner)
    pos = ndi.maximum_position(edt, gt, ids)
    return {g: int(np.ravel_multi_index(p, gt.shape)) for g, p in zip(ids, pos)}


def tos_diagnostics(run_dir: Path, gt: np.ndarray, valid: set[int], ref: set) -> tuple[dict, list[dict]]:
    """Oracle diagnostics (GT-based). Neck test per GT contact pair (a, b): P = LCA(centre_a, centre_b) in the ToS,
    C_a / C_b = children of P holding each centre; 'neck' if |C_a & a| >= 0.5|a| and |C_b & b| >= 0.5|b| (the ToS
    separates the two grains before either has lost half of its volume to the merge), else 'no neck'.
    IoU status: 'split' / 'no_neck' (smallest IoU>=0.5 nodes nested) / 'no_shape' (a grain has no IoU>=0.5 node)."""
    import higra as hg
    z = np.load(run_dir / "tree.npz")
    par = z["parents"].astype(np.int64)
    tree = hg.Tree(par)
    nl, nv = tree.num_leaves(), tree.num_vertices()
    area = np.asarray(hg.attribute_area(tree), dtype=np.float64)
    alt = z["alt"].astype(np.float64)
    maxlike = np.zeros(nv, dtype=bool)
    maxlike[z["maxlike"]] = True
    lca = hg.make_lca_fast(tree)
    ids = sorted(valid)
    centre = grain_centers(gt, ids) if ids else {}
    need: dict[int, set[int]] = {g: set() for g in ids}
    pair_nodes = {}
    for a, b in sorted(ref):
        ca, cb = centre[a], centre[b]
        P = int(lca.lca(np.array([ca]), np.array([cb]))[0])
        kids = []
        for leaf in (ca, cb):
            x = leaf
            while par[x] != P:
                x = par[x]
            kids.append(int(x))
        pair_nodes[(a, b)] = (P, kids[0], kids[1])
        need[a].add(kids[0])
        need[b].add(kids[1])
    flat = gt.ravel()
    best, inter_at = {}, {}
    for gid in ids:
        ind = (flat == gid).astype(np.float64)
        n = ind.sum()
        inter = np.asarray(hg.accumulate_sequential(tree, ind, hg.Accumulators.sum), dtype=np.float64)
        if inter.size == nv - nl:
            inter = np.concatenate([ind, inter])
        inter_at[gid] = {k: float(inter[k]) / n for k in need[gid]}
        iou = inter / (area + n - inter)
        iou[:nl] = 0.0
        rec = {}
        for tag, msk in (("all", np.ones(nv, bool)), ("max", maxlike)):
            v = np.where(msk, iou, 0.0)
            rec[f"best_{tag}"] = float(v.max())
            for t in (0.5, 0.75):
                cand = np.flatnonzero(v >= t)
                rec[f"min_node_{tag}_{t}"] = int(cand[np.argmin(area[cand])]) if cand.size else -1
        best[gid] = rec
    necks = []
    for a, b in sorted(ref):
        P, ka, kb = pair_nodes[(a, b)]
        ra, rb = inter_at[a][ka], inter_at[b][kb]
        row = {"a": a, "b": b, "merge_level": alt[P], "recall_a_before_merge": ra, "recall_b_before_merge": rb,
               "neck": bool(ra >= 0.5 and rb >= 0.5)}
        for tag in ("all", "max"):
            na, nb = best[a][f"min_node_{tag}_0.5"], best[b][f"min_node_{tag}_0.5"]
            if na < 0 or nb < 0:
                st = "no_shape"
            else:
                l = int(lca.lca(np.array([na]), np.array([nb]))[0])
                st = "no_neck" if l in (na, nb) else "split"
            row[f"status_{tag}"] = st
        necks.append(row)
    summ = {}
    for tag in ("all", "max"):
        for t in (0.5, 0.75):
            summ[f"representable_{tag}_{t}"] = int(sum(best[g][f"min_node_{tag}_{t}"] >= 0 for g in best))
        summ[f"best_iou_median_{tag}"] = float(np.median([best[g][f"best_{tag}"] for g in best])) if best else np.nan
        for st in ("split", "no_neck", "no_shape"):
            summ[f"pairs_{st}_{tag}"] = int(sum(r[f"status_{tag}"] == st for r in necks))
    summ["pairs_neck_centre"] = int(sum(r["neck"] for r in necks))
    summ["pairs_no_neck_centre"] = int(sum(not r["neck"] for r in necks))
    summ["valid_gt"] = len(best)
    return summ, necks


def eval_crop(c: dict) -> dict:
    from batos_v2.evaluate_v2 import evaluate
    run_dir = RUNS / c["variant"] / c["crop_id"]
    out_json = RUNS / f"eval_{c['variant']}" / f"{c['crop_id']}.json"
    if out_json.exists():
        return json.loads(out_json.read_text(encoding="utf-8"))
    out_json.parent.mkdir(parents=True, exist_ok=True)
    gt = tifffile.imread(c["gt"]).astype(np.int64)
    v4 = tifffile.imread(run_dir / "labels.tif").astype(np.int64)
    sfd = sf_dir(c)
    sf = tifffile.imread(sfd / SF_SEG).astype(np.int64)
    sfm = tifffile.imread(sfd / SF_MRK).astype(np.int64)
    valid = valid_labels(gt, c["min_gt_voxels"])
    res = {k: c[k] for k in ("crop_id", "scan", "factor", "min_gt_voxels")}
    run = json.loads((run_dir / "run.json").read_text(encoding="utf-8"))
    res |= {f"v4_{k}": run[k] for k in ("n_instances", "n_regional_maxima", "n_ext_passed", "n_nesting_conflicts_dropped",
                                        "n_face_rejected", "n_contacts", "median_V", "v_grain", "r_granulo",
                                        "seconds_total", "peak_memory_mb")}
    for name, pred, mk in (("v4", v4, None), ("sf", sf, None), ("sf_seedignore", sf, sfm)):
        kw = dict(rule="dominant") if mk is not None else FRACTION
        m, _, _ = evaluate(pred, gt, mk, min_gt_voxels=c["min_gt_voxels"], morph_iou=None, **kw)
        for k, v in m.items():
            if any(k.startswith(p) for p in ("tp_", "fp_", "fn_", "f1_", "precision_", "recall_", "mean_matched")) \
                    or k in ("prediction_count_evaluable", "valid_gt_count", "n_pred_ignored"):
                res[f"{name}_{k}"] = v
    m, _, _ = evaluate(v4, sf, None, min_gt_voxels=c["min_gt_voxels"], morph_iou=None, **FRACTION)
    res |= {"v4_vs_sf_f1_iou050": m["f1_iou050"], "v4_vs_sf_f1_iou075": m["f1_iou075"],
            "v4_vs_sf_n_ref": m["valid_gt_count"]}
    ref = {p for p in adjacency(gt) if p[0] in valid and p[1] in valid}
    au = author_pairs(c["scan"], valid)
    cdf = pd.read_csv(run_dir / "contacts.csv")
    v4_contacts = {(int(a), int(b)) for a, b, k in zip(cdf.a, cdf.b, cdf.contact) if k}
    v4_adj = {(int(a), int(b)) for a, b, k in zip(cdf.a, cdf.b, cdf.adjacent_faces) if k > 0}
    for name, pred, pairs_sets in (("v4", v4, {"tos": v4_contacts, "adj6": v4_adj}), ("sf", sf, {"adj6": adjacency(sf)})):
        ms = match_and_seed(pred, gt, valid)
        res |= {f"{name}_seeded": ms["seeded"], f"{name}_split": ms["split"], f"{name}_matched050": len(ms["match"])}
        for pname, ps in pairs_sets.items():
            res |= contact_scores(ps, ms["match"], ref, f"{name}_{pname}_gt")
            if au is not None:
                res |= contact_scores(ps, ms["match"], au, f"{name}_{pname}_authors")
    if au is not None:
        res |= {"authors_pairs_valid": len(au), "authors_in_gt_adj": len(au & ref)}
    if len(cdf):
        k = cdf[cdf.contact]
        res |= {"v4_contact_area_median": float(k.contact_area.median()) if len(k) else np.nan,
                "v4_merge_level_median": float(k.merge_level.median()) if len(k) else np.nan}
    summ, necks = tos_diagnostics(run_dir, gt, valid, ref)
    res |= {f"tos_{k}": v for k, v in summ.items()}
    res["gt_contact_pairs"] = len(ref)
    pd.DataFrame(necks).assign(crop_id=c["crop_id"]).to_csv(RUNS / f"eval_{c['variant']}" / f"{c['crop_id']}_necks.csv", index=False)
    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    return res


def git_commit() -> str:
    return subprocess.run(["git", "rev-parse", "HEAD"], cwd=REPO, capture_output=True, text=True).stdout.strip()


def f1(tp, fp, fn):
    return 2 * tp / (2 * tp + fp + fn) if tp + fp + fn else np.nan


def md_table(df: pd.DataFrame, floatfmt: str = ".3f") -> str:
    """Markdown table without the optional tabulate dependency."""
    def fmt(v):
        if isinstance(v, (float, np.floating)):
            return "" if np.isnan(v) else format(v, floatfmt)
        return str(v)
    head = "| " + " | ".join(map(str, df.columns)) + " |"
    sep = "|" + "|".join("---" for _ in df.columns) + "|"
    body = ["| " + " | ".join(fmt(v) for v in row) + " |" for row in df.itertuples(index=False)]
    return chr(10).join([head, sep, *body])


def aggregate(rows: list[dict], variant: str) -> None:
    out = OUT / variant
    out.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(rows).sort_values(["factor", "crop_id"])
    df.to_csv(out / "per_crop.csv", index=False)
    md = ["# Phase 6b — ToS shapes (v4) vs BA-TOS-SF (v3) — tables", "",
          "Generated by `scripts/evaluate_tos_shapes.py`. Size filter off. Instance scores: evaluate_v2 no-marker mode "
          "(fraction 0.50) for both methods; SF seed-ignore (its own protocol) for reference. Crop-macro and pooled "
          "tables are separate.", ""]
    # crop-macro
    mac = []
    for f, d in df.groupby("factor"):
        for name, lab in (("v4", "v4 ToS shapes"), ("sf", "SF (v3) no-marker"), ("sf_seedignore", "SF (v3) seed-ignore")):
            r = {"factor": f, "method": lab, "n": len(d)}
            for t in ("025", "050", "075"):
                x = d[f"{name}_f1_iou{t}"]
                r[f"F1@{t}"] = f"{x.mean():.3f} ± {x.std(ddof=1):.3f}" if len(d) > 1 else f"{x.mean():.3f}"
            r["min F1@050"] = f"{d[f'{name}_f1_iou050'].min():.3f}"
            mac.append(r)
        mac.append({"factor": f, "method": "v4 vs SF (agreement)", "n": len(d),
                    "F1@050": f"{d.v4_vs_sf_f1_iou050.mean():.3f}", "F1@075": f"{d.v4_vs_sf_f1_iou075.mean():.3f}"})
    mac = pd.DataFrame(mac)
    mac.to_csv(out / "crop_macro.csv", index=False)
    md += ["## Crop-macro F1 (mean ± sample SD)", "", md_table(mac), ""]
    # pooled
    pool = []
    for f, d in df.groupby("factor"):
        for name, lab in (("v4", "v4 ToS shapes"), ("sf", "SF (v3) no-marker"), ("sf_seedignore", "SF (v3) seed-ignore")):
            tp, fp, fn = (int(d[f"{k}_iou050"].sum()) for k in (f"{name}_tp", f"{name}_fp", f"{name}_fn"))
            r = {"factor": f, "method": lab, "GT": int(d[f"{name}_valid_gt_count"].sum()),
                 "pred": int(d[f"{name}_prediction_count_evaluable"].sum()), "TP": tp, "FP": fp, "FN": fn,
                 "P@0.50": tp / (tp + fp) if tp + fp else np.nan, "R@0.50": tp / (tp + fn) if tp + fn else np.nan,
                 "F1@0.50": f1(tp, fp, fn),
                 "F1@0.75": f1(*(int(d[f"{k}_iou075"].sum()) for k in (f"{name}_tp", f"{name}_fp", f"{name}_fn")))}
            pool.append(r)
    pool = pd.DataFrame(pool)
    pool.to_csv(out / "pooled.csv", index=False)
    md += ["## Pooled objects", "", md_table(pool, ".3f"), ""]
    # seeded / split, selection counts
    sel = df.groupby("factor").agg(crops=("crop_id", "size"), valid_gt=("tos_valid_gt", "sum"),
                                   v4_instances=("v4_n_instances", "sum"), v4_seeded=("v4_seeded", "sum"),
                                   v4_split=("v4_split", "sum"), sf_seeded=("sf_seeded", "sum"), sf_split=("sf_split", "sum"),
                                   v4_regional_maxima=("v4_n_regional_maxima", "sum"), v4_ext_passed=("v4_n_ext_passed", "sum"),
                                   v4_nesting_dropped=("v4_n_nesting_conflicts_dropped", "sum"),
                                   v4_face_rejected=("v4_n_face_rejected", "sum"), v4_median_V=("v4_median_V", "median"),
                                   v_grain=("v4_v_grain", "median")).reset_index()
    sel["factor"] = sel["factor"].map("{:g}".format)
    sel.to_csv(out / "selection.csv", index=False)
    md += ["## Grains seeded / split (GT diagnosis) and selection counts (sums over crops)", "",
           md_table(sel, ".0f"), ""]
    # contacts (pooled counts)
    crow = []
    for f, d in df.groupby("factor"):
        for key, lab in (("v4_tos", "v4 ToS contacts (LCA + 2-voxel band)"), ("v4_adj6", "v4 6-adjacency only"),
                         ("sf_adj6", "SF 6-adjacency")):
            for refn in ("gt", "authors"):
                col = f"{key}_{refn}"
                if f"{col}_tp" not in d or d[f"{col}_tp"].isna().all():
                    continue
                dd = d.dropna(subset=[f"{col}_tp"])
                n_ref = int(dd[f"{col}_n_ref"].sum())
                tp = int(dd[f"{col}_tp"].sum())
                cnt = int(dd[f"{col}_n_pred_counted"].sum())
                rec = (dd[f"{col}_recall"] * dd[f"{col}_n_ref"]).sum() / n_ref if n_ref else np.nan
                crow.append({"factor": f, "method": lab, "reference": "GT 6-adj (valid pairs)" if refn == "gt"
                             else "authors ContactPoint (valid pairs)", "n_ref": n_ref, "pred_counted": cnt,
                             "precision": tp / cnt if cnt else np.nan, "recall": rec})
    crow = pd.DataFrame(crow)
    crow.to_csv(out / "contacts.csv", index=False)
    md += ["## Contacts (pooled over crops)", "", md_table(crow, ".3f"), ""]
    # ToS diagnostics
    nk = []
    for f, d in df.groupby("factor"):
        for tag, lab in (("all", "all ToS nodes"), ("max", "MAX-like nodes")):
            pairs = int(d.gt_contact_pairs.sum())
            r = {"factor": f, "node set": lab, "valid GT": int(d.tos_valid_gt.sum()),
                 "representable@0.50": d[f"tos_representable_{tag}_0.5"].sum() / d.tos_valid_gt.sum(),
                 "representable@0.75": d[f"tos_representable_{tag}_0.75"].sum() / d.tos_valid_gt.sum(),
                 "GT contact pairs": pairs}
            for st in ("split", "no_neck", "no_shape"):
                r[st] = d[f"tos_pairs_{st}_{tag}"].sum() / pairs if pairs else np.nan
            ok = d[f"tos_pairs_split_{tag}"].sum() + d[f"tos_pairs_no_neck_{tag}"].sum()
            r["no_neck given both representable"] = d[f"tos_pairs_no_neck_{tag}"].sum() / ok if ok else np.nan
            r["median best IoU"] = d[f"tos_best_iou_median_{tag}"].median()
            r["NO NECK (centre test)"] = d.tos_pairs_no_neck_centre.sum() / pairs if pairs else np.nan
            nk.append(r)
    nk = pd.DataFrame(nk)
    nk.to_csv(out / "necks.csv", index=False)
    md += ["## ToS diagnostics (oracle, GT-based; not a method)", "",
           "representable@t: fraction of valid GT grains for which some ToS node has IoU >= t. Pair status uses the "
           "smallest node with IoU >= 0.5 for each grain of a GT contact pair. NO NECK (centre test): fraction of GT "
           "contact pairs for which the two children of LCA(centre_a, centre_b) do not each hold >= 50 % of their grain "
           "(independent of the node set; median best IoU = median over grains of the per-grain best node IoU, "
           "crop medians then median).", "",
           md_table(nk, ".3f"), ""]
    (out / "tables.md").write_text("\n".join(md), encoding="utf-8")
    # all_runs.csv
    from batos_v2.extinction_run import upsert
    commit = git_commit()
    ar = []
    for r in rows:
        ar.append({"experiment_id": f"phase6b_tos_shapes_{variant}/{r['crop_id']}", "method": f"batos_v4_tos_shapes_{variant}",
                   "model": "ToS MAX-like shapes, grainness extinction", "volume": r["scan"], "crop": r["crop_id"],
                   "device": "cpu", "parameters": f"factor={r['factor']:g};ext>=V_grain/2;band=2;size_filter=none;"
                                                 "eval=evaluate_v2:no_markers_fraction050",
                   "runtime_seconds": r["v4_seconds_total"], "peak_memory_mb": r["v4_peak_memory_mb"],
                   "tp": r["v4_tp_iou050"], "fp": r["v4_fp_iou050"], "fn": r["v4_fn_iou050"],
                   "precision": r["v4_precision_iou050"], "recall": r["v4_recall_iou050"],
                   "f1_025": r["v4_f1_iou025"], "f1_050": r["v4_f1_iou050"], "f1_075": r["v4_f1_iou075"],
                   "ap50": "", "ap75": "", "mean_matched_iou": r["v4_mean_matched_iou050"],
                   "n_pred": r["v4_prediction_count_evaluable"], "n_gt": r["v4_valid_gt_count"], "git_commit": commit,
                   "run_json": str(RUNS / variant / r["crop_id"] / "run.json"), "memory_run_json": ""})
    upsert(REPO / "results" / "all_runs.csv", ar, ["experiment_id", "method", "parameters"])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--sets", nargs="+", default=["dev", "synth"])
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--variant", choices=["v4", "v4_openrec", "v4_raw"], default="v4",
                    help="v4: fixflat selector (specification); v4_openrec: openrec-flattened image (deviation)")
    ap.add_argument("--no-aggregate", action="store_true")
    a = ap.parse_args(argv)
    cs = [c for c in crops(a.sets) if not a.only or c["crop_id"] in a.only]
    cs = [c | {"variant": a.variant} for c in cs if (RUNS / a.variant / c["crop_id"] / "run.json").exists()]
    with ProcessPoolExecutor(a.workers) as ex:
        rows = list(ex.map(eval_crop, cs))
    if not a.no_aggregate:
        aggregate(rows, a.variant)
    for r in rows:
        print(r["crop_id"], f"v4 F1@.5 {r['v4_f1_iou050']:.3f}  SF {r['sf_f1_iou050']:.3f}  "
              f"seeded {r['v4_seeded']}/{r['tos_valid_gt']} split {r['v4_split']}  "
              f"repr@.5 {r['tos_representable_all_0.5']}  no-neck(centre) {r['tos_pairs_no_neck_centre']}/{r['gt_contact_pairs']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
