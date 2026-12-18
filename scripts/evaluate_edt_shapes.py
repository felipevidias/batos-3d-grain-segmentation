#!/usr/bin/env python3
"""Phase 6c evaluation (GT used here only): distance-function shapes (batos_v4.edt_shapes) vs baselines vs SF vs GT.

Methods per crop (size filter off): v4edt (flooded instances, face rule on the core reconstruction), v4edt_floodface
(face rule on the flooded instance: reaches layer 1 next to layer-0 Otsu foreground), v4edt_noface (no face rule),
v4edt_literal (unpruned shape space; dev only, from runs/edt_shapes/v4edt_all), v4edt_cores (raw representative cores), hmax
(h-maxima watershed, h = 0.5 r_granulo), dyncut (dynamics watershed hierarchy cut at N = |mask| / V_grain), SF (v3).
Protocols and reports as Phase 6b (scripts/evaluate_tos_shapes.py):
 1. evaluate_v2 no-marker (fraction 0.50) for every method; SF also seed-ignore. F1@0.25/0.50/0.75.
 2. Seeded / split (dominant-overlap assignment).
 3. Contacts: 6-adjacent instance pairs (v4edt: contacts.csv, same pairs, with neck radius and contact area) vs
    GT 6-adjacency of valid pairs and vs the authors' ContactPoint lists; pairs counted when both instances are
    matched at IoU > 0.5.
 4. Oracle (GT-based upper bounds, not methods) on the EDT max-tree:
    - core ceiling: fraction of valid GT grains with a core (node) at IoU >= 0.5 / 0.75;
    - oracle flood: for every GT label, the largest core with >= 95 % of its voxels inside that label; these cores
      flooded on -EDT in the same mask = "oracle prompt upper bound" of select-cores-then-flood on this geometry;
    - centre neck test: for a GT grain a, N_a = the largest core on the path from a's deepest voxel upward that is
      still >= 95 % inside a (none if the smallest core holding that voxel is already impure). A GT contact pair
      (a, b) has a neck if N_a and N_b both exist and are disjoint (the hierarchy separates the two grains before
      they merge); otherwise no neck.
 5. Confidence vs correctness (v4edt): per kept instance, extinction and g vs "matched at IoU > 0.5 to a valid GT
    grain", over instances whose dominant GT label is valid or background; ROC AUC (Mann-Whitney) and precision by
    extinction quartile.
Outputs: <runs>/eval/<crop>.json (+ _instances.csv), results/edt_shapes/{per_crop.csv, crop_macro.csv, pooled.csv,
selection.csv, contacts.csv, oracle.csv, confidence.csv, tables.md}; rows in results/all_runs.csv
(phase6c_edt_shapes_<method>/<crop>).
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
sys.path.insert(0, str(REPO / "src"))
sys.path.insert(0, str(REPO / "scripts"))
from evaluate_tos_shapes import (FRACTION, SF_MRK, SF_SEG, adjacency, author_pairs, contact_scores, crops,  # noqa: E402
                                 f1, git_commit, grain_centers, match_and_seed, md_table, sf_dir, valid_labels)

RUNS = Path(r"C:\BA_TOS_DATA\runs\edt_shapes")
PREP = Path(r"C:\BA_TOS_DATA\runs\tos_shapes\prep")
OUT = REPO / "results" / "edt_shapes"
METHODS = {"v4edt": "labels.tif", "v4edt_noface": "labels_all.tif", "v4edt_cores": "cores.tif", "hmax": "labels_hmax.tif", "dyncut": "labels_dyncut.tif"}
LABELS = {"v4edt": "v4-EDT shapes (flooded), face rule on reconstruction",
          "v4edt_floodface": "v4-EDT, face rule on flooded instance", "v4edt_noface": "v4-EDT, no face rule",
          "v4edt_literal": "v4-EDT literal (unpruned shape space), face rule on reconstruction", "v4edt_cores": "v4-EDT raw cores", "hmax": "h-maxima WS (h=0.5 r)",
          "dyncut": "dynamics WS cut at N", "sf": "SF (v3) no-marker", "sf_seedignore": "SF (v3) seed-ignore",
          "oracle_flood": "oracle prompt upper bound (pure cores flooded)"}
PURE = 0.95


def oracle(run_dir: Path, gt: np.ndarray, valid: set[int], ref: set) -> tuple[dict, np.ndarray]:
    import higra as hg
    from skimage.segmentation import watershed
    z = np.load(run_dir / "tree.npz")
    par = z["parents"].astype(np.int64)
    tree = hg.Tree(par)
    nl, nv, root = tree.num_leaves(), tree.num_vertices(), tree.root()
    area = np.asarray(hg.attribute_area(tree), dtype=np.float64)
    internal = np.zeros(nv, bool)
    internal[nl:] = True
    internal[root] = False
    lca = hg.make_lca_fast(tree)
    labels = [int(x) for x in np.unique(gt) if x > 0]
    ids = sorted(valid)
    centre = grain_centers(gt, ids) if ids else {}
    flat = gt.ravel()
    pure_core, best, top_pure = {}, {}, {}
    for gid in labels:
        ind = (flat == gid).astype(np.float64)
        n = ind.sum()
        inter = np.asarray(hg.accumulate_sequential(tree, ind, hg.Accumulators.sum), dtype=np.float64)
        if inter.size == nv - nl:
            inter = np.concatenate([ind, inter])
        pur = np.where(internal, inter / np.maximum(area, 1), 0.0)
        cand = np.flatnonzero(pur >= PURE)
        if cand.size:
            pure_core[gid] = int(cand[np.argmax(area[cand])])
        if gid in valid:
            iou = np.where(internal, inter / (area + n - inter), 0.0)
            best[gid] = float(iou.max())
            x, top = int(par[centre[gid]]), -1
            while x != root and pur[x] >= PURE:
                top, x = x, int(par[x])
            top_pure[gid] = top
    # oracle flood
    nodes = sorted(pure_core.items(), key=lambda kv: -area[kv[1]])
    lab_node = np.zeros(nv, dtype=np.int64)
    is_m = np.zeros(nv, dtype=bool)
    for gid, node in nodes:
        lab_node[node] = gid
        is_m[node] = True
    lab_node = np.asarray(hg.propagate_sequential(tree, lab_node, ~is_m), dtype=np.int64)
    markers = lab_node[:nl].reshape(gt.shape)
    mask = tifffile.imread(run_dir / "mask.tif") > 0
    edt = ndi.distance_transform_edt(mask)
    oflood = watershed(-edt, markers=markers, mask=mask, connectivity=1).astype(np.int64)
    necks = 0
    for a, b in ref:
        na, nb = top_pure[a], top_pure[b]
        if na >= 0 and nb >= 0 and int(lca.lca(np.array([na]), np.array([nb]))[0]) not in (na, nb):
            necks += 1
    summ = {"core_repr_050": int(sum(v >= 0.5 for v in best.values())),
            "core_repr_075": int(sum(v >= 0.75 for v in best.values())),
            "core_best_iou_median": float(np.median(list(best.values()))) if best else np.nan,
            "valid_with_pure_core": int(sum(g in pure_core for g in valid)),
            "pairs_neck": necks, "pairs_no_neck": len(ref) - necks, "valid_gt": len(best)}
    return summ, oflood


def confidence(run_dir: Path, pred: np.ndarray, gt: np.ndarray, valid: set[int], match: dict) -> pd.DataFrame:
    sh = pd.read_csv(run_dir / "shapes.csv")
    sh = sh[~sh.face.astype(bool)]
    m = pred > 0
    k = pred[m] * (int(gt.max()) + 1) + gt[m]
    u, c = np.unique(k, return_counts=True)
    d = pd.DataFrame({"label": u // (int(gt.max()) + 1), "gtid": u % (int(gt.max()) + 1), "n": c})
    d = d.sort_values("n", ascending=False).drop_duplicates("label")
    sh = sh.merge(d[["label", "gtid"]], on="label", how="left").fillna({"gtid": 0})
    sh["evaluable"] = sh.gtid.isin(list(valid)) | (sh.gtid == 0)
    sh["correct"] = sh.label.isin(list(match))
    return sh


def flood_face_rule(inst: np.ndarray, crop_id: str, thr: float) -> np.ndarray:
    """Face rule on the flooded instance: an instance touches a crop face when it reaches layer 1 next to a
    layer-0 voxel that is Otsu foreground (same threshold as the mask, before closing). GT-free."""
    from batos_v4.edt_shapes import _ws_module
    img = np.squeeze(tifffile.imread(PREP / crop_id / "openrec_flat.tif"))
    fg = _ws_module().normalize_image(img) > thr
    on = np.zeros(int(inst.max()) + 1, dtype=bool)
    for ax in range(3):
        for inner, outer in ((1, 0), (-2, -1)):
            li = np.take(inst, inner, axis=ax)
            on[np.unique(li[np.take(fg, outer, axis=ax)])] = True
    on[0] = False
    out = inst.copy()
    out[on[out]] = 0
    return out


def auc(score: np.ndarray, y: np.ndarray) -> float:
    pos, neg = score[y], score[~y]
    if not len(pos) or not len(neg):
        return np.nan
    r = pd.Series(np.concatenate([pos, neg])).rank().to_numpy()
    return float((r[:len(pos)].sum() - len(pos) * (len(pos) + 1) / 2) / (len(pos) * len(neg)))


def eval_crop(c: dict) -> dict:
    from batos_v2.evaluate_v2 import evaluate
    run_dir = RUNS / "v4edt" / c["crop_id"]
    out_json = RUNS / "eval" / f"{c['crop_id']}.json"
    if out_json.exists():
        return json.loads(out_json.read_text(encoding="utf-8"))
    out_json.parent.mkdir(parents=True, exist_ok=True)
    gt = tifffile.imread(c["gt"]).astype(np.int64)
    valid = valid_labels(gt, c["min_gt_voxels"])
    ref = {p for p in adjacency(gt) if p[0] in valid and p[1] in valid}
    au = author_pairs(c["scan"], valid)
    run = json.loads((run_dir / "run.json").read_text(encoding="utf-8"))
    res = {k: c[k] for k in ("crop_id", "scan", "factor", "min_gt_voxels")}
    res |= {f"run_{k}": run[k] for k in ("r_granulo", "mask_fraction", "n_regional_maxima", "n_nesting_conflicts_dropped",
                                         "n_selected", "n_face_rejected", "n_instances", "n_contacts", "hmax_markers",
                                         "dyncut_regions", "seconds_method", "seconds_hmax", "seconds_dyncut",
                                         "seconds_total", "peak_memory_mb")}
    preds = {m: tifffile.imread(run_dir / f).astype(np.int64) for m, f in METHODS.items()}
    preds["v4edt_floodface"] = flood_face_rule(preds["v4edt_noface"], c["crop_id"], run["otsu_threshold"])
    lit = RUNS / "v4edt_all" / c["crop_id"] / "labels.tif"
    if lit.exists():
        preds["v4edt_literal"] = tifffile.imread(lit).astype(np.int64)
    sfd = sf_dir(c)
    preds["sf"] = tifffile.imread(sfd / SF_SEG).astype(np.int64)
    summ, preds["oracle_flood"] = oracle(run_dir, gt, valid, ref)
    res |= {f"oracle_{k}": v for k, v in summ.items()}
    res["gt_contact_pairs"] = len(ref)
    keys = ("tp_", "fp_", "fn_", "f1_", "precision_", "recall_", "mean_matched")
    for name, pred in preds.items():
        m, _, _ = evaluate(pred, gt, None, min_gt_voxels=c["min_gt_voxels"], morph_iou=None, **FRACTION)
        res |= {f"{name}_{k}": v for k, v in m.items() if k.startswith(keys) or k in ("prediction_count_evaluable",
                                                                                       "valid_gt_count")}
        ms = match_and_seed(pred, gt, valid)
        res |= {f"{name}_seeded": ms["seeded"], f"{name}_split": ms["split"]}
        pairs = adjacency(pred)
        res |= contact_scores(pairs, ms["match"], ref, f"{name}_gt")
        if au is not None:
            res |= contact_scores(pairs, ms["match"], au, f"{name}_authors")
        if name == "v4edt":
            conf = confidence(run_dir, pred, gt, valid, ms["match"])
            conf.assign(crop_id=c["crop_id"]).to_csv(RUNS / "eval" / f"{c['crop_id']}_instances.csv", index=False)
            ev = conf[conf.evaluable]
            res |= {"conf_n": len(ev), "conf_correct": int(ev.correct.sum()),
                    "conf_auc_extinction": auc(ev.extinction.to_numpy(), ev.correct.to_numpy()),
                    "conf_auc_g": auc(ev.g.to_numpy(), ev.correct.to_numpy())}
            cdf = pd.read_csv(run_dir / "contacts.csv")
            if len(cdf):
                inv = {}
                tp_pairs = []
                for a, b, nr in zip(cdf.a, cdf.b, cdf.neck_radius):
                    if a in ms["match"] and b in ms["match"]:
                        ga, gb = ms["match"][a], ms["match"][b]
                        tp_pairs.append(((min(ga, gb), max(ga, gb)) in ref, nr))
                tp_pairs = pd.DataFrame(tp_pairs, columns=["true", "neck"])
                res |= {"neck_radius_true_median": float(tp_pairs[tp_pairs.true].neck.median()) if len(tp_pairs) else np.nan,
                        "neck_radius_false_median": float(tp_pairs[~tp_pairs.true].neck.median())
                        if (~tp_pairs.true).any() else np.nan,
                        "contact_area_median": float(cdf.contact_area.median())}
    m, _, _ = evaluate(preds["sf"], gt, tifffile.imread(sfd / SF_MRK).astype(np.int64), rule="dominant",
                       min_gt_voxels=c["min_gt_voxels"], morph_iou=None)
    res |= {f"sf_seedignore_{k}": v for k, v in m.items() if k.startswith(keys) or k in ("prediction_count_evaluable",
                                                                                         "valid_gt_count")}
    out_json.write_text(json.dumps(res, indent=1, default=float), encoding="utf-8")
    return res


def aggregate(rows: list[dict]) -> None:
    from batos_v2.extinction_run import upsert
    OUT.mkdir(parents=True, exist_ok=True)
    df = pd.DataFrame(rows).sort_values(["factor", "crop_id"])
    df.to_csv(OUT / "per_crop.csv", index=False)
    names = ["v4edt", "v4edt_floodface", "v4edt_noface", "v4edt_literal", "v4edt_cores", "hmax", "dyncut", "sf", "sf_seedignore", "oracle_flood"]
    md = ["# Phase 6c — distance-function shapes (v4-EDT) vs baselines vs BA-TOS-SF — tables", "",
          "Generated by `scripts/evaluate_edt_shapes.py`. Size filter off. evaluate_v2 no-marker (fraction 0.50) for "
          "every method; SF also in its seed-ignore protocol. The oracle row uses GT (upper bound, not a method). "
          "Crop-macro and pooled tables are separate.", ""]
    mac, pool = [], []
    for f, d in df.groupby("factor"):
        for n in names:
            if f"{n}_f1_iou050" not in d or d[f"{n}_f1_iou050"].isna().all():
                continue
            d = d.copy()
            r = {"factor": f"{f:g}", "method": LABELS[n], "n": int(d[f"{n}_f1_iou050"].notna().sum())}
            for t in ("025", "050", "075"):
                x = d[f"{n}_f1_iou{t}"]
                r[f"F1@{t}"] = f"{x.mean():.3f} ± {x.std(ddof=1):.3f}"
            r["min F1@050"] = f"{d[f'{n}_f1_iou050'].min():.3f}"
            mac.append(r)
            tp, fp, fn = (int(d[f"{n}_{k}_iou050"].sum()) for k in ("tp", "fp", "fn"))
            pool.append({"factor": f"{f:g}", "method": LABELS[n], "GT": int(d[f"{n}_valid_gt_count"].sum()),
                         "pred": int(d[f"{n}_prediction_count_evaluable"].sum()), "TP": tp, "FP": fp, "FN": fn,
                         "P@0.50": tp / (tp + fp) if tp + fp else np.nan, "R@0.50": tp / (tp + fn) if tp + fn else np.nan,
                         "F1@0.50": f1(tp, fp, fn),
                         "F1@0.75": f1(*(int(d[f"{n}_{k}_iou075"].sum()) for k in ("tp", "fp", "fn")))})
    mac, pool = pd.DataFrame(mac), pd.DataFrame(pool)
    mac.to_csv(OUT / "crop_macro.csv", index=False)
    pool.to_csv(OUT / "pooled.csv", index=False)
    md += ["## Crop-macro F1 (mean ± sample SD)", "", md_table(mac), "", "## Pooled objects", "", md_table(pool), ""]
    sel = []
    for f, d in df.groupby("factor"):
        r = {"factor": f"{f:g}", "valid GT": int(d.oracle_valid_gt.sum()),
             "regional maxima": int(d.run_n_regional_maxima.sum()), "nesting dropped": int(d.run_n_nesting_conflicts_dropped.sum()),
             "selected": int(d.run_n_selected.sum()), "face rejected": int(d.run_n_face_rejected.sum()),
             "instances": int(d.run_n_instances.sum()), "hmax markers": int(d.run_hmax_markers.sum()),
             "dyncut N": int(d.run_dyncut_regions.sum())}
        for n in ("v4edt", "v4edt_floodface", "v4edt_literal", "hmax", "dyncut", "sf"):
            if d[f"{n}_seeded"].isna().all() if f"{n}_seeded" in d else True:
                continue
            r[f"{n} seeded/split"] = f"{int(d[f'{n}_seeded'].sum())} / {int(d[f'{n}_split'].sum())}"
        sel.append(r)
    sel = pd.DataFrame(sel)
    sel.to_csv(OUT / "selection.csv", index=False)
    md += ["## Selection counts and grains seeded / split (sums over crops)", "", md_table(sel, ".0f"), ""]
    con = []
    for f, d in df.groupby("factor"):
        for n in ("v4edt", "v4edt_floodface", "v4edt_noface", "v4edt_literal", "hmax", "dyncut", "sf", "oracle_flood"):
            for refn, lab in (("gt", "GT 6-adj (valid pairs)"), ("authors", "authors ContactPoint (valid pairs)")):
                col = f"{n}_{refn}"
                if f"{col}_tp" not in d or d[f"{col}_tp"].isna().all():
                    continue
                dd = d.dropna(subset=[f"{col}_tp"])
                nref, tp, cnt = (int(dd[f"{col}_{k}"].sum()) for k in ("n_ref", "tp", "n_pred_counted"))
                rec = (dd[f"{col}_recall"] * dd[f"{col}_n_ref"]).sum() / nref if nref else np.nan
                con.append({"factor": f"{f:g}", "method": LABELS[n], "reference": lab, "n_ref": nref,
                            "pred_counted": cnt, "precision": tp / cnt if cnt else np.nan, "recall": rec})
    con = pd.DataFrame(con)
    con.to_csv(OUT / "contacts.csv", index=False)
    md += ["## Contacts (pooled over crops; pairs counted when both instances are matched at IoU > 0.5)", "",
           md_table(con), ""]
    orc = []
    for f, d in df.groupby("factor"):
        pairs = int(d.gt_contact_pairs.sum())
        orc.append({"factor": f"{f:g}", "valid GT": int(d.oracle_valid_gt.sum()),
                    "core IoU>=0.50": d.oracle_core_repr_050.sum() / d.oracle_valid_gt.sum(),
                    "core IoU>=0.75": d.oracle_core_repr_075.sum() / d.oracle_valid_gt.sum(),
                    "median best core IoU": d.oracle_core_best_iou_median.median(),
                    "grains with a >=95% pure core": d.oracle_valid_with_pure_core.sum() / d.oracle_valid_gt.sum(),
                    "oracle flood F1@0.50 (macro)": d.oracle_flood_f1_iou050.mean(),
                    "oracle flood F1@0.75 (macro)": d.oracle_flood_f1_iou075.mean(),
                    "GT contact pairs": pairs, "NO NECK (centre test)": d.oracle_pairs_no_neck.sum() / pairs if pairs else np.nan,
                    "v4edt neck radius true / false contacts (median)":
                        f"{d.neck_radius_true_median.median():.2f} / {d.neck_radius_false_median.median():.2f}"})
    orc = pd.DataFrame(orc)
    orc.to_csv(OUT / "oracle.csv", index=False)
    md += ["## Oracle (GT-based upper bounds on the EDT hierarchy; not methods)", "", md_table(orc), ""]
    insts = pd.concat([pd.read_csv(RUNS / "eval" / f"{r['crop_id']}_instances.csv").assign(factor=r["factor"])
                       for r in rows], ignore_index=True)
    insts = insts[insts.evaluable]
    cf = []
    for f, d in insts.groupby("factor"):
        r = {"factor": f"{f:g}", "instances": len(d), "precision@0.50": d.correct.mean(),
             "AUC extinction": auc(d.extinction.to_numpy(), d.correct.to_numpy()),
             "AUC g": auc(d.g.to_numpy(), d.correct.to_numpy())}
        q = pd.qcut(d.extinction.rank(method="first"), 4, labels=["Q1 (lowest ext)", "Q2", "Q3", "Q4 (highest)"])
        for k, v in d.groupby(q, observed=True).correct.mean().items():
            r[f"precision {k}"] = v
        cf.append(r)
    cf = pd.DataFrame(cf)
    cf.to_csv(OUT / "confidence.csv", index=False)
    md += ["## Per-instance confidence vs correctness (v4edt, instances whose dominant GT is valid or background)", "",
           md_table(cf), ""]
    (OUT / "tables.md").write_text("\n".join(md), encoding="utf-8")
    commit = git_commit()
    ar = []
    for r in rows:
        for n in ("v4edt", "v4edt_floodface", "v4edt_noface", "v4edt_literal", "v4edt_cores", "hmax", "dyncut"):
            if f"{n}_tp_iou050" not in r or pd.isna(r[f"{n}_tp_iou050"]):
                continue
            ar.append({"experiment_id": f"phase6c_edt_shapes_{n}/{r['crop_id']}", "method": f"phase6c_{n}",
                       "model": LABELS[n], "volume": r["scan"], "crop": r["crop_id"], "device": "cpu",
                       "parameters": f"factor={r['factor']:g};size_filter=none;eval=evaluate_v2:no_markers_fraction050",
                       "runtime_seconds": r["run_seconds_method"] if n.startswith("v4edt") else
                       r["run_seconds_hmax"] if n == "hmax" else r["run_seconds_dyncut"],
                       "peak_memory_mb": r["run_peak_memory_mb"],
                       "tp": r[f"{n}_tp_iou050"], "fp": r[f"{n}_fp_iou050"], "fn": r[f"{n}_fn_iou050"],
                       "precision": r[f"{n}_precision_iou050"], "recall": r[f"{n}_recall_iou050"],
                       "f1_025": r[f"{n}_f1_iou025"], "f1_050": r[f"{n}_f1_iou050"], "f1_075": r[f"{n}_f1_iou075"],
                       "ap50": "", "ap75": "", "mean_matched_iou": r[f"{n}_mean_matched_iou050"],
                       "n_pred": r[f"{n}_prediction_count_evaluable"], "n_gt": r[f"{n}_valid_gt_count"],
                       "git_commit": commit, "run_json": str(RUNS / "v4edt" / r["crop_id"] / "run.json"),
                       "memory_run_json": ""})
    upsert(REPO / "results" / "all_runs.csv", ar, ["experiment_id", "method", "parameters"])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--sets", nargs="+", default=["dev", "synth"])
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--no-aggregate", action="store_true")
    a = ap.parse_args(argv)
    cs = [c for c in crops(a.sets) if (not a.only or c["crop_id"] in a.only)
          and (RUNS / "v4edt" / c["crop_id"] / "run.json").exists()]
    with ProcessPoolExecutor(a.workers) as ex:
        rows = list(ex.map(eval_crop, cs))
    if not a.no_aggregate:
        aggregate(rows)
    for r in rows:
        print(r["crop_id"], "  ".join(f"{n} {r[f'{n}_f1_iou050']:.3f}" for n in
                                      ("v4edt", "v4edt_floodface", "v4edt_noface", "v4edt_literal", "hmax",
                                       "dyncut", "sf", "oracle_flood") if f"{n}_f1_iou050" in r),
              f" seeded/split {r['v4edt_seeded']}/{r['v4edt_split']} of {r['oracle_valid_gt']}",
              f" no-neck {r['oracle_pairs_no_neck']}/{r['gt_contact_pairs']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
