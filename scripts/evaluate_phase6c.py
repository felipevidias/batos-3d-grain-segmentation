#!/usr/bin/env python3
r"""Phase 6c on real data (GT used here only): 6c vs BA-TOS-SF (v3) vs Cellpose-SAM, dev (12) and test (52).

6c instances are scored without any face rule in the segmentation (batos_v4.edt_shapes --face-rule flag); whether an
instance is scored is decided by evaluate_v2:
  no_markers_fraction050 : the protocol common to the three methods (prediction ignored if >= 50 % of it is excluded GT);
  markers_dominant       : seed-ignore, 6c seeds = its representative cores (only for methods with seeds: 6c, SF).
Per crop: F1 / TP / FP / FN at IoU .25/.50/.75, mIoU (mean matched IoU at 0.50), HD95 (mean over pairs matched at
0.50, voxels), contacts P/R against the authors' Contacts/ContactPoint list and against GT 6-adjacency, tree size and
wall time. HD95, adjacency and the contact counting are imported from scripts/shape_contacts_cellpose_v3.py, which
produced the stored SF and cpsam_v2 numbers; those are read, not recomputed (results/cellpose/shape/{modes,contacts}.csv,
pairs.csv.gz, results/test_v3, results/v3_scale_test, results/cellpose/runtime.csv).
Runs of 2026-12-03 (face rule = reject) are read through labels_all.tif (labels before the rule) and the cores are
rebuilt from tree.npz; --check-legacy verifies on crop04 that this equals the rerun bit for bit.
Outputs: results/edt_shapes/real/{per_crop.csv, crop_macro.csv, pooled.csv, tables.md}; all_runs.csv rows
phase6c_keepface/<crop>.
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
from run_phase6c import KEPT, RUNS, crops, result_dir  # noqa: E402
from shape_contacts_cellpose_v3 import adjacency, author_contacts, boundary, valid_labels  # noqa: E402

OUT = REPO / "results" / "edt_shapes" / "real"
CACHE = RUNS / "edt_shapes" / "eval_keepface"
SHAPE = REPO / "results" / "cellpose" / "shape"
NAMES = {"6c": "6c (EDT shapes)", "v3": "BA-TOS-SF (v3)", "cellpose:cpsam_v2": "Cellpose-SAM (cpsam_v2)"}
FRAC = dict(rule="fraction", ignore_overlap_threshold=0.50)


def load_6c(d: Path) -> tuple[np.ndarray, np.ndarray]:
    """(instances, cores) of a run, before any face rule."""
    rec = json.loads((d / "run.json").read_text(encoding="utf-8"))
    inst = tifffile.imread(d / "labels_all.tif").astype(np.int64)
    if rec.get("face_rule") == "flag":
        return inst, tifffile.imread(d / "cores.tif").astype(np.int64)
    import higra as hg
    z = np.load(d / "tree.npz")
    tree, rep = hg.Tree(z["parents"].astype(np.int64)), z["rep"]
    lab = np.zeros(tree.num_vertices(), dtype=np.int64)
    lab[rep] = np.arange(1, len(rep) + 1)
    sel = np.zeros(tree.num_vertices(), dtype=bool)
    sel[rep] = True
    lab = np.asarray(hg.propagate_sequential(tree, lab, ~sel), dtype=np.int64)
    return inst, lab[:tree.num_leaves()].reshape(inst.shape)


def hd95_pairs(pred, gt, morph_pairs) -> list[float]:
    pb, gb = ndi.find_objects(pred), ndi.find_objects(gt)
    out = []
    for p, g in morph_pairs:
        sl = tuple(slice(max(0, min(a.start, b.start) - 2), max(a.stop, b.stop) + 2) for a, b in zip(pb[p - 1], gb[g - 1]))
        out.append(boundary(pred[sl] == p, gt[sl] == g)[1])
    return out


def contact_counts(pred, p2g: dict, ref: set) -> dict:
    g2p = {g: p for p, g in p2g.items()}
    padj = adjacency(pred)
    rec = sum(1 for a, b in ref if a in g2p and b in g2p and (min(g2p[a], g2p[b]), max(g2p[a], g2p[b])) in padj)
    cand = [(p2g[a], p2g[b]) for a, b in padj if a in p2g and b in p2g]
    return {"n_ref": len(ref), "tp_rec": rec, "n_cand": len(cand),
            "tp_prec": sum(1 for a, b in cand if (min(a, b), max(a, b)) in ref)}


def eval_crop(c: dict) -> dict:
    from batos_v2.evaluate_v2 import evaluate
    d = result_dir(c)
    cache = CACHE / f"{c['crop_id']}.json"
    if cache.exists():
        return json.loads(cache.read_text(encoding="utf-8"))
    run = json.loads((d / "run.json").read_text(encoding="utf-8"))
    pred, cores = load_6c(d)
    gt = tifffile.imread(c["gt"]).astype(np.int64)
    valid = valid_labels(gt)
    nl = int(gt.size)
    row = {"crop_id": c["crop_id"], "split": c["set"], "specimen": c["scan"][:3], "scan": c["scan"], "method": "6c",
           "tree_internal_nodes": run["n_nodes"] - nl, "tree_total_nodes": run["n_nodes"], "n_candidates": run["n_candidates"],
           "n_instances_total": int(len(np.unique(pred)) - 1), "n_face_flagged": run.get("n_face_flagged", run["n_face_rejected"]),
           "r_granulo": run["r_granulo"], "seconds": run["seconds_method"], "peak_memory_mb": run["peak_memory_mb"],
           "run_json": str(d / "run.json"), "legacy_run": d.parent == KEPT}
    pre = c["prep"] / c["crop_id"] / "prep.json"
    row["prep_json"] = str(pre)
    m, _, morph = evaluate(pred, gt, None, morph_iou=0.50, **FRAC)
    keys = ("tp_", "fp_", "fn_", "f1_", "precision_", "recall_", "mean_matched", "prediction_count", "valid_gt", "n_pred")
    row |= {k: v for k, v in m.items() if k.startswith(keys)}
    s, _, _ = evaluate(pred, gt, cores, rule="dominant", morph_iou=None)
    row |= {f"seedignore_{k}": v for k, v in s.items() if k.startswith(keys)}
    p2g = dict(zip(morph.prediction_label.astype(int), morph.gt_label.astype(int))) if len(morph) else {}
    hd = hd95_pairs(pred, gt, p2g.items())
    row |= {"hd95_sum": float(np.sum(hd)), "hd95_n": len(hd), "hd95_mean": float(np.mean(hd)) if hd else np.nan,
            "hd95_median": float(np.median(hd)) if hd else np.nan}
    refs = {"gt6": {p for p in adjacency(gt) if p[0] in valid and p[1] in valid}}
    au = author_contacts(c["scan"])
    if au is not None:
        sub = au[au.a.isin(valid) & au.b.isin(valid)]
        refs["authors"] = {(int(min(a, b)), int(max(a, b))) for a, b in zip(sub.a, sub.b)}
    for n, ref in refs.items():
        row |= {f"{n}_{k}": v for k, v in contact_counts(pred, p2g, ref).items()}
    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps(row, indent=1, default=float), encoding="utf-8")
    return row


def stored(ids: list[str]) -> pd.DataFrame:
    """SF and cpsam_v2 rows in the same columns, from the stored result tables."""
    mo = pd.read_csv(SHAPE / "modes.csv")
    mo = mo[(mo["mode"] == "no_markers_fraction050") & mo.crop_id.isin(ids)].drop(columns="mode")
    hd = pd.read_csv(SHAPE / "pairs.csv.gz").groupby(["crop_id", "method"]).hd95.agg(
        hd95_sum="sum", hd95_n="size", hd95_mean="mean", hd95_median="median").reset_index()
    out = mo.merge(hd, on=["crop_id", "method"], how="left")
    co = pd.read_csv(SHAPE / "contacts.csv")
    for tag, ref in (("gt6", "GT 6-adj"), ("authors", "authors")):
        x = co[(co.reference == ref) & (co.method != "GT (6-adj)")][["crop_id", "method", "n_ref", "tp", "n_pred_pairs", "tp_precision"]]
        x.columns = ["crop_id", "method", f"{tag}_n_ref", f"{tag}_tp_rec", f"{tag}_n_cand", f"{tag}_tp_prec"]
        out = out.merge(x, on=["crop_id", "method"], how="left")
    si = []
    for f in ("results/test_v3/per_crop_all_modes.csv", "results/v3_scale_test/per_crop_all_modes.csv"):
        x = pd.read_csv(REPO / f)
        if "factor" in x:
            x = x[x.factor == 1.0]
        x = x[(x.method == "v3") & (x.route == "BA-TOS_sel") & (x.size_filter == "none")]
        # consistency of the two stored sources for SF in the common protocol
        chk = x[x["mode"] == "no_markers_fraction050"].merge(mo[mo.method == "v3"], on="crop_id")
        if not (chk.tp_iou050_x == chk.tp_iou050_y).all() or not (chk.fp_iou050_x == chk.fp_iou050_y).all():
            raise RuntimeError(f"stored SF results disagree: {f}")
        x = x[x["mode"] == "markers_dominant"]
        cols = [k for k in x if k.startswith(("tp_", "fp_", "fn_", "f1_"))]
        si.append(x[["crop_id", *cols]].rename(columns={k: f"seedignore_{k}" for k in cols}).assign(method="v3"))
    out = out.merge(pd.concat(si), on=["crop_id", "method"], how="left")
    rt = pd.read_csv(REPO / "results/cellpose/runtime.csv")
    rt = rt[rt.method == "cellpose:cpsam_v2"].set_index("crop_id").seconds
    sf = pd.concat([pd.read_csv(REPO / "results/test_v3/crop_info.csv")[["crop_id", "v3_seconds"]],
                    pd.read_csv(REPO / "results/v3_scale_test/crop_info.csv").query("factor == 1")[["crop_id", "v3_seconds"]]]
                   ).set_index("crop_id").v3_seconds
    out["seconds"] = [rt.get(c) if m != "v3" else sf.get(c) for c, m in zip(out.crop_id, out.method)]
    return out


def scopes(d: pd.DataFrame):
    yield "dev (12)", d[d.split == "dev"]
    t = d[d.split == "test"]
    if len(t):
        yield "test (all 52)" if t.crop_id.nunique() == 52 else f"test ({t.crop_id.nunique()} crops)", t
        for s in sorted(t.specimen.unique()):
            yield f"test {s}", t[t.specimen == s]


def ratio(a, b):
    return a / b if b else np.nan


def summarize(d: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    mac, pool = [], []
    for sc, g in scopes(d):
        for m in NAMES:
            x = g[g.method == m]
            if x.empty:
                continue
            f = lambda col: f"{x[col].mean():.3f} ± {x[col].std(ddof=1):.3f}"  # noqa: E731
            seeds = x.seedignore_f1_iou050.notna().all()
            mac.append({"scope": sc, "method": NAMES[m], "n": len(x), "F1@0.50": f("f1_iou050"), "F1@0.75": f("f1_iou075"),
                        "min F1@0.50": f"{x.f1_iou050.min():.3f}", "F1@0.50 seed-ignore": f("seedignore_f1_iou050") if seeds else "n/a",
                        "mIoU": f("mean_matched_iou050"), "HD95": f("hd95_mean"), "s/crop (mean)": f"{x.seconds.mean():.0f}"})
            T = {k: int(x[f"{k}_iou050"].sum()) for k in ("tp", "fp", "fn")}
            T7 = {k: int(x[f"{k}_iou075"].sum()) for k in ("tp", "fp", "fn")}
            S = x[[f"seedignore_{k}_iou050" for k in ("tp", "fp", "fn")]].sum().tolist() if seeds else None
            F = lambda a, b, c: ratio(2 * a, 2 * a + b + c)  # noqa: E731
            au = x[x.authors_n_ref.notna()]
            pool.append({"scope": sc, "method": NAMES[m], "GT": T["tp"] + T["fn"], "TP": T["tp"], "FP": T["fp"], "FN": T["fn"],
                         "F1@0.50": F(*T.values()), "F1@0.75": F(*T7.values()), "F1@0.50 seed-ignore": F(*S) if S else np.nan,
                         "mIoU": ratio((x.mean_matched_iou050 * x.tp_iou050).sum(), T["tp"]),
                         "HD95": ratio(x.hd95_sum.sum(), x.hd95_n.sum()),
                         "contacts P (authors)": ratio(au.authors_tp_prec.sum(), au.authors_n_cand.sum()),
                         "contacts R (authors)": ratio(au.authors_tp_rec.sum(), au.authors_n_ref.sum()),
                         "contacts P (GT 6-adj)": ratio(x.gt6_tp_prec.sum(), x.gt6_n_cand.sum()),
                         "contacts R (GT 6-adj)": ratio(x.gt6_tp_rec.sum(), x.gt6_n_ref.sum())})
    return pd.DataFrame(mac), pd.DataFrame(pool)


def md_table(d: pd.DataFrame) -> str:
    fmt = lambda v: "n/a" if isinstance(v, float) and np.isnan(v) else f"{v:.3f}" if isinstance(v, float) else str(v)  # noqa: E731
    return "\n".join(["| " + " | ".join(d.columns) + " |", "|" + "---|" * len(d.columns)]
                     + ["| " + " | ".join(fmt(v) for v in r) + " |" for r in d.itertuples(index=False)])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--set", nargs="+", default=["dev"], dest="sets")
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--no-aggregate", action="store_true")
    ap.add_argument("--check-legacy", action="store_true")
    a = ap.parse_args(argv)
    if a.check_legacy:
        c = "EFRGP01_00_crop04"
        o, n = load_6c(KEPT / c), load_6c(RUNS / "edt_shapes" / "v4edt_keepface" / c)
        print("legacy labels == rerun:", np.array_equal(o[0], n[0]), " legacy cores == rerun:", np.array_equal(o[1], n[1]))
    cs = [c for c in crops(a.sets) if not a.only or c["crop_id"] in a.only]
    missing = [c["crop_id"] for c in cs if result_dir(c) is None]
    if missing:
        raise SystemExit(f"6c output missing for {len(missing)} crops: {missing}")
    with ProcessPoolExecutor(a.workers) as ex:
        rows = list(ex.map(eval_crop, cs))
    for r in rows:
        print(f"{r['crop_id']} F1@.5 {r['f1_iou050']:.3f} (TP {r['tp_iou050']:.0f} FP {r['fp_iou050']:.0f} FN {r['fn_iou050']:.0f}) "
              f"seed-ignore {r['seedignore_f1_iou050']:.3f} (FP {r['seedignore_fp_iou050']:.0f} FN {r['seedignore_fn_iou050']:.0f}) "
              f"mIoU {r['mean_matched_iou050']:.3f} HD95 {r['hd95_mean']:.2f} nodes {r['tree_internal_nodes']} {r['seconds']}s")
    if a.no_aggregate:
        return 0
    from batos_v2.extinction_run import upsert
    from evaluate_tos_shapes import git_commit
    six = pd.DataFrame(rows)
    st = stored(six.crop_id.tolist())
    for m in ("v3", "cellpose:cpsam_v2"):
        lack = set(six.crop_id) - set(st[st.method == m].crop_id)
        if lack:
            raise SystemExit(f"no stored {m} result for {sorted(lack)}")
    d = pd.concat([six, st], ignore_index=True)
    for t in ("authors", "gt6"):
        d[f"contacts_{t}_precision"] = d[f"{t}_tp_prec"] / d[f"{t}_n_cand"].where(d[f"{t}_n_cand"] > 0)
        d[f"contacts_{t}_recall"] = d[f"{t}_tp_rec"] / d[f"{t}_n_ref"].where(d[f"{t}_n_ref"] > 0)
    OUT.mkdir(parents=True, exist_ok=True)
    d.sort_values(["split", "crop_id", "method"]).to_csv(OUT / "per_crop.csv", index=False)
    mac, pool = summarize(d)
    mac.to_csv(OUT / "crop_macro.csv", index=False)
    pool.to_csv(OUT / "pooled.csv", index=False)
    w = d.pivot(index="crop_id", columns="method")
    pc = []
    for c in six.crop_id:
        r = {"crop": c}
        for lab, col in (("F1@0.50", "f1_iou050"), ("mIoU", "mean_matched_iou050"), ("HD95", "hd95_mean")):
            r[f"{lab} 6c / SF / CP"] = " / ".join(f"{w.loc[c, (col, m)]:.3f}" for m in NAMES)
        for m, l in (("6c", "6c"), ("v3", "SF"), ("cellpose:cpsam_v2", "CP")):
            r[f"contacts P/R {l}"] = f"{w.loc[c, ('contacts_authors_precision', m)]:.2f}/{w.loc[c, ('contacts_authors_recall', m)]:.2f}"
        x = six.set_index("crop_id").loc[c]
        r |= {"tree nodes (internal)": int(x.tree_internal_nodes), "6c s": f"{x.seconds:.0f}"}
        pc.append(r)
    md = ["# Phase 6c on real data — 6c vs BA-TOS-SF vs Cellpose-SAM", "",
          "Generated by `scripts/evaluate_phase6c.py`. Size filter off; common protocol evaluate_v2 no-marker, fraction 0.50. "
          "Seed-ignore exists only for methods with seeds. mIoU = mean matched IoU at 0.50; HD95 in voxels, over matched pairs. "
          "Contacts are counted between matched instances. The authors' ContactPoint list is a strict subset of GT 6-adjacency "
          "(the GT labels themselves reach only P 0.62–0.67 against it), so P (authors) has that ceiling.", "",
          "## Crop-macro (mean ± sample SD)", "", md_table(mac), "", "## Pooled objects", "", md_table(pool), "",
          "## Per crop (contacts vs the authors' lists)", "", md_table(pd.DataFrame(pc)), ""]
    (OUT / "tables.md").write_text("\n".join(md), encoding="utf-8")
    commit = git_commit()
    upsert(REPO / "results" / "all_runs.csv", [
        {"experiment_id": f"phase6c_keepface/{r['crop_id']}", "method": "phase6c_keepface", "model": NAMES["6c"],
         "volume": r["scan"], "crop": r["crop_id"], "device": "cpu",
         "parameters": f"split={r['split']};face_rule=flag;size_filter=none;eval=evaluate_v2:no_markers_fraction050",
         "runtime_seconds": r["seconds"], "peak_memory_mb": r["peak_memory_mb"], "tp": r["tp_iou050"], "fp": r["fp_iou050"],
         "fn": r["fn_iou050"], "precision": r["precision_iou050"], "recall": r["recall_iou050"], "f1_025": r["f1_iou025"],
         "f1_050": r["f1_iou050"], "f1_075": r["f1_iou075"], "ap50": "", "ap75": "",
         "mean_matched_iou": r["mean_matched_iou050"], "n_pred": r["prediction_count_evaluable"], "n_gt": r["valid_gt_count"],
         "git_commit": commit, "run_json": r["run_json"], "memory_run_json": ""} for r in rows],
        ["experiment_id", "method", "parameters"])
    print(mac.to_string(), "\n", pool.to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
