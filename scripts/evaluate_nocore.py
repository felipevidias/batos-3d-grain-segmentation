#!/usr/bin/env python3
r"""E3 dark-core ablation, step 3: evaluate 6c-v2, BA-TOS-SF (v3) and Cellpose-SAM (cpsam_v2) on the original and the core-free
crops (dev 12 + test 52) with the same code, and type the errors of crops that drop.

Predictions:
  6c-v2        original  runs\edt_shapes\fixes\a0.1_b8_s0.93_m0.1vg\<crop>\labels_all.tif ; core-free runs\nocore\6c\<same>\<crop>
  BA-TOS-SF    original  v3 run (dev runs\v3_scale_test\runs\v3\x1, test runs\test_protocol\v3) e23c/.../batos_selective_distance_c1.tif;
               core-free runs\nocore\sf\<crop>\<same>. FAILED / EMPTY / missing segmentation = empty prediction (as the stored SF numbers).
  Cellpose-SAM original  runs\cellpose\cpsam_v2\<crop>\labels.tif ; core-free runs\cellpose\nocore_cpsam_v2\<crop>\labels.tif
Metrics (GT of the original crop; the fill does not change GT): evaluate_v2 no-marker (fraction 0.50) F1/TP/FP/FN at .25/.50/.75 and mIoU;
contacts P/R vs the authors' ContactPoint lists and vs GT 6-adjacency (evaluate_phase6c.contact_counts); split = valid GT grain with
>= 2 instances each >= 10 % of the grain and > 50 % inside it; merge = valid grain covered >= 50 % by an instance that covers >= 50 % of
another valid grain (evaluate_synth_shapes.over_under, partner_valid). FN typing at IoU 0.50: merge if the grain is in a merge, else
split if split, else missed; FP typing: fragment if > 50 % of the instance lies in one valid GT grain, else spurious.
The original-crop F1 is checked against the stored values (results/edt_shapes/real/per_crop.csv, fixes/grid_{vmin,6cv2}.csv).
Outputs: results/nocore/{per_crop.csv, crop_macro.csv, pooled.csv, drops.csv, tables.md}. Cache: runs\nocore\eval\<method>_<cond>\<crop>.json.
Batos env: python -I scripts\evaluate_nocore.py --workers 3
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

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "scripts"), str(REPO / "src")]
from run_phase6c import RUNS  # noqa: E402

OUT = REPO / "results" / "nocore"
CACHE = RUNS / "nocore" / "eval"
V6C = "a0.1_b8_s0.93_m0.1vg"
SEG = Path("e23c") / "watershed" / "segmentations" / "batos_selective_distance_c1.tif"
SF_ORIG = {"dev": RUNS / "v3_scale_test/runs/v3/x1", "test": RUNS / "test_protocol/v3"}
METHODS = {"6c-v2": "6c-v2 (batos-6c-v2)", "sf": "BA-TOS-SF (v3)", "cpsam": "Cellpose-SAM (cpsam_v2)"}
FRAC = dict(rule="fraction", ignore_overlap_threshold=0.50)


def pred_path(method: str, cond: str, c: dict) -> Path | None:
    cid = c["crop_id"]
    if method == "6c-v2":
        return (RUNS / "edt_shapes/fixes" / V6C if cond == "original" else RUNS / "nocore/6c" / V6C) / cid / "labels_all.tif"
    if method == "sf":
        d = (SF_ORIG[c["set"]] if cond == "original" else RUNS / "nocore/sf") / cid
        if not any((d / n).exists() for n in ("DONE", "EMPTY", "FAILED.json")):
            raise SystemExit(f"SF run of {cid} ({cond}) not finished: {d}")
        return d / SEG if (d / SEG).exists() else None  # EMPTY / FAILED -> empty prediction
    return RUNS / "cellpose" / ("cpsam_v2" if cond == "original" else "nocore_cpsam_v2") / cid / "labels.tif"


def eval_one(job: tuple[str, str, dict]) -> dict:
    method, cond, c = job
    cache = CACHE / f"{method}_{cond}" / f"{c['crop_id']}.json"
    if cache.exists():
        return json.loads(cache.read_text(encoding="utf-8"))
    from batos_v2.evaluate_v2 import evaluate
    from evaluate_phase6c import contact_counts
    from evaluate_synth_shapes import joint, over_under
    from shape_contacts_cellpose_v3 import adjacency, author_contacts, valid_labels
    gt = tifffile.imread(c["gt"]).astype(np.int64)
    p = pred_path(method, cond, c)
    if p is not None and not p.exists() and method != "sf":
        raise SystemExit(f"missing prediction {p}")
    pred = tifffile.imread(p).astype(np.int64) if p is not None else np.zeros_like(gt)
    valid = valid_labels(gt)
    m, _, morph = evaluate(pred, gt, None, morph_iou=0.50, **FRAC)
    keys = ("tp_", "fp_", "fn_", "f1_", "precision_", "recall_", "mean_matched", "valid_gt", "prediction_count")
    row = {"method": method, "condition": cond, "crop_id": c["crop_id"], "set": c["set"], "specimen": c["crop_id"][:3],
           "empty_prediction": p is None, "pred": str(p)} | {k: v for k, v in m.items() if k.startswith(keys)}
    p2g = dict(zip(morph.prediction_label.astype(int), morph.gt_label.astype(int))) if len(morph) else {}
    ref = {q for q in adjacency(gt) if q[0] in valid and q[1] in valid}
    row |= {f"gt6_{k}": v for k, v in contact_counts(pred, p2g, ref).items()}
    au = author_contacts(c["scan"])
    if au is not None:
        sub = au[au.a.isin(valid) & au.b.isin(valid)]
        aref = {(int(min(a, b)), int(max(a, b))) for a, b in zip(sub.a, sub.b)}
        row |= {f"authors_{k}": v for k, v in contact_counts(pred, p2g, aref).items()}
    over, merge = over_under(pred, gt, valid, partner_valid=True)
    row |= {"split_grains": len(over), "merged_grains": len(merge)}
    matched = set(p2g.values())
    fn = [g for g in valid if g not in matched]
    row |= {"fn_merge": sum(g in merge for g in fn), "fn_split": sum(g in over and g not in merge for g in fn),
            "fn_missed": sum(g not in merge and g not in over for g in fn), "fn_typed": len(fn)}
    j = joint(pred, gt)
    unmatched = set(np.unique(pred[pred > 0]).tolist()) - set(p2g)
    excl = j[(j.g > 0) & ~j.g.isin(valid)].groupby("p").fp.sum()  # fraction of the instance on excluded GT
    fp_inst = {q for q in unmatched if excl.get(q, 0.0) < 0.5}  # evaluate_v2 fraction rule: >= 50 % excluded -> ignored
    frag = {int(q) for q in j[(j.fp > 0.5) & j.g.isin(valid)].p}
    row |= {"fp_inst_fragment": len(fp_inst & frag), "fp_inst_other": len(fp_inst - frag),
            "fp_typing_matches": len(fp_inst) == row["fp_iou050"]}
    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps(row, indent=1, default=float), encoding="utf-8")
    return row


def stored_original() -> pd.DataFrame:
    old = pd.read_csv(REPO / "results/edt_shapes/real/per_crop.csv")
    old = old[old.method.isin(["v3", "cellpose:cpsam_v2"])].replace({"method": {"v3": "sf", "cellpose:cpsam_v2": "cpsam"}})
    fx = REPO / "results/edt_shapes/fixes"
    v2 = pd.concat([pd.read_csv(fx / "grid_vmin.csv").query("variant == @V6C and set == 'dev'"), pd.read_csv(fx / "grid_6cv2.csv")])
    v2 = v2.assign(method="6c-v2")
    return pd.concat([old[["method", "crop_id", "f1_iou050"]], v2[["method", "crop_id", "f1_iou050"]]], ignore_index=True)


def ratio(a, b):
    return a / b if b else np.nan


def tables(d: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    macro, pooled = [], []
    for s in ("dev", "test"):
        for m in METHODS:
            for cond in ("original", "core-free"):
                x = d[(d.set == s) & (d.method == m) & (d.condition == cond)]
                macro.append({"set": s, "method": METHODS[m], "crops": cond, "n": len(x),
                              "F1@0.50": f"{x.f1_iou050.mean():.3f} ± {x.f1_iou050.std(ddof=1):.3f}", "min F1@0.50": f"{x.f1_iou050.min():.3f}",
                              "mIoU": f"{x.mean_matched_iou050.mean():.3f}", "empty predictions": int(x.empty_prediction.sum())})
                tp, fp, fn = (int(x[k].sum()) for k in ("tp_iou050", "fp_iou050", "fn_iou050"))
                pooled.append({"set": s, "method": METHODS[m], "crops": cond, "TP / FP / FN": f"{tp} / {fp} / {fn}",
                               "F1@0.50": f"{2 * tp / (2 * tp + fp + fn):.4f}",
                               "contacts vs authors P / R": f"{ratio(x.authors_tp_prec.sum(), x.authors_n_cand.sum()):.3f} / {ratio(x.authors_tp_rec.sum(), x.authors_n_ref.sum()):.3f}",
                               "contacts vs GT 6-adj. P / R": f"{ratio(x.gt6_tp_prec.sum(), x.gt6_n_cand.sum()):.3f} / {ratio(x.gt6_tp_rec.sum(), x.gt6_n_ref.sum()):.3f}",
                               "FN missed / merge / split": f"{int(x.fn_missed.sum())} / {int(x.fn_merge.sum())} / {int(x.fn_split.sum())}",
                               "split grains": int(x.split_grains.sum()), "merged grains": int(x.merged_grains.sum())})
    return pd.DataFrame(macro), pd.DataFrame(pooled)


def md(t: pd.DataFrame) -> str:
    return "\n".join(["| " + " | ".join(t.columns) + " |", "|" + "---|" * len(t.columns)]
                     + ["| " + " | ".join(str(v) for v in r) + " |" for r in t.itertuples(index=False)])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--workers", type=int, default=3)
    a = ap.parse_args(argv)
    from run_nocore import crops
    cs = crops(["dev", "test"])
    jobs = [(m, cond, c) for m in METHODS for cond in ("original", "core-free") for c in cs]
    with ProcessPoolExecutor(a.workers) as ex:
        d = pd.DataFrame(list(ex.map(eval_one, jobs, chunksize=2)))
    st = stored_original().merge(d[d.condition == "original"][["method", "crop_id", "f1_iou050"]], on=["method", "crop_id"],
                                 suffixes=("_stored", ""), validate="one_to_one")
    bad = st[(st.f1_iou050 - st.f1_iou050_stored).abs() > 1e-9]
    if len(st) != 3 * len(cs) or len(bad):
        raise SystemExit(f"original-crop F1 does not reproduce the stored values ({len(st)} compared):\n{bad}")
    OUT.mkdir(parents=True, exist_ok=True)
    d.to_csv(OUT / "per_crop.csv", index=False)
    macro, pooled = tables(d)
    macro.to_csv(OUT / "crop_macro.csv", index=False)
    pooled.to_csv(OUT / "pooled.csv", index=False)
    w = d.pivot_table(index=["method", "set", "crop_id"], columns="condition",
                      values=["f1_iou050", "tp_iou050", "fp_iou050", "fn_iou050", "fn_missed", "fn_merge", "fn_split",
                              "fp_inst_fragment", "fp_inst_other", "split_grains", "merged_grains"])
    w.columns = [f"{a}_{'nc' if b == 'core-free' else 'orig'}" for a, b in w.columns]
    w = w.reset_index()
    w["delta_f1"] = w.f1_iou050_nc - w.f1_iou050_orig
    for k in ("fn_iou050", "fp_iou050", "fn_missed", "fn_merge", "fn_split", "fp_inst_fragment", "fp_inst_other", "split_grains", "merged_grains"):
        w[f"d_{k}"] = w[f"{k}_nc"] - w[f"{k}_orig"]
    drops = w[w.delta_f1 < -0.02].sort_values(["method", "delta_f1"])
    drops.to_csv(OUT / "drops.csv", index=False)
    dsum = w.groupby(["method", "set"]).delta_f1.agg(["mean", "min", "max", lambda x: int((x < -0.02).sum())]).rename(
        columns={"<lambda_0>": "crops_drop_gt_0.02"}).reset_index()
    txt = ("### Crop-macro F1@0.50 (mean ± sample SD) and mIoU\n\n" + md(macro) + "\n\n### Pooled\n\n" + md(pooled)
           + "\n\n### Per-crop ΔF1@0.50 (core-free − original)\n\n" + md(dsum.round(4))
           + "\n\n### Crops dropping by more than 0.02 F1@0.50\n\n"
           + (md(drops[["method", "set", "crop_id", "f1_iou050_orig", "f1_iou050_nc", "delta_f1", "d_fn_iou050", "d_fn_missed",
                        "d_fn_merge", "d_fn_split", "d_fp_iou050", "d_fp_inst_fragment", "d_fp_inst_other"]].round(4))
              if len(drops) else "none") + "\n")
    (OUT / "tables.md").write_text(txt, encoding="utf-8")
    print(txt)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
