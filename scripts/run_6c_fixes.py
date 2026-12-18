#!/usr/bin/env python3
r"""Phase 6c selector fixes (F1 height floor alpha, F2 volume cap beta): run variants and evaluate them.

Variants are named a<alpha>[_b<beta>] (batos_v4.edt_shapes --selector height --alpha A [--beta B] --face-rule flag
--no-baselines) or v_b<beta> (frozen volume selector plus the F2 cap); the tree, the mask and the prep are those of the frozen 6c, prep folders are reused as they are.
Output: C:\BA_TOS_DATA\runs\edt_shapes\fixes\<variant>\<crop_id>\ ; resume-safe (run.json = done, partial folder deleted);
memory admission as run_phase6c (summed expected peak <= --ram-gb).
Sets: dev (12), test (52), pairs (40 synthetic pairs packs), ellipsoids (50 synthetic ellipsoid packs), collapsed (the
two synthetic packs where frozen 6c collapsed), or explicit ids with --only.
Evaluation (GT read only here), cached per variant and crop in runs\edt_shapes\fixes\eval\<variant>\<crop>.json:
  real crops : evaluate_v2 no-marker (fraction 0.50) F1/TP/FP/FN at .25/.50/.75, mIoU, seed-ignore (cores as seeds), HD95,
               contacts vs GT 6-adjacency and vs the authors' ContactPoint lists, face merges (batos_v2.face_merge).
  synthetic  : evaluate_v2 no-marker F1, over / under / under_valid (scripts/evaluate_synth_shapes.over_under), grains with
               >= 2 selected cores, face merges.
Commands:  run  --variants a0.1 a0.2 --set dev pairs ellipsoids
           eval --variants ... --set ... [--tag NAME]  -> results/edt_shapes/fixes/grid_<tag>.csv
           pick-convexity --tag f1b (F1b rule: as F1 plus dev FP = FN = 0 at IoU 0.50, as frozen 6c)
           solidity --variants a0.1_b8_s0.95 --set dev pairs ellipsoids  -> solidity_<variant>.csv (merge nodes vs GT)
           pick-alpha --tag f1   (F1 rule: pairs F1 = 1.00 on every pairs pack and 0 over-segmented ellipsoid grains;
                                  fails loudly if no alpha satisfies both)
Batos env: python -I scripts\run_6c_fixes.py run --variants a0.1 a0.2 a0.3 a0.4 --set dev pairs ellipsoids
"""
from __future__ import annotations

import argparse
import json
import re
import shutil
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "scripts"), str(REPO / "src")]
from run_phase6c import PEAK_GB, RUNS, Budget, call, crops, log  # noqa: E402

ROOT = RUNS / "edt_shapes" / "fixes"
OUT = REPO / "results" / "edt_shapes" / "fixes"
COLLAPSED = ["ellipsoid_ar1_s0_core", "ellipsoid_ar1p3_s3_nocore"]
FRAC = dict(rule="fraction", ignore_overlap_threshold=0.50)


def parse_variant(v: str) -> tuple[float | None, float | None, float | None]:
    """a<alpha>[_b<beta>][_s<solidity>] = height selector (+ cap, + F1b convexity tie-break); v_b<beta> = frozen volume
    selector with the F2 cap only."""
    m = re.fullmatch(r"(?:a([0-9.]+)|v)(?:_b([0-9.]+))?(?:_s([0-9.]+))?(?:_m([0-9.]+(?:vg)?))?", v)
    if not m or v == "v" or (m.group(3) and not m.group(1)):
        raise ValueError(f"variant {v!r} is not a<alpha>[_b<beta>][_s<S>][_m<V|fvg>] or v_b<beta>")
    fl = lambda x: float(x) if x else None  # noqa: E731
    return fl(m.group(1)), fl(m.group(2)), fl(m.group(3))


def min_instance_of(v: str) -> str | None:
    m = re.search(r"_m([0-9.]+(?:vg)?)$", v)
    return m.group(1) if m else None


def select(sets: list[str], only: list[str] | None) -> list[dict]:
    real = [s for s in sets if s in ("dev", "test")]
    syn = [s for s in sets if s in ("pairs", "ellipsoids", "collapsed", "synth")]
    bad = set(sets) - set(real) - set(syn)
    if bad:
        raise ValueError(f"unknown set(s) {bad}")
    out = crops(real) if real else []
    if syn:
        allsyn = crops(["synth_shapes"])
        keep = lambda c: (("pairs" in syn and c["family"] == "pairs") or ("ellipsoids" in syn and c["family"] == "ellipsoid")  # noqa: E731
                          or ("collapsed" in syn and c["crop_id"] in COLLAPSED) or "synth" in syn)
        out += [c for c in allsyn if keep(c)]
    if only:
        out = [c for c in out if c["crop_id"] in only]
    ids = [c["crop_id"] for c in out]
    if len(ids) != len(set(ids)):
        out = list({c["crop_id"]: c for c in out}.values())
    if not out:
        raise SystemExit("no crops selected")
    return out


def run_one(c: dict, variant: str, bud: Budget) -> str:
    alpha, beta, conv = parse_variant(variant)
    cid, scale = c["crop_id"], max(c["n_vox"] / 200 ** 3, 0.09)
    out = ROOT / variant
    d = out / cid
    if (d / "run.json").exists():
        return "kept"
    pj = c["prep"] / cid / "prep.json"
    if not pj.exists():
        raise SystemExit(f"{cid}: prep missing ({pj}); run scripts/run_phase6c.py first")
    if d.exists():
        shutil.rmtree(d)
    r = json.loads(pj.read_text(encoding="utf-8"))["r_granulo"]
    args = ["--crop-id", cid, "--openrec", c["prep"] / cid / "openrec_flat.tif", "--gray", c["gray"], "--r-granulo", r,
            "--sf-markers", c["sf"] / "e11/watershed/normalized_markers/tos_e11_min.tif", "--out", out, "--no-baselines",
            "--face-rule", "flag"]
    args += ["--selector", "volume"] if alpha is None else ["--selector", "height", "--alpha", alpha]
    if beta is not None:
        args += ["--beta", beta]
    if conv is not None:
        args += ["--convexity", conv]
    if min_instance_of(variant) is not None:
        args += ["--min-instance", min_instance_of(variant)]
    try:
        bud.run(PEAK_GB["6c"] * scale, lambda: call("batos_v4.edt_shapes", args, ROOT / "logs" / f"{variant}_{cid}.log"))
    except subprocess.CalledProcessError as e:
        log(f"{variant} {cid} FAILED: {e}")
        return "failed"
    rec = json.loads((d / "run.json").read_text(encoding="utf-8"))
    log(f"{variant} {cid} {rec['seconds_total']}s instances {rec['n_instances']} peak {rec['peak_memory_mb']} MB")
    return "ok"


def eval_one(job: tuple[dict, str]) -> dict:
    c, variant = job
    cache = ROOT / "eval" / variant / f"{c['crop_id']}.json"
    if cache.exists():
        return json.loads(cache.read_text(encoding="utf-8"))
    from batos_v2.face_merge import evaluate_with_face_merges
    from evaluate_phase6c import contact_counts, hd95_pairs
    from shape_contacts_cellpose_v3 import adjacency, author_contacts, valid_labels
    alpha, beta, conv = parse_variant(variant)
    d = ROOT / variant / c["crop_id"]
    run = json.loads((d / "run.json").read_text(encoding="utf-8"))
    pred = tifffile.imread(d / "labels_all.tif").astype(np.int64)
    cores = tifffile.imread(d / "cores.tif").astype(np.int64)
    gt = tifffile.imread(c["gt"]).astype(np.int64)
    valid = valid_labels(gt)
    row = {"variant": variant, "alpha": alpha, "beta": beta, "convexity": conv, "min_instance": min_instance_of(variant),
           "v_min": run.get("v_min"), "n_dropped_small": run.get("n_dropped_small"), "crop_id": c["crop_id"], "set": c["set"],
           "family": c.get("family", "real"), "condition": c.get("condition", c.get("scan", "")[:3]),
           "aspect_ratio": c.get("aspect_ratio"), "neck": c.get("neck"), "dark_core": c.get("dark_core"),
           "r_granulo": run["r_granulo"], "height_threshold": run["height_threshold"], "v_max": run["v_max"],
           "n_candidates": run["n_candidates"], "n_regional_maxima": run["n_regional_maxima"], "n_instances": run["n_instances"],
           "tree_internal_nodes": run["n_internal_nodes"], "n_merge_nodes_tested": run.get("n_merge_nodes_tested"),
           "n_merge_nodes_convex": run.get("n_merge_nodes_convex"), "seconds": run["seconds_method"],
           "peak_memory_mb": run.get("peak_memory_mb"), "run_json": str(d / "run.json")}
    keys = ("tp_", "fp_", "fn_", "f1_", "precision_", "recall_", "mean_matched", "prediction_count", "valid_gt", "face_merge")
    m, _, morph = evaluate_with_face_merges(pred, gt, None, morph_iou=0.50, **FRAC)
    row |= {k: v for k, v in m.items() if k.startswith(keys)}
    p2g = dict(zip(morph.prediction_label.astype(int), morph.gt_label.astype(int))) if len(morph) else {}
    ref = {p for p in adjacency(gt) if p[0] in valid and p[1] in valid}
    row |= {f"gt6_{k}": v for k, v in contact_counts(pred, p2g, ref).items()}
    if c["set"] in ("dev", "test"):
        from batos_v2.evaluate_v2 import evaluate
        s, _, _ = evaluate(pred, gt, cores, rule="dominant", morph_iou=None)
        row |= {f"seedignore_{k}": v for k, v in s.items() if k.startswith(keys)}
        hd = hd95_pairs(pred, gt, p2g.items())
        row |= {"hd95_sum": float(np.sum(hd)), "hd95_n": len(hd), "hd95_mean": float(np.mean(hd)) if hd else np.nan}
        au = author_contacts(c["scan"])
        if au is not None:
            sub = au[au.a.isin(valid) & au.b.isin(valid)]
            aref = {(int(min(a, b)), int(max(a, b))) for a, b in zip(sub.a, sub.b)}
            row |= {f"authors_{k}": v for k, v in contact_counts(pred, p2g, aref).items()}
    else:
        from evaluate_synth_shapes import joint, over_under
        over, under = over_under(pred, gt, valid)
        row |= {"over": len(over), "under": len(under), "under_valid": len(over_under(pred, gt, valid, partner_valid=True)[1])}
        j = joint(cores, gt)
        own = j[j.fp > 0.5].groupby("g").size()
        row["grains_2plus_cores"] = int(sum(1 for g, n in own.items() if g in valid and n >= 2))
    cache.parent.mkdir(parents=True, exist_ok=True)
    cache.write_text(json.dumps(row, indent=1, default=lambda x: None if x is None else float(x)), encoding="utf-8")
    return row


def pick_alpha(tag: str) -> int:
    g = pd.read_csv(OUT / f"grid_{tag}.csv")
    rows = []
    for v, x in g.groupby("variant"):
        pr, el, dv = x[x.family == "pairs"], x[x.family == "ellipsoid"], x[x.set == "dev"]
        if len(pr) != 40 or len(el) != 50:
            raise SystemExit(f"{v}: grid incomplete (pairs {len(pr)}/40, ellipsoids {len(el)}/50)")
        rows.append({"variant": v, "alpha": x.alpha.iloc[0], "pairs_min_f1": pr.f1_iou050.min(),
                     "pairs_packs_f1_1": int((pr.f1_iou050 >= 1.0 - 1e-12).sum()),
                     "ellipsoid_over": int(el.over.sum()), "ellipsoid_2plus_cores": int(el.grains_2plus_cores.sum()),
                     "dev_crops": len(dv), "dev_f1_min": dv.f1_iou050.min() if len(dv) else np.nan})
    r = pd.DataFrame(rows).sort_values("alpha")
    r["ok"] = (r.pairs_packs_f1_1 == 40) & (r.ellipsoid_over == 0)
    r.to_csv(OUT / f"pick_{tag}.csv", index=False)
    print(r.to_string(index=False))
    if not r.ok.any():
        raise SystemExit("FAIL: no alpha keeps all pairs at F1 = 1.00 without over-segmenting an ellipsoid")
    best = r[r.ok]
    print("alphas satisfying both:", best.alpha.tolist())
    return 0


def pick_vmin(tag: str) -> int:
    """Instance-floor rule: dev no-marker TP/FP/FN = 2808/0/0, 40/40 pairs packs at F1 = 1.00, 0 over-segmented valid ellipsoid
    grains; also reports the ellipsoid-pack FPs. Fails loudly if no V_min satisfies all three."""
    g = pd.read_csv(OUT / f"grid_{tag}.csv")
    rows = []
    for v, x in g.groupby("variant"):
        pr, el, dv = x[x.family == "pairs"], x[x.family == "ellipsoid"], x[x.set == "dev"]
        if len(pr) != 40 or len(el) != 50 or len(dv) != 12:
            raise SystemExit(f"{v}: grid incomplete (pairs {len(pr)}/40, ellipsoids {len(el)}/50, dev {len(dv)}/12)")
        rows.append({"variant": v, "min_instance": x.min_instance.iloc[0], "pairs_packs_f1_1": int((pr.f1_iou050 >= 1.0 - 1e-12).sum()),
                     "ellipsoid_over": int(el.over.sum()), "ellipsoid_fp": int(el.fp_iou050.sum()), "ellipsoid_fn": int(el.fn_iou050.sum()),
                     "pairs_fp": int(pr.fp_iou050.sum()),
                     "dev_tp": int(dv.tp_iou050.sum()), "dev_fp": int(dv.fp_iou050.sum()), "dev_fn": int(dv.fn_iou050.sum())})
    r = pd.DataFrame(rows)
    r["ok"] = (r.dev_tp == 2808) & (r.dev_fp == 0) & (r.dev_fn == 0) & (r.pairs_packs_f1_1 == 40) & (r.ellipsoid_over == 0)
    r.to_csv(OUT / f"pick_{tag}.csv", index=False)
    print(r.to_string(index=False))
    if not r.ok.any():
        raise SystemExit("FAIL: no V_min gives dev 2808/0/0, pairs 40/40 and 0 ellipsoid splits")
    print("V_min satisfying all:", r[r.ok].min_instance.tolist())
    return 0


def pick_convexity(tag: str) -> int:
    """F1b rule: 40/40 pairs packs at F1 = 1.00, 0 over-segmented valid ellipsoid grains, and no loss on dev against frozen 6c
    (no-marker TP/FP/FN 2808/0/0 at IoU 0.50, i.e. FP = FN = 0). Fails loudly if no S satisfies all three."""
    g = pd.read_csv(OUT / f"grid_{tag}.csv")
    rows = []
    for v, x in g.groupby("variant"):
        pr, el, dv = x[x.family == "pairs"], x[x.family == "ellipsoid"], x[x.set == "dev"]
        if len(pr) != 40 or len(el) != 50 or len(dv) != 12:
            raise SystemExit(f"{v}: grid incomplete (pairs {len(pr)}/40, ellipsoids {len(el)}/50, dev {len(dv)}/12)")
        rows.append({"variant": v, "convexity": x.convexity.iloc[0], "pairs_packs_f1_1": int((pr.f1_iou050 >= 1.0 - 1e-12).sum()),
                     "pairs_min_f1": pr.f1_iou050.min(), "ellipsoid_over": int(el.over.sum()),
                     "ellipsoid_under_valid": int(el.under_valid.sum()), "ellipsoid_min_f1": el.f1_iou050.min(),
                     "dev_tp": int(dv.tp_iou050.sum()), "dev_fp": int(dv.fp_iou050.sum()), "dev_fn": int(dv.fn_iou050.sum())})
    r = pd.DataFrame(rows).sort_values("convexity")
    r["ok"] = (r.pairs_packs_f1_1 == 40) & (r.ellipsoid_over == 0) & (r.dev_fp == 0) & (r.dev_fn == 0)
    r.to_csv(OUT / f"pick_{tag}.csv", index=False)
    print(r.to_string(index=False))
    if not r.ok.any():
        raise SystemExit("FAIL: no S keeps all pairs at F1 = 1.00, all ellipsoids unsplit and dev without loss")
    print("S satisfying all:", r[r.ok].convexity.tolist())
    return 0


def solidity_table(variant: str, sets: list[str], workers: int) -> int:
    """Solidity of every tested merge node of a convexity run (independent of S), classified with GT: the two branch tops
    (first leaf of the winning child and of the first passing other child) in different GT grains = a true contact or
    neck (should split), in the same grain = a within-grain waist (should not split); 'unknown' if a top is off the GT."""
    rows = []
    for c in select(sets, None):
        d = ROOT / variant / c["crop_id"]
        mf = d / "merge_nodes.csv"
        if not mf.exists():
            raise SystemExit(f"{mf} missing (run with --convexity first)")
        m = pd.read_csv(mf)
        if not len(m):
            continue
        gt = tifffile.imread(c["gt"]).ravel()
        a, b = gt[m.winner_leaf.to_numpy()], gt[m.loser_leaf.to_numpy()]
        m["kind"] = np.where((a == 0) | (b == 0), "unknown", np.where(a == b, "same_grain", "different_grains"))
        m["crop_id"], m["family"], m["condition"] = c["crop_id"], c.get("family", "real"), c.get("condition", "dev")
        rows.append(m)
    t = pd.concat(rows, ignore_index=True)
    t.to_csv(OUT / f"solidity_{variant}.csv", index=False)
    q = t[t.tested].groupby(["family", "condition", "kind"]).solidity.describe(percentiles=[0.05, 0.25, 0.5, 0.75, 0.95])
    pd.set_option("display.width", 220)
    print(q.round(3).to_string())
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cmd", choices=["run", "eval", "pick-alpha", "pick-convexity", "pick-vmin", "solidity"])
    ap.add_argument("--variants", nargs="+", default=[])
    ap.add_argument("--set", nargs="+", default=[], dest="sets")
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--ram-gb", type=float, default=14.0)
    ap.add_argument("--tag", default="grid")
    a = ap.parse_args(argv)
    if a.cmd == "pick-alpha":
        return pick_alpha(a.tag)
    if a.cmd == "pick-convexity":
        return pick_convexity(a.tag)
    if a.cmd == "pick-vmin":
        return pick_vmin(a.tag)
    if a.cmd == "solidity":
        if len(a.variants) != 1:
            raise SystemExit("solidity: give exactly one --variants")
        return solidity_table(a.variants[0], a.sets, a.workers)
    for v in a.variants:
        parse_variant(v)
    cs = select(a.sets, a.only)
    jobs = [(c, v) for v in a.variants for c in cs]
    if a.cmd == "run":
        bud = Budget(a.ram_gb)
        t = time.time()
        with ThreadPoolExecutor(a.workers) as ex:
            res = list(ex.map(lambda j: run_one(j[0], j[1], bud), jobs))
        s = pd.Series(res).value_counts().to_dict()
        log(f"finished {len(jobs)} jobs in {time.time() - t:.0f}s: {s}")
        return 1 if s.get("failed") else 0
    missing = [f"{v}/{c['crop_id']}" for c, v in jobs if not (ROOT / v / c["crop_id"] / "run.json").exists()]
    if missing:
        raise SystemExit(f"{len(missing)} runs missing, e.g. {missing[:5]}")
    with ProcessPoolExecutor(a.workers) as ex:
        rows = list(ex.map(eval_one, jobs))
    OUT.mkdir(parents=True, exist_ok=True)
    g = pd.DataFrame(rows)
    g.to_csv(OUT / f"grid_{a.tag}.csv", index=False)
    print(f"wrote {OUT / f'grid_{a.tag}.csv'} ({len(g)} rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
