#!/usr/bin/env python3
r"""E3 dark-core ablation, 6c-v3 arm: frozen 6c-v3 (tag batos-6c-v3, configs/batos_6c_v3.yaml) on the 64 core-free crops, and the
four-method report (BA-TOS-SF v3, 6c-v2, 6c-v3, Cellpose-SAM) original vs core-free.

Steps
  run     per crop: batos_v4.prep_lite (core-free gray, r_granulo from the core-free batos_v4.prep of scripts/run_nocore.py) then
          batos_v4.edt_shapes with the frozen 6c-v3 arguments (--mask/--face-fg). Both run with python -I from the detached worktree
          C:\BA_TOS_DATA\worktrees\batos-6c-v3 (module origin asserted) after checking its files against the LF-normalised SHA-256
          of the config. GT is never read. -> runs\nocore\6cv3\{masks,<variant>}\<crop>; resume-safe (prep_lite.json / run.json).
  eval    6c-v3 rows with evaluate_nocore.eval_one (same code as the other three methods; cache runs\nocore\eval\6c-v3_<cond>), the
          original-crop F1 checked against results/edt_shapes/fixes/grid_6cv3_lite.csv; membrane FPs for all four methods x both
          conditions (cache runs\nocore\6cv3\membrane\<method>_<cond>). Membrane = scripts/run_6c_lite.membrane of the ORIGINAL crop
          (GT background >= 10 000 voxels above the 6c-v2 openrec Otsu; the core fill changes grain interiors only); membrane FP =
          unmatched evaluable instance (compare_6c_cellpose.match) with >= 50 % membrane voxels; sheet = membrane > 2 vox from GT grains.
          The original-crop membrane FPs of 6c-v2 / 6c-v3 / Cellpose must reproduce results/edt_shapes/lite/{dev,test}_grain_level.csv.
  report  joins results/nocore/per_crop.csv (scripts/evaluate_nocore.py: SF, 6c-v2, Cellpose) with the 6c-v3 rows and membrane FPs
          -> results/nocore/four_methods/{per_crop.csv, crop_macro.csv, pooled.csv, delta.csv, tables.md}; upserts the 64 core-free
          6c-v3 runs into results/all_runs.csv (experiment_id e3_nocore_6cv3/<crop>).
Batos env: python -I scripts\run_nocore_6cv3.py run --workers 2 --ram-gb 6 ; ... eval --workers 3 ; ... report --commit <sha>
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
import sys
import time
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
import yaml

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "scripts"), str(REPO / "src")]
import evaluate_nocore as en  # noqa: E402
from run_nocore import crops  # noqa: E402
from run_phase6c import PY, RUNS, Budget, log  # noqa: E402
from run_phase6c import crops as orig_crops  # noqa: E402

CFG = REPO / "configs" / "batos_6c_v3.yaml"
WT = Path(r"C:\BA_TOS_DATA\worktrees\batos-6c-v3")
VARIANT = "a0.1_b8_s0.93_m0.1vg"
NC = RUNS / "nocore"
ROOT = NC / "6cv3"
LITE_ORIG = RUNS / "edt_shapes" / "lite" / VARIANT
MEMC = ROOT / "membrane"
OUT = REPO / "results" / "nocore" / "four_methods"
PEAK = {"lite": 1.5, "6c": 5.7}
ARGS = ["--selector", "height", "--alpha", "0.1", "--beta", "8", "--convexity", "0.93", "--min-instance", "0.1vg",
        "--face-rule", "flag", "--no-baselines"]
CONDS = ("original", "core-free")
METHODS = {"sf": "BA-TOS-SF (v3)", "6c-v2": "6c-v2 (batos-6c-v2)", "6c-v3": "6c-v3 (batos-6c-v3)", "cpsam": "Cellpose-SAM (cpsam_v2)"}

_pred_path = en.pred_path


def pred_path(method: str, cond: str, c: dict):
    if method == "6c-v3":
        return (LITE_ORIG if cond == "original" else ROOT / VARIANT) / c["crop_id"] / "labels_all.tif"
    return _pred_path(method, cond, c)


en.pred_path = pred_path  # eval_one resolves pred_path from its module globals (also in spawned workers: set at import)


# --------------------------------------------------------------------------- run
def check_frozen() -> None:
    cfg = yaml.safe_load(CFG.read_text(encoding="utf-8"))
    if Path(cfg["code"]["frozen_worktree"]) != WT:
        raise SystemExit(f"worktree mismatch: {cfg['code']['frozen_worktree']} vs {WT}")
    head = subprocess.run(["git", "-C", str(WT), "rev-parse", "HEAD"], capture_output=True, text=True, check=True).stdout.strip()
    if head != cfg["git_commit"]:
        raise SystemExit(f"{WT} is at {head}, not {cfg['git_commit']}")
    bad = [k for k, v in cfg["code"]["sha256_lf"].items()
           if hashlib.sha256((WT / k).read_bytes().replace(b"\r\n", b"\n")).hexdigest() != v]
    if bad:
        raise SystemExit(f"6c-v3 code in {WT} differs from the freeze: {bad}")


def call_frozen(module: str, args: list, logf: Path) -> None:
    """python -I with the worktree src first on sys.path; fails if the module resolves anywhere else."""
    src = WT / "src"
    code = ("import sys, runpy, importlib.util as u; sys.path.insert(0, sys.argv.pop(1)); m = sys.argv.pop(1); "
            "f = u.find_spec(m).origin; print(m, 'from', f, flush=True); "
            f"assert f.lower().startswith({str(src).lower()!r}), f; "
            "sys.argv[0] = f; runpy.run_module(m, run_name='__main__', alter_sys=True)")
    logf.parent.mkdir(parents=True, exist_ok=True)
    with open(logf, "w", encoding="utf-8") as fh:
        subprocess.run([PY, "-I", "-c", code, str(src), module, *map(str, args)], check=True, cwd=str(REPO), stdout=fh,
                       stderr=subprocess.STDOUT)


def run_one(c: dict, bud: Budget) -> str:
    cid = c["crop_id"]
    md, d, logs = ROOT / "masks" / cid, ROOT / VARIANT / cid, ROOT / "logs"
    if (d / "run.json").exists():
        return "kept"
    prep = NC / "prep" / cid
    if not (prep / "prep.json").exists():
        raise SystemExit(f"{cid}: core-free prep missing ({prep}); run scripts/run_nocore.py first")
    try:
        if not (md / "prep_lite.json").exists():
            if md.exists():
                shutil.rmtree(md)
            bud.run(PEAK["lite"], lambda: call_frozen("batos_v4.prep_lite", ["--gray", c["gray"], "--prep-json", prep / "prep.json",
                                                                             "--out", md], logs / f"{cid}_prep_lite.log"))
        if d.exists():
            shutil.rmtree(d)
        r = json.loads((prep / "prep.json").read_text(encoding="utf-8"))["r_granulo"]
        args = ["--crop-id", cid, "--openrec", prep / "openrec_flat.tif", "--gray", c["gray"], "--r-granulo", r,
                "--sf-markers", NC / "sf" / cid / "e11/watershed/normalized_markers/tos_e11_min.tif", "--out", ROOT / VARIANT,
                *ARGS, "--mask", md / "mask_lite.tif", "--face-fg", md / "face_fg.tif"]
        bud.run(PEAK["6c"], lambda: call_frozen("batos_v4.edt_shapes", args, logs / f"{cid}_6c.log"))
    except subprocess.CalledProcessError as e:
        log(f"{cid} FAILED: {e}")
        return "failed"
    rec = json.loads((d / "run.json").read_text(encoding="utf-8"))
    log(f"{cid} 6c-v3 {rec['seconds_total']}s r {r:g} instances {rec['n_instances']} peak {rec['peak_memory_mb']} MB")
    return "ok"


def step_run(workers: int, ram: float, only: list[str] | None) -> int:
    check_frozen()
    cs = [c for c in crops(["dev", "test"]) if not only or c["crop_id"] in only]
    bud = Budget(ram)
    t = time.time()
    log(f"6c-v3 core-free: {len(cs)} crops, {workers} workers, {ram} GB, code {WT}")
    with ThreadPoolExecutor(workers) as ex:
        res = list(ex.map(lambda c: run_one(c, bud), cs))
    s = pd.Series(res).value_counts().to_dict()
    log(f"finished {len(cs)} crops in {time.time() - t:.0f}s: {s}")
    return 1 if s.get("failed") else 0


# --------------------------------------------------------------------------- eval
def membrane_one(job: tuple[str, str, dict]) -> dict:
    method, cond, c = job
    f = MEMC / f"{method}_{cond}" / f"{c['crop_id']}.json"
    if f.exists():
        return json.loads(f.read_text(encoding="utf-8"))
    from scipy import ndimage as ndi
    from batos_v2.evaluate_v2 import reference_protocol
    from compare_6c_cellpose import match
    from run_6c_lite import membrane
    gt = tifffile.imread(c["gt"]).astype(np.int64)
    oc = {o["crop_id"]: o for o in orig_crops([c["set"]])}[c["crop_id"]]
    mem = membrane(oc, gt)
    sheet = mem & (ndi.distance_transform_edt(gt == 0) > 2)
    p = pred_path(method, cond, c)
    pred = tifffile.imread(p).astype(np.int64) if p is not None else np.zeros_like(gt)
    ev, _, (mp, _, _), _ = match(pred, reference_protocol(gt))
    psize = np.bincount(pred.ravel())
    pmem = np.bincount(pred[mem], minlength=len(psize))
    psheet = np.bincount(pred[sheet], minlength=len(psize))
    fps = sorted(set(ev.tolist()) - set(mp.tolist()))
    row = {"method": method, "condition": cond, "crop_id": c["crop_id"], "set": c["set"], "fp_match": len(fps), "tp_match": len(mp),
           "membrane_fp": sum(pmem[q] >= 0.5 * psize[q] for q in fps), "fp_with_sheet": sum(psheet[q] > 0 for q in fps),
           "sheet_voxels": int(sheet.sum()), "sheet_in_instances": int(psheet[1:].sum())}
    row = {k: (int(v) if isinstance(v, (np.integer, np.bool_)) else v) for k, v in row.items()}
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(row, indent=1), encoding="utf-8")
    return row


def step_eval(workers: int) -> int:
    cs = crops(["dev", "test"])
    miss = [c["crop_id"] for c in cs if not (ROOT / VARIANT / c["crop_id"] / "run.json").exists()]
    if miss:
        raise SystemExit(f"{len(miss)} core-free 6c-v3 runs missing, e.g. {miss[:5]}")
    with ProcessPoolExecutor(workers) as ex:
        v3 = pd.DataFrame(list(ex.map(en.eval_one, [("6c-v3", cond, c) for cond in CONDS for c in cs], chunksize=2)))
        mem = pd.DataFrame(list(ex.map(membrane_one, [(m, cond, c) for m in METHODS for cond in CONDS for c in cs], chunksize=2)))
    g = pd.read_csv(REPO / "results/edt_shapes/fixes/grid_6cv3_lite.csv")
    st = g[["crop_id", "f1_iou050"]].merge(v3[v3.condition == "original"][["crop_id", "f1_iou050"]], on="crop_id",
                                            suffixes=("_stored", ""), validate="one_to_one")
    bad = st[(st.f1_iou050 - st.f1_iou050_stored).abs() > 1e-9]
    if len(st) != len(cs) or len(bad):
        raise SystemExit(f"6c-v3 original F1 does not reproduce grid_6cv3_lite.csv ({len(st)} compared):\n{bad}")
    OUT.mkdir(parents=True, exist_ok=True)
    v3.to_csv(OUT / "per_crop_6cv3.csv", index=False)
    mem.to_csv(OUT / "membrane_per_crop.csv", index=False)
    log(f"6c-v3 eval {len(v3)} rows, membrane {len(mem)} rows; original F1 reproduces grid_6cv3_lite.csv on {len(st)} crops")
    return 0


# --------------------------------------------------------------------------- report
def ratio(a, b):
    return a / b if b else np.nan


def step_report(commit: str | None) -> int:
    base = pd.read_csv(REPO / "results/nocore/per_crop.csv")
    v3 = pd.read_csv(OUT / "per_crop_6cv3.csv")
    mem = pd.read_csv(OUT / "membrane_per_crop.csv")
    d = pd.concat([base, v3], ignore_index=True)
    if len(d) != 4 * 2 * 64 or d.duplicated(["method", "condition", "crop_id"]).any():
        raise SystemExit(f"expected 4 x 2 x 64 rows, got {len(d)}")
    d = d.merge(mem.drop(columns="set"), on=["method", "condition", "crop_id"], validate="one_to_one")
    # matching consistency: compare_6c_cellpose.match vs evaluate_v2 (the evaluator) on every (method, condition, crop)
    bad = d[(d.tp_match != d.tp_iou050) | (d.fp_match != d.fp_iou050)]
    if len(bad):
        raise SystemExit(f"membrane matching != evaluator on {len(bad)} rows:\n{bad[['method', 'condition', 'crop_id']].head()}")
    # original-crop membrane FPs must reproduce the 6c-v3 report (results/edt_shapes/lite/<set>_grain_level.csv)
    names = {"6c-v3": "6c-v3 candidate prep-lite", "6c-v2": "6c-v2 (frozen)", "cpsam": "Cellpose-SAM (cpsam_v2)"}
    for s in ("dev", "test"):
        ref = pd.read_csv(REPO / f"results/edt_shapes/lite/{s}_grain_level.csv").set_index("method")["membrane FPs (≥ 50 % membrane)"]
        for m, nm in names.items():
            got = int(d[(d.set == s) & (d.method == m) & (d.condition == "original")].membrane_fp.sum())
            if got != int(ref[nm]):
                raise SystemExit(f"{s} {m} original membrane FPs {got} != stored {int(ref[nm])}")
    OUT.mkdir(parents=True, exist_ok=True)
    d.to_csv(OUT / "per_crop.csv", index=False)
    macro, pooled = [], []
    for s in ("dev", "test"):
        for m in METHODS:
            for cond in CONDS:
                x = d[(d.set == s) & (d.method == m) & (d.condition == cond)]
                macro.append({"set": s, "method": METHODS[m], "crops": cond, "n": len(x),
                              "F1@0.50": f"{x.f1_iou050.mean():.3f} ± {x.f1_iou050.std(ddof=1):.3f}",
                              "min F1@0.50": f"{x.f1_iou050.min():.3f}", "mIoU": f"{x.mean_matched_iou050.mean():.3f}",
                              "empty predictions": int(x.empty_prediction.sum())})
                tp, fp, fn = (int(x[k].sum()) for k in ("tp_iou050", "fp_iou050", "fn_iou050"))
                pooled.append({"set": s, "method": METHODS[m], "crops": cond, "TP / FP / FN": f"{tp} / {fp} / {fn}",
                               "F1@0.50": f"{2 * tp / (2 * tp + fp + fn):.4f}",
                               "contacts vs GT 6-adj. P / R": f"{ratio(x.gt6_tp_prec.sum(), x.gt6_n_cand.sum()):.3f} / "
                                                              f"{ratio(x.gt6_tp_rec.sum(), x.gt6_n_ref.sum()):.3f}",
                               "contacts vs authors P / R": f"{ratio(x.authors_tp_prec.sum(), x.authors_n_cand.sum()):.3f} / "
                                                           f"{ratio(x.authors_tp_rec.sum(), x.authors_n_ref.sum()):.3f}",
                               "membrane FPs": int(x.membrane_fp.sum()), "FPs with membrane sheet": int(x.fp_with_sheet.sum()),
                               "membrane sheet in instances": f"{ratio(x.sheet_in_instances.sum(), x.sheet_voxels.sum()):.3f}"})
    macro, pooled = pd.DataFrame(macro), pd.DataFrame(pooled)
    macro.to_csv(OUT / "crop_macro.csv", index=False)
    pooled.to_csv(OUT / "pooled.csv", index=False)
    w = d.pivot_table(index=["method", "set", "crop_id"], columns="condition",
                      values=["f1_iou050", "tp_iou050", "fp_iou050", "fn_iou050", "membrane_fp"]).reset_index()
    w.columns = ["_".join(k for k in c if k).replace("core-free", "nc").replace("original", "orig") for c in w.columns]
    w["delta_f1"] = w.f1_iou050_nc - w.f1_iou050_orig
    w.to_csv(OUT / "delta.csv", index=False)
    ds = w.groupby(["method", "set"]).delta_f1.agg(["mean", "min", "max", lambda x: int((x < -0.02).sum())]).rename(
        columns={"<lambda_0>": "crops ΔF1 < -0.02"}).reset_index().round(4)
    drops = w[w.delta_f1 < -0.02].sort_values(["method", "delta_f1"])[
        ["method", "set", "crop_id", "f1_iou050_orig", "f1_iou050_nc", "delta_f1", "fn_iou050_orig", "fn_iou050_nc",
         "fp_iou050_orig", "fp_iou050_nc"]].round(4)
    txt = ["# E3 core-free crops: four methods, original vs core-free\n",
           "Generated by `scripts/run_nocore_6cv3.py report`. SF / 6c-v2 / Cellpose rows from `results/nocore/per_crop.csv` "
           "(`scripts/evaluate_nocore.py`); 6c-v3 with the same `eval_one`. evaluate_v2 no-marker, fraction 0.50, IoU 0.50. "
           "Membrane FP = unmatched instance with ≥ 50 % of its voxels on the membrane of the original crop. "
           "Crop-macro and pooled tables are separate.\n",
           "## Crop-macro (mean ± sample SD over crops)\n", en.md(macro), "",
           "## Pooled over crops\n", en.md(pooled), "",
           "## Per-crop ΔF1@0.50 (core-free − original)\n", en.md(ds), "",
           "## Crops dropping by more than 0.02 F1@0.50\n", en.md(drops) if len(drops) else "none", ""]
    (OUT / "tables.md").write_text("\n".join(txt), encoding="utf-8")
    print("\n".join(txt))
    if commit:
        upsert(d, commit)
    return 0


def upsert(d: pd.DataFrame, commit: str) -> None:
    allp = REPO / "results" / "all_runs.csv"
    x = d[(d.method == "6c-v3") & (d.condition == "core-free")].copy()
    rj = [ROOT / VARIANT / c / "run.json" for c in x.crop_id]
    recs = [json.loads(p.read_text(encoding="utf-8")) for p in rj]
    rows = pd.DataFrame({
        "experiment_id": "e3_nocore_6cv3/" + x.crop_id, "method": "e3_nocore_6cv3", "model": "6c-v3 (batos-6c-v3) on core-free crop",
        "volume": x.set.values, "crop": x.crop_id.values, "device": "cpu",
        "parameters": f"variant={VARIANT};mask=prep_lite;input=core-free (scripts/make_nocore_crops.py);code=tag batos-6c-v3 "
                      "worktree;size_filter=none;eval=evaluate_v2:no_markers_fraction050",
        "runtime_seconds": [r["seconds_total"] for r in recs], "peak_memory_mb": [r["peak_memory_mb"] for r in recs],
        "tp": x.tp_iou050.values, "fp": x.fp_iou050.values, "fn": x.fn_iou050.values, "precision": x.precision_iou050.values,
        "recall": x.recall_iou050.values, "f1_025": x.f1_iou025.values, "f1_050": x.f1_iou050.values, "f1_075": x.f1_iou075.values,
        "mean_matched_iou": x.mean_matched_iou050.values, "n_pred": x.prediction_count_evaluable.values,
        "n_gt": x.valid_gt_count.values, "git_commit": commit, "run_json": [str(p) for p in rj]})
    al = pd.read_csv(allp, low_memory=False)
    before = len(al)
    al = al[~al.experiment_id.isin(rows.experiment_id)]
    al = pd.concat([al, rows.reindex(columns=al.columns)], ignore_index=True)
    al.to_csv(allp, index=False)
    log(f"all_runs.csv: {before} -> {len(al)} rows ({len(rows)} upserted)")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("step", choices=["run", "eval", "report"])
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--ram-gb", type=float, default=6.0)
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--commit", help="report: git commit of the 6c-v3 code that ran (upserts all_runs.csv)")
    a = ap.parse_args(argv)
    if a.step == "run":
        return step_run(a.workers, a.ram_gb, a.only)
    if a.step == "eval":
        return step_eval(a.workers)
    return step_report(a.commit)


if __name__ == "__main__":
    raise SystemExit(main())
