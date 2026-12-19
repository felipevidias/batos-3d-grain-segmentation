#!/usr/bin/env python3
r"""One-at-a-time sensitivity of the distance-tree selector on the 12 development crops (technical report, Fig. F13).

The frozen code of the tag batos-6c-v3 (worktree, checked by run_nocore_6cv3.check_frozen) is run with ONE selector argument
changed at a time, the others at their frozen values (alpha 0.1, beta 8, s 0.93, V_min 0.1 V_g, r_g as estimated). The mask is
the frozen prep-lite mask of each crop (runs\edt_shapes\lite\masks), so only the selector varies. GT is read by the evaluation only.

  alpha   0.05 0.075 0.15 0.2            (branch-height floor, units of r_g)
  beta    2 4 16                          (candidate volume cap, units of V_g)
  s       0.85 0.90 0.97, and off         (merge-node solidity above which a node is not split)
  V_min   one run with --min-instance 1; the floor only deletes grown instances after the flooding (edt_shapes.py), so
          every V_min in {0, 0.025, 0.05, 0.2, 0.3, 0.5} V_g is obtained exactly by deleting the smaller instances of that run
  r_g     the selector's r_granulo multiplied by 0.8 0.9 1.1 1.2 (the mask keeps the estimated r_g)
The frozen setting itself is read from runs\edt_shapes\lite\a0.1_b8_s0.93_m0.1vg (the production run).

Evaluation: evaluate_v2 no-marker, fraction 0.50 (batos_v2.face_merge.evaluate_with_face_merges, as run_6c_fixes.eval_one).
Outputs: runs\report_sweep\<variant>\<crop>, results/report/sensitivity_dev.csv (one row per variant x crop).
Batos env: python -I scripts\report_figs\sweep_dev.py run --workers 2 --ram-gb 11.5 ; ... eval --workers 4
"""
from __future__ import annotations

import argparse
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

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO / "scripts"), str(REPO / "src")]
from run_nocore_6cv3 import VARIANT, call_frozen, check_frozen  # noqa: E402
from run_phase6c import RUNS, Budget, crops, log  # noqa: E402

ROOT = RUNS / "report_sweep"
LITE = RUNS / "edt_shapes" / "lite"
OUT = REPO / "results" / "report"
PEAK = 5.7
BASE = {"alpha": 0.1, "beta": 8.0, "s": 0.93, "vmin": "0.1vg", "rg": 1.0}
SWEEP = {"alpha": [0.05, 0.075, 0.15, 0.2], "beta": [2.0, 4.0, 16.0], "s": [0.85, 0.90, 0.97, None], "rg": [0.8, 0.9, 1.1, 1.2]}
VMIN_POST = [0.0, 0.025, 0.05, 0.1, 0.2, 0.3, 0.5]
FRAC = dict(rule="fraction", ignore_overlap_threshold=0.50)


def variants() -> dict[str, dict]:
    out = {}
    for p, vals in SWEEP.items():
        for v in vals:
            cfg = dict(BASE, **{p: v})
            out[f"{p}_{'off' if v is None else v}"] = dict(cfg, param=p, value=v)
    out["vmin_1vox"] = dict(BASE, vmin="1", param="vmin", value=None)
    return out


def args_of(cfg: dict) -> list:
    a = ["--no-baselines", "--face-rule", "flag", "--selector", "height", "--alpha", cfg["alpha"], "--beta", cfg["beta"],
         "--min-instance", cfg["vmin"]]
    if cfg["s"] is not None:
        a += ["--convexity", cfg["s"]]
    return a


def run_one(job: tuple[str, dict, dict], bud: Budget) -> str:
    name, cfg, c = job
    cid = c["crop_id"]
    d, md = ROOT / name / cid, LITE / "masks" / cid
    if (d / "run.json").exists():
        return "kept"
    if d.exists():
        shutil.rmtree(d)
    pj = c["prep"] / cid / "prep.json"
    r = json.loads(pj.read_text(encoding="utf-8"))["r_granulo"] * cfg["rg"]
    args = ["--crop-id", cid, "--openrec", c["prep"] / cid / "openrec_flat.tif", "--gray", c["gray"], "--r-granulo", r,
            "--out", ROOT / name, *args_of(cfg), "--mask", md / "mask_lite.tif", "--face-fg", md / "face_fg.tif"]
    try:
        bud.run(PEAK, lambda: call_frozen("batos_v4.edt_shapes", args, ROOT / "logs" / f"{name}_{cid}.log"))
    except subprocess.CalledProcessError as e:
        log(f"sweep {name} {cid} FAILED: {e}")
        return "failed"
    return "ok"


def step_run(workers: int, ram: float) -> int:
    check_frozen()
    cs = crops(["dev"])
    if len(cs) != 12:
        raise SystemExit(f"expected 12 dev crops, got {len(cs)}")
    for c in cs:
        if not (LITE / "masks" / c["crop_id"] / "mask_lite.tif").exists():
            raise SystemExit(f"frozen prep-lite mask missing for {c['crop_id']}")
    jobs = [(n, cfg, c) for n, cfg in variants().items() for c in cs]
    bud = Budget(ram)
    t = time.time()
    with ThreadPoolExecutor(workers) as ex:
        res = list(ex.map(lambda j: run_one(j, bud), jobs))
    s = pd.Series(res).value_counts().to_dict()
    log(f"sweep: {len(jobs)} runs in {time.time() - t:.0f}s: {s}")
    return 1 if s.get("failed") else 0


def eval_one(job: tuple[str, dict, dict]) -> list[dict]:
    name, cfg, c = job
    from batos_v2.face_merge import evaluate_with_face_merges
    d = (LITE / VARIANT if name == "frozen" else ROOT / name) / c["crop_id"]
    run = json.loads((d / "run.json").read_text(encoding="utf-8"))
    pred0 = tifffile.imread(d / "labels_all.tif").astype(np.int64)
    gt = tifffile.imread(c["gt"]).astype(np.int64)
    floors = [(f, f * run["v_grain"]) for f in VMIN_POST] if name == "vmin_1vox" else [(None, None)]
    rows = []
    for f, v in floors:
        pred = pred0.copy()
        if v:
            sizes = np.bincount(pred.ravel())
            small = sizes < v
            small[0] = False
            pred[small[pred]] = 0
        m, _, _ = evaluate_with_face_merges(pred, gt, None, morph_iou=0.50, **FRAC)
        keep = ("tp_", "fp_", "fn_", "f1_", "precision_", "recall_", "mean_matched", "valid_gt", "face_merge")
        rows.append({"variant": name if f is None else f"vmin_{f}", "param": "vmin" if f is not None else cfg["param"],
                     "value": f if f is not None else cfg["value"], "crop_id": c["crop_id"], "r_granulo": run["r_granulo"],
                     "n_instances": int(len(np.unique(pred)) - 1), "seconds": run["seconds_method"],
                     "peak_memory_mb": run.get("peak_memory_mb"), **{k: v for k, v in m.items() if k.startswith(keep)}})
    return rows


def step_eval(workers: int) -> int:
    cs = crops(["dev"])
    vs = dict(variants(), frozen=dict(BASE, param="frozen", value=None))
    jobs = [(n, cfg, c) for n, cfg in vs.items() for c in cs]
    with ProcessPoolExecutor(workers) as ex:
        rows = [r for rs in ex.map(eval_one, jobs) for r in rs]
    d = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    d.to_csv(OUT / "sensitivity_dev.csv", index=False)
    log(f"sweep eval: {len(d)} rows -> {OUT / 'sensitivity_dev.csv'}")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("step", choices=["run", "eval"])
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--ram-gb", type=float, default=11.5)
    a = ap.parse_args(argv)
    return step_run(a.workers, a.ram_gb) if a.step == "run" else step_eval(a.workers)


if __name__ == "__main__":
    raise SystemExit(main())
