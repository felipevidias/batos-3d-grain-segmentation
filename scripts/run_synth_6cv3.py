#!/usr/bin/env python3
r"""Frozen 6c-v3 (tag batos-6c-v3) on the 110 synthetic geometric packs of Phase 6c E2 (scripts/make_synth_shapes.py), so that the
synthetic table compares the final method with BA-TOS-SF and Cellpose-SAM (results/synth_shapes/by_condition.csv, unchanged).

Steps
  run     per pack: batos_v4.prep_lite (gray, r_granulo of the existing synth prep.json) then batos_v4.edt_shapes with the frozen
          6c-v3 arguments, both from the worktree of the tag (scripts/run_nocore_6cv3.check_frozen / call_frozen). GT never read.
          -> runs\synth_shapes\6cv3\{masks,<variant>}\<pack>; resume-safe.
  eval    run_6c_fixes.eval_one (the evaluator of the 6c-v2 synthetic grids: evaluate_v2 no-marker fraction 0.50, over / under /
          under_valid of evaluate_synth_shapes, contacts vs GT 6-adjacency) -> results/edt_shapes/fixes/grid_6cv3_synth.csv,
          results/synth_shapes/6cv3_by_condition.csv and 6cv3_tables.md (6c-v3 next to the stored SF and Cellpose-SAM columns).
Batos env: python -I scripts\run_synth_6cv3.py run --workers 3 --ram-gb 9 ; ... eval --workers 3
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

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "scripts"), str(REPO / "src")]
import run_6c_fixes as fx  # noqa: E402
from run_nocore_6cv3 import ARGS, VARIANT, call_frozen, check_frozen  # noqa: E402
from run_phase6c import RUNS, Budget, crops, log  # noqa: E402

ROOT = RUNS / "synth_shapes" / "6cv3"
fx.ROOT = ROOT  # eval_one reads <ROOT>/<variant>/<pack> and caches in <ROOT>/eval/<variant>/ (set at import: also in workers)
SYN = REPO / "results" / "synth_shapes"
PEAK = {"lite": 0.6, "6c": 2.5}  # 128^3 packs


def run_one(c: dict, bud: Budget) -> str:
    cid = c["crop_id"]
    md, d, logs = ROOT / "masks" / cid, ROOT / VARIANT / cid, ROOT / "logs"
    if (d / "run.json").exists():
        return "kept"
    pj = c["prep"] / cid / "prep.json"
    if not pj.exists():
        raise SystemExit(f"{cid}: synth prep missing ({pj})")
    try:
        if not (md / "prep_lite.json").exists():
            if md.exists():
                shutil.rmtree(md)
            bud.run(PEAK["lite"], lambda: call_frozen("batos_v4.prep_lite", ["--gray", c["gray"], "--prep-json", pj, "--out", md],
                                                      logs / f"{cid}_prep_lite.log"))
        if d.exists():
            shutil.rmtree(d)
        r = json.loads(pj.read_text(encoding="utf-8"))["r_granulo"]
        args = ["--crop-id", cid, "--openrec", c["prep"] / cid / "openrec_flat.tif", "--gray", c["gray"], "--r-granulo", r,
                "--sf-markers", c["sf"] / "e11/watershed/normalized_markers/tos_e11_min.tif", "--out", ROOT / VARIANT,
                *ARGS, "--mask", md / "mask_lite.tif", "--face-fg", md / "face_fg.tif"]
        bud.run(PEAK["6c"], lambda: call_frozen("batos_v4.edt_shapes", args, logs / f"{cid}_6c.log"))
    except subprocess.CalledProcessError as e:
        log(f"{cid} FAILED: {e}")
        return "failed"
    return "ok"


def step_run(workers: int, ram: float) -> int:
    check_frozen()
    cs = crops(["synth_shapes"])
    if len(cs) != 110:
        raise SystemExit(f"expected 110 packs, got {len(cs)}")
    bud = Budget(ram)
    t = time.time()
    with ThreadPoolExecutor(workers) as ex:
        res = list(ex.map(lambda c: run_one(c, bud), cs))
    s = pd.Series(res).value_counts().to_dict()
    log(f"6c-v3 synth: {len(cs)} packs in {time.time() - t:.0f}s: {s}")
    return 1 if s.get("failed") else 0


def step_eval(workers: int) -> int:
    cs = crops(["synth_shapes"])
    miss = [c["crop_id"] for c in cs if not (ROOT / VARIANT / c["crop_id"] / "run.json").exists()]
    if miss:
        raise SystemExit(f"{len(miss)} runs missing, e.g. {miss[:5]}")
    with ProcessPoolExecutor(workers) as ex:
        g = pd.DataFrame(list(ex.map(fx.eval_one, [(c, VARIANT) for c in cs]))).assign(variant="6cv3_" + VARIANT)
    g.to_csv(REPO / "results/edt_shapes/fixes/grid_6cv3_synth.csv", index=False)
    rows = []
    for (cond, core), x in g.groupby(["condition", "dark_core"], sort=False):
        tp, fp, fn = (int(x[k].sum()) for k in ("tp_iou050", "fp_iou050", "fn_iou050"))
        rows.append({"condition": cond, "dark_core": bool(core), "packs": len(x), "valid_gt": int(x.valid_gt_count.sum()),
                     "6cv3_f1": x.f1_iou050.mean(), "6cv3_f1_sd": x.f1_iou050.std(ddof=1), "6cv3_f1_075": x.f1_iou075.mean(),
                     "6cv3_miou": x.mean_matched_iou050.mean(), "6cv3_tp": tp, "6cv3_fp": fp, "6cv3_fn": fn,
                     "6cv3_over": int(x.over.sum()), "6cv3_under": int(x.under.sum()), "6cv3_under_valid": int(x.under_valid.sum()),
                     "6cv3_contacts_p": x.gt6_tp_prec.sum() / max(1, x.gt6_n_cand.sum()),
                     "6cv3_contacts_r": x.gt6_tp_rec.sum() / max(1, x.gt6_n_ref.sum())})
    v3 = pd.DataFrame(rows)
    old = pd.read_csv(SYN / "by_condition.csv")
    keep = ["condition", "dark_core", "valid_gt"] + [c for c in old.columns if c.startswith(("sf_", "cellpose_", "6c_"))]
    t = v3.merge(old[keep], on=["condition", "dark_core"], suffixes=("", "_stored"), validate="one_to_one")
    if (t.valid_gt != t.valid_gt_stored).any():
        raise SystemExit("valid GT count differs from the stored E2 table")
    t.drop(columns="valid_gt_stored").to_csv(SYN / "6cv3_by_condition.csv", index=False)
    md = ["| condition | dark core | valid GT | 6c-v3 F1@0.50 (sd) | 6c-v3 over / under_valid | frozen 6c F1 | SF F1 | Cellpose-SAM F1 |",
          "|---|---|---|---|---|---|---|---|"]
    md += [f"| {r.condition} | {'yes' if r.dark_core else 'no'} | {r.valid_gt} | {r['6cv3_f1']:.3f} ({r['6cv3_f1_sd']:.3f}) | "
           f"{r['6cv3_over']} / {r['6cv3_under_valid']} | {r['6c_f1']:.3f} | {r.sf_f1:.3f} | {r.cellpose_f1:.3f} |" for _, r in t.iterrows()]
    (SYN / "6cv3_tables.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print("\n".join(md))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("step", choices=["run", "eval"])
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--ram-gb", type=float, default=9.0)
    a = ap.parse_args(argv)
    return step_run(a.workers, a.ram_gb) if a.step == "run" else step_eval(a.workers)


if __name__ == "__main__":
    raise SystemExit(main())
