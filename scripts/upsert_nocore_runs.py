#!/usr/bin/env python3
r"""Upsert the E3 core-free runs (BA-TOS-SF v3, 6c-v2, Cellpose-SAM cpsam_v2 on the 64 crops of crops_nocore / crops_test_nocore)
into results/all_runs.csv. One row per (method, crop): experiment_id e3_nocore_<method>/<crop>; metrics = results/nocore/per_crop.csv
(core-free rows; evaluate_v2 no-marker, fraction 0.50); runtime / peak memory from each run's json. The original-crop runs already
have rows. git_commit: the commit of the run driver (SF, 6c-v2) or the commit Cellpose recorded. Existing rows with the same
experiment_id are replaced. Batos env: python -I scripts\upsert_nocore_runs.py --commit <sha of the driver commit>
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
ALL = REPO / "results" / "all_runs.csv"
RUNS = Path(r"C:\BA_TOS_DATA\runs")
EVAL = "eval=evaluate_v2:no_markers_fraction050;size_filter=none;input=core-free (scripts/make_nocore_crops.py, rim 2)"


def meta(method: str, cid: str, commit: str) -> dict:
    if method == "sf":
        f = RUNS / "nocore/sf" / cid / "v3_run.json"
        r = json.loads(f.read_text(encoding="utf-8"))
        return {"model": "BA-TOS-SF v3 (batos-v3 frozen)", "device": "cpu", "runtime_seconds": r["seconds_total"],
                "peak_memory_mb": r["peak_memory_mb"], "git_commit": commit, "run_json": str(f),
                "parameters": f"preset=v3;r_granulo={r['r_granulo']};tos_markers={r['tos_markers']};{EVAL}"}
    if method == "6c-v2":
        f = RUNS / "nocore/6c/a0.1_b8_s0.93_m0.1vg" / cid / "run.json"
        r = json.loads(f.read_text(encoding="utf-8"))
        return {"model": "6c-v2 (tag batos-6c-v2)", "device": "cpu", "runtime_seconds": r["seconds_total"],
                "peak_memory_mb": r["peak_memory_mb"], "git_commit": commit, "run_json": str(f),
                "parameters": f"variant=a0.1_b8_s0.93_m0.1vg;code=batos-6c-v2 worktree;r_granulo={r['r_granulo']};{EVAL}"}
    f = RUNS / "cellpose/nocore_cpsam_v2" / cid / "run.json"
    r = json.loads(f.read_text(encoding="utf-8"))
    return {"model": "cpsam_v2", "device": "cuda", "runtime_seconds": r["runtime_seconds"], "peak_memory_mb": r["peak_host_rss_mb"],
            "git_commit": r["git"]["commit"], "run_json": str(f),
            "parameters": f"tag=nocore_cpsam_v2;config=configs/cellpose_cpsam_v2.yaml;peak_vram_reserved_mb={r['peak_vram_reserved_mb']};{EVAL}"}


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--commit", required=True)
    a = ap.parse_args(argv)
    pc = pd.read_csv(REPO / "results/nocore/per_crop.csv").query("condition == 'core-free'")
    name = {"sf": "e3_nocore_sf", "6c-v2": "e3_nocore_6c-v2", "cpsam": "e3_nocore_cellpose"}
    rows = []
    for g in pc.itertuples(index=False):
        rows.append({"experiment_id": f"{name[g.method]}/{g.crop_id}", "method": name[g.method], "volume": g.set, "crop": g.crop_id,
                     "tp": g.tp_iou050, "fp": g.fp_iou050, "fn": g.fn_iou050, "precision": g.precision_iou050,
                     "recall": g.recall_iou050, "f1_025": g.f1_iou025, "f1_050": g.f1_iou050, "f1_075": g.f1_iou075,
                     "mean_matched_iou": g.mean_matched_iou050, "n_pred": g.prediction_count_evaluable, "n_gt": g.valid_gt_count}
                    | meta(g.method, g.crop_id, a.commit))
    rows = pd.DataFrame(rows)
    al = pd.read_csv(ALL, low_memory=False)
    before = len(al)
    al = al[~al.experiment_id.isin(rows.experiment_id)]
    al = pd.concat([al, rows.reindex(columns=al.columns)], ignore_index=True)
    al.to_csv(ALL, index=False)
    print(f"all_runs.csv: {before} -> {len(al)} rows ({len(rows)} upserted)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
