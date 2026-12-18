#!/usr/bin/env python3
"""Upsert Phase 6c selector-fix runs from a grid CSV (scripts/run_6c_fixes.py eval) into results/all_runs.csv.

One row per (variant, crop): experiment_id phase6c_fix_<variant>/<crop>, method phase6c_fix_selector, metrics from evaluate_v2
no-marker (fraction 0.50), runtime / peak memory from run.json, git_commit as given (the commit holding the code that ran).
Existing rows with the same experiment_id are replaced.
Batos env: python -I scripts\\upsert_6c_fix_runs.py --grid vmin --commit <sha>
"""
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
FX = REPO / "results" / "edt_shapes" / "fixes"
ALL = REPO / "results" / "all_runs.csv"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--grid", required=True, help="tag of results/edt_shapes/fixes/grid_<tag>.csv")
    ap.add_argument("--commit", required=True)
    a = ap.parse_args(argv)
    g = pd.read_csv(FX / f"grid_{a.grid}.csv")
    vol = {"dev": "dev", "test": "test"}
    rows = pd.DataFrame({
        "experiment_id": "phase6c_fix_" + g.variant + "/" + g.crop_id, "method": "phase6c_fix_selector",
        "model": "6c EDT shapes, selector fix", "volume": g.set.map(vol).fillna("synthetic"), "crop": g.crop_id, "device": "cpu",
        "parameters": "variant=" + g.variant + f";grid={a.grid};size_filter=none;eval=evaluate_v2:no_markers_fraction050",
        "runtime_seconds": g.seconds, "peak_memory_mb": g.peak_memory_mb, "tp": g.tp_iou050, "fp": g.fp_iou050, "fn": g.fn_iou050,
        "precision": g.precision_iou050, "recall": g.recall_iou050, "f1_025": g.f1_iou025, "f1_050": g.f1_iou050,
        "f1_075": g.f1_iou075, "mean_matched_iou": g.mean_matched_iou050, "n_pred": g.prediction_count_evaluable, "n_gt": g.valid_gt_count,
        "git_commit": a.commit, "run_json": g.run_json})
    al = pd.read_csv(ALL, low_memory=False)
    before = len(al)
    al = al[~al.experiment_id.isin(rows.experiment_id)]
    al = pd.concat([al, rows.reindex(columns=al.columns)], ignore_index=True)
    al.to_csv(ALL, index=False)
    print(f"all_runs.csv: {before} -> {len(al)} rows ({len(rows)} upserted from grid_{a.grid})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
