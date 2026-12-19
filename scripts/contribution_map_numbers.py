#!/usr/bin/env python3
r"""Numbers for docs/CONTRIBUTION_MAP.tex and the meeting slides: the final 52-test-crop table BA-TOS-SF (v3) vs BA-TOS-D (6c-v3)
vs Cellpose-SAM (cpsam_v2), all columns POOLED over the 52 test crops (8,614 valid GT grains).

Sources (no new segmentation):
  detection, mIoU, contacts, core-free F1  results/nocore/four_methods/per_crop.csv (evaluate_nocore.eval_one: evaluate_v2 no-marker,
                                           fraction 0.50; contacts vs GT 6-adjacency of valid pairs)
  grain level (6c-v3, Cellpose-SAM)        runs\edt_shapes\lite\grains\<crop>.json (scripts/run_6c_lite.py grains)
  grain level (SF)                         computed here with the same run_6c_lite.grains_one, METHODS = {"sf": v3 test run},
                                           cache runs\edt_shapes\lite_sfgrains\grains\<crop>.json
  runtime                                  run.json / prep_lite.json (6c-v3), v3_run.json (SF), results/cellpose/REPORT.md (Cellpose)
  parameters                               configs/batos_6c_v3.yaml, src/batos_v3/constants.py TABLE, cpsam_v2 checkpoint (counted)
Checks: grain-level TP equals the evaluator TP for every method; 6c-v3 / Cellpose grain numbers equal results/edt_shapes/lite/test_grain_level.csv.
Output: results/contribution_map/final_table.{csv,md}
Batos env: python -I scripts\contribution_map_numbers.py --workers 3
"""
from __future__ import annotations

import argparse
import datetime as dt
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "scripts"), str(REPO / "src")]
import run_6c_lite as rl  # noqa: E402
from run_phase6c import RUNS, crops  # noqa: E402

SEG = "e23c/watershed/segmentations/batos_selective_distance_c1.tif"
SFG = RUNS / "edt_shapes" / "lite_sfgrains"
OUT = REPO / "results" / "contribution_map"
NAMES = {"sf": "BA-TOS-SF (v3)", "6c-v3": "BA-TOS-D (6c-v3)", "cpsam": "Cellpose-SAM (cpsam_v2)"}


def sf_grains(c: dict) -> str:
    rl.LITE = SFG  # grains_one caches in <LITE>/grains/<crop>.json
    rl.METHODS = {"sf": (RUNS / "test_protocol" / "v3", SEG)}
    return rl.grains_one(c)


def grain_rows(root: Path, m_in: str, m_out: str, cs: list[dict]) -> pd.DataFrame:
    rows = []
    for c in cs:
        r = json.loads((root / "grains" / f"{c['crop_id']}.json").read_text(encoding="utf-8"))["methods"][m_in]
        rows += [{"method": m_out, "crop_id": c["crop_id"], **g} for g in r["grains"]]
    return pd.DataFrame(rows)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--workers", type=int, default=3)
    a = ap.parse_args(argv)
    cs = crops(["test"])
    with ProcessPoolExecutor(a.workers) as ex:
        list(ex.map(sf_grains, cs))
    gr = pd.concat([grain_rows(SFG, "sf", "sf", cs), grain_rows(rl.LITE, "lite", "6c-v3", cs), grain_rows(rl.LITE, "cp", "cpsam", cs)])
    d = pd.read_csv(REPO / "results/nocore/four_methods/per_crop.csv")
    d = d[(d.set == "test") & d.method.isin(NAMES)]
    o, nc = d[d.condition == "original"], d[d.condition == "core-free"]
    tp_g = gr.groupby("method").size()
    tp_e = o.groupby("method").tp_iou050.sum()
    if not (tp_g.reindex(tp_e.index) == tp_e).all():
        raise SystemExit(f"grain matching TP {tp_g.to_dict()} != evaluator TP {tp_e.to_dict()}")
    ref = pd.read_csv(REPO / "results/edt_shapes/lite/test_grain_level.csv").set_index("method")

    def f1(x, t):
        tp, fp, fn = (x[f"{k}_iou0{t}"].sum() for k in ("tp", "fp", "fn"))
        return 2 * tp / (2 * tp + fp + fn), int(tp), int(fp), int(fn)

    sec, scale_s = {"6c-v3": [], "sf": []}, []
    for c in cs:
        cid = c["crop_id"]
        sec["6c-v3"].append(json.loads((rl.LITE / rl.VARIANT / cid / "run.json").read_text(encoding="utf-8"))["seconds_total"]
                            + json.loads((rl.LITE / "masks" / cid / "prep_lite.json").read_text(encoding="utf-8"))["seconds"])
        v3r = json.loads((RUNS / "test_protocol/v3" / cid / "v3_run.json").read_text(encoding="utf-8"))
        sec["sf"].append(v3r["seconds_total"])
        scale_s.append(os.path.getmtime(RUNS / "test_protocol/v3" / cid / "00_scale" / "scale.json")
                       - dt.datetime.fromisoformat(v3r["timestamp"]).timestamp())
    hw = {"sf": f"CPU, {np.median(sec['sf']):.0f} s/crop (median)",
          "6c-v3": f"CPU, {np.median(sec['6c-v3']):.0f} s/crop (median; mask + selector) + {np.median(scale_s):.0f} s GT-free scale "
                   "estimate (median, start of the v3 run to scale.json)",
          "cpsam": "GPU RTX 5060 8 GB, 30 s/crop (median, results/cellpose/REPORT.md)"}
    params = {"sf": "93 constants: 43 scaled by r_g (length / volume / count), 34 dimensionless, 7 image-histogram relative, "
                    "3 guards removed, 6 rules (src/batos_v3/constants.py)",
              "6c-v3": "4 selector (alpha 0.1 r_g, beta 8 V_g, s 0.93, V_min 0.1 V_g) + 2 mask (erosion r_g, opening r_g/2); "
                       "all in units of r_g or dimensionless (configs/batos_6c_v3.yaml)",
              "cpsam": "304.6 M learned weights (304.5 M in the SAM ViT-L encoder; cpsam_v2 checkpoint), no tuning"}
    rows = []
    for m, nm in NAMES.items():
        x, y, g = o[o.method == m], nc[nc.method == m], gr[gr.method == m]
        f50, tp, fp, fn = f1(x, 50)
        vr = g.vol_ratio_domain
        row = {"method": nm, "TP / FP / FN": f"{tp} / {fp} / {fn}", "F1@0.50": round(f50, 4), "F1@0.75": round(f1(x, 75)[0], 4),
               "mIoU (matched grains)": round(g.iou.mean(), 3),
               "median signed surface dist. [vox]": round(g.sd_mean_domain.median(), 3),
               "grains within ±5 % volume": round(((vr - 1).abs() <= 0.05).mean(), 3),
               "contacts P": round(x.gt6_tp_prec.sum() / x.gt6_n_cand.sum(), 3),
               "contacts R": round(x.gt6_tp_rec.sum() / x.gt6_n_ref.sum(), 3),
               "F1@0.50 core-free": round(f1(y, 50)[0], 4), "hardware": hw[m], "parameters": params[m]}
        if m != "sf":
            rn = {"6c-v3": "6c-v3 candidate prep-lite", "cpsam": "Cellpose-SAM (cpsam_v2)"}[m]
            exp = (f"{float(ref.loc[rn, 'median signed surface dist. [vox]']):+.3f}", f"{float(ref.loc[rn, 'within ±5 %']):.3f}")
            got = (f"{row['median signed surface dist. [vox]']:+.3f}", f"{row['grains within ±5 % volume']:.3f}")
            if exp != got:
                raise SystemExit(f"{m}: grain level {got} != stored {exp}")
        rows.append(row)
    t = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    t.to_csv(OUT / "final_table.csv", index=False)
    md = ["| " + " | ".join(t.columns) + " |", "|" + "---|" * len(t.columns)]
    md += ["| " + " | ".join(str(v) for v in r) + " |" for r in t.itertuples(index=False)]
    (OUT / "final_table.md").write_text("Pooled over the 52 test crops (8,614 valid GT grains); generated by "
                                        "`scripts/contribution_map_numbers.py`.\n\n" + "\n".join(md) + "\n", encoding="utf-8")
    print("\n".join(md))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
