#!/usr/bin/env python3
r"""Phase 6c E2 step 4: why 6c fails on some synthetic packs (diagnosis only, the method is not changed).

Three checks, read from the 6c run folders (runs/synth_shapes/6c/<pack>) and the pack GT:
  pairs   : for every contacting pair, the EDT saddle at the neck (max EDT on the GT interface), the grains' EDT maximum and
            the volume of each grain's own max-tree node just above the saddle (the component of {EDT > saddle} inside
            the grain), compared with the shape-space floor ext_threshold = v_grain / 8 used by edt_shapes.
  bimodal : per population (r = 7 / r = 14 by GT volume), grains with a selected core, grains merged with another valid
            grain, and median coverage of the grain by the 6c mask, next to the pack's GT-free r_granulo.
  giant   : selected nodes whose core volume exceeds 20 v_grain (all synthetic packs, and the real dev/test runs).
Outputs: results/synth_shapes/diagnosis_{pairs,bimodal,giant}.csv. GT is read only here, for the diagnosis.
Batos env: python -I scripts\diagnose_synth_6c.py
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from scipy import ndimage as ndi

REPO = Path(__file__).resolve().parents[1]
PACKS = Path(r"C:\BA_TOS_DATA\crops_synth_shapes")
RUN6 = Path(r"C:\BA_TOS_DATA\runs\synth_shapes\6c")
REAL = Path(r"C:\BA_TOS_DATA\runs\edt_shapes")
OUT = REPO / "results" / "synth_shapes"


def pairs() -> pd.DataFrame:
    rows = []
    for d in sorted(RUN6.glob("pairs_*")):
        gt = tifffile.imread(PACKS / d.name / "labels.tif")
        run = json.loads((d / "run.json").read_text(encoding="utf-8"))
        edt = ndi.distance_transform_edt(tifffile.imread(d / "mask.tif") > 0)
        con = pd.read_csv(PACKS / d.name / "contacts.csv")
        for a, b in con[["a", "b"]].to_numpy():
            A, B = gt == a, gt == b
            iface = (A & ndi.binary_dilation(B)) | (B & ndi.binary_dilation(A))
            if not iface.any():
                raise RuntimeError(f"{d.name}: pair {a}-{b} has no interface")
            s = float(edt[iface].max())
            for g, X in ((a, A), (b, B)):
                lab, n = ndi.label(X & (edt > s))
                v = int(np.bincount(lab.ravel())[1:].max()) if n else 0
                rows.append({"pack": d.name, "gt": int(g), "partner": int(b if g == a else a), "saddle": s,
                             "r_max": float(edt[X].max()), "node_volume_above_saddle": v,
                             "ext_threshold": run["ext_threshold"], "r_granulo": run["r_granulo"],
                             "below_floor": v < run["ext_threshold"]})
    return pd.DataFrame(rows)


def bimodal(grains: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for p, x in grains[grains.condition == "bimodal"].groupby("crop_id"):
        gt = tifffile.imread(PACKS / p / "labels.tif")
        m = tifffile.imread(RUN6 / p / "mask.tif") > 0
        run = json.loads((RUN6 / p / "run.json").read_text(encoding="utf-8"))
        vol = np.bincount(gt.ravel())
        cov = np.bincount(gt.ravel(), weights=m.ravel(), minlength=vol.size) / np.maximum(vol, 1)
        ids = x["gt"].to_numpy()
        big = vol[ids] > 6000          # r = 14 sphere: 11,494 voxels; r = 7: 1,437
        for name, sel in (("r7", ~big), ("r14", big)):
            rows.append({"pack": p, "population": name, "r_granulo": run["r_granulo"], "ext_threshold": run["ext_threshold"],
                         "grains": int(sel.sum()), "with_core": int((x.n_cores.to_numpy()[sel] >= 1).sum()),
                         "merged_with_valid": int(x.under_valid.to_numpy()[sel].astype(bool).sum()),
                         "mask_coverage_median": float(np.median(cov[ids[sel]]))})
    return pd.DataFrame(rows)


def giant() -> pd.DataFrame:
    rows = []
    runs = [(d, "synthetic") for d in sorted(RUN6.iterdir())] + [(d, "real") for d in sorted(REAL.glob("v4edt*/*"))]
    for d, kind in runs:
        if not (d / "shapes.csv").exists():
            continue
        s = pd.read_csv(d / "shapes.csv")
        run = json.loads((d / "run.json").read_text(encoding="utf-8"))
        big = s[s.V_core > 20 * run["v_grain"]]
        rows.append({"run": d.name, "set": kind, "n_selected": len(s), "n_giant": len(big),
                     "giant_V_core_max": float(big.V_core.max()) if len(big) else np.nan,
                     "giant_g_min": float(big.g.min()) if len(big) else np.nan,
                     "giant_extinction_max": float(big.extinction.max()) if len(big) else np.nan,
                     "v_grain": run["v_grain"], "n_regional_maxima": run["n_regional_maxima"],
                     "n_nesting_conflicts_dropped": run["n_nesting_conflicts_dropped"]})
    return pd.DataFrame(rows)


def main() -> int:
    grains = pd.read_csv(OUT / "grains_6c.csv")
    p, b, g = pairs(), bimodal(grains), giant()
    p.to_csv(OUT / "diagnosis_pairs.csv", index=False)
    b.to_csv(OUT / "diagnosis_bimodal.csv", index=False)
    g.to_csv(OUT / "diagnosis_giant.csv", index=False)
    p["w"] = p.pack.str.extract(r"pairs_w(\dp\d)")[0].str.replace("p", ".").astype(float)
    pd.set_option("display.width", 200)
    print(p.groupby("w").agg(saddle=("saddle", "median"), r_max=("r_max", "median"), V_med=("node_volume_above_saddle", "median"),
                             V_min=("node_volume_above_saddle", "min"), V_max=("node_volume_above_saddle", "max"),
                             floor=("ext_threshold", "median"), below=("below_floor", "mean")).round(2).to_string())
    print(b.groupby(["population", "r_granulo"]).agg(packs=("pack", "size"), grains=("grains", "sum"), with_core=("with_core", "sum"),
                                                     merged=("merged_with_valid", "sum"),
                                                     coverage=("mask_coverage_median", "median")).round(2).to_string())
    print(g[g.n_giant > 0].to_string(index=False))
    print(g.groupby("set").agg(runs=("run", "size"), with_giant=("n_giant", lambda s: int((s > 0).sum()))).to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
