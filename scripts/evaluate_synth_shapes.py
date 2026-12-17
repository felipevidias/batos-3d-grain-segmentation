#!/usr/bin/env python3
r"""Phase 6c E2 evaluation: 6c, BA-TOS-SF (v3) and Cellpose-SAM (cpsam_v2) on the synthetic shape packs.

Protocol as on real data: evaluate_v2 no-marker, fraction 0.50, size filter off, valid GT = >= 1000 voxels and not touching a
face. Per pack and method: TP/FP/FN and F1 at 0.50 / 0.75, mIoU, contacts P/R vs GT 6-adjacency, and, over valid grains:
  over-segmented  : >= 2 instances lie mostly in the grain (more than half of the instance) and each covers >= 10 % of it;
  under-segmented : the grain is merged, i.e. one instance covers >= 50 % of it and >= 50 % of another GT grain (any GT
                    grain, excluded face-cut ones included); under_valid counts only merges whose partner is also valid.
6c diagnostics per valid grain (grains.csv): selected cores with most of their voxels in the grain (each core = one selected
maximum), EDT maxima in the grain (h-maxima at h = 0.1 and 1 voxel), and for the grain's largest core its compactness
(36 pi V^2 / S^3), that of its selected maximum, its g, r_max and volume.
Outputs: results/synth_shapes/{per_pack.csv, by_condition.csv, grains_6c.csv, maxima_6c.csv, f1_vs_aspect_ratio.png,
f1_vs_neck.png}; all_runs.csv rows phase6c_synth_shapes_<method>/<pack>. The report is written by hand from these.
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
from evaluate_phase6c import FRAC, contact_counts  # noqa: E402
from run_phase6c import RUNS, crops, result_dir  # noqa: E402
from shape_contacts_cellpose_v3 import adjacency, valid_labels  # noqa: E402

OUT = REPO / "results" / "synth_shapes"
CP = RUNS / "cellpose" / "synth_shapes_cpsam_v2"
METHODS = {"6c": "6c (EDT shapes)", "sf": "BA-TOS-SF", "cellpose": "Cellpose-SAM"}
SEG = "e23c/watershed/segmentations/batos_selective_distance_c1.tif"
MAX_H = (0.1, 1.0)


def joint(a: np.ndarray, b: np.ndarray) -> pd.DataFrame:
    m = (a > 0) & (b > 0)
    k = b.max() + 1
    u, n = np.unique(a[m].astype(np.int64) * k + b[m], return_counts=True)
    d = pd.DataFrame({"p": u // k, "g": u % k, "n": n})
    return d.assign(fp=d.n / np.bincount(a.ravel())[d.p], fg=d.n / np.bincount(b.ravel())[d.g])


def over_under(pred, gt, valid, partner_valid: bool = False) -> tuple[set, set]:
    """partner_valid=True: count a merge only if the other grain covered >= 50 % by the same instance is also valid
    (merges with excluded face-cut or < 1000-voxel grains are invisible to the matching, see E1 REPORT)."""
    j = joint(pred, gt)
    frag = j[(j.fp > 0.5) & (j.fg >= 0.10)].groupby("g").size()
    big = j[j.fg >= 0.5]
    if partner_valid:
        big = big[big.g.isin(valid)]
    multi = big.groupby("p").g.transform("size") >= 2
    return {int(g) for g in frag[frag >= 2].index if g in valid}, {int(g) for g in big[multi].g if g in valid}


def diagnostics(d: Path, gt, valid) -> pd.DataFrame:
    from skimage.morphology import h_maxima
    cores = tifffile.imread(d / "cores.tif").astype(np.int64)
    edt = ndi.distance_transform_edt(tifffile.imread(d / "mask.tif") > 0)
    g = pd.DataFrame({"gt": sorted(valid)}).set_index("gt")
    j = joint(cores, gt)
    j = j[j.fp > 0.5]
    g["n_cores"] = j.groupby("g").size()
    sh = pd.read_csv(d / "shapes.csv").set_index("label")
    top = j.sort_values("n", ascending=False).drop_duplicates("g").set_index("g").p
    for k in ("compactness_core", "compactness_max", "g", "r_max", "V_core", "rep_level"):
        g[k] = top.map(sh[k])
    for h in MAX_H:
        lab, n = ndi.label(h_maxima(edt, h) > 0, np.ones((3, 3, 3)))
        at = gt[tuple(np.array(ndi.maximum_position(lab > 0, lab, range(1, n + 1))).T)] if n else np.zeros(0, int)
        g[f"edt_maxima_h{h:g}"] = pd.Series(at).value_counts()
    cnt = [k for k in g if k.startswith(("n_cores", "edt_"))]
    g[cnt] = g[cnt].fillna(0).astype(int)
    return g.reset_index()


def eval_pack(c: dict) -> tuple[list[dict], pd.DataFrame]:
    from batos_v2.evaluate_v2 import evaluate
    gt = tifffile.imread(c["gt"]).astype(np.int64)
    valid = valid_labels(gt)
    ref = {p for p in adjacency(gt) if p[0] in valid and p[1] in valid}
    meta = {k: c[k] for k in ("crop_id", "condition", "family", "aspect_ratio", "neck", "dark_core", "seed")}
    d, sf = result_dir(c), Path(c["sf"])
    run6 = json.loads((d / "run.json").read_text(encoding="utf-8"))
    cp = CP / c["crop_id"]
    runc = json.loads((cp / "run.json").read_text(encoding="utf-8"))
    pred = {"6c": tifffile.imread(d / "labels.tif"), "cellpose": tifffile.imread(cp / "labels.tif")}
    failed, empty = (sf / "FAILED.json").exists(), (sf / "EMPTY").exists()
    runs = json.loads((sf / ("FAILED.json" if failed else "v3_run.json")).read_text(encoding="utf-8"))
    pred["sf"] = np.zeros(gt.shape, np.int64) if failed or empty else tifffile.imread(sf / SEG)
    gate = runs.get("gate") or {}
    info = {"6c": {"seconds": run6["seconds_method"], "peak_memory_mb": run6["peak_memory_mb"], "run_json": str(d / "run.json"),
                   "tree_internal_nodes": run6["n_internal_nodes"], "r_granulo": run6["r_granulo"],
                   "specimen_fraction": run6["specimen_fraction"], "mask_fraction": run6["mask_fraction"]},
            "sf": {"seconds": runs.get("seconds_total", runs.get("seconds")), "peak_memory_mb": runs.get("peak_memory_mb"),
                   "run_json": str(sf / "v3_run.json"), "sf_status": "failed" if failed else "empty" if empty else "ok",
                   "r_granulo": runs.get("r_granulo"), "sf_gate": gate.get("gate_triggered"), "sf_tos_markers": runs.get("tos_markers")},
            "cellpose": {"seconds": runc["runtime_seconds"], "peak_memory_mb": runc["peak_host_rss_mb"], "run_json": str(cp / "run.json")}}
    rows = []
    for m in METHODS:
        p = pred[m].astype(np.int64)
        s, _, morph = evaluate(p, gt, None, morph_iou=0.50, **FRAC)
        over, under = over_under(p, gt, valid)
        under_v = over_under(p, gt, valid, partner_valid=True)[1]
        p2g = dict(zip(morph.prediction_label.astype(int), morph.gt_label.astype(int))) if len(morph) else {}
        hit = set(p2g.values())
        rows.append(meta | {"method": m, "n_valid_gt": len(valid)}
                    | {k: v for k, v in s.items() if k.startswith(("tp_", "fp_", "fn_", "f1_", "precision_", "recall_", "mean_matched", "prediction_count"))}
                    | {"over": len(over), "under": len(under), "over_and_unmatched": len(over - hit), "under_and_unmatched": len(under - hit),
                       "under_valid": len(under_v), "under_valid_and_unmatched": len(under_v - hit),
                       "unmatched_other": len(valid - hit - over - under)}
                    | {f"contacts_{k}": v for k, v in contact_counts(p, p2g, ref).items()} | info[m])
    g = diagnostics(d, gt, valid)
    over, under = over_under(pred["6c"].astype(np.int64), gt, valid)
    under_v = over_under(pred["6c"].astype(np.int64), gt, valid, partner_valid=True)[1]
    g = g.assign(**meta, over=g["gt"].isin(over), under=g["gt"].isin(under), under_valid=g["gt"].isin(under_v))
    return rows, g


def by_condition(d: pd.DataFrame) -> pd.DataFrame:
    out = []
    for (cond, core), x in d.groupby(["condition", "dark_core"], sort=False):
        r = {"condition": cond, "dark_core": core, "aspect_ratio": x.aspect_ratio.iloc[0], "neck": x.neck.iloc[0],
             "packs": x.crop_id.nunique(), "valid_gt": int(x[x.method == "6c"].n_valid_gt.sum())}
        for m in METHODS:
            y = x[x.method == m]
            r |= {f"{m}_f1": y.f1_iou050.mean(), f"{m}_f1_sd": y.f1_iou050.std(ddof=1), f"{m}_f1_075": y.f1_iou075.mean(),
                  f"{m}_miou": y.mean_matched_iou050.mean()}
            r |= {f"{m}_{k}": int(y[c].sum()) for k, c in (("tp", "tp_iou050"), ("fp", "fp_iou050"), ("fn", "fn_iou050"),
                                                           ("over", "over"), ("under", "under"),
                                                           ("under_valid", "under_valid"))}
            r |= {f"{m}_contacts_p": y.contacts_tp_prec.sum() / max(1, y.contacts_n_cand.sum()),
                  f"{m}_contacts_r": y.contacts_tp_rec.sum() / max(1, y.contacts_n_ref.sum())}
        out.append(r)
    return pd.DataFrame(out)


def plot(d: pd.DataFrame, x: str, xlabel: str, path: Path, ref=None) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    style = {"6c": ("#2a78d6", "o"), "sf": ("#eb6834", "s"), "cellpose": ("#1baf7a", "^")}
    fig, ax = plt.subplots(1, 2, figsize=(9.5, 3.8), sharey=True)
    for k, core in enumerate((True, False)):
        for i, (m, lab) in enumerate(METHODS.items()):
            y = d[(d.method == m) & (d.dark_core == core) & d[x].notna()].groupby(x).f1_iou050.agg(["mean", "min", "max"])
            off = (i - 1) * 0.012 * (y.index.max() - y.index.min())
            ax[k].errorbar(y.index + off, y["mean"], [y["mean"] - y["min"], y["max"] - y["mean"]], label=lab, color=style[m][0],
                           marker=style[m][1], lw=2, ms=6, elinewidth=1, capsize=2)
            if m == "sf":   # frozen SF that failed or returned an empty volume scores 0: say so on the plot
                z = d[(d.method == m) & (d.dark_core == core) & d[x].notna()]
                nf = z.assign(no=z.sf_status != "ok").groupby(x).no.agg(["sum", "size"])
                for xv, r in nf[nf["sum"] > 0].iterrows():
                    ax[k].annotate(f"{int(r['sum'])}/{int(r['size'])} no output", (xv + off, y.loc[xv, "mean"]),
                                   textcoords="offset points", xytext=(0, 9), ha="center", fontsize=7, color=style[m][0])
        ax[k].set_title("with dark core" if core else "without dark core", fontsize=10)
        ax[k].set_xlabel(xlabel)
        ax[k].set_xticks(sorted(d[x].dropna().unique()))
        ax[k].set_ylim(-0.03, 1.05)
        ax[k].grid(axis="y", color="#dddddd", lw=0.6)
        ax[k].spines[["top", "right"]].set_visible(False)
    ax[0].set_ylabel("F1@0.50 (mean, range of 5 seeds)")
    fig.text(0.5, 0.005, "SF packs with no output (pipeline error or empty) are scored F1 = 0", ha="center", fontsize=7, color="#666666")
    ax[0].legend(frameon=False, fontsize=9, loc="center left")
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--workers", type=int, default=6)
    a = ap.parse_args(argv)
    from batos_v2.extinction_run import upsert
    from evaluate_tos_shapes import git_commit
    cs = crops(["synth_shapes"])
    missing = [c["crop_id"] for c in cs if result_dir(c) is None or not (CP / c["crop_id"] / "run.json").exists()
               or not any((Path(c["sf"]) / n).exists() for n in ("DONE", "EMPTY", "FAILED.json"))]
    if missing:
        raise SystemExit(f"{len(missing)} packs incomplete: {missing[:10]}")
    with ProcessPoolExecutor(a.workers) as ex:
        res = list(ex.map(eval_pack, cs))
    d = pd.DataFrame([r for rows, _ in res for r in rows])
    g = pd.concat([x for _, x in res], ignore_index=True)
    OUT.mkdir(parents=True, exist_ok=True)
    d.to_csv(OUT / "per_pack.csv", index=False)
    g.to_csv(OUT / "grains_6c.csv", index=False)
    b = by_condition(d)
    b.to_csv(OUT / "by_condition.csv", index=False)
    mx = g.groupby(["condition", "dark_core"], sort=False).agg(
        grains=("gt", "size"), cores_0=("n_cores", lambda s: int((s == 0).sum())), cores_1=("n_cores", lambda s: int((s == 1).sum())),
        cores_2plus=("n_cores", lambda s: int((s >= 2).sum())), edt_maxima_h01_mean=("edt_maxima_h0.1", "mean"),
        edt_maxima_h1_mean=("edt_maxima_h1", "mean"), edt_h1_2plus=("edt_maxima_h1", lambda s: int((s >= 2).sum())),
        compactness_core_median=("compactness_core", "median"), compactness_max_median=("compactness_max", "median"),
        g_median=("g", "median"), r_max_median=("r_max", "median"), over=("over", "sum"), under=("under", "sum"),
        under_valid=("under_valid", "sum")).reset_index()
    mx.to_csv(OUT / "maxima_6c.csv", index=False)
    plot(d, "aspect_ratio", "aspect ratio a/b", OUT / "f1_vs_aspect_ratio.png")
    plot(d, "neck", "neck radius w/r", OUT / "f1_vs_neck.png")
    commit = git_commit()
    upsert(REPO / "results" / "all_runs.csv", [
        {"experiment_id": f"phase6c_synth_shapes_{r['method']}/{r['crop_id']}", "method": f"phase6c_synth_{r['method']}",
         "model": METHODS[r["method"]], "volume": "synthetic", "crop": r["crop_id"], "device": "cuda" if r["method"] == "cellpose" else "cpu",
         "parameters": "split=synth_shapes;size_filter=none;eval=evaluate_v2:no_markers_fraction050",
         "runtime_seconds": r["seconds"], "peak_memory_mb": r["peak_memory_mb"], "tp": r["tp_iou050"], "fp": r["fp_iou050"],
         "fn": r["fn_iou050"], "precision": r["precision_iou050"], "recall": r["recall_iou050"], "f1_025": r["f1_iou025"],
         "f1_050": r["f1_iou050"], "f1_075": r["f1_iou075"], "ap50": "", "ap75": "", "mean_matched_iou": r["mean_matched_iou050"],
         "n_pred": r["prediction_count_evaluable"], "n_gt": r["n_valid_gt"], "git_commit": commit, "run_json": r["run_json"],
         "memory_run_json": ""} for r in d.to_dict("records")], ["experiment_id", "method", "parameters"])
    pd.set_option("display.width", 250, "display.max_columns", 60)
    print(b[["condition", "dark_core", "valid_gt", *[f"{m}_{k}" for m in METHODS for k in ("f1", "over", "under", "under_valid")]]].round(3).to_string())
    print(mx.round(3).to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
