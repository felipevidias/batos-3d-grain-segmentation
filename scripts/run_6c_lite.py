#!/usr/bin/env python3
r"""6c-v3 candidate "prep-lite": the frozen 6c-v2 selector (alpha 0.1, beta 8, s 0.93, V_min 0.1 V_grain) on the mask of
batos_v4.prep_lite (raw greyscale, specimen without membrane, Otsu, fill holes; no openrec, no subtraction, no closing).
r_granulo from the frozen prep; only the mask changes. 12 dev + 52 test crops. GT is read only by eval / grains.

Steps (resume-safe, outputs in C:\BA_TOS_DATA\runs\edt_shapes\lite\):
  run    masks\<crop>\ (prep_lite) then a0.1_b8_s0.93_m0.1vg\<crop>\ (edt_shapes --mask --face-fg); memory admission as
         run_phase6c (prep-lite 1.5 GB, 6c 4.4 GB per 200^3 crop).
  eval   scripts/run_6c_fixes.eval_one on the lite runs (evaluate_v2 no-marker fraction 0.50, seed-ignore, HD95, contacts,
         face merges) -> results/edt_shapes/fixes/grid_6cv3_lite.csv (variant 'lite_a0.1_b8_s0.93_m0.1vg').
  grains per crop and method (lite, 6c-v2, Cellpose-SAM cpsam_v2): matched grains (no-marker, IoU 0.50) with IoU, domain
         volume ratio, domain mean signed surface distance, max outward distance outside the membrane; FPs with their
         membrane fraction. Membrane (GT-based, evaluation only) = 6-connected components >= 10 000 voxels of GT background
         above the 6c-v2 Otsu threshold on the normalised openrec image (as BOUNDARY.md §2). Cache: lite\grains\<crop>.json.
  report tables (dev and test separately; crop-macro and pooled separately), pass rule, 20 interior bleeding grains
         -> results/edt_shapes/lite/*.csv, tables.md.
Batos env: python -I scripts\run_6c_lite.py run --workers 2 --ram-gb 6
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
import scipy.ndimage as ndi
import tifffile

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "scripts"), str(REPO / "src")]
import run_6c_fixes as fx  # noqa: E402
from run_phase6c import PEAK_GB, RUNS, Budget, call, crops, log  # noqa: E402

VARIANT = "a0.1_b8_s0.93_m0.1vg"
NAME = "lite_" + VARIANT
LITE = RUNS / "edt_shapes" / "lite"
fx.ROOT = LITE  # eval_one reads <ROOT>/<variant>/<crop> and caches in <ROOT>/eval/<variant>/ (set at import: also in workers)
V2 = RUNS / "edt_shapes" / "fixes" / VARIANT
CP = RUNS / "cellpose" / "cpsam_v2"
OUT = REPO / "results" / "edt_shapes" / "lite"
FX = REPO / "results" / "edt_shapes" / "fixes"
PEAK_LITE = 1.5
PEAK_6C = 5.7  # measured 5.6 GB on EFRGP01_00_crop04 (lite mask; PEAK_GB["6c"] = 4.4 is the SF-mask value)
SIX = ndi.generate_binary_structure(3, 1)
MEMBRANE_MIN = 10_000
METHODS = {"lite": (LITE / VARIANT, "labels_all.tif"), "v2": (V2, "labels_all.tif"), "cp": (CP, "labels.tif")}


def all_crops() -> list[dict]:
    cs = crops(["dev", "test"])
    if len(cs) != 64:
        raise SystemExit(f"expected 12 + 52 crops, got {len(cs)}")
    return cs


def run_one(c: dict, bud: Budget) -> str:
    cid = c["crop_id"]
    md, d = LITE / "masks" / cid, LITE / VARIANT / cid
    if (d / "run.json").exists():
        return "kept"
    pj = c["prep"] / cid / "prep.json"
    if not pj.exists():
        raise SystemExit(f"{cid}: frozen prep missing ({pj})")
    try:
        if not (md / "prep_lite.json").exists():
            if md.exists():
                shutil.rmtree(md)
            bud.run(PEAK_LITE, lambda: call("batos_v4.prep_lite", ["--gray", c["gray"], "--prep-json", pj, "--out", md],
                                            LITE / "logs" / f"{cid}_prep_lite.log"))
        if d.exists():
            shutil.rmtree(d)
        r = json.loads(pj.read_text(encoding="utf-8"))["r_granulo"]
        args = ["--crop-id", cid, "--openrec", c["prep"] / cid / "openrec_flat.tif", "--gray", c["gray"], "--r-granulo", r,
                "--sf-markers", c["sf"] / "e11/watershed/normalized_markers/tos_e11_min.tif", "--out", LITE / VARIANT,
                "--no-baselines", "--face-rule", "flag", "--selector", "height", "--alpha", 0.1, "--beta", 8,
                "--convexity", 0.93, "--min-instance", "0.1vg", "--mask", md / "mask_lite.tif", "--face-fg", md / "face_fg.tif"]
        bud.run(PEAK_6C, lambda: call("batos_v4.edt_shapes", args, LITE / "logs" / f"{cid}_6c.log"))
    except subprocess.CalledProcessError as e:
        log(f"{cid} FAILED: {e}")
        return "failed"
    rec = json.loads((d / "run.json").read_text(encoding="utf-8"))
    log(f"{cid} {rec['seconds_total']}s instances {rec['n_instances']} peak {rec['peak_memory_mb']} MB")
    return "ok"


def step_run(workers: int, ram: float, only: list[str] | None) -> int:
    cs = [c for c in all_crops() if not only or c["crop_id"] in only]
    bud = Budget(ram)
    t = time.time()
    with ThreadPoolExecutor(workers) as ex:
        res = list(ex.map(lambda c: run_one(c, bud), cs))
    s = pd.Series(res).value_counts().to_dict()
    log(f"finished {len(cs)} crops in {time.time() - t:.0f}s: {s}")
    return 1 if s.get("failed") else 0


def eval_job(c: dict) -> dict:
    return fx.eval_one((c, VARIANT))


def step_eval(workers: int) -> int:
    cs = all_crops()
    miss = [c["crop_id"] for c in cs if not (LITE / VARIANT / c["crop_id"] / "run.json").exists()]
    if miss:
        raise SystemExit(f"{len(miss)} lite runs missing, e.g. {miss[:5]}")
    with ProcessPoolExecutor(workers) as ex:
        rows = list(ex.map(eval_job, cs))
    g = pd.DataFrame(rows).assign(variant=NAME)
    g.to_csv(FX / "grid_6cv3_lite.csv", index=False)
    log(f"wrote {FX / 'grid_6cv3_lite.csv'} ({len(g)} rows)")
    return 0


# --------------------------------------------------------------------------- grain level
def membrane(c: dict, gt: np.ndarray) -> np.ndarray:
    from diagnose_6cv2_boundary import ws_mod
    img = ws_mod().normalize_image(np.squeeze(tifffile.imread(c["prep"] / c["crop_id"] / "openrec_flat.tif")))
    thr = json.loads((V2 / c["crop_id"] / "run.json").read_text(encoding="utf-8"))["otsu_threshold"]
    lab, _ = ndi.label((gt == 0) & (img > thr), SIX)
    big = np.bincount(lab.ravel()) >= MEMBRANE_MIN
    big[0] = False
    return big[lab]


def grains_one(c: dict) -> str:
    from compare_6c_cellpose import box, match, signed_surface
    from batos_v2.evaluate_v2 import reference_protocol
    cid = c["crop_id"]
    f = LITE / "grains" / f"{cid}.json"
    if f.exists():
        return cid
    gt = tifffile.imread(c["gt"]).astype(np.int64)
    prot = reference_protocol(gt)
    mem = membrane(c, gt)
    # membrane sheet: membrane voxels > 2 voxels from every GT grain (the component also holds the partial-volume rims of the
    # grains that touch it: 36 % of it within 2 voxels on EOSGP01_00_test04); membrane metrics use the sheet
    sheet = mem & (ndi.distance_transform_edt(gt == 0) > 2)
    ign = prot["ignore_mask"]
    gsize = np.bincount(gt.ravel())
    gsl = ndi.find_objects(gt)
    res = {"crop_id": cid, "set": c["set"], "membrane_voxels": int(mem.sum()), "sheet_voxels": int(sheet.sum()), "methods": {}}
    for m, (root, fname) in METHODS.items():
        p = root / cid / fname
        if not p.exists():
            raise SystemExit(f"missing prediction {p}")
        pred = tifffile.imread(p).astype(np.int64)
        ev, _, (mp, mg, miou), _ = match(pred, prot)
        psize = np.bincount(pred.ravel())
        psl = ndi.find_objects(pred)
        pmem = np.bincount(pred[mem], minlength=len(psize))
        psheet = np.bincount(pred[sheet], minlength=len(psize))
        grains = []
        for q, g, v in zip(mp.tolist(), mg.tolist(), miou.tolist()):
            sl = box(tuple(slice(min(a.start, b.start), max(a.stop, b.stop)) for a, b in zip(psl[q - 1], gsl[g - 1])), gt.shape)
            pm = (pred[sl] == q) & ~ign[sl]
            gm = gt[sl] == g
            d = signed_surface(pm, gm)
            # max outward distance of a surface voxel outside the membrane (BOUNDARY.md §2 'sd_max')
            sdf = np.where(gm, -(ndi.distance_transform_edt(gm) - 0.5), ndi.distance_transform_edt(~gm) - 0.5)
            surf = pm & ~ndi.binary_erosion(pm, SIX) & ~mem[sl]
            grains.append({"gt": g, "pred": q, "iou": v, "vol_ratio_domain": float(pm.sum() / gsize[g]),
                           "sd_mean_domain": float(d.mean()), "sd_max_nonmembrane": float((sdf[surf] + 0.5).max()) if surf.any() else np.nan,
                           "face_merged": bool(pm.sum() < 0.98 * psize[q]), "membrane_voxels": int(pmem[q]),
                           "sheet_voxels": int(psheet[q])})
        fps = [{"pred": int(q), "voxels": int(psize[q]), "membrane_fraction": float(pmem[q] / psize[q]),
                "sheet_fraction": float(psheet[q] / psize[q])}
               for q in sorted(set(ev.tolist()) - set(mp.tolist()))]
        res["methods"][m] = {"tp": len(mp), "fp": len(ev) - len(mp), "fn": len(prot["valid_ids"]) - len(mp), "grains": grains,
                             "fps": fps, "membrane_voxels_in_instances": int(pmem[1:].sum()), "sheet_voxels_in_instances": int(psheet[1:].sum())}
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(res, default=lambda x: x.item() if hasattr(x, "item") else str(x)), encoding="utf-8")
    return cid


def step_grains(workers: int) -> int:
    cs = all_crops()
    with ProcessPoolExecutor(workers) as ex:
        for cid in ex.map(grains_one, cs):
            log(f"grains {cid}")
    return 0


# --------------------------------------------------------------------------- report
LABEL = {"lite": "6c-v3 candidate prep-lite", "v2": "6c-v2 (frozen)", "cp": "Cellpose-SAM (cpsam_v2)"}


def per_crop_metrics() -> pd.DataFrame:
    """evaluate_v2-based per-crop rows for lite (grid_6cv3_lite), 6c-v2 (its eval cache) and Cellpose (real/per_crop.csv)."""
    cs = {c["crop_id"]: c for c in all_crops()}
    lite = pd.read_csv(FX / "grid_6cv3_lite.csv").assign(method="lite")
    v2 = pd.DataFrame([json.loads((RUNS / "edt_shapes" / "fixes" / "eval" / VARIANT / f"{cid}.json").read_text(encoding="utf-8"))
                       for cid in cs]).assign(method="v2")
    cp = pd.read_csv(REPO / "results" / "edt_shapes" / "real" / "per_crop.csv")
    cp = cp[cp.method == "cellpose:cpsam_v2"].assign(method="cp")
    fm = pd.read_csv(FX / "face_merges_per_crop.csv")
    cpf = fm[fm.method == "cellpose:cpsam_v2"].drop(columns=["split", "specimen", "method"])
    cp = cp.drop(columns=[k for k in cpf.columns if k != "crop_id" and k in cp]).merge(cpf, on="crop_id", validate="one_to_one")
    gv = fm[fm.method == "6c_frozen"][["crop_id", "gt_voxels"]]
    lite, v2 = (x.merge(gv, on="crop_id", validate="one_to_one") for x in (lite, v2))
    from report_6c_fixes_f4 import COLS
    d = pd.concat([x[[k for k in COLS if k in x]] for x in (lite, v2, cp)], ignore_index=True)
    d["set"] = d.crop_id.map(lambda k: cs[k]["set"])
    n = d.groupby(["set", "method"]).crop_id.nunique()
    if not ((n.xs("dev", level=0) == 12).all() and (n.xs("test", level=0) == 52).all() and len(n) == 6):
        raise SystemExit(f"incomplete per-crop table: {n.to_dict()}")
    return d


def grain_tables() -> tuple[pd.DataFrame, pd.DataFrame]:
    gr, fp, cr = [], [], []
    for f in sorted((LITE / "grains").glob("*.json")):
        r = json.loads(f.read_text(encoding="utf-8"))
        for m, x in r["methods"].items():
            cr.append({"crop_id": r["crop_id"], "set": r["set"], "method": m, "sheet_voxels": r["sheet_voxels"],
                       "sheet_in_instances": x["sheet_voxels_in_instances"]})
            gr += [dict(g, crop_id=r["crop_id"], set=r["set"], method=m) for g in x["grains"]]
            fp += [dict(q, crop_id=r["crop_id"], set=r["set"], method=m) for q in x["fps"]]
    return pd.DataFrame(gr), pd.DataFrame(fp), pd.DataFrame(cr)


def step_report() -> int:
    import report_6c_fixes_f4 as f4
    OUT.mkdir(parents=True, exist_ok=True)
    d = per_crop_metrics()
    gr, fp, cr = grain_tables()
    if gr.crop_id.nunique() != 64:
        raise SystemExit(f"grain cache incomplete: {gr.crop_id.nunique()} / 64 crops")
    # consistency: the grain-level matching must reproduce the evaluator's TP per method and crop
    tp_g = gr.groupby(["crop_id", "method"]).size()
    tp_e = d.set_index(["crop_id", "method"]).tp_iou050
    bad = (tp_g.reindex(tp_e.index).fillna(0) != tp_e)
    if bad.any():
        raise SystemExit(f"grain matching != evaluator TP on {int(bad.sum())} (crop, method), e.g. {bad[bad].index[:5].tolist()}")
    f4.NAMES = LABEL
    txt, rows = [], []
    for s in ("dev", "test"):
        x = d[d.set == s]
        macro, pooled = f4.tables(x)
        g, q, k = gr[gr.set == s], fp[fp.set == s], cr[cr.set == s]
        extra = []
        for m in LABEL:
            gm, qm, km = g[g.method == m], q[q.method == m], k[k.method == m]
            vr = gm.vol_ratio_domain
            extra.append({"method": LABEL[m], "matched grains": len(gm),
                          "median signed surface dist. [vox]": f"{gm.sd_mean_domain.median():+.3f}",
                          "volume ratio mean ± SD": f"{vr.mean():.3f} ± {vr.std(ddof=1):.3f}",
                          "within ±5 %": f"{((vr - 1).abs() <= 0.05).mean():.3f}",
                          "membrane FPs (≥ 50 % membrane)": int((qm.membrane_fraction >= 0.5).sum()),
                          "FPs with membrane-sheet voxels": int((qm.sheet_fraction > 0).sum()),
                          "membrane sheet in instances": f"{km.sheet_in_instances.sum() / max(1, km.sheet_voxels.sum()):.3f}",
                          "matched grains with ≥ 100 sheet voxels": int((gm.sheet_voxels >= 100).sum())})
        extra = pd.DataFrame(extra)
        for t, nm in ((macro, "crop_macro"), (pooled, "pooled"), (extra, "grain_level")):
            t.to_csv(OUT / f"{s}_{nm}.csv", index=False)
        txt += [f"## {s} ({x.crop_id.nunique()} crops)\n", "### Crop-macro (mean ± sample SD over crops)\n", f4.md(macro),
                "\n### Pooled over crops\n", f4.md(pooled), "\n### Grain level (pooled over matched grains, evaluation domain)\n", f4.md(extra), ""]
        for m in ("lite", "v2"):
            y = x[x.method == m]
            rows.append({"set": s, "method": m, "tp": int(y.tp_iou050.sum()), "fp": int(y.fp_iou050.sum()), "fn": int(y.fn_iou050.sum())})
    det = pd.DataFrame(rows).pivot(index="set", columns="method")
    ok = {s: bool(det.loc[s, ("tp", "lite")] >= det.loc[s, ("tp", "v2")] and det.loc[s, ("fp", "lite")] <= det.loc[s, ("fp", "v2")]
                  and det.loc[s, ("fn", "lite")] <= det.loc[s, ("fn", "v2")]) for s in ("dev", "test")}
    txt += ["## Pass rule (TP/FP/FN at IoU 0.50, no-marker, pooled: not worse than 6c-v2 on both sets)\n",
            f4.md(pd.DataFrame([{"set": s, "lite TP / FP / FN": "{} / {} / {}".format(*(det.loc[s, (k, 'lite')] for k in ('tp', 'fp', 'fn'))),
                                 "6c-v2 TP / FP / FN": "{} / {} / {}".format(*(det.loc[s, (k, 'v2')] for k in ('tp', 'fp', 'fn'))),
                                 "not worse": ok[s]} for s in ("dev", "test")])),
            f"\n**{'PASS' if all(ok.values()) else 'FAIL'}**\n"]
    # per-crop detection deltas
    pc = d[d.method.isin(["lite", "v2"])].pivot_table(index=["set", "crop_id"], columns="method",
                                                      values=["tp_iou050", "fp_iou050", "fn_iou050", "f1_iou050", "mean_matched_iou050"])
    pc.columns = [f"{a}_{b}" for a, b in pc.columns]
    pc = pc.reset_index()
    pc["worse"] = (pc.tp_iou050_lite < pc.tp_iou050_v2) | (pc.fp_iou050_lite > pc.fp_iou050_v2) | (pc.fn_iou050_lite > pc.fn_iou050_v2)
    pc.to_csv(OUT / "per_crop_detection.csv", index=False)
    w = pc[pc.worse]
    txt += [f"Crops where lite detection is worse than 6c-v2: {len(w)}\n",
            f4.md(w[["set", "crop_id", "tp_iou050_v2", "fp_iou050_v2", "fn_iou050_v2", "tp_iou050_lite", "fp_iou050_lite", "fn_iou050_lite"]]) if len(w) else "", ""]
    # 20 interior bleeding grains (BOUNDARY.md §2b) before / after
    top = pd.read_csv(REPO / "results" / "compare_6c_cellpose" / "boundary" / "bleed_top20.csv")
    b = []
    for r in top.itertuples():
        row = {"crop_id": r.crop_id, "gt_label": r.gt_label, "class": r.class_line.split(" (")[0], "BOUNDARY sd_max": round(r.sd_max, 2)}
        for m in ("v2", "lite", "cp"):
            h = gr[(gr.crop_id == r.crop_id) & (gr["gt"] == r.gt_label) & (gr.method == m)]
            row[f"{m} matched"] = len(h) == 1
            row[f"{m} IoU"] = round(float(h.iou.iloc[0]), 3) if len(h) else np.nan
            row[f"{m} max outward"] = round(float(h.sd_max_nonmembrane.iloc[0]), 2) if len(h) else np.nan
            row[f"{m} membrane voxels"] = int(h.membrane_voxels.iloc[0]) if len(h) else np.nan
        b.append(row)
    b = pd.DataFrame(b)
    b.to_csv(OUT / "bleed_top20_before_after.csv", index=False)
    if not ((b["v2 max outward"] - b["BOUNDARY sd_max"]).abs() <= 0.01).all():
        raise SystemExit("6c-v2 max outward distance does not reproduce BOUNDARY.md bleed_top20.csv")
    txt += ["## 20 interior bleeding grains (BOUNDARY.md §2b), max outward surface distance outside the membrane [vox]\n",
            f4.md(b),
            f"\nmedian max outward: 6c-v2 {b['v2 max outward'].median():.2f}, lite {b['lite max outward'].median():.2f}, "
            f"Cellpose {b['cp max outward'].median():.2f}; lite lower on {int((b['lite max outward'] < b['v2 max outward']).sum())} / 20\n"]
    (OUT / "tables.md").write_text("\n".join(txt), encoding="utf-8")
    print("\n".join(txt))
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("cmd", choices=["run", "eval", "grains", "report"])
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--ram-gb", type=float, default=6.0)
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args(argv)
    if a.cmd == "run":
        return step_run(a.workers, a.ram_gb, a.only)
    if a.cmd == "eval":
        return step_eval(a.workers)
    if a.cmd == "grains":
        return step_grains(a.workers)
    return step_report()


if __name__ == "__main__":
    raise SystemExit(main())
