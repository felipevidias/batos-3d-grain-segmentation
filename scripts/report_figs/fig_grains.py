#!/usr/bin/env python3
"""F8 (technical report): grain-level accuracy on the 52 test crops.
  f08a  per-grain IoU, distance-tree vs Cellpose-SAM, grains matched by both (inset: IoU difference)
  f08b  predicted / GT volume per matched grain, BA-TOS, distance-tree, Cellpose-SAM (evaluation domain), +-5 % band
  f08c  boundaries of three grains at the 5th, 50th and 95th percentile of the distance-tree IoU: GT / distance-tree /
        Cellpose-SAM contours on the central z slice, and r(method) - r(GT) along rays from the GT centroid
Data: runs\\edt_shapes\\lite\\grains\\<crop>.json (distance-tree "lite", Cellpose-SAM "cp") and runs\\edt_shapes\\lite_sfgrains\\grains
(BA-TOS "sf"): evaluate_v2 no-marker matching at IoU 0.50, evaluation domain (scripts/run_6c_lite.py grains).
Outputs: paper/figs/report/f08a_iou_scatter.png, f08b_volume_ratio.png, f08c_boundary_profiles.png, results/report/f08_numbers.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402

from common import (BT, CP, DT, GTC, INK, MUTED, NUM, RUNS, all_crops, contour, edges, gray, labels, ndi, np, plt, save,  # noqa: E402
                    show_gray, style)


def load() -> pd.DataFrame:
    rows = []
    for cid in all_crops(["test"]):
        r = json.loads((RUNS / "edt_shapes/lite/grains" / f"{cid}.json").read_text(encoding="utf-8"))["methods"]
        s = json.loads((RUNS / "edt_shapes/lite_sfgrains/grains" / f"{cid}.json").read_text(encoding="utf-8"))["methods"]
        for m, k, src in (("lite", "dt", r), ("cp", "cp", r), ("sf", "bt", s)):
            rows += [{"crop_id": cid, "gt": g["gt"], "method": k, "pred": g["pred"], "iou": g["iou"], "vr": g["vol_ratio_domain"],
                      "sd": g["sd_mean_domain"]} for g in src[m]["grains"]]
    return pd.DataFrame(rows)


def scatter(d: pd.DataFrame, res: dict) -> None:
    w = d[d.method.isin(["dt", "cp"])].pivot_table(index=["crop_id", "gt"], columns="method", values="iou").dropna()
    above, below = float((w.dt > w.cp).mean()), float((w.dt < w.cp).mean())
    res["scatter"] = {"n": len(w), "dt_higher": above, "dt_lower": below, "median_dt": float(w.dt.median()),
                      "median_cp": float(w.cp.median())}
    fig, ax = plt.subplots(figsize=(3.5, 3.4))
    ax.scatter(w.cp, w.dt, s=3, c=DT, alpha=0.25, lw=0)
    ax.plot([0.5, 1], [0.5, 1], color=INK, lw=0.7)
    ax.set_xlim(0.5, 1), ax.set_ylim(0.5, 1), ax.set_aspect("equal")
    ax.set_xlabel("IoU Cellpose-SAM"), ax.set_ylabel("IoU distance-tree")
    style(ax)
    ax.set_title(f"{len(w):,} grains matched by both; line = equal IoU\ndistance-tree higher on {above:.1%}, "
                 f"lower on {below:.1%}", fontsize=7)
    ins = ax.inset_axes([0.55, 0.1, 0.42, 0.3])
    ins.hist((w.dt - w.cp).clip(-0.1, 0.15), bins=50, color=DT)
    ins.axvline(0, color=INK, lw=0.6)
    ins.set_yticks([]), ins.tick_params(labelsize=6)
    ins.set_title("IoU difference", fontsize=6)
    for s in ("top", "right", "left"):
        ins.spines[s].set_visible(False)
    fig.tight_layout()
    save(fig, "f08a_iou_scatter")


def volumes(d: pd.DataFrame, res: dict) -> None:
    fig, ax = plt.subplots(figsize=(3.6, 3.4))
    bins = np.linspace(0.8, 1.3, 101)
    res["volume"] = {}
    for k, col, name in (("bt", BT, "BA-TOS"), ("dt", DT, "distance-tree"), ("cp", CP, "Cellpose-SAM")):
        v = d.loc[d.method == k, "vr"]
        within = float((v.sub(1).abs() <= 0.05).mean())
        res["volume"][k] = {"n": int(len(v)), "mean": float(v.mean()), "sd": float(v.std()), "within5": within}
        ax.hist(v.clip(0.8, 1.3), bins=bins, histtype="step", lw=1.4, color=col,
                label=f"{name}: {v.mean():.3f} ± {v.std():.3f}, ±5 %: {within:.1%}")
    ax.axvspan(0.95, 1.05, color="#eeeeee", zorder=0)
    ax.axvline(1, color=INK, lw=0.6)
    ax.set_xlabel("predicted / GT volume per matched grain\n(evaluation domain; clipped to 0.8-1.3)")
    ax.set_ylabel("grains")
    style(ax, "y")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, 1.27), frameon=False, fontsize=6.5)
    fig.tight_layout()
    save(fig, "f08b_volume_ratio")


def radial(m2: np.ndarray, c, ang) -> np.ndarray:
    out = np.full(len(ang), np.nan)
    r = np.arange(0, 60, 0.25)
    for i, t in enumerate(ang):
        y = np.round(c[0] + r * np.sin(t)).astype(int)
        x = np.round(c[1] + r * np.cos(t)).astype(int)
        ok = (y >= 0) & (y < m2.shape[0]) & (x >= 0) & (x < m2.shape[1])
        inside = np.zeros(len(r), bool)
        inside[ok] = m2[y[ok], x[ok]]
        if inside[0]:
            k = np.argmin(inside) if not inside.all() else len(r)
            out[i] = r[k - 1] + 0.5
    return out


def profiles(d: pd.DataFrame, res: dict) -> None:
    C = all_crops(["test"])
    w = d[d.method.isin(["dt", "cp"])].pivot_table(index=["crop_id", "gt"], columns="method", values=["iou", "pred", "sd"]).dropna()
    w.columns = [f"{a}_{b}" for a, b in w.columns]
    w = w.sort_values("iou_dt").reset_index()
    picks = [(p, w.iloc[int(round(p / 100 * (len(w) - 1)))]) for p in (5, 50, 95)]
    fig, axs = plt.subplots(3, 2, figsize=(7.2, 7.6), gridspec_kw={"width_ratios": [1, 2.2]})
    ang = np.deg2rad(np.arange(0, 360, 2))
    res["profiles"] = []
    for i, (p, r) in enumerate(picks):
        c = C[r.crop_id]
        gt = labels("gt", c)
        sl = ndi.find_objects((gt == int(r["gt"])).astype(np.int32))[0]
        z = (sl[0].start + sl[0].stop) // 2
        cy, cx = [float(v) for v in ndi.center_of_mass(gt[z] == int(r["gt"]))]
        g2 = gray(c)[z]
        m = {"gt": gt[z] == int(r["gt"]), "dt": labels("dt", c)[z] == int(r.pred_dt), "cp": labels("cp", c)[z] == int(r.pred_cp)}
        ax = axs[i, 0]
        show_gray(ax, g2, 13000, 54000)
        for k, col in (("dt", DT), ("cp", CP), ("gt", GTC)):
            contour(ax, m[k].astype(int), col)
        ax.set_xlim(cx - 28, cx + 28), ax.set_ylim(cy + 28, cy - 28)
        ax.set_title(f"P{p} of distance-tree IoU\n{r.crop_id}, GT {int(r["gt"])}, z = {z}", fontsize=6.5)
        rad = {k: radial(v, (cy, cx), ang) for k, v in m.items()}
        ax = axs[i, 1]
        for k, col, name in (("dt", DT, "distance-tree"), ("cp", CP, "Cellpose-SAM")):
            ax.plot(np.rad2deg(ang), rad[k] - rad["gt"], color=col, lw=1.3,
                    label=f"{name}: IoU {r[f'iou_{k}']:.3f}, 3-D mean signed dist. {r[f'sd_{k}']:+.2f} voxel")
        ax.axhline(0, color=INK, lw=0.6)
        ax.set_xlim(0, 360), ax.set_xticks(range(0, 361, 90))
        ax.set_ylabel("r(method) - r(GT) [voxel]")
        style(ax, "y")
        ax.legend(fontsize=6.5, loc="lower left", bbox_to_anchor=(0, 0.98), ncol=1, frameon=False)
        res["profiles"].append({"percentile": p, "crop_id": r.crop_id, "gt": int(r["gt"]), "iou_dt": float(r.iou_dt),
                                "iou_cp": float(r.iou_cp), "radial_mean_dt": float(np.nanmean(rad["dt"] - rad["gt"])),
                                "radial_mean_cp": float(np.nanmean(rad["cp"] - rad["gt"]))})
    axs[-1, 1].set_xlabel("angle on the central z slice [deg]")
    fig.suptitle("Contours: distance-tree (blue), Cellpose-SAM (orange), GT (magenta, drawn last); right: radial distance to the GT "
                 "contour (+ = outside GT)", fontsize=7.5)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    save(fig, "f08c_boundary_profiles")


if __name__ == "__main__":
    d = load()
    res = {}
    scatter(d, res)
    volumes(d, res)
    profiles(d, res)
    NUM.mkdir(parents=True, exist_ok=True)
    (NUM / "f08_numbers.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    print(json.dumps(res, indent=1))
