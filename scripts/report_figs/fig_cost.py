#!/usr/bin/env python3
"""F14 (technical report): runtime and peak memory per 200^3 test crop and method, from the stored run records.
  BA-TOS         runs\\test_protocol\\v3\\<crop>\\v3_run.json: seconds_total, peak_memory_mb (CPU, whole pipeline)
  distance-tree  scale step of the same v3 run (steps[0], GT-free r_granulo) + prep_lite.json seconds + edt_shapes run.json
                 seconds_total; peak = max of the three stages (CPU; runs made 3 at a time, so not contention-free)
  Cellpose-SAM   runs\\cellpose\\cpsam_v2\\<crop>\\run.json: runtime_seconds (model.eval only, GPU RTX 5060), peak host RSS and
                 peak reserved VRAM
Different devices: this is not a like-for-like speed comparison.
Outputs: paper/figs/report/f14_cost.png, results/report/cost_per_crop.csv
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402

from common import BT, CP, DT, LITE, NUM, RUNS, VARIANT, all_crops, np, plt, save, style  # noqa: E402


def rows() -> pd.DataFrame:
    out = []
    for cid, c in all_crops(["test"]).items():
        v3 = json.loads((c["sf"] / "v3_run.json").read_text(encoding="utf-8"))
        sc = v3["steps"][0]
        assert sc["step"] == "scale", sc
        pl = json.loads((LITE / "masks" / cid / "prep_lite.json").read_text(encoding="utf-8"))
        es = json.loads((LITE / VARIANT / cid / "run.json").read_text(encoding="utf-8"))
        cp = json.loads((RUNS / "cellpose/cpsam_v2" / cid / "run.json").read_text(encoding="utf-8"))
        out += [{"crop_id": cid, "method": "bt", "seconds": v3["seconds_total"], "peak_gb": v3["peak_memory_mb"] / 1024},
                {"crop_id": cid, "method": "dt", "seconds": sc["seconds"] + pl["seconds"] + es["seconds_total"],
                 "seconds_scale": sc["seconds"], "seconds_mask": pl["seconds"], "seconds_tree": es["seconds_total"],
                 "peak_gb": max(sc["peak_memory_mb"], pl["peak_memory_mb"], es["peak_memory_mb"]) / 1024},
                {"crop_id": cid, "method": "cp", "seconds": cp["runtime_seconds"], "peak_gb": cp["peak_host_rss_mb"] / 1024,
                 "vram_gb": cp["peak_vram_reserved_mb"] / 1024}]
    return pd.DataFrame(out)


def main() -> None:
    d = rows()
    NUM.mkdir(parents=True, exist_ok=True)
    d.to_csv(NUM / "cost_per_crop.csv", index=False)
    order = sorted(d.crop_id.unique())
    x = np.arange(len(order))
    fig, axs = plt.subplots(2, 1, figsize=(7.2, 3.9), sharex=True)
    names = {"bt": ("BA-TOS, CPU", BT), "dt": ("distance-tree, CPU", DT), "cp": ("Cellpose-SAM, GPU (model.eval only)", CP)}
    w = 0.27
    summary = {}
    for k, (m, (name, col)) in enumerate(names.items()):
        s = d[d.method == m].set_index("crop_id").loc[order]
        summary[m] = {"median_s": float(s.seconds.median()), "max_s": float(s.seconds.max()),
                      "median_peak_gb": float(s.peak_gb.median()), "max_peak_gb": float(s.peak_gb.max())}
        axs[0].bar(x + (k - 1) * w, s.seconds, width=w, color=col, label=f"{name}: median {s.seconds.median():.0f} s")
        axs[1].bar(x + (k - 1) * w, s.peak_gb, width=w, color=col, label=f"{name}: median {s.peak_gb.median():.1f} GB")
    vr = d.loc[d.method == "cp", "vram_gb"]
    summary["cp"]["median_vram_gb"] = float(vr.median())
    axs[0].set_ylabel("seconds per crop")
    axs[1].set_ylabel("peak host memory [GB]")
    axs[1].set_xticks(x[::4]), axs[1].set_xticklabels([o.replace("GP01_", " ") for o in order[::4]], rotation=35, ha="right",
                                                      fontsize=5.5)
    for ax in axs:
        style(ax, "y")
        ax.legend(fontsize=6, frameon=False, loc="upper left", bbox_to_anchor=(0, 1.22), ncol=3)
    fig.text(0.99, 0.005, f"Cellpose-SAM also reserves {vr.median():.1f} GB of GPU memory (median)", ha="right", fontsize=6)
    fig.tight_layout(h_pad=1.6)
    save(fig, "f14_cost")
    dd = d[d.method == "dt"]
    summary["dt"] |= {"median_scale_s": float(dd.seconds_scale.median()), "median_mask_s": float(dd.seconds_mask.median()),
                      "median_tree_s": float(dd.seconds_tree.median())}
    (NUM / "f14_numbers.json").write_text(json.dumps(summary, indent=1), encoding="utf-8")
    print(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
