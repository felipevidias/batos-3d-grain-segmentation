#!/usr/bin/env python3
r"""E3: before / after figures of the dark-core fill (scripts/make_nocore_crops.py), for a visual check.

Per crop: the central z slice before and after, the filled voxels outlined, a zoom on the slice window with the most filled voxels,
and a grey-level profile along x through the largest filled core in that slice (before vs after).
Output: results/nocore/figs/<crop>_z<z>.png
Batos env: python -I scripts\make_nocore_figs.py EFRGP01_00_crop04 <test crop> <test crop>  |  --literal EFRGP01_00_crop04
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import scipy.ndimage as ndi  # noqa: E402
import tifffile  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "results" / "nocore" / "figs"
ROOTS = [Path(r"C:\BA_TOS_DATA\crops_nocore"), Path(r"C:\BA_TOS_DATA\crops_test_nocore")]


def fig(cid: str, root: Path | None = None, suffix: str = "") -> Path:
    d = root / cid if root else next(r / cid for r in ROOTS if (r / cid / "nocore.json").exists())
    info = json.loads((d / "nocore.json").read_text(encoding="utf-8"))
    before = tifffile.imread(info["gray_original"])
    after = tifffile.imread(d / "gray.tif")
    filled = tifffile.imread(d / "filled.tif") > 0
    z = before.shape[0] // 2
    b, a, f = before[z].astype(float), after[z].astype(float), filled[z]
    w = 64
    dens = ndi.uniform_filter(f.astype(float), w)
    cy, cx = np.unravel_index(np.argmax(dens), dens.shape)
    y0, x0 = int(np.clip(cy - w // 2, 0, b.shape[0] - w)), int(np.clip(cx - w // 2, 0, b.shape[1] - w))
    lab, n = ndi.label(f)
    k = int(np.argmax(np.bincount(lab.ravel())[1:])) + 1 if n else 0
    py, px = (np.round(ndi.center_of_mass(lab == k)).astype(int) if n else (b.shape[0] // 2, b.shape[1] // 2))
    lo, hi = np.percentile(b, [1, 99.5])
    fg, ax = plt.subplots(2, 3, figsize=(15, 10), constrained_layout=True)
    for i, (im, t) in enumerate(((b, "before"), (a, "after (cores filled)"))):
        ax[0, i].imshow(im, cmap="gray", vmin=lo, vmax=hi)
        ax[0, i].add_patch(plt.Rectangle((x0, y0), w, w, fill=False, ec="orange", lw=1.2))
        ax[0, i].set_title(f"{cid} z={z}: {t}")
        ax[1, i].imshow(im[y0:y0 + w, x0:x0 + w], cmap="gray", vmin=lo, vmax=hi, interpolation="nearest")
        ax[1, i].set_title(f"zoom {w}x{w} at y={y0}, x={x0}: {t}")
    ax[0, 2].imshow(a, cmap="gray", vmin=lo, vmax=hi)
    ax[0, 2].contour(f, levels=[0.5], colors="red", linewidths=0.6)
    ax[0, 2].axhline(py, color="cyan", lw=0.6)
    ax[0, 2].set_title(f"after, filled voxels outlined (slice: {int(f.sum())} voxels)")
    xs = np.arange(max(px - 25, 0), min(px + 26, b.shape[1]))
    ax[1, 2].plot(xs, b[py, xs], label="before")
    ax[1, 2].plot(xs, a[py, xs], label="after")
    ax[1, 2].axhline(info["grain_median"], ls=":", c="k", lw=0.8, label="grain median")
    ax[1, 2].axhline(info["pore_median"], ls="--", c="k", lw=0.8, label="pore median")
    ax[1, 2].set_title(f"grey profile along x at y={py} through the largest filled core")
    ax[1, 2].set_xlabel("x (voxels)")
    ax[1, 2].legend(fontsize=8)
    for x in ax[:, :2].ravel().tolist() + [ax[0, 2]]:
        x.set_xticks([])
        x.set_yticks([])
    fg.suptitle(f"{cid} (rim {info.get('rim', 0):g}): {info['n_filled']} cores filled ({info['filled_voxels']} voxels, "
                f"{100 * info['filled_fraction_of_specimen']:.2f} % of specimen); fill median {info['fill_value_median']:.0f}, "
                f"core median before {info['core_median_before']:.0f}, 1-voxel ring before {info['ring1_median_before']:.0f}")
    OUT.mkdir(parents=True, exist_ok=True)
    p = OUT / f"{cid}_z{z}{suffix}.png"
    fg.savefig(p, dpi=110)
    plt.close(fg)
    return p


if __name__ == "__main__":
    args = sys.argv[1:]
    if args[:1] == ["--literal"]:  # the --rim 0 copy, for comparison
        print(fig(args[1], Path(r"C:\BA_TOS_DATA\crops_nocore_rim0"), "_literal_rim0"))
    else:
        for c in args:
            print(fig(c))
