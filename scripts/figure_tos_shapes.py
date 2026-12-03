#!/usr/bin/env python3
"""Phase 6b figure: the three ToS input images of EFRGP01_00_crop04 (central z slice) with GT boundaries (top) and the
ToS-shape instances selected on each image (bottom). Output: paper/figs/tos_shapes_three_images_crop04.png."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import tifffile
from scipy import ndimage as ndi

R = Path(r"C:\BA_TOS_DATA\runs\tos_shapes")
CID = "EFRGP01_00_crop04"
REPO = Path(__file__).resolve().parents[1]
Z = 100
imgs = [("fixflat (spec.)", R / "prep" / CID / "selector.tif", "v4"),
        ("openrec-flattened", R / "prep" / CID / "openrec_flat.tif", "v4_openrec"),
        ("raw, specimen p1-p99", R / "prep_raw" / CID / "raw_spec.tif", "v4_raw")]
gt = tifffile.imread(rf"C:\BA_TOS_DATA\crops\{CID}\labels.tif")[Z]
edge = (ndi.maximum_filter(gt, 3) != ndi.minimum_filter(gt, 3))
fig, ax = plt.subplots(2, 3, figsize=(12, 8.2))
rng = np.random.default_rng(1)
cmap = matplotlib.colors.ListedColormap(rng.uniform(0.2, 1.0, (4096, 3)))
for k, (title, p, v) in enumerate(imgs):
    im = tifffile.imread(p)[Z]
    a = ax[0, k]
    a.imshow(im, cmap="gray", vmin=0, vmax=255)
    a.imshow(np.ma.masked_where(~edge, edge), cmap="autumn", alpha=0.7, interpolation="nearest")
    a.set_title(f"{title}\n(GT boundaries in red)", fontsize=10)
    lab = tifffile.imread(R / v / CID / "labels.tif")[Z].astype(int)
    b = ax[1, k]
    b.imshow(im, cmap="gray", vmin=0, vmax=255)
    b.imshow(np.ma.masked_where(lab == 0, lab % 4096), cmap=cmap, alpha=0.55, interpolation="nearest")
    b.imshow(np.ma.masked_where(~edge, edge), cmap="autumn", alpha=0.5, interpolation="nearest")
    b.set_title(f"selected ToS shapes ({v})", fontsize=10)
for a in ax.ravel():
    a.set_xticks([]); a.set_yticks([])
fig.suptitle(f"{CID}, z = {Z}: ToS input images and selected shapes", fontsize=12)
fig.tight_layout()
out = REPO / "paper" / "figs" / "tos_shapes_three_images_crop04.png"
fig.savefig(out, dpi=110)
print(out)
