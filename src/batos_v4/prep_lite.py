r"""Phase 6c-v3 candidate "prep-lite": the 6c mask from the raw greyscale, without opening-by-reconstruction, background
subtraction or closing. GT-free; the only scale is r_granulo of the frozen prep (prep.json). Definition and reasons:
results/edt_shapes/6C_V3.md (written whether the variant passes or not) and results/compare_6c_cellpose/BOUNDARY.md §1.

  1. u0 = p1-p99 rescale of the whole crop to uint8 (batos_v3.scale.robust_u8); fg0 = u0 > Otsu(u0) (frozen otsu_u8).
  2. H = convex hull of fg0 (qhull on the first and last foreground voxel of every x-row: the hull of a set equals the hull
     of its row extremes). On an interior crop H is the whole crop; on a boundary crop it ends at the latex membrane, the
     outermost bright layer, with air outside.
  3. Specimen core C = the largest 6-connected component of {x in H : distance to the complement of H > r_granulo}, i.e. H
     eroded by 1 r_granulo. Crop faces are not specimen boundary (H is extended across them before the distance), so on an
     interior crop C is the whole crop. C contains neither the membrane nor air.
  4. Threshold: u1 = p1-p99 rescale computed on C; t1 = Otsu(u1[C]); fg = u1 > t1 (raw greyscale, specimen only).
  5. F = fill_holes(fg & H) (enclosed dark grain cores; nothing else).
  6. Membrane removal in the band H \ C only: there a voxel of F is kept iff it lies in the opening of F by the ball of radius
     r_granulo / 2 (EDT form: erosion {EDT_F > rho}, dilation {EDT to it <= rho}; crop faces not background). The membrane
     is a sheet a few voxels thick and disappears; a grain (inscribed radius ~ r_granulo) is unchanged by the opening except
     for a fillet where it touches the membrane. Inside C nothing is opened, so interior crops get exactly F.
     Reason for step 6 instead of cutting the mask at C (design check 2026-12-18, EOSGP01_00_test04, EFRGP01_00_test02):
     cutting at C truncates 41/121 and 39/148 valid GT grains by > 10 % of their volume.
  mask = F & (C | opening(F, r_granulo / 2));  face_fg = fg (the face rule's "Otsu foreground before closing").
No closing, no minimum component size (the 6c-v2 instance floor V_min still applies after the flooding).

CLI: python -I -m batos_v4.prep_lite --gray G --prep-json P --out DIR   -> DIR/mask_lite.tif, face_fg.tif, specimen_core.tif,
     hull.tif, prep_lite.json
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import math
import time
from pathlib import Path

import numpy as np
import scipy.ndimage as ndi
import tifffile
from scipy.spatial import ConvexHull

from batos_v3.scale import otsu_u8, robust_u8

SIX = ndi.generate_binary_structure(3, 1)


def convex_hull(fg: np.ndarray) -> tuple[np.ndarray, int]:
    z, y = np.nonzero(fg.any(2))
    if len(z) == 0:
        raise RuntimeError("empty Otsu foreground")
    first = np.argmax(fg[z, y], 1)
    last = fg.shape[2] - 1 - np.argmax(fg[z, y, ::-1], 1)
    pts = np.concatenate([np.c_[z, y, first], np.c_[z, y, last]]).astype(np.float64)
    h = ConvexHull(pts)
    a, b = h.equations[:, :3], h.equations[:, 3]
    out = np.zeros(fg.shape, dtype=bool)
    yy, xx = np.mgrid[: fg.shape[1], : fg.shape[2]]
    yx = np.stack([yy.ravel(), xx.ravel()], 1).astype(np.float64)
    base = yx @ a[:, 1:].T + b  # (n_yx, n_facets)
    for k in range(fg.shape[0]):
        out[k] = ((base + k * a[:, 0]) <= 1e-6).all(1).reshape(yy.shape)
    return out, int(len(h.vertices))


def edt_faces_open(m: np.ndarray, pad: int) -> np.ndarray:
    """EDT of m with the crop faces not acting as background (m extended across them by replication)."""
    return ndi.distance_transform_edt(np.pad(m, pad, mode="edge"))[pad:-pad, pad:-pad, pad:-pad]


def opening(m: np.ndarray, rho: float) -> np.ndarray:
    pad = int(math.ceil(rho)) + 2
    ero = edt_faces_open(m, pad) > rho
    if not ero.any():
        return ero
    return edt_faces_open(~ero, pad) <= rho


def build(gray: np.ndarray, r_granulo: float) -> tuple[dict[str, np.ndarray], dict]:
    gray = np.squeeze(gray)
    u0 = robust_u8(gray, gray)
    t0 = otsu_u8(u0)
    fg0 = u0 > t0
    hull, n_vert = convex_hull(fg0)
    pad = int(math.ceil(r_granulo)) + 2
    er = edt_faces_open(hull, pad) > r_granulo
    lab, n = ndi.label(er, structure=SIX)
    if n == 0:
        raise RuntimeError("specimen core empty: hull thinner than 2 r_granulo")
    sizes = np.bincount(lab.ravel())
    sizes[0] = 0
    core = lab == int(np.argmax(sizes))
    del lab, er
    u1 = robust_u8(gray, gray[core])
    t1 = otsu_u8(u1[core])
    fg = u1 > t1
    filled = ndi.binary_fill_holes(fg & hull)
    band = hull & ~core
    if band.any():
        op = opening(filled, r_granulo / 2.0)
        mask = filled & (core | op)
    else:
        mask = filled
    info = {"otsu_u8_pass0": int(t0), "fg0_fraction": float(fg0.mean()), "hull_fraction": float(hull.mean()),
            "hull_vertices": n_vert, "core_fraction": float(core.mean()), "core_components": int(n),
            "otsu_u8_core": int(t1), "p1_p99_core": [float(v) for v in np.percentile(gray[core].astype(np.float32), [1, 99])],
            "fg_fraction": float(fg.mean()), "filled_fraction": float(filled.mean()),
            "band_fraction": float(band.mean()), "band_voxels_removed": int((filled & ~mask).sum()),
            "mask_fraction": float(mask.mean()), "opening_radius": r_granulo / 2.0, "r_granulo": r_granulo, "gt_used": False}
    return {"mask": mask, "face_fg": fg, "core": core, "hull": hull}, info


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--gray", type=Path, required=True)
    ap.add_argument("--prep-json", type=Path, required=True, help="frozen prep.json (r_granulo)")
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    t = time.time()
    r = float(json.loads(a.prep_json.read_text(encoding="utf-8"))["r_granulo"])
    vols, info = build(tifffile.imread(a.gray), r)
    a.out.mkdir(parents=True, exist_ok=True)
    names = {"mask": "mask_lite.tif", "face_fg": "face_fg.tif", "core": "specimen_core.tif", "hull": "hull.tif"}
    for k, f in names.items():
        tifffile.imwrite(a.out / f, vols[k].astype(np.uint8), compression="zlib")
    info |= {"gray": str(a.gray), "prep_json": str(a.prep_json), "seconds": round(time.time() - t, 1),
             "timestamp": dt.datetime.now().astimezone().isoformat(timespec="seconds")}
    try:
        import psutil
        m = psutil.Process().memory_info()
        info["peak_memory_mb"] = round(float(getattr(m, "peak_wset", m.rss)) / 2 ** 20, 1)
    except Exception:
        pass
    (a.out / "prep_lite.json").write_text(json.dumps(info, indent=1), encoding="utf-8")
    print(json.dumps(info), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
