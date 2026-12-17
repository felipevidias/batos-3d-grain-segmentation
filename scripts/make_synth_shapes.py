#!/usr/bin/env python3
r"""Phase 6c E2: synthetic 128^3 packs of geometric shapes with known labels and contacts, rendered as micro-CT.

Conditions (volume-equivalent radius r = 10 voxels unless stated; 5 seeds each; two renderings per geometry):
  spheres            spheres r = 10 (control)
  ellipsoid_ar<AR>   prolate spheroids (a, b, b), a/b = 1.0 / 1.3 / 1.6 / 2.0 / 2.5, a b^2 = 10^3, isotropic random axes
                     (AR 1.0 is the same condition as `spheres` with other seeds: an internal replicate)
  bimodal            spheres r = 7 and r = 14, equal volume shares (number ratio 8:1)
  pairs_w<w>         isolated pairs of r = 10 spheres whose intersection circle has radius w (neck radius), w/r = 0.2 /
                     0.4 / 0.6 / 0.8, i.e. centre distance 2 r sqrt(1 - (w/r)^2); pairs at least 4 voxels apart, whole
                     in the crop
Packs (all but pairs): N = PHI L^3 / V shapes (PHI = 0.55 for every condition, the density at which AR 2.5 still converges) at uniform positions in a periodic box L = 168; overlaps removed by
translations only (pair overlap by the Perram-Wertheim contact function F; overlapping pairs are pushed apart along their
centre line to F = 1) for shapes shrunk by (1 - DELTA); rendered at full size, so shapes in contact interpenetrate by at
most about DELTA of their size and share a small neck (spheres: w/r <= sqrt(1 - (1 - DELTA)^2) = 0.24). Crop = central
128^3, so grains are cut by the faces as in real crops.
Labels: voxel centre inside a shape (level q <= 1), smallest q wins where two shapes overlap.
Contacts: contacts.csv lists every 6-adjacent label pair with its number of adjacent voxel faces; `overlap` = the full-size
shapes intersect (F < 1). The evaluation reference is 6-adjacency, as for the real GT.
Rendering: pore 20000, grain 48800 (medians of the dev crops), optional dark core q <= 0.2^2 (a 0.2-scaled copy of the shape)
at 0.40 of the grain grey level (= 19520, the pore level, as the real dark cores), Gaussian blur sigma 1.0, additive
Gaussian noise sigma = 3 % of the grain-pore contrast (the convention of scripts/robustness_cellpose_v3.py), uint16.
Output: C:\BA_TOS_DATA\crops_synth_shapes\<crop_id>\{gray,labels}.tif, shapes.csv, contacts.csv; manifest.{json,csv}.
Finished crops are skipped. Batos env: python -I scripts\make_synth_shapes.py --workers 4
"""

from __future__ import annotations

import argparse
import json
import math
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from scipy import ndimage as ndi
from scipy.spatial import cKDTree

ROOT = Path(r"C:\BA_TOS_DATA\crops_synth_shapes")
N, BOX, R = 128, 168.0, 10.0
PHI, DELTA = 0.55, 0.03
PORE, GRAIN, CORE_FRAC, CORE_LEVEL = 20000.0, 48800.0, 0.2, 0.40
BLUR, NOISE = 1.0, 0.03
SEEDS, SEED0 = 5, 20261217
ARS, NECKS = (1.0, 1.3, 1.6, 2.0, 2.5), (0.2, 0.4, 0.6, 0.8)
PAIRS_TARGET, PAIR_GAP = 24, 4.0
LAM = np.linspace(0.02, 0.98, 25)


def conditions() -> list[dict]:
    out = [{"condition": "spheres", "family": "spheres"}]
    out += [{"condition": f"ellipsoid_ar{a:g}".replace(".", "p"), "family": "ellipsoid", "aspect_ratio": a} for a in ARS]
    out += [{"condition": "bimodal", "family": "bimodal"}]
    out += [{"condition": f"pairs_w{w:g}".replace(".", "p"), "family": "pairs", "neck": w} for w in NECKS]
    return out


def pw_contact(d: np.ndarray, A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Perram-Wertheim F = max_l l(1-l) d^T [(1-l)A + l B]^-1 d; A, B = shape matrices U diag(semi^2) U^T.
    F < 1: overlap; separation scaled by 1/sqrt(F) = external tangency."""
    best = np.zeros(len(d))
    for lam in LAM:
        x = np.linalg.solve((1 - lam) * A + lam * B, d[..., None])[..., 0]
        best = np.maximum(best, lam * (1 - lam) * np.einsum("ij,ij->i", d, x))
    return best


def axes_random(rng, n) -> np.ndarray:
    v = rng.normal(size=(n, 3))
    return v / np.linalg.norm(v, axis=1, keepdims=True)


def shape_matrices(semi: np.ndarray, axis: np.ndarray) -> np.ndarray:
    """(a, b, b) spheroids with long axis `axis`: b^2 I + (a^2 - b^2) u u^T."""
    a2, b2 = semi[:, 0] ** 2, semi[:, 1] ** 2
    return b2[:, None, None] * np.eye(3) + (a2 - b2)[:, None, None] * axis[:, :, None] * axis[:, None, :]


def pack(semi: np.ndarray, axis: np.ndarray, rng, max_iter=4000, tol=0.005) -> tuple[np.ndarray, dict]:
    """Periodic packing by overlap removal. Residual = largest remaining linear overlap 1 - sqrt(F)."""
    M = shape_matrices(semi * (1 - DELTA), axis)
    rb = semi.max(1) * (1 - DELTA)
    x = rng.uniform(0, BOX, (len(semi), 3))
    res = np.inf
    for it in range(max_iter):
        p = cKDTree(x, boxsize=BOX).query_pairs(2 * rb.max(), output_type="ndarray")
        d = x[p[:, 1]] - x[p[:, 0]]
        d -= BOX * np.round(d / BOX)
        near = np.linalg.norm(d, axis=1) < rb[p[:, 0]] + rb[p[:, 1]]
        p, d = p[near], d[near]
        F = np.maximum(pw_contact(d, M[p[:, 0]], M[p[:, 1]]), 1e-4)
        ov = F < 1
        res = float((1 - np.sqrt(F[ov])).max()) if ov.any() else 0.0
        if res < tol:
            break
        # small over-relaxation so that contacts open slightly and the pack converges
        s = (np.minimum(1 / np.sqrt(F[ov]), 1.5) - 1 + 1e-3)[:, None] * d[ov] * 0.5
        np.add.at(x, p[ov, 0], -s)
        np.add.at(x, p[ov, 1], s)
        x %= BOX
    else:
        raise RuntimeError(f"packing did not converge: residual overlap {res:.4f} after {max_iter} iterations")
    return x, {"pack_iterations": it + 1, "pack_residual_overlap": res}


def place_pairs(w: float, rng) -> tuple[np.ndarray, np.ndarray]:
    dist = 2 * R * math.sqrt(1 - w ** 2)
    c = np.zeros((0, 3))
    lo, hi = R + 3, N - 1 - R - 3
    for _ in range(200000):
        if len(c) >= 2 * PAIRS_TARGET:
            break
        m, u = rng.uniform(lo, hi, 3), axes_random(rng, 1)[0]
        q = np.stack([m - u * dist / 2, m + u * dist / 2])
        if (q < lo).any() or (q > hi).any():
            continue
        if len(c) and np.linalg.norm(c[None] - q[:, None], axis=2).min() < 2 * R + PAIR_GAP:
            continue
        c = np.vstack([c, q])
    return c, np.full(len(c), R)


def render_labels(x, M) -> tuple[np.ndarray, np.ndarray]:
    lab, best = np.zeros((N, N, N), np.uint16), np.full((N, N, N), np.inf, np.float32)
    for i, (c, m) in enumerate(zip(x, M), 1):
        h = np.sqrt(np.diag(m))
        lo, hi = np.maximum(np.ceil(c - h), 0).astype(int), np.minimum(np.floor(c + h), N - 1).astype(int) + 1
        if (hi <= lo).any():
            continue
        g = np.stack(np.meshgrid(*[np.arange(a, b) for a, b in zip(lo, hi)], indexing="ij"), -1) - c
        q = np.einsum("...i,ij,...j->...", g, np.linalg.inv(m), g)
        sl = tuple(slice(a, b) for a, b in zip(lo, hi))
        win = (q <= 1) & (q < best[sl])
        lab[sl][win], best[sl][win] = i, q[win]
    return lab, best


def face_counts(lab: np.ndarray) -> dict:
    out: dict = {}
    for ax in range(3):
        a = np.moveaxis(lab.astype(np.int64), ax, 0)
        u, v = a[:-1], a[1:]
        m = (u > 0) & (v > 0) & (u != v)
        k, n = np.unique(np.minimum(u[m], v[m]) * 100000 + np.maximum(u[m], v[m]), return_counts=True)
        for kk, nn in zip(k, n):
            key = (int(kk // 100000), int(kk % 100000))
            out[key] = out.get(key, 0) + int(nn)
    return out


def make(job: dict) -> list[dict]:
    cid0 = f"{job['condition']}_s{job['seed']}"
    ids = {v: f"{cid0}_{v}" for v in ("core", "nocore")}
    if all((ROOT / i / "meta.json").exists() for i in ids.values()):
        return [json.loads((ROOT / i / "meta.json").read_text(encoding="utf-8")) for i in ids.values()]
    rng = np.random.default_rng([SEED0, job["index"], job["seed"]])
    info: dict = {}
    if job["family"] == "pairs":
        x, r = place_pairs(job["neck"], rng)
        semi, axis = np.stack([r, r], 1), np.tile([1.0, 0, 0], (len(r), 1))
    else:
        vol = PHI * BOX ** 3
        if job["family"] == "bimodal":
            k = [int(round(vol / 2 / (4 / 3 * math.pi * q ** 3))) for q in (7.0, 14.0)]
            r = np.repeat([7.0, 14.0], k)
            semi = np.stack([r, r], 1)
        else:
            ar = job.get("aspect_ratio", 1.0)
            b = R * ar ** (-1 / 3)
            semi = np.tile([ar * b, b], (int(round(vol / (4 / 3 * math.pi * R ** 3))), 1))
        axis = axes_random(rng, len(semi))
        x, info = pack(semi, axis, rng)
        x = x - (BOX - N) / 2
    M = shape_matrices(semi, axis)
    lab, q = render_labels(x, M)
    cnt = face_counts(lab)
    rows = []
    if cnt:
        ab = np.array(list(cnt))
        F = pw_contact(x[ab[:, 1] - 1] - x[ab[:, 0] - 1], M[ab[:, 0] - 1], M[ab[:, 1] - 1])
        rows = [{"a": a, "b": b, "adjacent_faces": cnt[(a, b)], "F": f, "overlap": bool(f < 1)}
                for (a, b), f in zip(cnt, F)]
    contacts = pd.DataFrame(rows, columns=["a", "b", "adjacent_faces", "F", "overlap"])
    shapes = pd.DataFrame({"label": np.arange(1, len(x) + 1), "z": x[:, 0], "y": x[:, 1], "x": x[:, 2], "a": semi[:, 0],
                           "b": semi[:, 1], "uz": axis[:, 0], "uy": axis[:, 1], "ux": axis[:, 2],
                           "voxels": np.bincount(lab.ravel(), minlength=len(x) + 1)[1:]})
    shapes = shapes[shapes.voxels > 0]
    out = []
    for k, (v, cid) in enumerate(ids.items()):
        im = np.where(lab > 0, GRAIN, PORE)
        if v == "core":
            im[(lab > 0) & (q <= CORE_FRAC ** 2)] = CORE_LEVEL * GRAIN
        im = ndi.gaussian_filter(im, BLUR, mode="nearest")
        im += np.random.default_rng([SEED0, job["index"], job["seed"], k]).normal(0, NOISE * (GRAIN - PORE), im.shape)
        d = ROOT / cid
        d.mkdir(parents=True, exist_ok=True)
        tifffile.imwrite(d / "gray.tif", np.clip(im, 0, 65535).astype(np.uint16))
        tifffile.imwrite(d / "labels.tif", lab, compression="zlib")
        contacts.to_csv(d / "contacts.csv", index=False)
        shapes.to_csv(d / "shapes.csv", index=False)
        meta = {"crop_id": cid, "gray": str(d / "gray.tif"), "gt": str(d / "labels.tif"), "condition": job["condition"],
                "family": job["family"], "aspect_ratio": job.get("aspect_ratio"), "neck": job.get("neck"),
                "dark_core": v == "core", "seed": job["seed"], "n_shapes": int(len(shapes)),
                "solid_fraction": float((lab > 0).mean()), "n_contacts_6adj": len(contacts),
                "n_contacts_overlap": int(contacts.overlap.sum()) if len(contacts) else 0,
                "median_contact_faces": float(contacts.adjacent_faces.median()) if len(contacts) else None, **info}
        (d / "meta.json").write_text(json.dumps(meta, indent=1), encoding="utf-8")
        out.append(meta)
    print(cid0, {k: meta[k] for k in ("n_shapes", "solid_fraction", "n_contacts_6adj", "n_contacts_overlap",
                                      "median_contact_faces")}, info, flush=True)
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--only", nargs="*", help="condition names")
    ap.add_argument("--seeds", type=int, default=SEEDS)
    a = ap.parse_args(argv)
    jobs = [c | {"index": i, "seed": s} for i, c in enumerate(conditions()) for s in range(a.seeds)
            if not a.only or c["condition"] in a.only]
    with ProcessPoolExecutor(a.workers) as ex:
        metas = [m for r in ex.map(make, jobs) for m in r]
    if not a.only and a.seeds == SEEDS:
        params = {"phi": PHI, "delta": DELTA, "box": BOX, "crop": N, "pore": PORE, "grain": GRAIN, "core_radius_fraction": CORE_FRAC,
                  "core_level": CORE_LEVEL, "blur_sigma": BLUR, "noise_fraction_of_contrast": NOISE, "seed0": SEED0}
        (ROOT / "manifest.json").write_text(json.dumps({"parameters": params, "crops": metas}, indent=1), encoding="utf-8")
        m = pd.DataFrame(metas)
        m.insert(1, "gray_path", m.gray)
        m.to_csv(ROOT / "manifest.csv", index=False)
        print(len(metas), "packs")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
