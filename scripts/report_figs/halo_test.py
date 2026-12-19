#!/usr/bin/env python3
r"""F6 (technical report): 3-D renders of one test crop (EFRGP01_00_test01) and the 20-voxel halo check with the final method.

Run (frozen code of the tag batos-6c-v3 from its worktree, run_nocore_6cv3.check_frozen / call_frozen; GT never read by a run):
  1. cut the crop plus 20 voxels of real greyscale on every side from the full scan (memory-mapped; the inner 200^3 must be
     bit-identical to the stored crop gray.tif), -> C:\BA_TOS_DATA\crops_padded20_test\<crop>\gray.tif
  2. batos_v4.prep_lite on the padded greyscale with the crop's own prep.json (same r_granulo)
  3. batos_v4.edt_shapes with the frozen selector arguments and that mask. --openrec only feeds a recorded attribute (the
     contrast of each core) when --mask is given; no openrec image exists for the padded block, so the padded greyscale is
     passed there. The labels do not depend on it.
  4. cut labels_all and cores back to the inner 200^3; "owned" = instances whose core lies in the inner block (tiling rule);
     evaluate both with evaluate_v2 no-marker fraction 0.50 + face merges, next to the unpadded production run.
Figures: f06a_render.png (GT | distance-tree | Cellpose-SAM, one camera, colour = GT grain, a prediction takes the colour of the
GT grain it overlaps most), f06b_halo.png (distance-tree without / with the halo; face-merge instances red, others grey).
Numbers: results/report/f06_halo.json.  Batos env: python -I scripts/report_figs/halo_test.py   (peak about 9.5 GB, run alone)
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402

from common import (GREY, LITE, NUM, RUNS, VARIANT, all_crops, labels, load, ndi, np, plt, save, tifffile)  # noqa: E402
from run_nocore_6cv3 import ARGS, call_frozen, check_frozen  # noqa: E402

CID, PAD = "EFRGP01_00_test01", 20
GDIR = Path(r"C:\BA_TOS_DATA\crops_padded20_test")
ROOT = RUNS / "report_halo"
FRAC = dict(rule="fraction", ignore_overlap_threshold=0.50)


def run(c: dict) -> Path:
    check_frozen()
    g = GDIR / CID / "gray.tif"
    if not g.exists():
        vol = tifffile.memmap(GREY / c["specimen"] / "Greyscale" / f"{c['scan']}.tif")
        lo = np.array([c["z"], c["y"], c["x"]]) - PAD
        hi = lo + 200 + 2 * PAD
        assert (lo >= 0).all() and (hi <= np.array(vol.shape)).all(), (lo, hi, vol.shape)
        block = np.asarray(vol[lo[0]:hi[0], lo[1]:hi[1], lo[2]:hi[2]])
        if not np.array_equal(block[PAD:PAD + 200, PAD:PAD + 200, PAD:PAD + 200], tifffile.imread(c["gray"])):
            raise SystemExit("inner block differs from the stored crop gray.tif")
        g.parent.mkdir(parents=True, exist_ok=True)
        tifffile.imwrite(g, block, compression="zlib")
    pj = RUNS / "edt_shapes" / "prep_test" / CID / "prep.json"
    md = ROOT / "masks" / CID
    if not (md / "prep_lite.json").exists():
        call_frozen("batos_v4.prep_lite", ["--gray", g, "--prep-json", pj, "--out", md], ROOT / "logs" / "prep_lite.log")
    out = ROOT / VARIANT
    if not (out / CID / "run.json").exists():
        r = json.loads(pj.read_text(encoding="utf-8"))["r_granulo"]
        call_frozen("batos_v4.edt_shapes", ["--crop-id", CID, "--openrec", g, "--gray", g, "--r-granulo", r, "--out", out, *ARGS,
                                            "--mask", md / "mask_lite.tif", "--face-fg", md / "face_fg.tif"], ROOT / "logs" / "6c.log")
    return out / CID


def evaluate(pred, gt) -> dict:
    from batos_v2.face_merge import evaluate_with_face_merges
    m, _, _ = evaluate_with_face_merges(pred, gt, None, morph_iou=None, **FRAC)
    keep = ("tp_iou050", "fp_iou050", "fn_iou050", "f1_iou050", "mean_matched_iou050", "face_merge")
    return {k: (float(v) if v is not None else None) for k, v in m.items() if k.startswith(keep)}


def face_merged(pred, gt) -> set[int]:
    """Instances covering >= 50 % of the in-crop volume of >= 2 GT grains (the face-merge definition of batos_v2.face_merge)."""
    k = (pred > 0) & (gt > 0)
    pairs, cnt = np.unique(np.stack([gt[k], pred[k]]), axis=1, return_counts=True)
    gs = np.bincount(gt.ravel())
    cov = pd.DataFrame({"g": pairs[0], "p": pairs[1], "n": cnt})
    cov = cov[cov.n >= 0.5 * gs[cov.g]]
    n = cov.groupby("p").size()
    return set(int(p) for p in n[n >= 2].index)


def render(ax, lab, colour, title):
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    from skimage.measure import marching_cubes
    light = np.array([0.4, -0.5, 0.75]) / np.linalg.norm([0.4, -0.5, 0.75])
    polys, cols = [], []
    for l, sl in enumerate(ndi.find_objects(lab), 1):
        if sl is None:
            continue
        m = np.pad(lab[sl] == l, 1)
        if m.sum() < 30:
            continue
        try:
            v, f, _, _ = marching_cubes(m.astype(np.float32), 0.5, step_size=2)
        except RuntimeError:
            v, f, _, _ = marching_cubes(m.astype(np.float32), 0.5, step_size=1)
        v += np.array([s.start - 1 for s in sl])
        tri = v[f][:, :, ::-1]
        nrm = np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0])
        nrm /= np.linalg.norm(nrm, axis=1, keepdims=True) + 1e-9
        polys.append(tri)
        cols.append(np.clip(np.asarray(colour(l))[None] * (0.35 + 0.65 * np.abs(nrm @ light))[:, None], 0, 1))
    ax.add_collection3d(Poly3DCollection(np.concatenate(polys), facecolors=np.concatenate(cols), edgecolors="none"))
    ax.set_xlim(0, 200), ax.set_ylim(0, 200), ax.set_zlim(0, 200), ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev=24, azim=-55)
    ax.set_xticks([]), ax.set_yticks([]), ax.set_zticks([])
    for a in (ax.xaxis, ax.yaxis, ax.zaxis):
        a.pane.set_visible(False)
    ax.set_title(title, fontsize=7)


def main() -> int:
    c = all_crops(["test"])[CID]
    d = run(c)
    gt = labels("gt", c)
    sl = (slice(PAD, PAD + 200),) * 3
    padded = load(d / "labels_all.tif").astype(np.int64)[sl]
    cores = load(d / "cores.tif").astype(np.int64)[sl]
    own = np.unique(cores)
    owned = np.where(np.isin(padded, own[own > 0]), padded, 0)
    orig = labels("dt", c)
    cp = labels("cp", c)
    res = {"crop_id": CID, "pad": PAD, "unpadded": evaluate(orig, gt), "padded_raw": evaluate(padded, gt),
           "padded_owned": evaluate(owned, gt), "instances_removed_halo": int(len(np.unique(padded)) - len(np.unique(owned)))}
    NUM.mkdir(parents=True, exist_ok=True)
    (NUM / "f06_halo.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    print(json.dumps(res, indent=1))
    rng = np.random.default_rng(0)
    cmap = rng.uniform(0.15, 0.95, size=(int(gt.max()) + 1, 3))

    def by_gt(lab):
        k = lab > 0
        pr = pd.DataFrame({"p": lab[k], "g": gt[k]}).value_counts().reset_index().sort_values("count", ascending=False)
        dom = pr.drop_duplicates("p").set_index("p")["g"].to_dict()
        return lambda l: cmap[dom[l]] if dom.get(l, 0) > 0 else np.array([0.5, 0.5, 0.5])

    fig = plt.figure(figsize=(7.2, 2.6))
    for k, (name, lab, col) in enumerate((("GT", gt, lambda l: cmap[l]), ("distance-tree", orig, by_gt(orig)),
                                          ("Cellpose-SAM", cp, by_gt(cp)))):
        ax = fig.add_subplot(1, 3, k + 1, projection="3d")
        render(ax, lab, col, f"{name} ({len(np.unique(lab)) - 1} instances)")
    fig.tight_layout()
    save(fig, "f06a_render")
    fig = plt.figure(figsize=(7.2, 2.7))
    for k, (name, lab) in enumerate((("without halo", orig), ("20-voxel halo, cut back, owned", owned))):
        fm = face_merged(lab, gt)
        ax = fig.add_subplot(1, 2, k + 1, projection="3d")
        render(ax, lab, lambda l, fm=fm: np.array([0.93, 0.27, 0.28]) if l in fm else np.array([0.78, 0.8, 0.84]),
               f"distance-tree, {name}: {len(fm)} face-merge instances (red)")
    fig.tight_layout()
    save(fig, "f06b_halo")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
