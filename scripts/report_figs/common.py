"""Shared paths, names, colours and drawing helpers for the technical report figures (docs/TECHNICAL_REPORT_2026-12.tex).

Names in every figure: "BA-TOS" (the SIBGRAPI'26 method, runs of the v3 scale-free pipeline), "distance-tree" (the proposed
method, frozen runs of the tag batos-6c-v3), "Cellpose-SAM" (cpsam_v2, default configuration), "GT" (the authors' Label).
Colours follow the entity: categorical slots 1-3 of the validated default palette (dataviz skill), light surface.
Nothing here runs a method: every figure reads stored, frozen outputs. GT is read for display and evaluation only.
"""
from __future__ import annotations

import io
import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import scipy.ndimage as ndi  # noqa: E402
import tifffile  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO / "scripts"), str(REPO / "src")]
from run_phase6c import RUNS, crops  # noqa: E402

FIG = REPO / "paper" / "figs" / "report"
NUM = REPO / "results" / "report"
VARIANT = "a0.1_b8_s0.93_m0.1vg"
LITE = RUNS / "edt_shapes" / "lite"
SEG = Path("e23c") / "watershed" / "segmentations" / "batos_selective_distance_c1.tif"
GREY = Path(r"C:\Users\USER\Downloads\PhDUpload\PhDUpload")

DT, CP, BT, GTC = "#257de0", "#f47230", "#00b894", "#e24d8b"  # distance-tree, Cellpose-SAM, BA-TOS, GT contours
INK, MUTED, GRID = "#191919", "#666666", "#dddddd"
NAME = {"bt": "BA-TOS", "dt": "distance-tree", "cp": "Cellpose-SAM", "gt": "GT"}
COLOR = {"bt": BT, "dt": DT, "cp": CP, "gt": GTC}

plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "legend.fontsize": 7, "axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED,
                     "axes.labelcolor": INK, "text.color": INK, "font.family": "DejaVu Sans", "savefig.facecolor": "white"})


def all_crops(sets=("test",)) -> dict[str, dict]:
    meta = {}
    for s in sets:
        f = REPO / "data/metadata" / ("crops_sibgrapi.json" if s == "dev" else "crops_test.json")
        meta |= {c["crop_id"]: c for c in json.loads(f.read_text(encoding="utf-8"))["crops"]}
    out = {}
    for c in crops(list(sets)):
        out[c["crop_id"]] = dict(c, **{k: v for k, v in meta[c["crop_id"]].items() if k not in c})
    return out


def pred_path(m: str, c: dict, cond: str = "original") -> Path | None:
    cid = c["crop_id"]
    if m == "dt":
        return (LITE / VARIANT if cond == "original" else RUNS / "nocore" / "6cv3" / VARIANT) / cid / "labels_all.tif"
    if m == "cp":
        return RUNS / "cellpose" / ("cpsam_v2" if cond == "original" else "nocore_cpsam_v2") / cid / "labels.tif"
    if m == "bt":
        d = (c["sf"] if cond == "original" else RUNS / "nocore" / "sf" / cid)
        return d / SEG if (d / SEG).exists() else None
    raise ValueError(m)


def load(p) -> np.ndarray:
    return np.squeeze(tifffile.imread(p))


def labels(m: str, c: dict, cond: str = "original") -> np.ndarray:
    if m == "gt":
        return load(c["gt"]).astype(np.int64)
    p = pred_path(m, c, cond)
    if p is None:
        return np.zeros((200, 200, 200), np.int64)  # failed / empty BA-TOS run, scored as empty
    return load(p).astype(np.int64)


def gray(c: dict, cond: str = "original") -> np.ndarray:
    if cond == "original":
        return load(c["gray"]).astype(np.float32)
    root = Path(r"C:\BA_TOS_DATA") / ("crops_nocore" if c["set"] == "dev" else "crops_test_nocore")
    return load(root / c["crop_id"] / "gray.tif").astype(np.float32)


def window(img: np.ndarray, lo=1, hi=99.5) -> tuple[float, float]:
    return tuple(np.percentile(img, [lo, hi]))


def edges(lab2d: np.ndarray) -> np.ndarray:
    """Boundary pixels of a 2-D label image (a pixel whose 4-neighbour has another label, background included)."""
    e = np.zeros(lab2d.shape, bool)
    e[:-1] |= lab2d[:-1] != lab2d[1:]
    e[1:] |= lab2d[1:] != lab2d[:-1]
    e[:, :-1] |= lab2d[:, :-1] != lab2d[:, 1:]
    e[:, 1:] |= lab2d[:, 1:] != lab2d[:, :-1]
    return e & (lab2d > 0)


def show_gray(ax, g2, lo, hi):
    ax.imshow(g2, cmap="gray", vmin=lo, vmax=hi, interpolation="nearest")
    ax.set_xticks([]), ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(False)


def contour(ax, lab2d, color, alpha=1.0):
    e = edges(lab2d)
    rgba = np.zeros(e.shape + (4,))
    rgba[e] = matplotlib.colors.to_rgba(color, alpha)
    ax.imshow(rgba, interpolation="nearest")


def random_cmap(n: int, seed=0) -> np.ndarray:
    rng = np.random.default_rng(seed)
    c = rng.uniform(0.25, 0.95, size=(n + 1, 3))
    c[0] = 0
    return c


def fill(ax, lab2d, cmap=None, alpha=0.55, g2=None, lo=None, hi=None):
    if g2 is not None:
        show_gray(ax, g2, lo, hi)
    cmap = random_cmap(int(lab2d.max())) if cmap is None else cmap
    rgba = np.zeros(lab2d.shape + (4,))
    rgba[..., :3] = cmap[lab2d]
    rgba[..., 3] = np.where(lab2d > 0, alpha, 0)
    ax.imshow(rgba, interpolation="nearest")
    ax.set_xticks([]), ax.set_yticks([])


def style(ax, grid_axis=None):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    if grid_axis:
        ax.grid(axis=grid_axis, color=GRID, lw=0.6)
        ax.set_axisbelow(True)


def save(fig, name: str, dpi=200) -> Path:
    """PNG, palette-quantised when that keeps it under ~1.2 MB (the report embeds 20-30 of them)."""
    from PIL import Image
    FIG.mkdir(parents=True, exist_ok=True)
    b = io.BytesIO()
    fig.savefig(b, format="png", dpi=dpi, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    im = Image.open(io.BytesIO(b.getvalue())).convert("RGB")
    out = io.BytesIO()
    im.save(out, "PNG", optimize=True)
    if out.tell() > 1_200_000:
        out = io.BytesIO()
        im.quantize(256, method=Image.Quantize.MEDIANCUT).save(out, "PNG", optimize=True)
    p = FIG / f"{name}.png"
    p.write_bytes(out.getvalue())
    print(f"{p.name}: {im.size[0]}x{im.size[1]}, {out.tell() // 1024} kB", flush=True)
    return p


def match_iou(pred: np.ndarray, gt: np.ndarray, valid: set[int]) -> dict[int, tuple[int, float]]:
    """GT label -> (best prediction, IoU) for valid GT grains: one-to-one at IoU > 0.5 (unique by construction)."""
    k = (pred > 0) & (gt > 0)
    pairs, cnt = np.unique(np.stack([gt[k], pred[k]]), axis=1, return_counts=True)
    gs, ps = np.bincount(gt.ravel()), np.bincount(pred.ravel())
    out = {}
    for (g, p), n in zip(pairs.T, cnt):
        if g in valid:
            iou = n / (gs[g] + ps[p] - n)
            if iou > out.get(int(g), (0, 0.0))[1]:
                out[int(g)] = (int(p), float(iou))
    return out
