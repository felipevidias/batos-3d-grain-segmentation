"""Figures for the contribution-map deck (paper/slides_meeting/BATOS_contribution_map.tex).

Read-only on existing results; GT is not read. Writes 300-dpi PNGs to paper/figs/journal/cm*.png.
Numbers are read from results/ CSVs (held-out bars) or quoted from docs/CONTRIBUTION_MAP.md (schematics).

  python -I scripts/make_contribution_figures.py
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import tifffile
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Rectangle, Wedge

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "paper" / "figs" / "journal"
DPI = 300
CROP04_GRAY = Path(r"C:\BA_TOS_DATA\crops\EFRGP01_00_crop04\gray.tif")
CROP04_6C = Path(r"C:\BA_TOS_DATA\runs\edt_shapes\v4edt\EFRGP01_00_crop04\labels.tif")

INK = "#222222"
MUTED = "#8a8a8a"
BLUE = "#2f6db3"
ORANGE = "#d9822b"
GREEN = "#3a9a5b"
RED = "#c0392b"
PURPLE = "#7b5ea7"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": INK,
                     "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK})


def save(fig, name):
    p = OUT / name
    fig.savefig(p, dpi=DPI, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("wrote", p.relative_to(ROOT))


# ---------------------------------------------------------------------------------------------
def fig_measurement_errors():
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.9))
    r = 1.0
    for ax in axes:
        ax.set_aspect("equal"); ax.axis("off"); ax.set_xlim(-2.6, 2.6); ax.set_ylim(-2.3, 1.9)

    # (a) merge
    ax = axes[0]
    c1, c2 = (-0.95, 0), (0.95, 0)
    for c in (c1, c2):
        ax.add_patch(Circle(c, r, color=ORANGE, alpha=0.55, lw=0))
    for c in (c1, c2):
        ax.add_patch(Circle(c, r, fill=False, ls="--", lw=1.5, ec=INK))
    ax.plot(0, 0, marker="x", ms=13, mew=3, color=RED)
    ax.set_title("(a) Merge", fontsize=13, fontweight="bold", color=INK)
    ax.text(0, -1.45, "2 grains → 1 object", ha="center", fontsize=11)
    ax.text(0, -1.85, "volume ×2, centroid wrong,\ncontact lost, tracking fails", ha="center", va="top",
            fontsize=10, color=RED)

    # (b) split
    ax = axes[1]
    ax.add_patch(Wedge((0, 0), 1.25, 90, 270, color=BLUE, alpha=0.55, lw=0))
    ax.add_patch(Wedge((0, 0), 1.25, -90, 90, color=PURPLE, alpha=0.55, lw=0))
    ax.add_patch(Circle((0, 0), 1.25, fill=False, ls="--", lw=1.5, ec=INK))
    ax.plot([0, 0], [-1.25, 1.25], color=RED, lw=2.5)
    ax.set_title("(b) Split", fontsize=13, fontweight="bold", color=INK)
    ax.text(0, -1.45, "1 grain → 2 objects", ha="center", fontsize=11)
    ax.text(0, -1.85, "spurious grain + spurious contact,\ntwo half-volumes in the size curve",
            ha="center", va="top", fontsize=10, color=RED)

    # (c) boundary shift
    ax = axes[2]
    ax.add_patch(Circle((0, 0), 1.25, color=GREEN, alpha=0.55, lw=0))
    ax.add_patch(Circle((0, 0), 1.08, fill=False, ls="--", lw=1.5, ec=INK))
    ax.annotate("", xy=(1.25, 0), xytext=(1.08, 0), arrowprops=dict(arrowstyle="<->", color=RED, lw=1.5,
                shrinkA=0, shrinkB=0))
    ax.text(1.32, 0.12, "1 voxel\n(exaggerated)", fontsize=8.5, color=RED)
    ax.set_title("(c) 1-voxel boundary shift", fontsize=13, fontweight="bold", color=INK)
    ax.text(0, -1.45, "detected correctly (F1 = 1)", ha="center", fontsize=11)
    ax.text(0, -1.85, "every volume ≈ +10 %\n(Cellpose-SAM, measured: +9.8 %)", ha="center", va="top",
            fontsize=10, color=RED)

    fig.text(0.5, 0.01, "dashed = true grain   ·   filled = segmented object   ·   ✕ = lost contact",
             ha="center", fontsize=9.5, color=MUTED)
    save(fig, "cm2_measurement_errors.png")


# ---------------------------------------------------------------------------------------------
def fig_landscape():
    fams = ["Threshold + EDT\n+ watershed", "Post-watershed\ncorrection", "Supervised\n3D networks",
            "Promptable /\nfoundation", "Hierarchical\nmorphology"]
    # (label, year, family index, needs GPU/training, dy, is_ours)
    m = [
        ("spam", 2020, 0, False, 0, False),
        ("Burgmann\n(adaptive h)", 2022, 0, False, 0, False),
        ("Alshembari\n(random forest)", 2024, 1, True, 0, False),
        ("Wang\n(level set)", 2025, 1, False, 0, False),
        ("ParticleSeg3D", 2024, 2, True, 0, False),
        ("Cellpose", 2021, 3, True, 0, False),
        ("Cellpose-SAM", 2025, 3, True, 0.0, False),
        ("SVL", 2025.35, 3, True, 0.0, False),
        ("ReplaySAM", 2026, 3, True, 0, False),
        ("BA-TOS\n(SIBGRAPI'26)", 2026, 4, False, 0.25, True),
        ("BA-TOS-SF", 2026, 4, False, 0, True),
        ("6c distance\nhierarchy", 2026, 4, False, -0.25, True),
    ]
    fig, ax = plt.subplots(figsize=(11, 4.6))
    for i in range(len(fams)):
        ax.axhline(i, color="#e6e6e6", lw=1, zorder=0)
    for lab, yr, f, gpu, dy, ours in m:
        x = yr if not ours else {0.25: 2025.75, 0: 2026.2, -0.25: 2026.65}[dy]
        y = f + (0 if ours else dy)
        col = ORANGE if gpu else BLUE
        ax.scatter(x, y, s=150 if ours else 110, marker="*" if ours else "o", color=col,
                   edgecolor=INK, lw=0.8, zorder=3)
        if ours:
            ax.text(x, y + {0.25: 0.36, 0: -0.36, -0.25: 0.36}[dy],
                    lab, fontsize=8, ha="center", va="center", color=INK)
        else:
            if lab == "SVL":
                ax.text(x + 0.12, y - 0.27, lab, fontsize=8.5, ha="left", va="top", color=INK)
            elif lab == "Cellpose-SAM":
                ax.text(x - 0.1, y + 0.27, lab, fontsize=8.5, ha="center", va="bottom", color=INK)
            else:
                ax.text(x, y + 0.27, lab, fontsize=8.5, ha="center", va="bottom", color=INK)
    ax.set_yticks(range(len(fams))); ax.set_yticklabels(fams, fontsize=9.5)
    ax.set_xticks(range(2017, 2027)); ax.set_xlim(2016.6, 2027.1); ax.set_ylim(-0.6, 4.75)
    ax.set_xlabel("year of publication")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    h1 = ax.scatter([], [], s=90, color=ORANGE, edgecolor=INK, label="needs GPU and/or training")
    h2 = ax.scatter([], [], s=90, color=BLUE, edgecolor=INK, label="CPU, no training")
    h3 = ax.scatter([], [], s=140, marker="*", color=BLUE, edgecolor=INK, label="this work")
    ax.legend(handles=[h1, h2, h3], loc="upper left", fontsize=9, frameon=False)
    save(fig, "cm3_solution_landscape.png")


# ---------------------------------------------------------------------------------------------
def box(ax, x, y, w, h, text, fc, ec=INK, fs=10, bold=False, lw=1.2, tc=INK):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0.02,rounding_size=0.08",
                                fc=fc, ec=ec, lw=lw))
    ax.text(x, y, text, ha="center", va="center", fontsize=fs, fontweight="bold" if bold else "normal", color=tc)


def arrow(ax, p, q, color=INK, lw=1.4, style="-|>", ls="-"):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle=style, mutation_scale=14, color=color, lw=lw, ls=ls,
                                 shrinkA=2, shrinkB=2))


def fig_weak_link():
    fig, ax = plt.subplots(figsize=(11, 4.6))
    ax.set_xlim(0, 11); ax.set_ylim(0, 4.6); ax.axis("off")
    box(ax, 1.0, 3.1, 1.6, 0.8, "micro-CT\nvolume", "#f2f2f2")
    box(ax, 2.95, 3.1, 1.7, 0.8, "binarise\n+ EDT", "#f2f2f2")
    box(ax, 5.25, 3.1, 2.3, 1.05, "EDT maxima\n+ suppression\n(h, radius in voxels)", "#fbe3e0", ec=RED, lw=2.6,
        bold=True)
    arrow(ax, (1.8, 3.1), (2.1, 3.1)); arrow(ax, (3.8, 3.1), (4.1, 3.1))
    outs = [(4.05, "markers → watershed\n(spam, Burgmann, ANU 'advanced WS')"),
            (3.1, "prompts → SAM 2\n(ReplaySAM)"),
            (2.15, "prompts → SAM / pseudo-labels\n(Self-Validated Learning)")]
    for y, t in outs:
        box(ax, 8.95, y, 3.3, 0.78, t, "#eef3fa", fs=9)
        arrow(ax, (6.4, 3.1), (7.3, y))
    ax.text(5.25, 3.85, "shared weak link", ha="center", fontsize=10, color=RED, fontweight="bold")
    box(ax, 5.25, 0.85, 7.4, 0.95,
        "this work: scale-free ToS markers (BA-TOS-SF, one GT-free scale $r_{granulo}$)\n"
        "or nodes of the distance hierarchy (6c): instances + contacts + confidence",
        "#e3f2e8", ec=GREEN, lw=2.2, fs=9.5)
    arrow(ax, (5.25, 1.33), (5.25, 2.55), color=GREEN, lw=2.2, ls="--")
    ax.text(5.42, 1.95, "replaces", color=GREEN, fontsize=10, fontweight="bold", va="center")
    save(fig, "cm4_weak_link.png")


# ---------------------------------------------------------------------------------------------
def fig_gaps():
    gaps = [
        ("Small particles,\nlow resolution", "Dice 0.46",
         "small particles,\nReplaySAM [11]\n\nSAM 74 % vs\nwatershed 89 % [12]"),
        ("Marker / prompt\ngeneration", "EDT maxima",
         "same step in\nwatershed [4, 5]\nand SAM prompts [11, 12]\n\nours: h-maxima WS\n0.840 on crop04"),
        ("Voxel constants,\nbinarisation", "25 / 96",
         "influential constants\nin BA-TOS (our audit)\n\nh, radii, thresholds\nin voxels [5, 11]"),
        ("GPU cost", "24–41 GPU-h",
         "per volume,\nReplaySAM [11]\n\nwatershed on CPU,\n10× faster [12]"),
        ("Contacts and\nconfidence", "recall 0.80",
         "BA-TOS-SF contacts\n(EO: 0.45)\n\nmeasured after\nsegmentation [3]"),
    ]
    fig, axes = plt.subplots(1, 5, figsize=(12, 4.2))
    cols = [RED, ORANGE, PURPLE, BLUE, GREEN]
    for ax, (t, n, d), c in zip(axes, gaps, cols):
        ax.axis("off"); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
        ax.add_patch(FancyBboxPatch((0.03, 0.02), 0.94, 0.96, boxstyle="round,pad=0,rounding_size=0.05",
                                    fc="white", ec=c, lw=2.2))
        ax.add_patch(Rectangle((0.03, 0.76), 0.94, 0.22, fc=c, ec="none", alpha=0.9))
        ax.text(0.5, 0.87, t, ha="center", va="center", fontsize=10.5, color="white", fontweight="bold")
        ax.text(0.5, 0.64, n, ha="center", va="center", fontsize=14, color=c, fontweight="bold")
        ax.text(0.5, 0.52, d, ha="center", va="top", fontsize=9, color=INK, linespacing=1.35)
    plt.subplots_adjust(wspace=0.06)
    save(fig, "cm5_gaps.png")


# ---------------------------------------------------------------------------------------------
def fig_heldout_bars():
    d = pd.read_csv(ROOT / "results/test_v3/crop_macro.csv")
    d = d[(d["mode"] == "no_markers_fraction050") & (d.size_filter == "none") & (d.route == "BA-TOS_sel")]
    c = pd.read_csv(ROOT / "results/cellpose/crop_macro.csv")
    c = c[(c.size_filter == "none") & (c.method == "cellpose:cpsam_v2")]
    specs = ["EFR", "EFS", "EMR", "EMS", "EOR", "EOS", "all"]
    get = lambda m, s: float(d[(d.method == m) & (d.scope == s)].f1_050_mean.iloc[0])
    cp = lambda s: float(c[c.scope == f"test: {s if s != 'all' else 'all 52'}"].f1_050_mean.iloc[0])
    series = [("BA-TOS [SIBGRAPI'26]", [get("frozen", s) for s in specs], "#b8b8b8"),
              ("+ corrected flattening", [get("fixflat", s) for s in specs], "#7a7a7a"),
              ("BA-TOS-SF (proposed)", [get("v3", s) for s in specs], BLUE),
              ("Cellpose-SAM (GPU)", [cp(s) for s in specs], ORANGE)]
    rows = []
    for lab, v, _ in series:
        rows.append({"method": lab, **dict(zip(specs, v))})
    pd.DataFrame(rows).to_csv(OUT / "cm6_heldout_bars.csv", index=False, float_format="%.4f")
    x = np.arange(len(specs)); w = 0.2
    fig, ax = plt.subplots(figsize=(8.6, 3.9))
    for k, (lab, v, col) in enumerate(series):
        b = ax.bar(x + (k - 1.5) * w, v, w, label=lab, color=col, edgecolor=INK, lw=0.4)
        if col == BLUE:
            for xi, vi in zip(x, v):
                ax.text(xi + (k - 1.5) * w, vi + 0.015, f"{vi:.2f}", ha="center", fontsize=7.5, color=BLUE)
    ax.axvline(len(specs) - 1.5, color=MUTED, lw=0.8, ls=":")
    ax.set_xticks(x)
    n = {"EFR": 12, "EFS": 8, "EMR": 8, "EMS": 8, "EOR": 8, "EOS": 8, "all": 52}
    ax.set_xticklabels([f"{s}\n(n={n[s]})" for s in specs])
    ax.set_ylim(0, 1.12); ax.set_ylabel("crop-macro F1@0.50")
    ax.legend(ncol=4, fontsize=8, frameon=False, loc="upper center", bbox_to_anchor=(0.5, 1.13))
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    save(fig, "cm6_heldout_bars.png")


# ---------------------------------------------------------------------------------------------
def fig_6c_crop04(z=100):
    from skimage.segmentation import find_boundaries
    g = tifffile.imread(CROP04_GRAY)[z].astype(float)
    lab = tifffile.imread(CROP04_6C)[z]
    lo, hi = np.percentile(g, [1, 99]); g = np.clip((g - lo) / (hi - lo), 0, 1)
    rng = np.random.default_rng(7)
    ids = np.unique(lab); ids = ids[ids > 0]
    lut = np.zeros((int(lab.max()) + 1, 3)); lut[ids] = rng.uniform(0.25, 1.0, (len(ids), 3))
    rgb = np.dstack([g] * 3)
    m = lab > 0
    rgb[m] = 0.45 * rgb[m] + 0.55 * lut[lab[m]]
    rgb[find_boundaries(lab, mode="inner")] = 0
    fig, ax = plt.subplots(figsize=(4.2, 4.2))
    ax.imshow(rgb, interpolation="nearest"); ax.axis("off")
    save(fig, "cm8_6c_crop04.png")


# ---------------------------------------------------------------------------------------------
def fig_roadmap():
    months = ["Feb", "Mar", "Apr", "May", "Jun"]
    items = [  # (label, start, end) in months from Feb 2027 = 0
        ("1  Finish 6c: 12 dev crops, ×2 synthetic, freeze, test set 2", 0, 1.0),
        ("2  Resolution sweep r = 8, 6, 5, 4, 3: Cellpose-SAM vs SF vs 6c", 0.5, 2.0),
        ("3  Data with internal structure (iron ore, ANU/Biomedisa packs)", 1.5, 3.0),
        ("4  Baselines: ReplaySAM, ParticleSeg3D (+ SF prompts)", 2.0, 3.25),
        ("5  Contacts on full volumes vs ContactPoint files", 2.75, 4.0),
        ("6  Noise robustness of SF (ToS marker collapse)", 3.0, 4.0),
        ("7  Topological guarantees (with coauthors)", 1.0, 5.0),
        ("8  Grain tracking 00 → 01", 3.75, 5.0),
    ]
    fig, ax = plt.subplots(figsize=(11, 4.3))
    n = len(items)
    for i, (lab, a, b) in enumerate(items):
        y = n - 1 - i
        hot = i == 1
        ax.barh(y, b - a, left=a, height=0.62, color=RED if hot else BLUE, alpha=0.9 if hot else 0.75,
                edgecolor=INK, lw=0.5)
        ax.text(-0.08, y, lab, ha="right", va="center", fontsize=9.2, color=INK,
                fontweight="bold" if hot else "normal")
        if hot:
            ax.text(b + 0.08, y, "decides the thesis", va="center", fontsize=10, color=RED, fontweight="bold")
    for k in range(6):
        ax.axvline(k, color="#e0e0e0", lw=0.8, zorder=0)
    ax.set_xticks([k + 0.5 for k in range(5)]); ax.set_xticklabels([f"{m} 2027" for m in months])
    ax.set_xlim(0, 5.0); ax.set_yticks([]); ax.set_ylim(-0.6, n - 0.4)
    ax.tick_params(axis="x", length=0)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    save(fig, "cm9_roadmap.png")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    fig_measurement_errors()
    fig_landscape()
    fig_weak_link()
    fig_gaps()
    fig_heldout_bars()
    fig_6c_crop04()
    fig_roadmap()
