# Phase 6c E2 — synthetic geometric packs: 6c vs BA-TOS-SF vs Cellpose-SAM

2026-12-17. Branch `journal-extension`. 6c method code d17a969 (frozen before the 52 test crops, not changed or tuned
here; `--face-rule flag --no-baselines`). BA-TOS-SF = frozen `batos_v3` v3 after `check_freeze()`. Cellpose-SAM = `cpsam_v2`
default config. Generator `scripts/make_synth_shapes.py` (commit 1e7ae07), evaluator `scripts/evaluate_synth_shapes.py`.

## 1. Setup

- 110 packs of 128³ in `C:\BA_TOS_DATA\crops_synth_shapes\`: 11 conditions × 5 seeds × two renderings (dark core
  r_core = 0.2 r at 40 % of the grain level / no core) that share one geometry. Conditions: spheres r = 10; prolate
  ellipsoids a/b ∈ {1.0, 1.3, 1.6, 2.0, 2.5} with the volume of the r = 10 sphere and random orientation; bimodal
  spheres r ∈ {7, 14} (equal volume shares); 24 sphere pairs (r = 10) per pack with neck radius w/r ∈ {0.2, 0.4, 0.6, 0.8}.
  Packing density 0.55, Gaussian blur σ = 1, noise 3 % of the grain–pore contrast.
- Protocol as on real data: evaluate_v2 no-marker mode, matching fraction 0.50, no size filter; valid GT = ≥ 1000 voxels
  and not touching a face. Over-segmented grain: ≥ 2 instances lie mostly inside it and each covers ≥ 10 % of it.
  Under-segmented grain: one instance covers ≥ 50 % of it and ≥ 50 % of another GT grain. Because evaluate_v2 masks
  excluded grains out of the IoU (E1 finding, `results/edt_shapes/real/REPORT.md`), `under` counts merges with any GT
  grain, face-cut ones included, and `under_valid` counts only merges between two valid grains. Pairs packs are sparse
  (24 isolated pairs), so they have no face-cut partners.
- Tables: `per_pack.csv` (pack × method), `by_condition.csv`, `maxima_6c.csv` (6c per-condition diagnostics),
  `grains_6c.csv` (6c per-grain diagnostics, 2.3 MB, not committed; rerun the evaluator to regenerate it), plots
  `f1_vs_aspect_ratio.png` and `f1_vs_neck.png` (PNG not committed; same folder on disk). Each pack × method is also a
  row `phase6c_synth_shapes_<method>/<pack>` in `results/all_runs.csv`.
- Cost per pack: 6c 14 s + about 30 s prep (CPU), SF 128 s (CPU), Cellpose-SAM 19 s (GPU, 1.8 GB VRAM).

## 2. BA-TOS-SF did not run on much of this set

The frozen SF pipeline gives no output on 48/110 packs. Failed or empty packs are scored as empty predictions (F1 = 0).

| condition | ok | empty | failed |
|---|---:|---:|---:|
| bimodal | 6 | 2 | 2 |
| ellipsoid_ar1 | 9 | 1 | 0 |
| ellipsoid_ar1p3 | 10 | 0 | 0 |
| ellipsoid_ar1p6 | 10 | 0 | 0 |
| ellipsoid_ar2 | 10 | 0 | 0 |
| ellipsoid_ar2p5 | 9 | 0 | 1 |
| pairs_w0p2 | 0 | 0 | 10 |
| pairs_w0p4 | 0 | 0 | 10 |
| pairs_w0p6 | 0 | 0 | 10 |
| pairs_w0p8 | 0 | 0 | 10 |
| spheres | 8 | 2 | 0 |

All 40 pairs packs stop in the frozen EDT-Otsu matched-count control (`otsu_edt: only 53 markers after NMS; target=105`,
with 48 grains in the pack), so **SF has no neck-width result**. The gate fired on 44/70 non-pairs packs. SF numbers
on this set mostly show that the frozen SF pipeline is out of domain here; they are not a fair test of the BA-TOS
marker idea.

## 3. Results per condition (pooled over 5 seeds; F1 = mean over packs, sd = between packs)

F1@0.50 and over/under-segmentation counts over valid grains:

| condition | core | valid GT | 6c F1 (sd) | SF F1 (sd) | Cellpose F1 (sd) | 6c over / under / under_valid | SF over / under / under_valid | Cellpose over / under / under_valid |
|---|---|---:|---|---|---|---|---|---|
| spheres | yes | 788 | 0.991 (0.002) | 0.181 (0.385) | 1.000 (0.000) | 0 / 221 / 0 | 0 / 689 / 641 | 0 / 20 / 0 |
| spheres | no | 788 | 0.989 (0.002) | 0.000 (0.000) | 1.000 (0.000) | 0 / 218 / 0 | 0 / 470 / 468 | 0 / 21 / 0 |
| ellipsoid_ar1 | yes | 795 | 0.794 (0.430) | 0.037 (0.035) | 1.000 (0.000) | 0 / 353 / 158 | 0 / 778 / 770 | 0 / 13 / 0 |
| ellipsoid_ar1 | no | 795 | 0.987 (0.005) | 0.000 (0.000) | 1.000 (0.000) | 0 / 236 / 0 | 0 / 630 / 630 | 0 / 12 / 0 |
| ellipsoid_ar1p3 | yes | 782 | 0.997 (0.002) | 0.626 (0.351) | 1.000 (0.000) | 0 / 184 / 0 | 0 / 364 / 191 | 0 / 10 / 0 |
| ellipsoid_ar1p3 | no | 782 | 0.802 (0.441) | 0.310 (0.297) | 1.000 (0.000) | 0 / 292 / 160 | 0 / 654 / 545 | 0 / 12 / 0 |
| ellipsoid_ar1p6 | yes | 786 | 0.994 (0.005) | 0.628 (0.355) | 1.000 (0.000) | 0 / 177 / 0 | 1 / 371 / 219 | 0 / 16 / 0 |
| ellipsoid_ar1p6 | no | 786 | 0.998 (0.002) | 0.075 (0.110) | 1.000 (0.000) | 0 / 149 / 0 | 0 / 739 / 710 | 0 / 16 / 0 |
| ellipsoid_ar2 | yes | 751 | 0.999 (0.002) | 0.640 (0.026) | 1.000 (0.000) | 0 / 135 / 0 | 9 / 233 / 51 | 0 / 8 / 0 |
| ellipsoid_ar2 | no | 751 | 1.000 (0.000) | 0.410 (0.233) | 1.000 (0.000) | 0 / 115 / 0 | 325 / 206 / 137 | 0 / 9 / 0 |
| ellipsoid_ar2p5 | yes | 706 | 1.000 (0.000) | 0.107 (0.116) | 1.000 (0.000) | 0 / 71 / 0 | 567 / 86 / 71 | 0 / 6 / 0 |
| ellipsoid_ar2p5 | no | 706 | 1.000 (0.000) | 0.118 (0.151) | 1.000 (0.000) | 0 / 36 / 0 | 276 / 206 / 176 | 0 / 6 / 0 |
| bimodal | yes | 1469 | 0.138 (0.104) | 0.265 (0.363) | 1.000 (0.000) | 0 / 268 / 256 | 0 / 129 / 64 | 0 / 18 / 0 |
| bimodal | no | 1469 | 0.089 (0.034) | 0.001 (0.003) | 1.000 (0.000) | 0 / 1119 / 1096 | 0 / 586 / 586 | 0 / 20 / 0 |
| pairs_w0p2 | yes | 240 | 1.000 (0.000) | 0.000 (0.000) | 1.000 (0.000) | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| pairs_w0p2 | no | 240 | 1.000 (0.000) | 0.000 (0.000) | 1.000 (0.000) | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| pairs_w0p4 | yes | 240 | 1.000 (0.000) | 0.000 (0.000) | 1.000 (0.000) | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| pairs_w0p4 | no | 240 | 1.000 (0.000) | 0.000 (0.000) | 1.000 (0.000) | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| pairs_w0p6 | yes | 240 | 0.000 (0.000) | 0.000 (0.000) | 1.000 (0.000) | 0 / 240 / 240 | 0 / 0 / 0 | 0 / 0 / 0 |
| pairs_w0p6 | no | 240 | 0.000 (0.000) | 0.000 (0.000) | 1.000 (0.000) | 0 / 240 / 240 | 0 / 0 / 0 | 0 / 0 / 0 |
| pairs_w0p8 | yes | 240 | 0.000 (0.000) | 0.000 (0.000) | 1.000 (0.000) | 0 / 240 / 240 | 0 / 0 / 0 | 0 / 0 / 0 |
| pairs_w0p8 | no | 240 | 0.000 (0.000) | 0.000 (0.000) | 1.000 (0.000) | 0 / 240 / 240 | 0 / 0 / 0 | 0 / 0 / 0 |

F1@0.75, mean matched IoU and contacts (vs GT 6-adjacency of valid pairs):

| condition | core | 6c F1@0.75 | 6c mIoU | SF F1@0.75 | SF mIoU | Cellpose F1@0.75 | Cellpose mIoU | 6c contacts P / R | Cellpose contacts P / R |
|---|---|---|---|---|---|---|---|---|---|
| spheres | yes | 0.991 | 0.941 | 0.176 | 0.565 | 1.000 | 0.884 | 0.825 / 0.982 | 0.844 / 1.000 |
| spheres | no | 0.989 | 0.939 | 0.000 | 0.000 | 1.000 | 0.906 | 0.825 / 0.978 | 0.856 / 1.000 |
| ellipsoid_ar1 | yes | 0.794 | 0.945 | 0.030 | 0.851 | 1.000 | 0.883 | 0.805 / 0.761 | 0.831 / 1.000 |
| ellipsoid_ar1 | no | 0.987 | 0.939 | 0.000 | 0.000 | 1.000 | 0.906 | 0.812 / 0.973 | 0.845 / 1.000 |
| ellipsoid_ar1p3 | yes | 0.997 | 0.930 | 0.608 | 0.735 | 1.000 | 0.888 | 0.853 / 0.993 | 0.870 / 1.000 |
| ellipsoid_ar1p3 | no | 0.802 | 0.930 | 0.278 | 0.535 | 1.000 | 0.910 | 0.867 / 0.780 | 0.883 / 1.000 |
| ellipsoid_ar1p6 | yes | 0.994 | 0.914 | 0.621 | 0.723 | 1.000 | 0.900 | 0.858 / 0.983 | 0.867 / 1.000 |
| ellipsoid_ar1p6 | no | 0.798 | 0.881 | 0.049 | 0.677 | 1.000 | 0.920 | 0.883 / 0.986 | 0.876 / 1.000 |
| ellipsoid_ar2 | yes | 0.999 | 0.873 | 0.627 | 0.864 | 1.000 | 0.912 | 0.900 / 0.999 | 0.886 / 1.000 |
| ellipsoid_ar2 | no | 1.000 | 0.851 | 0.257 | 0.729 | 1.000 | 0.927 | 0.932 / 0.999 | 0.890 / 1.000 |
| ellipsoid_ar2p5 | yes | 0.800 | 0.832 | 0.007 | 0.604 | 1.000 | 0.922 | 0.933 / 0.992 | 0.893 / 1.000 |
| ellipsoid_ar2p5 | no | 0.600 | 0.761 | 0.011 | 0.507 | 1.000 | 0.935 | 0.960 / 0.953 | 0.904 / 1.000 |
| bimodal | yes | 0.003 | 0.660 | 0.183 | 0.533 | 1.000 | 0.910 | 0.883 / 0.070 | 0.866 / 1.000 |
| bimodal | no | 0.005 | 0.621 | 0.000 | 0.111 | 1.000 | 0.913 | 0.390 / 0.018 | 0.863 / 1.000 |
| pairs_w0p2 | yes | 1.000 | 0.979 | 0.000 | 0.000 | 1.000 | 0.944 | 1.000 / 1.000 | 1.000 / 1.000 |
| pairs_w0p2 | no | 1.000 | 0.981 | 0.000 | 0.000 | 1.000 | 0.965 | 1.000 / 1.000 | 1.000 / 1.000 |
| pairs_w0p4 | yes | 1.000 | 0.974 | 0.000 | 0.000 | 1.000 | 0.940 | 1.000 / 1.000 | 1.000 / 1.000 |
| pairs_w0p4 | no | 1.000 | 0.976 | 0.000 | 0.000 | 1.000 | 0.965 | 1.000 / 1.000 | 1.000 / 1.000 |
| pairs_w0p6 | yes | 0.000 | 0.000 | 0.000 | 0.000 | 1.000 | 0.930 | 0.000 / 0.000 | 1.000 / 1.000 |
| pairs_w0p6 | no | 0.000 | 0.000 | 0.000 | 0.000 | 1.000 | 0.961 | 0.000 / 0.000 | 1.000 / 1.000 |
| pairs_w0p8 | yes | 0.000 | 0.000 | 0.000 | 0.000 | 1.000 | 0.941 | 0.000 / 0.000 | 1.000 / 1.000 |
| pairs_w0p8 | no | 0.000 | 0.000 | 0.000 | 0.000 | 1.000 | 0.955 | 0.000 / 0.000 | 1.000 / 1.000 |

Plots: `f1_vs_aspect_ratio.png` and `f1_vs_neck.png` (three methods, with dark core / without dark core, mean and range
over the 5 seeds; SF points with no output are labelled).

Cellpose-SAM scores F1 = 1.000 on all 110 packs. These renderings are easy for it.

## 4. Flag: aspect ratio at which 6c starts splitting single ellipsoids

**None up to a/b = 2.5.** 6c over-segments 0 grains in every ellipsoid condition, and no valid grain gets ≥ 2 selected
cores (0 of 7,640 grain-renderings). Secondary EDT maxima do appear as the aspect ratio grows: at h = 1 voxel, 4 % of
grains at 1.3, 8–10 % at 1.6, 20 % at 2.0 and 21 % at 2.5 have ≥ 2 maxima. 6c never selects them. Over the same range the
compactness of the selected node falls from 0.27 to 0.13 and g from 0.26 to 0.12 (§5.4). Ellipsoids beyond 2.5 were
not tested.

What does degrade with the aspect ratio is boundary accuracy, not splitting. 6c mIoU falls from 0.94 to 0.76–0.83
and F1@0.75 drops on 3/10 packs at AR 2.5. Over all 50 ellipsoid packs, per-pack mIoU tracks the recall of the
inherited Otsu mask (r = 0.998; mask recall 0.57–0.94). The mask is SF's openrec + Otsu prep; its radius is
1.5 × the GT-free scale estimate, which falls from 9 to 6 as the grains elongate. This is a prep effect, not a 6c
selection effect.

The two 6c collapses at AR 1.0 and 1.3 (F1 0.79 and 0.80 means) are single packs that fail completely. They are
unrelated to elongation (§5.3).
