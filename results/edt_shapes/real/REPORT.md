# Phase 6c on real data: dev (12 crops) and held-out test (52 crops)

6c = EDT max-tree, grainness + shape-space extinction, cores flooded on −EDT (`src/batos_v4/edt_shapes.py`). It was frozen at
commit 6a31908 before any test crop was processed; nothing was tuned on test. SF and Cellpose-SAM numbers are the stored ones.
Per-crop and per-specimen tables: `tables.md`, `per_crop.csv`. Protocol: evaluate_v2 no-marker (fraction 0.50), size filter off.

## Result

Crop-macro (mean ± sample SD):

| set | method | F1@0.50 | F1@0.75 | min F1@0.50 | F1@0.50 seed-ignore | mIoU | HD95 (voxels) |
|---|---|---|---|---|---|---|---|
| dev | 6c | 1.000 ± 0.000 | 1.000 ± 0.000 | 1.000 | 1.000 | 0.917 | 3.33 |
| dev | SF | 0.979 ± 0.011 | 0.977 ± 0.013 | 0.958 | 0.989 | 0.916 | 4.73 |
| dev | Cellpose-SAM | 0.998 ± 0.004 | 0.998 ± 0.004 | 0.987 | n/a | 0.888 | 1.04 |
| test | 6c | 0.994 ± 0.008 | 0.970 ± 0.057 | 0.970 | 1.000 | 0.911 | 5.98 |
| test | SF | 0.896 ± 0.168 | 0.853 ± 0.190 | 0.398 | 0.912 | 0.902 | 7.47 |
| test | Cellpose-SAM | 0.998 ± 0.004 | 0.997 ± 0.013 | 0.980 | n/a | 0.899 | 1.11 |

Pooled objects, test (8,614 valid grains), contacts between matched instances:

| method | TP / FP / FN | F1@0.50 | F1@0.75 | contacts P / R vs authors | contacts P / R vs GT 6-adjacency |
|---|---|---|---|---|---|
| 6c | 8534 / 2 / 80 | 0.995 | 0.980 | 0.632 / 0.988 | 0.938 / 0.979 |
| SF | 7437 / 354 / 1177 | 0.907 | 0.875 | 0.607 / 0.782 | 0.930 / 0.801 |
| Cellpose-SAM | 8613 / 32 / 1 | 0.998 | 0.997 | 0.644 / 1.000 | 0.962 / 0.998 |

The authors' list is a strict subset of GT 6-adjacency, and the GT labels themselves only reach P 0.62–0.67 against it, so
P vs authors cannot separate the methods.

6c closes most of the gap between SF and Cellpose-SAM, above all on EO (F1 0.98 vs SF 0.73). It does not beat Cellpose-SAM on
test.

## The F1 hides merges with grains cut by the crop face

evaluate_v2 computes IoU outside the excluded GT (grains that touch a face or have < 1000 voxels). An instance that swallows an
excluded neighbour therefore still matches its valid grain. Scoring whole objects instead
(`scripts/check_full_object_iou.py`, `full_object_pooled.csv`):

| set | method | recall @0.50 | recall @0.75 | valid grains whose instance also covers ≥ 50 % of an excluded grain | … of another valid grain |
|---|---|---|---|---|---|
| dev | 6c | 0.999 | 0.923 | 438 / 2808 (16 %) | 0 |
| dev | SF | 0.956 | 0.806 | 645 (23 %) | 35 |
| dev | Cellpose-SAM | 1.000 | 1.000 | 18 (0.6 %) | 0 |
| test | 6c | 0.982 | 0.830 | 2051 / 8614 (24 %) | 4 |
| test | SF | 0.843 | 0.669 | 2729 (32 %) | 942 |
| test | Cellpose-SAM | 1.000 | 0.999 | 45 (0.5 %) | 0 |

- 6c separates interior grains almost perfectly (4 merges between valid grains in 8,614), but often gives a face-cut grain no
  core of its own, so the neighbour floods into it. This also explains the HD95 of 6c and SF (whole objects) against 1.1 for Cellpose-SAM.
- Seed-ignore hides this more than no-marker does. Of the 80 no-marker FN, 77 disappear under seed-ignore. The seed-ignore
  score of 1.000 should not be quoted without this table. The published SF protocol has the same property.
- Likely cause (not tested): the crop faces act as EDT background and cores below V_ball(r/2) are pruned, so a cut grain
  can lose its maximum. Candidate fix: run on a crop padded with real surrounding voxels, then cut. Not applied.

## Face rule and holes

- Face-cut instances are now kept and flagged, and the evaluator decides what is scored. crop04: FN 22 → 0 (TP 272, FP 0).
- The mask already fills holes before the EDT; 0 enclosed holes remain in the 12 dev masks. No change was needed.

## Cost

Tree: 8.0 M nodes per 200³ crop, of which 14–43 k are internal (the 8 M leaves are voxels). 6c takes 31–47 s per test crop (mean
41 s) at 4.3 GB, three at a time. That excludes the shared preprocessing (opening by reconstruction), about 1.5 min per crop
at the same load. SF: 415 s in total. Cellpose-SAM: 30 s on the GPU.

## Limits

- Undocumented reference: on crop04 an EDT watershed on the GT's own foreground, seeded at the GT grain centres, reproduces 98.9 %
  of GT voxels and 95.4 % at grain interfaces. The GT may itself be an EDT watershed, which would favour 6c and SF.
- The 52 crops were new to 6c, but SF and Cellpose-SAM results on them were already known when 6c was designed.
- The face-rule change was made after seeing dev results, so dev scores are development scores.
