# E3 — dark-core ablation (core-free crops)

Branch journal-extension, 2026-12-19. Methods unchanged: BA-TOS-SF = frozen v3; 6c-v2 = tag batos-6c-v2 (α 0.1, β 8, s 0.93,
V_min 0.1 V_grain); Cellpose-SAM = cpsam_v2 (configs/cellpose_cpsam_v2.yaml). Same GT and evaluator on both conditions
(evaluate_v2 no-marker, fraction 0.50; GT of the original crop, which the fill does not change).

## Input

`scripts/make_nocore_crops.py` → `C:\BA_TOS_DATA\crops_nocore\` (12 dev) and `crops_test_nocore\` (52 test).
- Inside the specimen Otsu mask, each enclosed dark component (6-connected low class, fully surrounded by grain, volume
  < 0.1 × 4/3 π r_granulo³) is filled with the median of its 3-voxel shell.
- **Deviation from the brief, logged:** the fill also covers a 2-voxel partial-volume rim around each core (voxels closer to
  the core than to the pore space); the shell is at distance 2–5. Filling only the literal core leaves a dark annulus (ring 1
  median 38.7 k vs grain 48.1 k on EFRGP01_00_crop04). With the rim, ring 1 after the fill is at grain level
  (48.4 k; 49.1–50.1 k across specimens). The literal variant is `--rim 0`
  (figure `figs/EFRGP01_00_crop04_z100_literal_rim0.png`).
- Per crop: 105–520 cores filled; 1.3 % (EF) – 3.5 % (EO) of the specimen. Faint cores above the Otsu threshold are not
  filled, and the fill has no noise texture. Details: `fill_stats.csv`; before/after slices in `figs/`.

## Results

Original-crop F1 reproduces the stored per-crop values exactly for all 3 methods × 64 crops (checked by the evaluator).
Tables of record: `per_crop.csv`, `crop_macro.csv` (crop-macro), `pooled.csv` (pooled), `drops.csv`, `sf_routes.csv`.

### Crop-macro F1@0.50 (mean ± sample SD) and mIoU

| set | method | crops | n | F1@0.50 | min F1@0.50 | mIoU | empty predictions |
|---|---|---|---|---|---|---|---|
| dev | 6c-v2 (batos-6c-v2) | original | 12 | 1.000 ± 0.000 | 1.000 | 0.917 | 0 |
| dev | 6c-v2 (batos-6c-v2) | core-free | 12 | 1.000 ± 0.000 | 1.000 | 0.902 | 0 |
| dev | BA-TOS-SF (v3) | original | 12 | 0.979 ± 0.011 | 0.958 | 0.916 | 0 |
| dev | BA-TOS-SF (v3) | core-free | 12 | 0.277 ± 0.254 | 0.000 | 0.796 | 0 |
| dev | Cellpose-SAM (cpsam_v2) | original | 12 | 0.998 ± 0.004 | 0.987 | 0.888 | 0 |
| dev | Cellpose-SAM (cpsam_v2) | core-free | 12 | 1.000 ± 0.001 | 0.998 | 0.895 | 0 |
| test | 6c-v2 (batos-6c-v2) | original | 52 | 0.999 ± 0.003 | 0.986 | 0.914 | 0 |
| test | 6c-v2 (batos-6c-v2) | core-free | 52 | 0.999 ± 0.003 | 0.986 | 0.907 | 0 |
| test | BA-TOS-SF (v3) | original | 52 | 0.896 ± 0.168 | 0.398 | 0.902 | 0 |
| test | BA-TOS-SF (v3) | core-free | 52 | 0.158 ± 0.258 | 0.000 | 0.476 | 0 |
| test | Cellpose-SAM (cpsam_v2) | original | 52 | 0.998 ± 0.004 | 0.980 | 0.899 | 0 |
| test | Cellpose-SAM (cpsam_v2) | core-free | 52 | 0.998 ± 0.003 | 0.983 | 0.902 | 0 |

### Pooled

| set | method | crops | TP / FP / FN | F1@0.50 | contacts vs authors P / R | contacts vs GT 6-adj. P / R | FN missed / merge / split | split grains | merged grains |
|---|---|---|---|---|---|---|---|---|---|
| dev | 6c-v2 (batos-6c-v2) | original | 2808 / 0 / 0 | 1.0000 | 0.619 / 1.000 | 0.987 / 0.986 | 0 / 0 / 0 | 0 | 0 |
| dev | 6c-v2 (batos-6c-v2) | core-free | 2808 / 0 / 0 | 1.0000 | 0.627 / 1.000 | 0.989 / 0.975 | 0 / 0 / 0 | 0 | 0 |
| dev | BA-TOS-SF (v3) | original | 2711 / 25 / 97 | 0.9780 | 0.606 / 0.951 | 0.967 / 0.938 | 63 / 32 / 2 | 2 | 34 |
| dev | BA-TOS-SF (v3) | core-free | 526 / 370 / 2282 | 0.2840 | 0.376 / 0.056 | 0.910 / 0.083 | 151 / 2124 / 7 | 12 | 2130 |
| dev | Cellpose-SAM (cpsam_v2) | original | 2808 / 13 / 0 | 0.9977 | 0.595 / 1.000 | 0.962 / 0.999 | 0 / 0 / 0 | 0 | 0 |
| dev | Cellpose-SAM (cpsam_v2) | core-free | 2808 / 2 / 0 | 0.9996 | 0.597 / 1.000 | 0.964 / 0.999 | 0 / 0 / 0 | 0 | 0 |
| test | 6c-v2 (batos-6c-v2) | original | 8611 / 6 / 3 | 0.9995 | 0.642 / 0.999 | 0.951 / 0.989 | 2 / 0 / 1 | 1 | 0 |
| test | 6c-v2 (batos-6c-v2) | core-free | 8611 / 6 / 3 | 0.9995 | 0.649 / 0.999 | 0.953 / 0.982 | 2 / 0 / 1 | 1 | 0 |
| test | BA-TOS-SF (v3) | original | 7437 / 354 / 1177 | 0.9067 | 0.607 / 0.782 | 0.930 / 0.801 | 300 / 877 / 0 | 1 | 916 |
| test | BA-TOS-SF (v3) | core-free | 950 / 713 / 7664 | 0.1849 | 0.385 / 0.039 | 0.926 / 0.063 | 225 / 7377 / 62 | 80 | 7401 |
| test | Cellpose-SAM (cpsam_v2) | original | 8613 / 32 / 1 | 0.9981 | 0.644 / 1.000 | 0.962 / 0.998 | 0 / 0 / 1 | 1 | 0 |
| test | Cellpose-SAM (cpsam_v2) | core-free | 8613 / 30 / 1 | 0.9982 | 0.644 / 1.000 | 0.962 / 0.998 | 0 / 0 / 1 | 1 | 0 |

### Per-crop ΔF1@0.50 (core-free − original)

| method | set | mean | min | max | crops_drop_gt_0.02 |
|---|---|---|---|---|---|
| 6c-v2 | dev | 0.0 | 0.0 | 0.0 | 0 |
| 6c-v2 | test | 0.0 | -0.0031 | 0.0036 | 0 |
| cpsam | dev | 0.0017 | 0.0 | 0.0114 | 0 |
| cpsam | test | 0.0 | -0.0051 | 0.0058 | 0 |
| sf | dev | -0.7026 | -0.9769 | -0.3412 | 12 |
| sf | test | -0.7384 | -0.9854 | -0.0805 | 52 |


## Crops dropping by more than 0.02 F1@0.50

- **6c-v2:** none. Per-crop ΔF1 ranges from −0.003 to +0.004; pooled TP / FP / FN is identical (test 8611 / 6 / 3, dev 2808 / 0 / 0).
- **Cellpose-SAM:** none. ΔF1 ranges from −0.005 to +0.011; FP goes down slightly (dev 13 → 2, test 32 → 30).
- **BA-TOS-SF:** all 64 crops (12 dev + 52 test).

### Error type (BA-TOS-SF)

- The errors are merges. Pooled FN goes 1274 → 9946, and 95.5 % of the core-free FN are merges (dev 2124 / 2282, test 7377 / 7664).
- Missed: dev +88, test −75. Split: dev +5, test +62.
- The splits come from 2 crops only, where the EDT-Otsu fallback places more markers than grains:
  - EFSGP01_01_test06: 487 markers for 197 grains, +43 split;
  - EFRGP01_00_test06: +6.
- FP changes are small next to the FN increase.
- The −0.40 to −0.57 drops on EO/ER crops are crops that already started low (0.40–0.70) and now reach 0.

### Mechanism (no fix, per the brief)

- SF's ToS MIN markers are the dark cores. Without them the ToS marker count collapses: median markers per valid GT grain
  goes from 1.44 to 0.14.
- **Gate fired (34 / 64 core-free crops, 0 / 64 original):** the support-collapse gate (median ≤ 3 ∧ Q75 ≤ 4) routes to EDT-Otsu.
  - EDT-Otsu is the matched-count control: its target count equals the ToS candidate count (`control_config.json`
    target_count), so it inherits the collapse (median 0.49 markers per grain).
  - F1 0.983 → 0.330.
- **Gate not fired (30 crops):** the few surviving ToS markers are not degenerate enough (core-free median / Q75 region
  size 17 / 105), so the watershed floods with a median of 7 markers.
  - F1 0.832 → 0.011.
- Across crops, core-free F1 tracks markers per grain (Spearman 0.96).
- 6c-v2 and Cellpose do not use intensity minima as seeds; 6c-v2 seeds from the EDT of the mask.

### Secondary effect on 6c-v2: mIoU, not detection

- 6c-v2 test mIoU goes 0.914 → 0.907 (dev 0.917 → 0.902) with identical TP. The loss is concentrated in 7 crops where the
  mask shrinks by more than 2 % of the crop:
  - EFSGP01_01_test06: mask fraction 0.460 → 0.363, mIoU 0.900 → 0.752, F1@0.75 1.000 → 0.431;
  - EFRGP01_00_crop02: 0.623 → 0.558, mIoU 0.922 → 0.839.
- Spearman(ΔmIoU, Δmask fraction) = 0.67 over 64 crops.
- Cause: the mask comes from Otsu on the p1–p99-normalised openrec image. Removing the dark core voxels moves the
  normalisation and the threshold, so grains are thresholded tighter. This is a property of the SF-inherited mask step,
  not of the selector.

## BA-TOS-SF per crop (all 64 crops drop by more than 0.02)

Δ = core-free − original. FN typing at IoU 0.50:
- merge: the grain is in a merge (an instance covers ≥ 50 % of it and ≥ 50 % of another valid grain);
- split: the grain has ≥ 2 instances each ≥ 10 % of it;
- missed: neither.

Gate and markers come from `e23c/route/route_summary.csv`.

| set | crop | F1 orig → core-free | ΔF1 | FN orig → core-free | ΔFN missed / merge / split | ΔFP | gate (core-free) | markers orig → core-free | valid GT |
|---|---|---|---|---|---|---|---|---|---|
| dev | EFRGP01_00_crop02 | 0.981 → 0.378 | -0.603 | 8 → 190 | +23 / +160 / -1 | +55 | EDT-Otsu | 402 → 189 | 265 |
| dev | EFRGP01_00_crop03 | 0.993 → 0.257 | -0.736 | 2 → 178 | +15 / +161 / +0 | +41 | EDT-Otsu | 297 → 102 | 216 |
| dev | EFRGP01_00_crop04 | 0.980 → 0.007 | -0.973 | 9 → 271 | +2 / +260 / +0 | +13 | ToS | 396 → 22 | 272 |
| dev | EFRGP01_00_crop05 | 0.988 → 0.647 | -0.342 | 3 → 54 | +10 / +37 / +4 | +28 | EDT-Otsu | 188 → 132 | 129 |
| dev | EFRGP01_00_crop06 | 0.958 → 0.617 | -0.341 | 18 → 134 | +16 / +100 / +0 | +32 | EDT-Otsu | 368 → 216 | 271 |
| dev | EFRGP01_00_crop07 | 0.977 → 0.048 | -0.928 | 9 → 256 | +2 / +245 / +0 | +16 | EDT-Otsu | 392 → 42 | 263 |
| dev | EFRGP01_01_crop02 | 0.967 → 0.014 | -0.953 | 13 → 260 | -2 / +250 / -1 | +24 | EDT-Otsu | 400 → 40 | 262 |
| dev | EFRGP01_01_crop03 | 0.993 → 0.416 | -0.577 | 2 → 146 | +12 / +132 / +0 | +41 | EDT-Otsu | 296 → 133 | 213 |
| dev | EFRGP01_01_crop04 | 0.977 → 0.000 | -0.977 | 10 → 264 | -2 / +256 / +0 | +11 | EDT-Otsu | 395 → 22 | 264 |
| dev | EFRGP01_01_crop05 | 0.992 → 0.595 | -0.397 | 2 → 64 | +7 / +52 / +3 | +23 | EDT-Otsu | 187 → 116 | 128 |
| dev | EFRGP01_01_crop06 | 0.967 → 0.303 | -0.664 | 13 → 211 | +3 / +195 / +0 | +33 | EDT-Otsu | 371 → 115 | 265 |
| dev | EFRGP01_01_crop07 | 0.981 → 0.041 | -0.940 | 8 → 254 | +2 / +244 / +0 | +28 | ToS | 386 → 51 | 260 |
| test | EFRGP01_00_test01 | 0.972 → 0.057 | -0.915 | 12 → 261 | +12 / +237 / +0 | +33 | EDT-Otsu | 388 → 55 | 270 |
| test | EFRGP01_00_test02 | 0.997 → 0.713 | -0.283 | 0 → 56 | +10 / +46 / +0 | +17 | EDT-Otsu | 204 → 136 | 148 |
| test | EFRGP01_00_test03 | 0.977 → 0.014 | -0.962 | 10 → 258 | -3 / +251 / +0 | +14 | EDT-Otsu | 392 → 25 | 260 |
| test | EFRGP01_00_test04 | 0.998 → 0.264 | -0.734 | 1 → 165 | +14 / +150 / +0 | +36 | EDT-Otsu | 274 → 92 | 201 |
| test | EFRGP01_00_test05 | 0.983 → 0.046 | -0.937 | 7 → 261 | +9 / +245 / +0 | +26 | EDT-Otsu | 393 → 53 | 268 |
| test | EFRGP01_00_test06 | 0.954 → 0.874 | -0.081 | 2 → 6 | -2 / +0 / +6 | +13 | EDT-Otsu | 151 → 298 | 96 |
| test | EFRGP01_01_test07 | 0.988 → 0.014 | -0.974 | 5 → 258 | +3 / +250 / +0 | +18 | EDT-Otsu | 396 → 32 | 260 |
| test | EFRGP01_01_test08 | 0.973 → 0.327 | -0.646 | 7 → 142 | +16 / +118 / +1 | +36 | EDT-Otsu | 271 → 117 | 186 |
| test | EFRGP01_01_test09 | 0.964 → 0.014 | -0.950 | 13 → 264 | +3 / +248 / +0 | +22 | EDT-Otsu | 390 → 39 | 266 |
| test | EFRGP01_01_test10 | 0.982 → 0.875 | -0.107 | 1 → 12 | +5 / +0 / +6 | +13 | EDT-Otsu | 170 → 163 | 110 |
| test | EFRGP01_01_test11 | 0.953 → 0.007 | -0.946 | 21 → 271 | -5 / +255 / +0 | +12 | ToS | 393 → 33 | 272 |
| test | EFRGP01_01_test12 | 0.982 → 0.738 | -0.244 | 3 → 46 | +9 / +31 / +3 | +18 | EDT-Otsu | 192 → 145 | 139 |
| test | EFSGP01_00_test01 | 0.989 → 0.007 | -0.982 | 5 → 269 | -2 / +266 / +0 | +7 | ToS | 402 → 16 | 270 |
| test | EFSGP01_00_test02 | 0.987 → 0.570 | -0.416 | 4 → 80 | +10 / +65 / +1 | +27 | EDT-Otsu | 211 → 132 | 151 |
| test | EFSGP01_00_test03 | 0.976 → 0.000 | -0.976 | 11 → 273 | -4 / +266 / +0 | +12 | EDT-Otsu | 394 → 16 | 273 |
| test | EFSGP01_00_test04 | 0.985 → 0.426 | -0.559 | 4 → 139 | +10 / +125 / +0 | +29 | EDT-Otsu | 283 → 122 | 202 |
| test | EFSGP01_01_test05 | 0.858 → 0.092 | -0.766 | 53 → 256 | +7 / +196 / +0 | +21 | ToS | 351 → 92 | 271 |
| test | EFSGP01_01_test06 | 0.995 → 0.691 | -0.304 | 2 → 43 | -2 / +0 / +43 | +95 | EDT-Otsu | 282 → 487 | 197 |
| test | EFSGP01_01_test07 | 0.927 → 0.007 | -0.920 | 27 → 262 | +5 / +230 / +0 | -4 | ToS | 371 → 17 | 263 |
| test | EFSGP01_01_test08 | 0.997 → 0.411 | -0.586 | 1 → 115 | +11 / +101 / +2 | +31 | EDT-Otsu | 241 → 110 | 166 |
| test | EMRGP01_00_test01 | 0.960 → 0.000 | -0.960 | 11 → 166 | -7 / +162 / +0 | +0 | ToS | 252 → 7 | 166 |
| test | EMRGP01_00_test02 | 0.984 → 0.660 | -0.324 | 2 → 30 | +2 / +26 / +0 | +5 | EDT-Otsu | 104 → 52 | 64 |
| test | EMRGP01_00_test03 | 0.910 → 0.000 | -0.910 | 23 → 175 | -8 / +160 / +0 | -5 | ToS | 248 → 8 | 175 |
| test | EMRGP01_00_test04 | 0.989 → 0.039 | -0.950 | 2 → 87 | +1 / +84 / +0 | +12 | EDT-Otsu | 123 → 15 | 89 |
| test | EMRGP01_01_test05 | 0.927 → 0.000 | -0.927 | 18 → 170 | -6 / +158 / +0 | -5 | ToS | 248 → 5 | 170 |
| test | EMRGP01_01_test06 | 0.993 → 0.167 | -0.826 | 1 → 64 | +1 / +62 / +0 | +16 | EDT-Otsu | 105 → 28 | 72 |
| test | EMRGP01_01_test07 | 0.972 → 0.000 | -0.972 | 8 → 181 | -2 / +175 / +0 | +0 | ToS | 260 → 2 | 181 |
| test | EMRGP01_01_test08 | 0.996 → 0.029 | -0.966 | 1 → 120 | +0 / +119 / +0 | +12 | EDT-Otsu | 166 → 15 | 122 |
| test | EMSGP01_00_test01 | 0.943 → 0.000 | -0.943 | 15 → 171 | -6 / +162 / +0 | -3 | ToS | 252 → 11 | 171 |
| test | EMSGP01_00_test02 | 0.993 → 0.303 | -0.690 | 1 → 55 | +4 / +50 / +0 | +14 | EDT-Otsu | 116 → 37 | 70 |
| test | EMSGP01_00_test03 | 0.966 → 0.000 | -0.966 | 11 → 180 | -8 / +177 / +0 | +1 | ToS | 266 → 7 | 180 |
| test | EMSGP01_00_test04 | 0.983 → 0.372 | -0.611 | 3 → 68 | +1 / +64 / +0 | +13 | EDT-Otsu | 151 → 47 | 92 |
| test | EMSGP01_01_test05 | 0.931 → 0.000 | -0.931 | 17 → 166 | -5 / +154 / +0 | -4 | ToS | 248 → 2 | 166 |
| test | EMSGP01_01_test06 | 0.986 → 0.095 | -0.891 | 3 → 105 | -3 / +105 / +0 | +9 | EDT-Otsu | 164 → 18 | 111 |
| test | EMSGP01_01_test07 | 0.963 → 0.000 | -0.963 | 11 → 168 | -4 / +161 / +0 | +1 | ToS | 261 → 7 | 168 |
| test | EMSGP01_01_test08 | 0.991 → 0.243 | -0.748 | 2 → 94 | +0 / +92 / +0 | +18 | EDT-Otsu | 161 → 41 | 112 |
| test | EORGP01_00_test01 | 0.544 → 0.000 | -0.544 | 96 → 170 | -11 / +85 / +0 | -27 | ToS | 156 → 5 | 170 |
| test | EORGP01_00_test02 | 0.936 → 0.000 | -0.936 | 14 → 139 | -6 / +131 / +0 | -1 | ToS | 179 → 6 | 139 |
| test | EORGP01_00_test03 | 0.572 → 0.000 | -0.572 | 89 → 166 | -12 / +89 / +0 | -25 | ToS | 156 → 3 | 166 |
| test | EORGP01_00_test04 | 0.985 → 0.000 | -0.985 | 3 → 104 | -3 / +104 / +0 | +3 | ToS | 149 → 4 | 104 |
| test | EORGP01_01_test05 | 0.398 → 0.000 | -0.398 | 114 → 162 | -14 / +62 / +0 | -30 | ToS | 128 → 3 | 162 |
| test | EORGP01_01_test06 | 0.923 → 0.000 | -0.923 | 14 → 128 | -4 / +118 / +0 | -3 | ToS | 175 → 5 | 128 |
| test | EORGP01_01_test07 | 0.540 → 0.000 | -0.540 | 95 → 170 | -14 / +89 / +0 | -31 | ToS | 157 → 5 | 170 |
| test | EORGP01_01_test08 | 0.981 → 0.000 | -0.981 | 3 → 81 | -3 / +81 / +0 | +1 | ToS | 119 → 3 | 81 |
| test | EOSGP01_00_test01 | 0.698 → 0.000 | -0.698 | 69 → 172 | -14 / +117 / +0 | -16 | ToS | 186 → 7 | 172 |
| test | EOSGP01_00_test02 | 0.963 → 0.114 | -0.849 | 5 → 78 | -2 / +75 / +0 | +14 | ToS | 117 → 27 | 84 |
| test | EOSGP01_00_test03 | 0.573 → 0.000 | -0.573 | 90 → 170 | -9 / +89 / +0 | -27 | ToS | 171 → 11 | 170 |
| test | EOSGP01_00_test04 | 0.966 → 0.030 | -0.936 | 6 → 119 | -3 / +116 / +0 | +8 | ToS | 164 → 17 | 121 |
| test | EOSGP01_01_test05 | 0.421 → 0.000 | -0.421 | 110 → 161 | -16 / +67 / +0 | -28 | ToS | 141 → 5 | 161 |
| test | EOSGP01_01_test06 | 0.968 → 0.017 | -0.951 | 6 → 110 | -4 / +108 / +0 | +4 | ToS | 159 → 9 | 111 |
| test | EOSGP01_01_test07 | 0.468 → 0.000 | -0.468 | 103 → 162 | -19 / +78 / +0 | -29 | ToS | 153 → 8 | 162 |
| test | EOSGP01_01_test08 | 0.756 → 0.000 | -0.756 | 42 → 135 | -7 / +100 / +0 | -14 | ToS | 171 → 7 | 135 |

## Reproduce

```
python -I scripts\make_nocore_crops.py            # core-free crops + manifests
python -I scripts\make_nocore_figs.py             # figs/
<cellpose env> python scripts/run_cellpose.py --config configs/cellpose_cpsam_v2.yaml --manifest data/metadata/crops_manifest_nocore.csv --set extra --tag nocore_cpsam_v2
python -I scripts\run_nocore.py --set dev test --workers 3 --ram-gb 11
python -I scripts\evaluate_nocore.py --workers 3
python -I scripts\nocore_sf_routes.py
python -I scripts\upsert_nocore_runs.py --commit <driver commit>
```

- Runs are in `C:\BA_TOS_DATA\runs\nocore\{sf,prep,6c}` and `runs\cellpose\nocore_cpsam_v2`.
- From 2026-12-18 20:41, 6c-v2 ran from the detached worktree of tag batos-6c-v2 (see EXPERIMENT_LOG). It is bit-identical
  on a check crop.
