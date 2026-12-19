### Crop-macro (mean ± sample SD over 52 test crops)

| method | crops | F1@0.50 | min F1@0.50 | F1@0.75 | F1@0.50 seed-ignore | mIoU | HD95 | face-merge GT volume fraction |
|---|---|---|---|---|---|---|---|---|
| 6c-v2 (a0.1_b8_s0.93_m0.1vg) | 52 | 0.999 ± 0.003 | 0.986 | 0.982 | 1.000 | 0.914 | 3.90 | 0.185 ± 0.060 |
| 6c F4 (α 0.2, β 8) | 52 | 0.994 ± 0.008 | 0.964 | 0.971 | 1.000 | 0.912 | 5.82 | 0.342 ± 0.102 |
| 6c previous (frozen 6a31908) | 52 | 0.994 ± 0.008 | 0.970 | 0.970 | 1.000 | 0.911 | 5.98 | 0.363 ± 0.085 |
| BA-TOS-SF (v3) | 52 | 0.896 ± 0.168 | 0.398 | 0.853 | 0.912 | 0.902 | 7.47 | 0.498 ± 0.117 |
| Cellpose-SAM (cpsam_v2) | 52 | 0.998 ± 0.004 | 0.980 | 0.997 | n/a | 0.899 | 1.11 | 0.024 ± 0.011 |

### Pooled over 52 test crops

| method | TP / FP / FN | F1@0.50 | seed-ignore TP / FP / FN | HD95 (matched pairs) | contacts vs authors P / R | contacts vs GT 6-adj. P / R | face-merge instances (with excluded) | valid grains in face-merges | face-merge GT volume fraction |
|---|---|---|---|---|---|---|---|---|---|
| 6c-v2 (a0.1_b8_s0.93_m0.1vg) | 8611 / 6 / 3 | 0.9995 | 8613 / 4 / 1 | 3.46 | 0.642 / 0.999 | 0.951 / 0.989 | 2043 (2043) | 1186 | 0.180 |
| 6c F4 (α 0.2, β 8) | 8537 / 2 / 77 | 0.9954 | 8613 / 2 / 1 | 5.20 | 0.633 / 0.988 | 0.940 / 0.980 | 3325 (3325) | 1978 | 0.340 |
| 6c previous (frozen 6a31908) | 8534 / 2 / 80 | 0.9952 | 8611 / 2 / 3 | 5.37 | 0.632 / 0.988 | 0.938 / 0.979 | 3532 (3531) | 2053 | 0.360 |
| BA-TOS-SF (v3) | 7437 / 354 / 1177 | 0.9067 | 7652 / 358 / 962 | 6.51 | 0.607 / 0.782 | 0.930 / 0.801 | 4114 (3937) | 3118 | 0.510 |
| Cellpose-SAM (cpsam_v2) | 8613 / 32 / 1 | 0.9981 | n/a | 1.07 | 0.644 / 1.000 | 0.962 / 0.998 | 391 (391) | 45 | 0.024 |

Per crop, 6c-v2 − frozen 6c F1@0.50: 24 better, 2 worse, 26 equal; largest drop -0.0137 (EMRGP01_01_test06), largest gain +0.0244 (EOSGP01_00_test02). Instances dropped by the floor on test: 86.
