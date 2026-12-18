## dev (12 crops)

### Crop-macro (mean ± sample SD over crops)

| method | crops | F1@0.50 | min F1@0.50 | F1@0.75 | F1@0.50 seed-ignore | mIoU | HD95 | face-merge GT volume fraction |
|---|---|---|---|---|---|---|---|---|
| 6c-v3 candidate prep-lite | 12 | 1.000 ± 0.000 | 1.000 | 1.000 | 1.000 | 0.955 | 1.15 | 0.086 ± 0.011 |
| 6c-v2 (frozen) | 12 | 1.000 ± 0.000 | 1.000 | 1.000 | 1.000 | 0.917 | 2.27 | 0.114 ± 0.023 |
| Cellpose-SAM (cpsam_v2) | 12 | 0.998 ± 0.004 | 0.987 | 0.998 | n/a | 0.888 | 1.04 | 0.030 ± 0.011 |

### Pooled over crops

| method | TP / FP / FN | F1@0.50 | seed-ignore TP / FP / FN | HD95 (matched pairs) | contacts vs authors P / R | contacts vs GT 6-adj. P / R | face-merge instances (with excluded) | valid grains in face-merges | face-merge GT volume fraction |
|---|---|---|---|---|---|---|---|---|---|
| 6c-v3 candidate prep-lite | 2808 / 0 / 0 | 1.0000 | 2808 / 0 / 0 | 1.15 | 0.629 / 1.000 | 0.998 / 0.981 | 417 (417) | 67 | 0.087 |
| 6c-v2 (frozen) | 2808 / 0 / 0 | 1.0000 | 2808 / 0 / 0 | 2.13 | 0.619 / 1.000 | 0.987 / 0.986 | 450 (450) | 234 | 0.111 |
| Cellpose-SAM (cpsam_v2) | 2808 / 13 / 0 | 0.9977 | n/a | 1.04 | 0.595 / 1.000 | 0.962 / 0.999 | 142 (142) | 18 | 0.029 |

### Grain level (pooled over matched grains, evaluation domain)

| method | matched grains | median signed surface dist. [vox] | volume ratio mean ± SD | within ±5 % | membrane FPs (≥ 50 % membrane) | FPs with membrane-sheet voxels | membrane sheet in instances | matched grains with ≥ 100 sheet voxels |
|---|---|---|---|---|---|---|---|---|
| 6c-v3 candidate prep-lite | 2808 | -0.005 | 0.986 ± 0.021 | 0.980 | 0 | 0 | 0.049 | 7 |
| 6c-v2 (frozen) | 2808 | -0.082 | 0.956 ± 0.042 | 0.369 | 0 | 0 | 0.980 | 186 |
| Cellpose-SAM (cpsam_v2) | 2808 | +0.624 | 1.111 ± 0.017 | 0.002 | 0 | 0 | 0.008 | 1 |

## test (52 crops)

### Crop-macro (mean ± sample SD over crops)

| method | crops | F1@0.50 | min F1@0.50 | F1@0.75 | F1@0.50 seed-ignore | mIoU | HD95 | face-merge GT volume fraction |
|---|---|---|---|---|---|---|---|---|
| 6c-v3 candidate prep-lite | 52 | 1.000 ± 0.002 | 0.991 | 0.998 | 1.000 | 0.948 | 1.36 | 0.092 ± 0.016 |
| 6c-v2 (frozen) | 52 | 0.999 ± 0.003 | 0.986 | 0.982 | 1.000 | 0.914 | 3.90 | 0.185 ± 0.060 |
| Cellpose-SAM (cpsam_v2) | 52 | 0.998 ± 0.004 | 0.980 | 0.997 | n/a | 0.899 | 1.11 | 0.024 ± 0.011 |

### Pooled over crops

| method | TP / FP / FN | F1@0.50 | seed-ignore TP / FP / FN | HD95 (matched pairs) | contacts vs authors P / R | contacts vs GT 6-adj. P / R | face-merge instances (with excluded) | valid grains in face-merges | face-merge GT volume fraction |
|---|---|---|---|---|---|---|---|---|---|
| 6c-v3 candidate prep-lite | 8613 / 4 / 1 | 0.9997 | 8613 / 2 / 1 | 1.27 | 0.682 / 1.000 | 0.995 / 0.975 | 1421 (1421) | 270 | 0.093 |
| 6c-v2 (frozen) | 8611 / 6 / 3 | 0.9995 | 8613 / 4 / 1 | 3.46 | 0.642 / 0.999 | 0.951 / 0.989 | 2043 (2043) | 1186 | 0.180 |
| Cellpose-SAM (cpsam_v2) | 8613 / 32 / 1 | 0.9981 | n/a | 1.07 | 0.644 / 1.000 | 0.962 / 0.998 | 391 (391) | 45 | 0.024 |

### Grain level (pooled over matched grains, evaluation domain)

| method | matched grains | median signed surface dist. [vox] | volume ratio mean ± SD | within ±5 % | membrane FPs (≥ 50 % membrane) | FPs with membrane-sheet voxels | membrane sheet in instances | matched grains with ≥ 100 sheet voxels |
|---|---|---|---|---|---|---|---|---|
| 6c-v3 candidate prep-lite | 8613 | -0.019 | 0.986 ± 0.034 | 0.918 | 0 | 1 | 0.120 | 360 |
| 6c-v2 (frozen) | 8611 | +0.028 | 0.993 ± 0.085 | 0.560 | 4 | 4 | 0.968 | 831 |
| Cellpose-SAM (cpsam_v2) | 8613 | +0.580 | 1.096 ± 0.026 | 0.013 | 4 | 4 | 0.049 | 83 |

## Pass rule (TP/FP/FN at IoU 0.50, no-marker, pooled: not worse than 6c-v2 on both sets)

| set | lite TP / FP / FN | 6c-v2 TP / FP / FN | not worse |
|---|---|---|---|
| dev | 2808 / 0 / 0 | 2808 / 0 / 0 | True |
| test | 8613 / 4 / 1 | 8611 / 6 / 3 | True |

**PASS**

Crops where lite detection is worse than 6c-v2: 1

| set | crop_id | tp_iou050_v2 | fp_iou050_v2 | fn_iou050_v2 | tp_iou050_lite | fp_iou050_lite | fn_iou050_lite |
|---|---|---|---|---|---|---|---|
| test | EORGP01_01_test08 | 80.0 | 0.0 | 1.0 | 81.0 | 1.0 | 0.0 |

## 20 interior bleeding grains (BOUNDARY.md §2b), max outward surface distance outside the membrane [vox]

| crop_id | gt_label | class | BOUNDARY sd_max | v2 matched | v2 IoU | v2 max outward | v2 membrane voxels | lite matched | lite IoU | lite max outward | lite membrane voxels | cp matched | cp IoU | cp max outward | cp membrane voxels |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| EMSGP01_00_test03 | 19076 | gap below Otsu | 6.16 | True | 0.895 | 6.16 | 0 | True | 0.906 | 6.56 | 0 | True | 0.856 | 6.48 | 0 |
| EMSGP01_00_test03 | 18710 | gap below Otsu | 6.0 | True | 0.897 | 6.0 | 1094 | True | 0.894 | 2.45 | 1028 | True | 0.827 | 2.24 | 1002 |
| EMSGP01_01_test05 | 643 | gap above Otsu | 5.74 | True | 0.923 | 5.74 | 0 | True | 0.927 | 4.24 | 0 | True | 0.891 | 4.36 | 0 |
| EMSGP01_01_test07 | 10668 | gap below Otsu | 5.1 | True | 0.915 | 5.1 | 0 | True | 0.93 | 5.1 | 0 | True | 0.882 | 4.69 | 0 |
| EOSGP01_00_test03 | 13753 | gap above Otsu | 5.0 | True | 0.81 | 5.0 | 2882 | True | 0.915 | 2.24 | 1092 | True | 0.899 | 1.73 | 521 |
| EMSGP01_00_test01 | 9131 | gap above Otsu | 4.69 | True | 0.879 | 4.69 | 0 | True | 0.881 | 4.69 | 0 | True | 0.847 | 4.12 | 0 |
| EMSGP01_00_test03 | 19054 | gap above Otsu | 4.58 | True | 0.912 | 4.58 | 0 | True | 0.925 | 4.36 | 0 | True | 0.897 | 4.36 | 0 |
| EMSGP01_00_test03 | 19144 | gap above Otsu | 4.58 | True | 0.912 | 4.58 | 0 | True | 0.923 | 4.58 | 0 | True | 0.888 | 4.36 | 0 |
| EOSGP01_00_test03 | 13663 | gap above Otsu | 4.47 | True | 0.819 | 4.47 | 2411 | True | 0.907 | 2.24 | 1019 | True | 0.907 | 3.61 | 415 |
| EMSGP01_01_test07 | 10742 | gap below Otsu | 4.36 | True | 0.912 | 4.36 | 0 | True | 0.926 | 4.36 | 0 | True | 0.878 | 4.9 | 0 |
| EOSGP01_00_test03 | 13918 | gap below Otsu | 4.12 | True | 0.83 | 4.12 | 2618 | True | 0.911 | 1.73 | 1199 | True | 0.887 | 3.74 | 786 |
| EOSGP01_01_test05 | 6259 | gap above Otsu | 4.12 | True | 0.93 | 4.12 | 0 | True | 0.954 | 2.24 | 0 | True | 0.92 | 1.41 | 0 |
| EORGP01_00_test01 | 2002 | gap below Otsu | 4.0 | True | 0.959 | 4.0 | 0 | True | 0.994 | 1.73 | 0 | True | 0.898 | 1.41 | 0 |
| EORGP01_00_test03 | 10024 | gap below Otsu | 3.74 | True | 0.959 | 3.74 | 0 | True | 0.979 | 1.73 | 0 | True | 0.903 | 1.41 | 0 |
| EOSGP01_01_test07 | 9770 | gap below Otsu | 3.74 | True | 0.939 | 3.74 | 0 | True | 0.962 | 2.24 | 0 | True | 0.909 | 1.41 | 0 |
| EFRGP01_00_test05 | 22124 | gap below Otsu | 3.74 | True | 0.919 | 3.74 | 0 | True | 0.965 | 3.0 | 0 | True | 0.873 | 1.73 | 0 |
| EOSGP01_00_test01 | 2461 | gap below Otsu | 3.74 | True | 0.929 | 3.74 | 0 | True | 0.956 | 2.24 | 0 | True | 0.895 | 1.73 | 0 |
| EORGP01_01_test05 | 9339 | gap above Otsu | 3.61 | True | 0.937 | 3.61 | 0 | True | 0.962 | 2.24 | 0 | True | 0.909 | 1.73 | 0 |
| EOSGP01_00_test01 | 7899 | gap above Otsu | 3.61 | True | 0.926 | 3.61 | 0 | True | 0.957 | 2.24 | 0 | True | 0.906 | 1.73 | 0 |
| EORGP01_01_test05 | 4822 | gap above Otsu | 3.61 | True | 0.936 | 3.61 | 0 | True | 0.967 | 2.24 | 0 | True | 0.914 | 1.41 | 0 |

median max outward: 6c-v2 4.24, lite 2.24, Cellpose 1.99; lite lower on 15 / 20
