Pooled over the 52 test crops (8,614 valid GT grains); scripts/report_figs/report_numbers.py

| metric | BA-TOS | distance-tree | Cellpose-SAM |
|---|---|---|---|
| TP / FP / FN | 7437 / 354 / 1177 | 8613 / 4 / 1 | 8613 / 32 / 1 |
| F1@0.50 | 0.9067 | 0.9997 | 0.9981 |
| F1@0.75 | 0.8746 | 0.999 | 0.9972 |
| mIoU | 0.908 | 0.951 | 0.898 |
| median signed surface distance | 0.02 | -0.019 | 0.58 |
| within 5 % | 0.5 | 0.918 | 0.013 |
| contacts P | 0.93 | 0.995 | 0.962 |
| contacts R | 0.801 | 0.975 | 0.998 |
| F1@0.50 core-free | 0.1849 | 0.9997 | 0.9982 |
| median s per crop | 397.2 | 82 | 30 |
| median peak GB | 3.235 | 5.428 | 3.365 |
| HD95 | 6.514 | 1.27 | 1.07 |
| volume ratio | 1.004 ± 0.113 | 0.986 ± 0.034 | 1.096 ± 0.026 |
| face-merge instances | 4114 | 1421 | 391 |
| face-merge GT volume fraction | 0.5102 | 0.093 | 0.024 |
| membrane FPs | 1 | 0 | 4 |
