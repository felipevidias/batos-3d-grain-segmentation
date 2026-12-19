# 3D grain instance segmentation in micro-CT: BA-TOS and the distance-tree method

This repository contains BA-TOS, the method published at SIBGRAPI 2026. BA-TOS builds watershed markers from the Tree of Shapes, keeping only markers that do not touch the crop boundary. The repository also has the BA-TOS evaluation and the proposed **distance-tree method**. The distance-tree method selects grains by their shape on the max-tree of the Euclidean distance transform of the foreground. It floods them with a marker-controlled watershed. It takes the grain contacts and their neck radii from the merge nodes of the tree. No learned weights and no ground truth are used at run time. The data are the granular micro-CT scans of Pinzón et al. (Zenodo record 8014905).

## Results: 52 held-out 200³ crops (six specimens, 8,614 valid reference grains, pooled over grains)

| | BA-TOS | distance-tree | Cellpose-SAM |
|---|---:|---:|---:|
| F1@0.50 (TP / FP / FN) | 0.907 (7437 / 354 / 1177) | **0.9997** (8613 / 4 / 1) | 0.998 (8613 / 32 / 1) |
| mIoU, matched grains | 0.908 | **0.951** | 0.898 |
| grains within ±5 % of reference volume | 50.0 % | **91.8 %** | 1.3 % |
| contacts P / R (vs reference 6-adjacency) | 0.930 / 0.801 | 0.995 / 0.975 | 0.962 / 0.998 |
| median runtime per crop | 397 s CPU | 82 s CPU | 30 s GPU |

Hardware: AMD Ryzen 7 5700X CPU with 32 GB RAM, and an NVIDIA RTX 5060 GPU with 8 GB. The Cellpose-SAM time counts only model evaluation.

## Where to find things

- `docs/TECHNICAL_REPORT_2026-12.pdf`: the full report (methods, all results, error analysis, synthetic tests, limitations).
- `docs/CONTRIBUTION_MAP.pdf`: a 4-page summary.
- `configs/`: the frozen settings. Each file records the git tag, the commit and the SHA-256 of every source file.
- `results/all_runs.csv`: one row per run (command, time, commit, environment, parameters, inputs, outputs, metrics).
- Tags: `batos-paper-v2-frozen` is BA-TOS as evaluated for SIBGRAPI'26. `batos-6c-v3` is the final distance-tree method.

## How to run

Environment (Python 3.12):

```bash
python -m venv .venv && .venv/Scripts/activate        # or source .venv/bin/activate
pip install -r environments/batos-py312.txt && pip install -e .
# Cellpose-SAM comparison only: separate environment from environments/cellpose.txt
```

Entry points:

```bash
python -I -m batos_v2.frozen --crop-id EFRGP01_00_crop04     # BA-TOS on one crop (configs/batos_paper_v2.yaml)
python -I scripts/run_6c_lite.py run --workers 2 --ram-gb 6   # distance-tree method on the dev and test crops (configs/batos_6c_v3.yaml)
```

The distance-tree driver reads the grain-scale estimate (`prep.json`) that `batos_v4.prep` writes for each crop. The
per-module command lines are in `configs/batos_6c_v3.yaml`.

**The dataset is not included.** Download the greyscale and label volumes from Zenodo 8014905. The crop origins and the paths of
each crop's `gray.tif` and `labels.tif` are in `data/metadata/crops_sibgrapi.json` (12 development crops) and
`data/metadata/crops_test.json` (52 test crops). They default to `C:\BA_TOS_DATA\`, and runs are written under
`C:\BA_TOS_DATA\runs\`. `sample_data/` holds two synthetic crops for smoke tests only.

## Authors

Felipe Vilhena Dias¹, Silvio Jamil F. Guimarães¹, Yukiko Kenmochi², Nicolas Passat³, Zenilton K. G. Patrocínio Jr.¹
¹ IMScience, PUC Minas, Belo Horizonte, Brazil · ² GREYC, UMR CNRS 6072, Université de Caen Normandie, France ·
³ CReSTIC, Université de Reims Champagne-Ardenne, France
