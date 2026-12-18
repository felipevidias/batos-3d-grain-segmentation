# Phase 6c selector fixes (F1–F4)

2026-12-17, branch `journal-extension`. Only the 6c selector changed (`src/batos_v4/edt_shapes.py`, new
`--selector height --alpha A [--beta B]`). The EDT max-tree, the mask and the prep are those of the frozen 6c, and the
default (`--selector volume`) reproduces the frozen labels bit for bit (checked on `pairs_w0p8_s0_core`). Driver:
`scripts/run_6c_fixes.py`. Runs: `C:\BA_TOS_DATA\runs\edt_shapes\fixes\<variant>\`. The two-size (bimodal) failure is
left open for a later phase (§ Open).

## F3. Face-merge metric (extra column, published F1 unchanged)

`src/batos_v2/evaluate_v2.py` is SHA-256-pinned by the frozen v3 config (`configs/batos_paper_v3_scalefree.yaml`), so
`check_freeze()` would fail if it were edited. The metric therefore lives in `src/batos_v2/face_merge.py`;
`evaluate_with_face_merges()` returns evaluate_v2's row unchanged plus these columns. No F1, seed-ignore or otherwise,
is recomputed or altered.

Definition: for each predicted instance, count the GT grains (valid, face-cut and < 1000 voxels alike) it covers by
≥ 50 % of the grain's in-crop volume. An instance with ≥ 2 such grains is a face-merge. The volume fraction is the
in-crop voxels of the grains covered by face-merge instances over all GT voxels. The name follows the request; the
metric also counts merges between two valid grains, which are listed separately below.

Script `scripts/face_merge_real.py`; tables `face_merges_per_crop.csv` and `face_merges_summary.csv`.

| split | method | face-merge instances | ... with an excluded grain | GT grains in them | ... valid | GT volume fraction, pooled | crop-macro mean ± sd |
|---|---|---:|---:|---:|---:|---:|---|
| dev | 6c frozen (d17a969) | 895 | 895 | 1976 | 438 | 0.247 | 0.251 ± 0.027 |
| dev | BA-TOS-SF (v3) | 1187 | 1175 | 2946 | 669 | 0.405 | 0.407 ± 0.021 |
| dev | Cellpose-SAM | 142 | 142 | 288 | 18 | 0.029 | 0.030 ± 0.011 |
| test | 6c frozen (d17a969) | 3532 | 3531 | 8340 | 2053 | 0.360 | 0.363 ± 0.085 |
| test | BA-TOS-SF (v3) | 4114 | 3937 | 11043 | 3118 | 0.510 | 0.498 ± 0.117 |
| test | Cellpose-SAM | 391 | 391 | 786 | 45 | 0.024 | 0.024 ± 0.011 |

Most face-merges of every method contain no valid grain, or one valid grain plus excluded ones; the `with an excluded
grain` column is almost equal to the total. They are invisible to evaluate_v2 by construction. In GT volume they
affect about a quarter of the dev crops and a third of the test crops for frozen 6c, about half for SF, and 2–3 % for
Cellpose-SAM.
