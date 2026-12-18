# Phase 6c selector fixes (F1–F4)

2026-12-17, branch `journal-extension`. Only the 6c selector changed (`src/batos_v4/edt_shapes.py`, new
`--selector height --alpha A [--beta B]`). The EDT max-tree, the mask and the prep are those of the frozen 6c, and the
default (`--selector volume`) reproduces the frozen labels bit for bit (checked on `pairs_w0p8_s0_core`). Driver:
`scripts/run_6c_fixes.py`. Runs: `C:\BA_TOS_DATA\runs\edt_shapes\fixes\<variant>\`. The two-size (bimodal) failure is
left open for a later phase (§ Open).

## F1. Branch-height floor instead of the volume floor — FAILED: no α in {0.1, 0.2, 0.3, 0.4} satisfies both criteria

Change (`--selector height --alpha A`): a max-tree node is a candidate if the EDT height of its branch (its r_max minus
the EDT level of the node where the branch merges into a branch with a higher maximum; all nodes of a branch share it)
is ≥ α·r_granulo. This replaces both uses of V_ball(r_granulo/2): the node pruning and the extinction test. Every regional
maximum of g is then kept, and nesting is still resolved by extinction, then g. Tree, mask and prep are unchanged.

Sweep: 4 α × (12 dev + 40 pairs + 50 ellipsoid packs) = 408 runs, 0 failures (`grid_f1.csv`). Rule (`pick_f1.csv`, fixed
before the sweep): F1@0.50 = 1.00 on all 40 pairs packs **and** 0 over-segmented valid ellipsoid grains.

Synthetic pairs, F1@0.50 mean (packs at F1 = 1.00 of 10):

| | α = 0.1 | α = 0.2 | α = 0.3 | α = 0.4 |
|---|---:|---:|---:|---:|
| w/r = 0.2 | 1.000 (10) | 1.000 (10) | 1.000 (10) | 1.000 (10) |
| w/r = 0.4 | 1.000 (10) | 1.000 (10) | 1.000 (10) | 1.000 (10) |
| w/r = 0.6 | 1.000 (10) | 1.000 (10) | 0.978 (3) | 0.000 (0) |
| w/r = 0.8 | 1.000 (10) | 0.027 (0) | 0.000 (0) | 0.000 (0) |

Synthetic ellipsoids, F1@0.50 mean / over-segmented valid grains / valid grains with ≥ 2 cores / mIoU:

| | α = 0.1 | α = 0.2 | α = 0.3 | α = 0.4 |
|---|---:|---:|---:|---:|
| a/b = 1.0 | 1.000 / 0 / 0 / 0.942 | 0.996 / 0 / 0 / 0.941 | 0.984 / 0 / 0 / 0.940 | 0.956 / 0 / 0 / 0.940 |
| a/b = 1.3 | 1.000 / 0 / 0 / 0.930 | 1.000 / 0 / 0 / 0.929 | 0.991 / 0 / 0 / 0.928 | 0.977 / 0 / 0 / 0.928 |
| a/b = 1.6 | 1.000 / 0 / 0 / 0.899 | 0.999 / 0 / 0 / 0.898 | 0.992 / 0 / 0 / 0.898 | 0.976 / 0 / 0 / 0.897 |
| a/b = 2.0 | 0.998 / 1 / 2 / 0.862 | 0.999 / 0 / 0 / 0.862 | 0.998 / 0 / 0 / 0.862 | 0.989 / 0 / 0 / 0.862 |
| a/b = 2.5 | 0.986 / 19 / 29 / 0.794 | 1.000 / 0 / 0 / 0.796 | 0.999 / 0 / 0 / 0.796 | 0.997 / 0 / 0 / 0.796 |
| collapsed packs (frozen F1 0.025 / 0.012) | 1.000 / 1.000 | 0.991 / 1.000 | 0.981 / 0.984 | 0.971 / 0.961 |

Dev (12 crops; frozen 6c: TP/FP/FN 2808/0/0, crop-macro F1 1.000, mIoU 0.917, HD95 crop-macro 3.33 (pooled over matched pairs 3.19, the E1 figure), 895 face-merge instances):

| | α = 0.1 | α = 0.2 | α = 0.3 | α = 0.4 |
|---|---:|---:|---:|---:|
| no-marker TP / FP / FN | 2808 / 1 / 0 | 2807 / 0 / 1 | 2799 / 0 / 9 | 2774 / 0 / 34 |
| crop-macro F1@0.50 (min) | 0.9998 (0.9977) | 0.9998 (0.9981) | 0.9986 (0.9942) | 0.9940 (0.9903) |
| seed-ignore TP / FP / FN | 2808 / 1 / 0 | 2808 / 0 / 0 | 2808 / 0 / 0 | 2808 / 0 / 0 |
| mIoU / HD95 (crop-macro) | 0.917 / 2.27 | 0.917 / 3.13 | 0.917 / 3.91 | 0.916 / 4.59 |
| instances (incl. face-cut) | 5309 | 4763 | 4359 | 4009 |
| face-merge instances / valid grains in them | 450 / 234 | 801 / 402 | 1030 / 517 | 1152 / 623 |
| contacts vs GT 6-adj. P / R | 0.987 / 0.986 | 0.983 / 0.986 | 0.976 / 0.983 | 0.969 / 0.974 |

Result of the rule: α = 0.1 keeps 40/40 pairs packs but over-segments 20 ellipsoid grains (1 at AR 2.0, 19 at AR 2.5;
31 valid grains with ≥ 2 cores). α = 0.2–0.4 split no ellipsoid but lose the w/r = 0.8 pairs (and at 0.3–0.4 the
0.6 pairs). **No α satisfies both; `pick-alpha` exits with an error.** No α was chosen.

Why no α between 0.1 and 0.2 would work either (diagnosis from the α = 0.1 runs, `alpha_window_heights.csv`, AR 2.0–2.5
packs and w/r = 0.8 pairs; heights in units of r_granulo; all grains, face-cut ones included): the secondary branches
that split ellipsoids have heights 0.10–0.29 (median 0.11), and the smaller sphere of a w/r = 0.8 pair has heights from
0.105 upward. The two distributions overlap, so a single height threshold trades one error for the other:

| α | grains still split (of 109) | pair spheres losing their branch (of 480) |
|---:|---:|---:|
| 0.11 | 56 | 3 |
| 0.12 | 41 | 3 |
| 0.13 | 27 | 6 |
| 0.14 | 18 | 18 |
| 0.15 | 11 | 41 |
| 0.16 | 9 | 140 |
| 0.18 | 5 | 209 |

This is a property of the EDT: a w/r = 0.8 neck and the waist of a 2.5:1 ellipsoid have similar depth relative to the
inscribed radius. Telling them apart needs more than the branch height, for example the shape of the merged node
(an ellipsoid's merged node is convex, a pair's is not). That is a design question, not a parameter choice.

Side effects seen on the way (for the record, not a reason to choose):
- The height selector also removes both collapses: the two packs score 0.96–1.00 at every α, with 212–303 instances
  instead of 8 and 14. (Not checked node by node.)
- On dev, the face-merge instances fall from 895 (frozen) to 450 at α = 0.1 and 801 at α = 0.2, and rise to 1030–1152
  at α = 0.3–0.4. This is consistent with the E1 hypothesis: face-cut grains lose their own core under the volume floor,
  and a low height floor gives it back.

## F1b. Convexity tie-break on top of the height floor — rule FAILED on dev by 1 FP; synthetic criteria met for s = 0.90–0.95

Change (`--convexity S`, with `--selector height --alpha 0.1 --beta 8`): at each merge node where the winning child and at
least one other child are candidates (both branches pass the α test), compute the node's digital solidity = its voxels /
the lattice points inside the convex hull of its voxel centres (`scipy.spatial.ConvexHull`; exactly 1 for a digitally
convex set, checked on balls and ellipsoids). The node is the component of {EDT ≥ its level}. If solidity ≥ S, nothing
below the node is split (candidates outside its winning chain are removed); otherwise the selector decides as before.
Merge nodes larger than β·V_grain are not tested. Every tested node is written to `merge_nodes.csv`.

α = 0.1, not the 0.2 of F4: at α = 0.2 the smaller sphere of a w/r = 0.8 pair never passes the α test, so the tie-break
could not reach those pairs. β = 8 as chosen in F2.

Sweep: 4 s × (40 pairs + 50 ellipsoids + 12 dev) = 408 runs, 0 failures, 43 min (`grid_f1b.csv`). Rule (`pick_f1b.csv`,
fixed before the run): 40/40 pairs packs at F1 = 1.00, 0 over-segmented valid ellipsoid grains, and no loss on dev against
frozen 6c (no-marker TP/FP/FN 2808/0/0).

| | s = 0.90 | s = 0.93 | s = 0.95 | s = 0.97 |
|---|---:|---:|---:|---:|
| pairs packs at F1 = 1.00 (of 40) | 40 | 40 | 40 | 40 |
| ellipsoids a/b = 1.0: F1 / over-segmented / FP | 1.000 / 0 / 0 | 1.000 / 0 / 0 | 1.000 / 0 / 0 | 1.000 / 0 / 0 |
| ellipsoids a/b = 1.3: F1 / over-segmented / FP | 1.000 / 0 / 1 | 1.000 / 0 / 1 | 1.000 / 0 / 1 | 1.000 / 0 / 1 |
| ellipsoids a/b = 1.6: F1 / over-segmented / FP | 1.000 / 0 / 0 | 1.000 / 0 / 0 | 1.000 / 0 / 0 | 1.000 / 0 / 0 |
| ellipsoids a/b = 2.0: F1 / over-segmented / FP | 0.999 / 0 / 2 | 0.999 / 0 / 2 | 0.999 / 0 / 2 | 0.999 / 0 / 2 |
| ellipsoids a/b = 2.5: F1 / over-segmented / FP | 0.996 / 0 / 11 | 0.996 / 0 / 11 | 0.996 / 0 / 11 | 0.995 / 3 / 15 |
| convex merge nodes (ellipsoid packs) | 31 | 30 | 30 | 24 |
| dev TP / FP / FN (frozen 2808 / 0 / 0) | 2808 / 1 / 0 | 2808 / 1 / 0 | 2808 / 1 / 0 | 2808 / 1 / 0 |
| dev convex merge nodes / labels identical to α = 0.1 | 0 / 12 of 12 | 0 / 12 of 12 | 0 / 12 of 12 | 0 / 12 of 12 |
| dev mIoU / HD95 (crop-macro) / face-merge instances | 0.917 / 2.27 / 450 | 0.917 / 2.27 / 450 | 0.917 / 2.27 / 450 | 0.917 / 2.27 / 450 |

**Result: `pick-convexity` exits with FAIL**, but only on the dev criterion. s = 0.90, 0.93 and 0.95 meet both synthetic
criteria: all 40 pairs packs at 1.00, including w/r = 0.8, and no ellipsoid split. s = 0.97 lets 3 AR 2.5 grains split
again. Dev is 2808 / 1 / 0 at every s.

The dev FP is not caused by convexity. No dev merge node reaches s ≥ 0.90, and the dev labels are bit-identical to
α = 0.1 without the tie-break. It is a 205-voxel instance on EFRGP01_01_crop03 at the crop face (z 1–10), 98 % outside
any GT grain, with a core of r_max 2 and 12 voxels. α = 0.1 has no volume floor, so a small mask fragment with a
2-voxel EDT bump becomes an instance. The 14 FPs on AR 1.3–2.5 ellipsoid packs (no FN, no merges) are presumably of the
same kind; they were not inspected one by one.

Solidity of the tested merge nodes (from the s = 0.95 runs; solidity does not depend on s; `solidity_a0.1_b8_s0.95.csv`).
Groups are classified with GT by the two branch tops (first voxel of the winning child and of the other passing child):
in different grains = a contact or neck that should split, in the same grain = a waist that should not. The
classification is approximate near grain boundaries.

| group | merge nodes | min | 5 % | median | 95 % | max | ≥ 0.90 |
|---|---:|---:|---:|---:|---:|---:|---:|
| pair necks (pairs packs, tops in different grains) | 911 | 0.513 | 0.561 | 0.615 | 0.675 | 0.806 | 0 |
| contacts between ellipsoids (different grains) | 3793 | 0.094 | 0.190 | 0.425 | 0.582 | 0.788 | 0 |
| within-ellipsoid merge nodes, AR 2.0–2.5 (same grain) | 87 | 0.256 | 0.269 | 0.702 | 1.000 | 1.000 | 31 |
| within-ellipsoid merge nodes, AR 1.0–1.6 (same grain) | 51 | 0.175 | 0.253 | 0.525 | 0.667 | 0.711 | 0 |
| dev: contacts between grains | 2158 | 0.139 | 0.262 | 0.463 | 0.575 | 0.760 | 0 |
| dev: within one GT grain | 118 | 0.212 | 0.309 | 0.510 | 0.588 | 0.626 | 0 |

- Pair necks, w/r = 0.8 included, never exceed 0.806 (w/r = 0.8 alone: max 0.806). At the merge level the
  node is two eroded cores joined by a pinched neck, far from convex.
- The waists that made 6c split ellipsoids at α = 0.1 all have solidity ≥ 0.95: at s ≤ 0.95 no split remains, and at
  0.97 three come back. The within-grain group above also holds waists that never caused a split (their branch was not
  selected), which explains its low tail.
- Separation on these packs: necks and contacts ≤ 0.81, splitting waists ≥ 0.95. A gap of about 0.14, with s = 0.90–0.95
  inside it. On dev no contact node exceeds 0.76, so the tie-break never fires there.

What would close the dev gap (proposed, not applied): restore a size floor, but on the grown instance rather than on tree
nodes (drop instances < V_ball(r_granulo/2) = 382 voxels after flooding; the F1 diagnosis already pointed this way). That
removes fragments without pruning the core of a wide-necked grain. It would need the same dev + synthetic sweep before use.

## F2. Upper volume cap on candidates (β)

Change (`--beta B`): candidates with V > B·(4/3)π·r_granulo³ = B·V_grain are removed before extinction. F1 chose no α,
so the cap was tested on the frozen volume selector (`v_b<β>`), the selector that produced the two collapses. The
height selector removes them on its own (F1).
42 runs (3 β × (12 dev + 2 collapsed packs)), 0 failures (`grid_f2.csv`).

| | frozen (no cap) | β = 3 | β = 5 | β = 8 |
|---|---:|---:|---:|---:|
| ellipsoid_ar1_s0_core F1@0.50 (instances) | 0.025 (8) | 0.981 (235) | 0.981 (235) | 0.981 (235) |
| ellipsoid_ar1p3_s3_nocore F1@0.50 (instances) | 0.012 (14) | 0.991 (254) | 0.991 (254) | 0.991 (254) |
| dev no-marker TP / FP / FN | 2808 / 0 / 0 | 2808 / 0 / 0 | 2808 / 0 / 0 | 2808 / 0 / 0 |
| dev seed-ignore TP / FP / FN | 2808 / 0 / 0 | 2808 / 0 / 0 | 2808 / 0 / 0 | 2808 / 0 / 0 |
| dev mIoU / HD95 pooled | 0.917 / 3.19 | 0.917 / 3.19 | 0.917 / 3.19 | 0.917 / 3.19 |
| dev instances / face-merge instances | 4606 / 895 | 4607 / 894 | 4606 / 895 | 4606 / 895 |
| dev crops bit-identical to frozen labels | — | 10 / 12 | 12 / 12 | 12 / 12 |

- All three β repair both collapsed packs (F1 0.98 / 0.99). The percolating nodes held about 120–140 V_grain, far
  above any β tested.
- β = 5 and β = 8 leave every dev crop bit-identical to the frozen labels, so the cap never binds on dev. β = 3 changes
  2 dev crops (one more instance in total, one fewer face-merge), with no metric change at the shown precision.
- **Chosen β = 8:** the largest cap in the grid that repairs both packs and leaves dev unchanged, which keeps the
  widest margin for grains larger than r_granulo in other crops. The rule was stated here before any test run.

**Decision after F1/F2 (user, 2026-12-17): F4 uses α = 0.2.** w/r = 0.8 is documented as a known limit of the EDT-only
criterion (§ Known limit). β was then picked again with α = 0.2 by the same rule (`grid_f2_a0.2.csv`, variants
`a0.2_b3/b5/b8`, 12 dev + 2 collapsed packs, 42 runs, 0 failures):

| | α = 0.2, no cap | α = 0.2, β = 3 | β = 5 | β = 8 |
|---|---:|---:|---:|---:|
| ellipsoid_ar1_s0_core F1@0.50 (instances) | 0.991 (253) | 0.991 (253) | 0.991 (253) | 0.991 (253) |
| ellipsoid_ar1p3_s3_nocore F1@0.50 (instances) | 1.000 (278) | 1.000 (278) | 1.000 (278) | 1.000 (278) |
| dev no-marker TP / FP / FN | 2807 / 0 / 1 | 2807 / 0 / 1 | 2807 / 0 / 1 | 2807 / 0 / 1 |
| dev crops bit-identical to α = 0.2 without cap | — | 3 / 12 | 12 / 12 | 12 / 12 |

At α = 0.2 the collapsed packs are already recovered without a cap. β = 3 changes 9 dev crops (no change in the
counts); β = 5 and 8 change none. **F4 configuration: α = 0.2, β = 8** (`a0.2_b8`). The cap is a guard here: it is not
active on dev or on the two packs.

### Known limit: wide necks (w/r = 0.8)

At α = 0.2, a pair of spheres joined by a neck of radius 0.8 r is merged. The smaller sphere's branch rises only
0.105–0.15 r_granulo above the neck, about the same depth as the waist branch of a 2.5:1 ellipsoid (0.10–0.29 r_granulo,
F1 diagnosis). Any criterion that reads only the EDT depth shares this ambiguity: it cannot tell a pinched pair from an
elongated grain of the same depth profile. F1b tests whether a shape cue (convexity) resolves it.

## F4. 52 held-out test crops with α = 0.2, β = 8

`scripts/run_6c_fixes.py run --variants a0.2_b8 --set test` (code a5e30b9): 52/52, 0 failures, 13.5 min (3 at a time),
same prep as E1. Evaluation `run_6c_fixes.py eval --tag f4`; tables `scripts/report_6c_fixes_f4.py` →
`f4_per_crop.csv`, `f4_crop_macro.csv`, `f4_pooled.csv`. The previous 6c, SF and Cellpose numbers are the E1 values
(`results/edt_shapes/real/per_crop.csv`), and their face merges come from F3. Protocol: evaluate_v2 no-marker, fraction
0.50, no size filter; seed-ignore only for methods with seeds.

#### Crop-macro (mean ± sample SD over 52 crops)

| method | crops | F1@0.50 | min F1@0.50 | F1@0.75 | F1@0.50 seed-ignore | mIoU | HD95 | face-merge GT volume fraction |
|---|---|---|---|---|---|---|---|---|
| 6c fixed (α 0.2, β 8) | 52 | 0.994 ± 0.008 | 0.964 | 0.971 | 1.000 | 0.912 | 5.82 | 0.342 ± 0.102 |
| 6c previous (frozen d17a969) | 52 | 0.994 ± 0.008 | 0.970 | 0.970 | 1.000 | 0.911 | 5.98 | 0.363 ± 0.085 |
| BA-TOS-SF (v3) | 52 | 0.896 ± 0.168 | 0.398 | 0.853 | 0.912 | 0.902 | 7.47 | 0.498 ± 0.117 |
| Cellpose-SAM (cpsam_v2) | 52 | 0.998 ± 0.004 | 0.980 | 0.997 | n/a | 0.899 | 1.11 | 0.024 ± 0.011 |

#### Pooled over 52 crops

| method | TP / FP / FN | F1@0.50 | seed-ignore TP / FP / FN | HD95 (matched pairs) | contacts vs authors P / R | contacts vs GT 6-adj. P / R | face-merge instances (with excluded) | valid grains in face-merges | face-merge GT volume fraction |
|---|---|---|---|---|---|---|---|---|---|
| 6c fixed (α 0.2, β 8) | 8537 / 2 / 77 | 0.9954 | 8613 / 2 / 1 | 5.20 | 0.633 / 0.988 | 0.940 / 0.980 | 3325 (3325) | 1978 | 0.340 |
| 6c previous (frozen d17a969) | 8534 / 2 / 80 | 0.9952 | 8611 / 2 / 3 | 5.37 | 0.632 / 0.988 | 0.938 / 0.979 | 3532 (3531) | 2053 | 0.360 |
| BA-TOS-SF (v3) | 7437 / 354 / 1177 | 0.9067 | 7652 / 358 / 962 | 6.51 | 0.607 / 0.782 | 0.930 / 0.801 | 4114 (3937) | 3118 | 0.510 |
| Cellpose-SAM (cpsam_v2) | 8613 / 32 / 1 | 0.9981 | n/a | 1.07 | 0.644 / 1.000 | 0.962 / 0.998 | 391 (391) | 45 | 0.024 |

Per crop, fixed − previous 6c F1@0.50: 8 better, 6 worse, 38 equal; largest drop -0.0062 (EORGP01_00_test01), largest gain +0.0091 (EMSGP01_01_test07).

Reading:
- The fixed selector matches the frozen one on test. F1@0.50 is 0.994 crop-macro and 0.9954 pooled (previous 0.9952).
  TP is +3 and FN −3; seed-ignore FN goes from 3 to 1. HD95 improves slightly (5.20 vs 5.37 pooled) and contacts are
  unchanged.
- Face merges fall only a little (3532 → 3325 instances, GT volume 0.360 → 0.340). On dev the same α gave 895 → 801.
  So the volume floor explains only part of the face-merge problem. Almost all remaining face-merge instances join
  excluded (face-cut or < 1000-voxel) grains. The other suspected cause from E1, that the crop faces act as EDT
  background (SF's mask is empty on the outer layer), is untouched by a selector change. Padding the crop or a face-aware
  EDT would address it; neither is tested here.
- Cellpose-SAM keeps the best F1, HD95 and face-merge figures (0.024 of GT volume). 6c keeps the best mIoU.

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

## Open

- **Bimodal sizes (two grain populations):** left for a later phase, as requested. E2 found one GT-free r_granulo per
  pack; at the large mode the small grains get no core, and at the small mode the inherited mask covers only 44 % of a
  small grain (`results/synth_shapes/REPORT.md` §5.2). Not addressed by F1–F4; α and β are both scaled by that single
  r_granulo.
- **Face merges:** a third of the test GT volume for 6c is still in instances that merge grains (mostly face-cut ones).
  The selector fixes move this only slightly; padding the crop or a face-aware EDT is untested.
- **Fragments without a volume floor:** α = 0.1 admits small mask fragments (dev FP in F1b). A size floor on grown
  instances is proposed, not tested.
