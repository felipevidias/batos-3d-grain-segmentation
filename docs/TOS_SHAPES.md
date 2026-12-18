# Phase 6b — grains and contacts as shapes of the Tree of Shapes (CLOSED)

Date 2026-12-03. Dev (12 EFR crops) and synthetic scale crops (36, f = 0.7 / 1.4 / 2.0) only; no test crop was read.
BA-TOS-SF (v3, `batos-paper-v3-scalefree`) is the frozen reference; its outputs were read, not rerun.
Code: `src/batos_v4/` (`prep.py`, `prep_raw.py`, `tos_shapes.py`; GT never read), `scripts/run_tos_shapes.py` (driver),
`scripts/evaluate_tos_shapes.py` (GT evaluation and oracle diagnostics), `scripts/figure_tos_shapes.py`.
Tables: `results/tos_shapes/<variant>/{tables.md, per_crop.csv, crop_macro.csv, pooled.csv, selection.csv,
contacts.csv, necks.csv}`; figure `paper/figs/tos_shapes_three_images_crop04.png`. Runs: `C:\BA_TOS_DATA\runs\tos_shapes\`.

**Conclusion.** On these data a grain is almost never a shape of an intensity hierarchy. On the fixflat image no ToS
node matches any GT grain (IoU ≥ 0.5: 0 of 2,808 dev grains). On the openrec and raw images about 10 % of grains have
such a node, none at IoU ≥ 0.75, and 87 % of touching pairs have no neck. The selected-shape method therefore scores
F1@0.50 0.000 (fixflat) and about 0.10 (openrec, raw) against 0.979 for SF under the same protocol. Separating
touching grains needs a geometric criterion (§5).

## 1. Method (fixed; no parameter tuned)

Input image: one of three (§2), uint8, plus r_granulo from the frozen v3 scale stage (`00_scale/scale.json`).

1. **ToS:** `hg.component_tree_tree_of_shapes_image3d` (Higra defaults, as in the frozen selector). Leaves are voxels.
   - Candidates are MAX-like internal nodes, alt(n) > alt(parent).
   - The shape space is the ToS contracted to MAX-like nodes: parent = nearest MAX-like strict ancestor.
2. **Attributes per node:**
   - V = voxel count.
   - S = contour length on the 6-adjacency voxel graph (`attribute_contour_length`).
   - compactness = 36πV²/S³.
   - contrast = mean |I(u) − I(v)| over the contour edges (`attribute_contour_strength`). This is the contrast of the
     shape against the part of its parent that surrounds it. The literal alt(n) − alt(parent) is one grey level along
     ToS chains, so it does not discriminate. contrast_norm = contrast / 255.
   - face contact = the shape holds a voxel on a crop face.
   - scale = V / V_grain, with V_grain = 4/3 π r_granulo³.
3. **Grainness:** g = compactness · exp(−|log(V/V_grain)|) · contrast_norm. Positive constants change no ordering.
4. **Extinction in shape space** (Xu–Géraud–Najman):
   - Build the max-tree of g on the contracted tree by union-find in decreasing g.
   - The attribute of a connected node set is V of its top shape.
   - A regional maximum dies when it meets a higher one; ext = the attribute just before the merge.
   - Selection keeps regional maxima with ext ≥ V_grain / 2.
5. **Non-nesting:** the claim that selected shapes are non-nested "by construction" does **not** hold exactly.
   Regional maxima of g on a tree can be nested when a dip in g separates them. Conflicts are resolved greedily in
   decreasing ext (ties: higher g, then lower node id).
   - Conflicts dropped, 12 dev crops: fixflat 1,152, openrec 1,855, raw 1,905.
6. **Face rule:** selected shapes that touch a crop face are rejected.
   - Instances = the remaining shapes, hole-filled by the ToS.
7. **Contacts:** for selected a, b with P = LCA(a, b), the contact region is the voxels of shape(P) that lie in no
   selected shape and within 2 voxels (Euclidean) of both a and b.
   - A pair is a contact if that region is non-empty or a and b are 6-adjacent.
   - Recorded per pair: merge level alt(P), contact area (voxels), adjacent face count.
   - A path through a third grain does not count, because voxels of other selected shapes are excluded.

Runtime per 200³ crop is about 194 s on fixflat and 128 s on openrec/raw (ToS ≈ 60 s). Peak memory is 4.8 GB, all CPU.

**Evaluation** (size filter off):

- **Instance scores:** `evaluate_v2` no-marker mode (fraction 0.50, the Cellpose protocol; v4 has no seeds), for both
  v4 and SF. SF in its own seed-ignore mode is also shown. These reproduce `results/v3_scale_test` exactly, e.g. f = 1
  pooled 2765/25/43.
- **Seeded/split:** dominant-overlap assignment of each instance to a GT grain.
- **Contacts:**
  - Reference = 6-adjacent pairs of valid GT grains. The authors' `ContactPoint/<scan>.txt` pairs are scored the
    same way.
  - A predicted pair counts only if both instances are matched at IoU > 0.5.
- **Oracle diagnostics (GT-based; not a method):**
  - representable@t = fraction of valid GT grains for which some ToS node reaches IoU ≥ t.
  - **No-neck centre test:** take a GT contact pair (a, b) and P = LCA(deepest voxel of a, deepest voxel of b). The
    pair "splits" if the two children of P holding those voxels each contain ≥ 50 % of their grain; otherwise it has
    no neck. This test depends only on the tree, not on g.
  - The IoU-based variant ("no neck" = the smallest IoU ≥ 0.5 nodes are nested) never fires on any image. Every
    non-split pair falls under "no shape", so the centre test is the one reported.

## 2. The three input images

| variant | image | how it is built | voxel pairs ordered differently from raw |
|---|---|---|---|
| `v4` (specification) | **fixflat** selector | openrec r = max(8, round(1.5 r_granulo)) → `flatten_fixed --variant A`, λxy = s (rebuilt exactly; bg_ref 198.84 = v3 run) | 38–40 % |
| `v4_openrec` (added) | **openrec-flattened** | the openrec stage output, the input of the λ step | 0.0–0.9 % |
| `v4_raw` (added, dev only) | **raw** | p1–p99 stretch on v3 specimen voxels, outside specimen = 0 (`prep_raw.py`) | — |

The last column is the fraction of discordant voxel pairs against raw, from 200k sampled pairs on 00_crop04,
00_crop05 and 01_crop03. The ToS depends only on the grey-level ordering, so **openrec and raw give nearly the same
tree**: opening-by-reconstruction at r = 15 acts almost like a monotone clip on these crops. That is why their results
nearly coincide. The fixflat λ = 1 high-pass reorders 40 % of voxel pairs. Grains then appear as bright rims (median
195) around a darker interior (152), with contacts at 138 and gaps at 123 (crop04, GT regions). The rims of touching
grains join, so no level isolates a grain. See the figure: fixflat shapes are thin rim fragments; openrec/raw shapes
are speckled interior cores, and many grains get no shape.

## 3. Results — dev crops (the three images side by side)

### Crop04 (EFRGP01_00_crop04: 272 valid GT grains, 974 GT contact pairs)

| image | F1@0.50 | F1@0.75 | grains with a shape at IoU ≥ 0.5 | no-neck fraction | instances | seeded / split |
|---|---|---|---|---|---|---|
| fixflat | **0.000** | 0.000 | **0** / 272 | **1.00** | 193 (median V 2,592) | 173 / 1 |
| openrec | **0.242** | 0.000 | **62** / 272 | **0.70** | 243 (median V 5,646) | 231 / 1 |
| raw | **0.241** | 0.000 | **62** / 272 | **0.70** | 245 (median V 5,643) | 231 / 1 |
| SF (v3), same protocol | 0.980 (seed-ignore 0.985) | 0.972 | — | — | 265 evaluable (131 ignored) | 269 / 0 |

### 12 dev crops

| image | crop-macro F1@0.50 | F1@0.75 | pooled TP / FP / FN, F1@0.50 | grains with shape IoU ≥ 0.5 | IoU ≥ 0.75 | median best-node IoU | **no-neck fraction** (range) |
|---|---|---|---|---|---|---|---|
| fixflat | 0.000 ± 0.000 | 0.000 | 0 / 1,756 / 2,808, 0.000 | **0 / 2,808 (0.000)** | 0 | 0.177 | **1.000** (1.00–1.00) |
| openrec | 0.099 ± 0.060 | 0.000 | 273 / 2,040 / 2,535, 0.107 | **279 / 2,808 (0.099)** | 0 | 0.360 | **0.870** (0.70–0.97) |
| raw | 0.101 ± 0.057 | 0.000 | 277 / 2,085 / 2,531, 0.107 | **282 / 2,808 (0.100)** | 0 | 0.360 | **0.869** (0.70–0.97) |
| SF (v3) no-marker | 0.979 ± 0.011 | 0.977 | 2,711 / 25 / 97, 0.978 | — | — | — | — |
| SF (v3) seed-ignore | 0.989 ± 0.008 | 0.986 | 2,765 / 25 / 43, 0.988 | — | — | — | — |

Contact-pair totals: 10,149 GT pairs over the 12 dev crops.

Per crop (F1@0.50 / grains with shape at IoU ≥ 0.5 / no-neck fraction):

| crop | valid GT | contact pairs | SF F1@0.50 | fixflat | openrec | raw |
|---|---|---|---|---|---|---|
| EFRGP01_00_crop02 | 265 | 981 | 0.981 | 0.000 / 0 / 1.00 | 0.102 / 26 / 0.89 | 0.101 / 26 / 0.89 |
| EFRGP01_00_crop03 | 216 | 748 | 0.993 | 0.000 / 0 / 1.00 | 0.031 / 8 / 0.97 | 0.047 / 10 / 0.97 |
| EFRGP01_00_crop04 | 272 | 974 | 0.980 | 0.000 / 0 / 1.00 | 0.242 / 62 / 0.70 | 0.241 / 62 / 0.70 |
| EFRGP01_00_crop05 | 129 | 421 | 0.988 | 0.000 / 0 / 1.00 | 0.080 / 8 / 0.87 | 0.079 / 8 / 0.86 |
| EFRGP01_00_crop06 | 271 | 982 | 0.958 | 0.000 / 0 / 1.00 | 0.124 / 31 / 0.87 | 0.126 / 32 / 0.86 |
| EFRGP01_00_crop07 | 263 | 939 | 0.977 | 0.000 / 0 / 1.00 | 0.142 / 34 / 0.84 | 0.141 / 34 / 0.84 |
| EFRGP01_01_crop02 | 262 | 996 | 0.967 | 0.000 / 0 / 1.00 | 0.058 / 15 / 0.90 | 0.057 / 15 / 0.90 |
| EFRGP01_01_crop03 | 213 | 758 | 0.993 | 0.000 / 0 / 1.00 | 0.054 / 10 / 0.97 | 0.048 / 9 / 0.97 |
| EFRGP01_01_crop04 | 264 | 973 | 0.977 | 0.000 / 0 / 1.00 | 0.153 / 39 / 0.80 | 0.152 / 39 / 0.80 |
| EFRGP01_01_crop05 | 128 | 429 | 0.992 | 0.000 / 0 / 1.00 | 0.036 / 4 / 0.94 | 0.053 / 6 / 0.92 |
| EFRGP01_01_crop06 | 265 | 992 | 0.967 | 0.000 / 0 / 1.00 | 0.070 / 17 / 0.93 | 0.065 / 16 / 0.93 |
| EFRGP01_01_crop07 | 260 | 956 | 0.981 | 0.000 / 0 / 1.00 | 0.101 / 25 / 0.85 | 0.100 / 25 / 0.85 |

**Contacts, dev** (pooled over crops; reference = GT 6-adjacency of valid pairs, n = 10,149; authors' list n = 6,272):

| method | counted pairs | precision vs GT | recall vs GT | precision vs authors | recall vs authors |
|---|---|---|---|---|---|
| fixflat, ToS contacts | 0 | — | 0.000 | — | 0.000 |
| openrec, ToS contacts | 61 | 1.000 | 0.006 | 1.000 | 0.010 |
| raw, ToS contacts | 61 | 1.000 | 0.006 | 1.000 | 0.010 |
| SF, 6-adjacency of labels | 9,691 | 0.970 | 0.926 | 0.611 | 0.944 |

The ToS contacts are correct when they fire, but they almost never fire. First, a pair is counted only when both
instances are matched at IoU > 0.5, which happens for 10 % of grains. Second, matched shapes are eroded cores, and the
gap between neighbours exceeds the 2 + 2-voxel band (contact-area median 2 voxels when detected). Merge levels of the detected
contacts: median 225 (openrec) and 233 (raw), close to the grain interior (≈ 240 on openrec). The authors' list is a strict subset of
GT 6-adjacency (619/619 on crop04), hence SF's precision of 0.61 against it.

## 4. Results — synthetic scale crops (12 per factor; fixflat and openrec)

| f | valid GT | fixflat F1@0.50 (macro / pooled) | fixflat shape IoU ≥ 0.5 | fixflat no-neck | openrec F1@0.50 (macro / pooled) | openrec shape IoU ≥ 0.5 | openrec no-neck | openrec contact recall (GT) | SF no-marker F1@0.50 (macro / pooled) | SF seed-ignore (macro) |
|---|---|---|---|---|---|---|---|---|---|---|
| 0.7 | 8,939 | 0.000 / 0.000 | 0.000 | 1.000 | 0.218 ± 0.074 / 0.229 | 0.216 | 0.577 | 0.025 (precision 1.000) | 0.972 / 0.974 | 0.975 |
| 1.0 | 2,808 | 0.000 / 0.000 | 0.000 | 1.000 | 0.099 ± 0.060 / 0.107 | 0.099 | 0.870 | 0.006 | 0.979 / 0.978 | 0.989 |
| 1.4 | 877 | 0.000 / 0.000 | 0.000 | 1.000 | 0.147 ± 0.093 / 0.155 | 0.140 | 0.665 | 0.008 | 0.979 / 0.979 | 0.995 |
| 2.0 | 188 | 0.000 / 0.000 | 0.000 | 1.000 | 0.145 ± 0.116 / 0.171 | 0.138 | 0.505 | 0.005 | 0.900 / 0.909 | 0.938 |

- **F1@0.75 is 0.000** for v4 at every factor and on every image; no ToS node reaches IoU 0.75 for any grain anywhere.
- **fixflat at f = 0.7 degenerates:** median selected V is 40 voxels and 647 grains are split.
- **The no-neck fraction is not monotone in f.** It is lowest at 2.0 (0.51) and at 0.7 (0.58), and highest on the
  original data (0.87). The synthetic crops are linearly interpolated, which changes the partial-volume profile at the
  contacts, so the factor effect is confounded with the resampling.

## 5. Interpretation: intensity vs geometric hierarchies

The ToS (like min/max trees) is an **intensity hierarchy**. Two touching grains become separate nodes only if some grey
level lies below the whole contact and above the whole of both grains. In these dense micro-CT packings that is rare:

1. **No neck.** For 87 % of touching pairs on the original data (70–97 % per crop), the contact is as bright as the
   level at which the grain's own interior breaks up. Necked and non-necked pairs merge at the **same** median grey
   level (openrec 218 / 219, raw 229; dev GT pairs). The difference is what each grain looks like just below that
   merge: about 57 % of the grain is one shape in necked pairs, only about 2.5 % in non-necked ones (median of the
   smaller side). The contrast that matters is therefore contact against intra-grain texture, not contact against
   background, and the micro-CT texture (noise, inner pores) is as strong as the neck. No choice of grainness,
   extinction or node selection can recover such grains from the tree.
2. **Partial-volume erosion.** Where a neck does exist, its grey level equals the grain's own partial-volume edge (≈ 172
   on openrec for both). Every level that separates the grains also removes their outer ≈ 2-voxel shell, so shapes are
   cores. Best-node IoU has median 0.36 and is never ≥ 0.75. The same erosion opens gaps of more than 4 voxels between
   neighbours, which is why the ToS contacts have recall below 0.03.
3. **Pre-filters that reorder grey levels make it worse, and monotone ones change nothing.** The fixflat high-pass, the
   image the BA-TOS selector is designed for, turns grains into rims. Its ToS contains no grain at all: 0 of 2,808 at
   IoU 0.5, and 100 % of pairs have no neck. Openrec preserves the raw grey-level order, so it gives the same tree as raw.
4. **The selection rule is not the bottleneck.** The oracle ceilings (§3) are already about 10 % (openrec/raw) and 0 %
   (fixflat). The specified V_grain is also about 3× too small: r_granulo = 10 against GT r_eq ≈ 14.3, and median
   selected V is 4,712 against roughly 12,000 for GT grains. That pulls the selection toward cores, but even a perfect
   selector would be capped at about 10 %.

A **geometric hierarchy** separates grains by shape, not by grey level: necks in the distance map of the foreground
(EDT minima at the contact). SF uses exactly that. ToS minima give the markers, and a distance watershed inside the
Otsu mask gives the partition. It reaches 0.979–0.989 F1@0.50, and its label adjacency recovers contacts at precision
0.970 and recall 0.926 (dev). Reading both together, the ToS is useful in this problem as a **marker / proposal
source**: one internal extremum per grain, the job it does in BA-TOS. **Grains and contacts must come from a geometric
partition**, not from shapes of the intensity tree.

Not tested here: the oracle ceiling of a geometric hierarchy (e.g. the component tree of the foreground EDT, or a
hierarchical watershed on it) computed with the same representable@t and centre neck test. That is the natural
follow-up if Phase 6 pursues a hierarchy-based contact model.

## 6. Deviations and notes

- `v4_openrec` and `v4_raw` were not in the original specification. openrec was added after the fixflat oracle
  ceiling came out at 0 on crop04; raw was requested afterwards. Both run the same method unchanged, are labelled
  separately, and were not tuned. Raw ran on dev only, as requested.
- "Contrast to parent" is implemented as contour contrast (§1.2). Non-nesting is enforced explicitly (§1.5).
- The flattened images were rebuilt by `batos_v4.prep` because the 2026-11-23 cleanup had deleted them. bg_ref
  equals the original v3 run on crop04 (198.84).
- `results/all_runs.csv`: 108 rows `phase6b_tos_shapes_{v4,v4_openrec,v4_raw}/<crop>` (48 + 48 + 12).
