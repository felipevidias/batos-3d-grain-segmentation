# 6c-v2 boundary effects: diagnosis (analysis only, no fix)

Date 2026-12-18. Follows `REPORT.md` §2–§3. Script: `scripts/diagnose_6cv2_boundary.py` (steps `otsu`, `rerun`, `rerun-orig`, `bleed`), batos env.

- **Nothing frozen was changed.** Reruns write only to `C:\BA_TOS_DATA\runs\compare_6c_cellpose\boundary\`.
- **Figures** are in `boundary/` (gitignored, each < 1 MB).
- **Tables** are `boundary/*.csv`. `bleed_all_grains.csv` (1 MB) is not committed.

What the 6c-v2 mask is (`batos_v4.edt_shapes.sf_mask`, read from the code):
- **Input image:** `openrec_flat.tif`, written by the prep's opening-by-reconstruction stage (`flat = img_u8 − opened + median(opened)`, then rescaled between the 1st and 99th percentiles to 8 bits).
- **Threshold:** that image is normalised between its 1st and 99th percentiles, and Otsu is computed over the **whole crop**, not the specimen.
- **Clean-up:** 6-connected closing, hole filling, 6-connected components ≥ 500, then intersection with the specimen.
- **Instances:** watershed on −EDT(mask) from the frozen cores, then the V_min floor.

`selector.tif`, the output of the flattening stage, does not enter the mask.

## 1. EFSGP01_01_test05: the edge is moved inside GT by the prep, not by the threshold

### 1a. Threshold vs intensity modes, 52 crops (`boundary/otsu_52.csv`, `otsu_modes.png`, `edge_profiles.png`)

- **Modes (GT-free):** peaks of the smoothed whole-crop histogram, below and above Otsu, with the clipped end bins excluded. The air/pore mode sits at the clip floor (0.01) on every crop.
- **"Shell":** GT grain voxels 6-adjacent to GT background.
- **Edge position:** the outermost crossing of the mean intensity profile against signed distance to the GT surface, at the given level. Negative means inside GT.

| | EFSGP01_01_test05 | other 51 crops: median (min–max) |
|---|---|---|
| Otsu threshold (normalised) | **0.354**, the lowest of 52 | 0.455 (0.412–0.514) |
| grain mode | **0.666** | 0.936 (0.830–0.959) |
| Otsu position (thr − air) / (grain − air) | 0.524 | 0.489 (0.447–0.536): **normal** |
| GT shell voxels ≤ Otsu | **0.829** | 0.169 (0.002–0.613) |
| GT shell voxels outside the mask | 0.836 | 0.161 |
| image edge at the Otsu level | **−0.78 voxel** | |
| image edge at the mode midpoint | −0.75 | |
| image edge at the GT half-level (mean of GT grain and pore medians) | −0.76 | |
| 6c-v2 per-grain signed surface distance, crop median | −0.51 | |

- **The threshold is in its usual place between the modes.** The image edge sits 0.75 voxel inside GT at *every* level, so no threshold between the modes can move the boundary.
- **Across the 52 crops**, the 6c-v2 offset (crop median) follows where the image edge sits relative to GT, not where Otsu sits between the modes:
  - Spearman 0.93 with the edge at the Otsu level;
  - −0.94 with the fraction of shell voxels below Otsu;
  - −0.13 with the Otsu position.
- **`edge_profiles.png`** shows that every EF* crop (blue) has its edge left of the EM*/EO* crops. test05 is the extreme.

### 1b. Midpoint threshold, frozen markers (`boundary/rerun_midpoint.csv`, `rerun_midpoint.png`)

Procedure:
- The frozen cores are rebuilt from `tree.npz` (representative nodes propagated down the tree, as in `edt_shapes.run`).
- The rebuilt Otsu mask equals `mask.tif` and the rebuilt flood plus floor equals `labels_all.tif`, **bit-identical on all 4 crops**.
- Then only the threshold changes to the mode midpoint, and the same cores are flooded (same V_min). No core falls outside the new masks.
- Signed distance is per matched grain, on the evaluation domain (as in REPORT §3).

| crop | role | Otsu → midpoint | TP/FP/FN | median signed dist. Otsu → midpoint | median IoU | domain volume ratio (median) |
|---|---|---|---|---|---|---|
| EFSGP01_01_test05 | target | 0.354 → 0.338 | 271/0/0 → 271/0/0 | **−0.51 → −0.47** | 0.831 → 0.837 | 0.839 → 0.846 |
| EFRGP01_00_test03 | control (EF*) | 0.471 → 0.471 | 260/0/0 → same | −0.06 → −0.06 | 0.928 → 0.928 | 0.953 → 0.953 |
| EMSGP01_00_test01 | control (EM*) | 0.510 → 0.482 | 171/0/0 → same | −0.04 → +0.01 | 0.953 → 0.961 | 0.974 → 0.987 |
| EORGP01_01_test07 | control (EO*) | 0.494 → 0.463 | 170/0/0 → same | +0.13 → +0.18 | 0.938 → 0.942 | 1.000 → 1.015 |

The controls were picked as the crop with a typical 6c-v2 offset in each specimen family, without looking at the images.

**Result: the midpoint threshold does not restore the boundary.** test05 moves by only 0.03 voxel. The midpoint is 0.016 below Otsu, and the edge is too steep for that to matter.

### 1c. Where the shift comes from (added diagnosis)

**Edge position in raw greyscale.** The edge was located at the half-level between GT grain and pore medians:

| crop | raw greyscale | prep image (`openrec_flat`) |
|---|---|---|
| EFSGP01_01_test05 | **+0.10** | −0.77 |
| EFSGP01_01_test07 | +0.02 | −0.60 |
| EMSGP01_00_test01 | −0.05 | −0.09 |
| EORGP01_01_test07 | −0.06 | −0.08 |

**The GT is consistent with the raw image; the prep moves the edge.**

**Regenerated intermediates.** The intermediate images of the openrec stage were regenerated with the frozen script (`..._opening_reconstruction_v2.py`, radius `max(8, round(1.5 r_g))`) into the scratch folder. The regenerated `flatten_openrec` is bit-identical to the prep's `openrec_flat.tif` on all three crops.

| crop (radius) | `img_u8` grain / pore | `opened` inside grains | edge, `img_u8` | edge, `flat` |
|---|---|---|---|---|
| EFSGP01_01_test05 (15) | 212 / 12 | **116** | +0.10 | **−0.77** |
| EFRGP01_00_test03 (15) | 241 / 9 | 68 | +0.10 | −0.35 |
| EMSGP01_00_test01 (21) | 240 / 11 | 15 | −0.05 | −0.09 |

**Mechanism:**
1. Opening by reconstruction does not fall to the pore level inside grains. It stays on a plateau: the highest eroded-marker level connected to the grain network through bright contacts.
2. Next to a grain, `opened` follows `img_u8` wherever `img_u8` is below the plateau. So `flat = img_u8 − opened + c` turns the whole lower part of the edge ramp into the floor value.
3. On test05 that is everything below 116 of 212. What remains of the edge sits about 0.8 voxel inside GT.

**Source of the 116 plateau on test05.**
- It is the maximum of the erosion `erosion(img_u8, ball(15))`, a **single voxel on the crop face** (z = 0). Only 10 voxels in the crop have a marker ≥ 100.
- skimage 0.26 `erosion` defaults to `mode='reflect'`, and the frozen script does not override it. At the face, the mirrored ball fits inside a large face-cut grain (GT 113, equivalent radius 13.3).
- The opening radius is 15 = 1.5 r_g with r_g = 10, while the median GT equivalent radius on this crop is 13.9. **The radius barely exceeds the grain size.**
- On EFRGP01_00_test03 the same face-marker effect gives a plateau of 68 (shift −0.45). On the M/O crops the radius is 21–22 and the plateau stays at the pore level.

**Counterfactual** (`boundary/rerun_original8u.csv`). Same mask procedure and same frozen cores, but on `img_u8`, the image before the background subtraction:

| crop | median signed dist. (prep image → img_u8) | median IoU | TP/FP/FN |
|---|---|---|---|
| EFSGP01_01_test05 | −0.51 → **−0.05** | 0.831 → **0.934** | 271/0/0 (unchanged) |
| EFRGP01_00_test03 | −0.06 → +0.07 | 0.928 → 0.955 | 260/0/0 |
| EMSGP01_00_test01 | −0.04 → −0.03 | 0.953 → 0.955 | 171/0/0 |

**Conclusion §1.**
- **The undersize is a prep problem:** the opening-by-reconstruction background subtraction erases the lower part of the edge ramp.
- **It is amplified by** a face-voxel erosion marker (reflect border) and by an opening radius (1.5 r_g) that is barely above the grain size on the EF* specimens, where r_g = 10 underestimates the grains.
- **It is not a threshold problem.** The same mechanism gives the milder negative offsets on the other EF* crops.
- A fix is out of scope here. Without the subtraction the boundary is right, and the frozen markers keep TP unchanged.

## 2. Outward deviations ("gap bleeding")

**Data.** All matched 6c-v2 grains that are not face-merged (6932). Per grain, I took the max signed surface distance over the evaluation domain and the surface voxel where it occurs (`boundary/bleed_all_grains.csv`).

### 2a. The 6–8 voxel effect is the specimen membrane, not inter-grain gaps

| crops | grains | max dist. ≥ 5 | ≥ 6 | ≥ 8 | p99 | max |
|---|---|---|---|---|---|---|
| 26 crops touching the specimen boundary (manifest flag) | 2579 | 792 | 756 | 591 | 16.2 | 24.8 |
| 26 interior crops | 4353 | 7 | 5 | 3 | 3.46 | 9.3 |

**Boundary crops.**
- The largest deviations are all **leaks into the specimen membrane** (`bleed_slices_boundary_crops.png`, 20 / 20 by visual check).
- The membrane is GT background, mostly above Otsu, so it is in the mask, and it touches the grains. The watershed hands membrane pieces to the adjacent grain instance.
- 691 of the 756 grains ≥ 6 voxels have voxels in the membrane's main component, defined as a bright GT-background component ≥ 10 000 voxels. On the boundary crops it is a single component of 1.7–2.3 × 10⁵ voxels; every other bright GT-background component has ≤ 429 voxels.
- The rest touch thin membrane strands or its dimmer fringe, which fall outside that component.

**This corrects REPORT §3**, which read the P5 example (EOSGP01_01_test06, a boundary crop) as gap bleeding.

**Interior crops.** Only 7 grains deviate ≥ 5 voxels. The 3 grains ≥ 8 voxels are all on EOSGP01_00_test03, next to membrane: this "interior" crop does contain membrane near one face, where Cellpose had its membrane FPs, so the manifest flag is imperfect.

**First attempt, discarded.** The raw top 20 over all crops (any voxel) were all membrane (17–25 voxels). The line-profile class came out as "gap below Otsu" for all 20, but that was wrong: the line from the centroid crosses a dark pore, and the instance reaches the membrane by another path. That is why the ranking below is restricted to interior crops.

### 2b. Top 20 in the interior crops (`boundary/bleed_top20.csv`, `bleed_profiles.png`, `bleed_slices.png`)

- **Profile:** normalised openrec (the mask input) and raw grey along the line from the GT centroid through the bleeding point (the farthest outward surface voxel outside the membrane component), with Otsu, the GT edge, the mask edge and the bleeding point marked.
- **Requested class:** the minimum of the profile between the GT edge and the bleeding point, against Otsu.

| | count |
|---|---|
| gap below Otsu: a dark gap exists between the grain and the bleeding point | 10 |
| gap above Otsu: no dark gap; bright contact | 10 |
| of the 20, next to membrane (EOSGP01_00_test03 ×3, EMSGP01_00_test03 18710) | 4 (1 above, 3 below) |
| **remaining 16:** gap above Otsu, mask continuous: watershed / selector cut displaced between touching grains | **8** |
| gap below Otsu, mask continuous across the dark gap (closing / hole filling bridges it): **prep** | **4** |
| gap below Otsu, mask interrupted on the line: the instance reaches the far side by another 3D path (watershed) | 4 |

- **Where the bleeding points are:** 15 of 20 lie inside a neighbouring GT grain, 4 in GT background at or below Otsu, 1 in GT background above Otsu.
- **Magnitudes are small:** 3.6–6.2 voxels.
- **Over all interior grains deviating ≥ 3 voxels (439):** the farthest voxel lies in a neighbouring GT grain for 403, in GT background at or below Otsu for 22, and above Otsu for 14.
- **Several of the touching-grain cases** (e.g. EMSGP01_00_test03 19076, 19054, 19144; EMSGP01_01_test07 10668) are GT partitions crossing a bright region with no intensity dip (`bleed_slices.png`). The 6c-v2 cut and the GT cut disagree where the image gives no evidence.
- **Caveat:** the profile is a straight line sampled with linear interpolation. "Below Otsu" means the interpolated minimum, not necessarily a whole voxel.

**Conclusion §2.**
- **In interior crops**, 6c-v2's outward deviations are mostly **watershed/selector cuts between touching grains** (12 of 16 non-membrane cases), not mask leaks. A prep cause (closing bridging a dark gap) explains 4 of 16.
- **The large 6–8+ voxel deviations are membrane leaks** in the boundary crops: a mask-content problem (membrane above Otsu), not an inter-grain gap problem.

## Files

| file | content |
|---|---|
| `boundary/otsu_52.csv` | per crop: Otsu, modes, position, shell fractions, GT levels, edge crossings, raw levels, 6c-v2 offset |
| `boundary/rerun_midpoint.csv`, `rerun_original8u.csv` | §1b, §1c reruns (4 and 3 crops) |
| `boundary/bleed_top20.csv`, `bleed_top20_boundary_crops.csv` | §2b top 20 (interior), §2a top 20 (boundary crops) |
| `boundary/bleed_all_grains.csv` | all 6932 grains (not committed, 1 MB) |
| `boundary/*.png` | `otsu_modes`, `edge_profiles`, `rerun_midpoint`, `bleed_profiles`, `bleed_slices`, `bleed_slices_boundary_crops` |

## 3. Item 3: prep-lite (added 2026-12-18)

The proposal from §1 and §2 was tested as `results/edt_shapes/6C_V3.md`: the 6c-v2 selector on a mask from the raw greyscale, inside a specimen without the membrane, with no openrec, subtraction or closing.
- **Detection:** passes the rule on dev (2808/0/0) and test (8613/4/1 vs 8611/6/3). Tagged `batos-6c-v3`.
- **Test, 6c-v2 → 6c-v3:**

  | metric | 6c-v2 | 6c-v3 |
  |---|---|---|
  | mIoU | 0.914 | 0.948 |
  | HD95 | 3.90 | 1.36 |
  | grains with volume within ±5 % | 0.560 | 0.918 |
  | membrane sheet in instances | 0.968 | 0.120 |
  | membrane FPs | 4 | 0 |
  | 20 interior bleeding grains, median max outward distance [vox] | 4.24 | 2.24 |
