# Contribution map: the problem, the other solutions, where this work contributes, what to improve

F. V. Dias, 2026-12-19 (final results; consistent with `docs/TECHNICAL_REPORT_2026-12.pdf`). Answer to the advisor's request:
"go back to the problem, see which other solutions exist, say where this work contributes and what to improve." Every number
comes from this repository. The tables of record are `results/report/main_table.csv`, `results/contribution_map/final_table.csv`,
`results/synth_shapes/6cv3_by_condition.csv` and `results/nocore/four_methods/tables.md`. Literature is cited by number (list at the
end).

Naming: **the distance-tree method** is the method proposed here; **BA-TOS** is the SIBGRAPI 2026 method [16] in its scale-free
form, the one evaluated on the held-out crops. Internal version labels appear only in the last section.

## 1. The problem

The goal is a set of **per-particle measurements** from granular micro-CT: grain volume and shape, the contact network, and each
grain's motion between scans [1, 2, 3]. Segmentation is the measuring instrument, so its errors count in those units:

- a **merge** doubles a volume and deletes a contact;
- a **split** invents a grain and a contact;
- a one-voxel **boundary shift** biases every volume by about 10 % at this resolution, even when detection F1 is about 1.

We therefore report three things separately: detection (F1 at IoU 0.50 / 0.75), the boundary and volume error of each matched
grain, and contacts.

## 2. Solution space

| family | how grains are separated | known failure | evidence |
|---|---|---|---|
| Threshold + EDT + watershed [4, 5] | one marker per EDT maximum after h-suppression or a radius rule | over- or under-splitting of elongated or unequal grains; h and radii in voxels | [5] adapts h locally. Ours: h-maxima watershed scores 0.840 on dev crop04 |
| Post-watershed correction [6, 7] | over-segment, then merge or refine | needs training labels [6] or extra parameters [7] | as reported |
| Supervised 3D networks [8] | nnU-Net predicts border + core | needs a GPU, annotated volumes and retraining per material | as reported; not run here |
| Promptable / foundation models [9–15] | learned flows (Cellpose), or SAM 2 prompted at EDT maxima (ReplaySAM) | ReplaySAM: Dice 0.46 on small particles, 24–41 GPU-hours per volume [11]. SAM matches 74 % of small particles vs 89 % for watershed [12]. The Cellpose size model fails under large size diversity [14] | Cellpose-SAM, default settings, 52 held-out crops: pooled F1@0.50 0.998, a uniform +0.58-voxel boundary offset, 1.3 % of grains within ±5 % volume |
| Hierarchical morphology (this work) | BA-TOS: dark minima of the intensity Tree of Shapes [17, 18] as markers. The distance-tree method: shape-based selection of nodes of the max-tree of the EDT | BA-TOS needs the dark cores: without them, 95.5 % of its false negatives are merges (§6) | BA-TOS 0.907 → distance-tree method 0.9997 pooled F1@0.50 on 52 held-out crops (§4) |

Every family, including the training-free foundation-model pipelines [11], makes its markers or prompts from EDT maxima with a
radius or h rule in voxels. The strongest detector, Cellpose-SAM, is not the most accurate instrument, because of its boundary
offset.

## 3. Thesis and method

**Thesis.** The separation of touching grains should be decided by shape, not by brightness. The distance-tree method selects
grains as nodes of the max-tree of the Euclidean distance transform (EDT) of a foreground mask. Every rule is in units of one
GT-free grain radius r_g. The intensity Tree of Shapes of BA-TOS is no longer used.

- **Scale.** r_g is the argmax of the pattern spectrum of the specimen foreground. It reads no GT, and its ratio to the GT
  inscribed radius is 0.94–0.98 on all six specimens (Pearson 0.998, n = 52). V_g = 4/3 π r_g³.
- **Mask.** Otsu on the raw grey levels inside the specimen, then fill holes. The specimen core is the convex hull of the
  foreground eroded by r_g. The membrane is removed by an opening of radius r_g/2 in the band between hull and core. There is no
  background subtraction and no closing.
- **Selection on the EDT max-tree (Higra [18], 6-adjacency).**
  - A branch is a candidate core if it rises at least α = 0.1 r_g above its merge node and holds at most β = 8 V_g.
  - At a merge node with two candidates, nothing below it is split if the node's digital solidity is at least s = 0.93: a
    convex node is one grain.
  - Regional maxima of the grainness g (compactness × closeness of the inscribed radius to r_g), ranked by extinction, become
    the cores.
  - The cores flood the inverted EDT inside the mask, and instances smaller than V_min = 0.1 V_g are dropped.
- **Contacts** are 6-adjacent instance pairs. The neck radius is the level of their merge node.
- **Six parameters**, all in units of r_g or dimensionless: α, β, s and V_min for the selector, the core erosion (r_g) and the
  membrane opening (r_g/2) for the mask. BA-TOS has 93 constants, 43 of them scaled by r_g.
- **How it reached this form.**
  1. A first selector used a volume floor on the BA-TOS mask.
  2. It was replaced by α, β, s and V_min, fixed on the 12 dev crops and on the pair and ellipsoid packs.
  3. The mask was then rebuilt from the raw grey levels. The mask of the BA-TOS preprocessing eroded grain faces through its
     background subtraction.

## 4. Results on 52 held-out crops of six specimens

Pooled over the 52 test crops (8,614 valid GT grains). Matching is at IoU 0.50 with the evaluator's no-marker mode (fraction rule
0.50). Grain-level rows are over matched grains, and contacts are scored against the GT 6-adjacency of valid grain pairs.

| | BA-TOS | **distance-tree method** | Cellpose-SAM |
|---|---|---|---|
| TP / FP / FN | 7437 / 354 / 1177 | 8613 / 4 / 1 | 8613 / 32 / 1 |
| F1@0.50 / F1@0.75 | 0.907 / 0.875 | **0.9997 / 0.999** | 0.998 / 0.997 |
| mIoU (matched grains) | 0.908 | **0.951** | 0.898 |
| HD95 (mean over matched grains) [voxel] | 6.51 | 1.27 | **1.07** |
| median signed surface distance [voxel] | +0.02 | −0.02 | +0.58 |
| grains within ±5 % of GT volume | 50.0 % | **91.8 %** | 1.3 % |
| contacts P / R | 0.930 / 0.801 | **0.995** / 0.975 | 0.962 / **0.998** |
| face-merge instances / GT volume fraction | 4114 / 0.510 | 1421 / 0.093 | 391 / 0.024 |
| F1@0.50 on core-free crops | 0.185 | **0.9997** | 0.998 |
| median time per 200³ crop | CPU, 397 s | CPU, 82 s (scale estimate 21 s) | GPU (RTX 5060), 30 s |
| parameters | 93 constants | 6, in units of r_g or none | 304.6 M learned weights |

The distance-tree method matches Cellpose-SAM on detection and is the more accurate instrument:

- its boundaries sit on the GT surface;
- 91.8 % of its grains are within 5 % of the GT volume;
- its per-grain IoU is higher on 94.4 % of the grains.

Cellpose-SAM has the best contact recall, the fewest face merges, and runs faster, on a GPU.

## 5. Synthetic shapes: what the EDT can and cannot tell apart

Synthetic packs: 128³, 5 seeds per condition, blur σ = 1, 3 % noise. Values are F1@0.50, mean over packs, rendered with / without a
dark core. The pair and ellipsoid packs were design data for the selector; the sphere and bimodal packs were not.

| condition | valid GT | distance-tree method | first selector | BA-TOS | Cellpose-SAM |
|---|---|---|---|---|---|
| spheres r = 10 | 788 | 1.000 / 1.000 | 0.991 / 0.989 | 0.181 / 0.000 | 1.000 / 1.000 |
| ellipsoids a/b = 1.0 | 795 | 1.000 / 1.000 | 0.794 / 0.987 | 0.037 / 0.000 | 1.000 / 1.000 |
| ellipsoids a/b = 1.3 | 782 | 1.000 / 1.000 | 0.997 / 0.802 | 0.626 / 0.310 | 1.000 / 1.000 |
| ellipsoids a/b = 1.6 | 786 | 1.000 / 1.000 | 0.994 / 0.998 | 0.628 / 0.075 | 1.000 / 1.000 |
| ellipsoids a/b = 2.0 | 751 | 1.000 / 1.000 | 0.999 / 1.000 | 0.640 / 0.410 | 1.000 / 1.000 |
| ellipsoids a/b = 2.5 | 706 | 1.000 / 1.000 | 1.000 / 1.000 | 0.107 / 0.118 | 1.000 / 1.000 |
| bimodal r = 7 / 14 | 1469 | 1.000 / 1.000 | 0.138 / 0.089 | 0.265 / 0.001 | 1.000 / 1.000 |
| pairs, neck w/r = 0.2 | 240 | 1.000 / 1.000 | 1.000 / 1.000 | 0.000 / 0.000 | 1.000 / 1.000 |
| pairs, neck w/r = 0.4 | 240 | 1.000 / 1.000 | 1.000 / 1.000 | 0.000 / 0.000 | 1.000 / 1.000 |
| pairs, neck w/r = 0.6 | 240 | 1.000 / 1.000 | 0.000 / 0.000 | 0.000 / 0.000 | 1.000 / 1.000 |
| pairs, neck w/r = 0.8 | 240 | 0.994 / 0.994 | 0.000 / 0.000 | 0.000 / 0.000 | 1.000 / 1.000 |

**EDT ambiguity.** A sphere pair joined by a neck of radius 0.8 r and the waist of a 2.5:1 ellipsoid have the same EDT depth
relative to the grain radius:

- the pair's smaller branch rises 0.105 r_g and more above the neck;
- the ellipsoid's secondary branch rises 0.10–0.29 r_g.

No height threshold separates them.

**Convexity resolves it.** The digital solidity of the merge node is at most 0.81 for every pair neck (911 nodes) and every
contact (3,793 synthetic, 2,158 real dev). It is at least 0.95 for every waist that split an ellipsoid. s = 0.93 lies inside the
passing window 0.90–0.95. On real crops no contact exceeds 0.76, so the rule never fires there.

## 6. Error analysis and dark-core ablation

Every error of the distance-tree method on the 52 test crops (1 FN + 4 FP) was inspected:

- **GT grain 261 of EORGP01_00_test01** (36,112 voxels, about 2.5 V_g) is two touching spheres with a visible neck, labelled as
  one grain. It is split at the neck (1 FN + 2 FP). It is also the only FN of Cellpose-SAM.
- One grain cap at a crop face that GT leaves unlabelled.
- One sliver with 47 % of its voxels on the membrane.

Cellpose-SAM's 32 FPs are 19 fragments of face-cut grains, 8 membrane fragments, 2 splits and 3 GT-doubtful cases. No method has a
true miss.

**Dark-core ablation.** Every enclosed dark core (< 0.1 V_g) of the 64 crops was filled with the grey level of its shell, without
reading GT. Pooled test F1@0.50:

- **BA-TOS 0.907 → 0.185.** Its markers per grain fall from 1.44 to 0.14, and 95.5 % of its FNs become merges.
- **The distance-tree method 0.9997 → 0.9997**, unchanged.
- **Cellpose-SAM 0.998 → 0.998**, unchanged.

BA-TOS's markers are the cores, not the grains. Shape-based selection does not depend on them.

## 7. Limitations

- **Face merges in isolated crops.** A grain cut by the crop face loses part of its EDT and can be absorbed by its neighbour. In
  the test crops 9.3 % of the GT volume is in face merges (Cellpose-SAM 2.4 %). A 20-voxel halo of real data with core ownership
  removes 98 % of them on dev (450 → 11 instances, TP unchanged). See the report (§5) for one test crop with the final method.
- **Small contacts through blurred rims.** Contact recall is 0.975. 450 small GT contacts are missed; in 414 of them the contact
  voxels are at or below the Otsu level. Allowing one background voxel between instances recovers 297 of them but adds 270 false
  contacts (P / R 0.986 / 0.989).
- **Bright contacts.** In 8 of the 20 worst interior bleeding cases, the contact is as bright as the grains.
- **Broad size distributions.** One r_g serves both populations of the synthetic bimodal packs, but no real specimen with a
  broad size distribution has been tested.
- **The reference.** An EDT watershed on the GT's own foreground reproduces 98.9 % of GT voxels on dev crop04, so the GT is
  probably EDT-derived. This favours EDT methods at grain–grain interfaces.

## 8. Next

1. **Resolution sweep.** Downsample to r_g = 8 … 3 voxels and find where each method breaks (the small-particle gap).
2. **Full volume.** Run the distance-tree method in tiles with a halo and core ownership. Then compare its contacts with the
   authors' ContactPoint files and track grains from scan 00 to scan 01.
3. **Optional.** Use distance-tree cores as SAM 2 prompts (ReplaySAM comparison [11]), and replace the greedy selection with an
   optimal cut on the hierarchy.

## Internal labels

The distance-tree method is `6c-v3` (tag `batos-6c-v3`, commit 819057d). Its intermediate version is `6c-v2` (tag `batos-6c-v2`),
and its first selector is `6c` (6a31908). BA-TOS as evaluated is `v3` / BA-TOS-SF (tag `batos-paper-v3-scalefree`). Cellpose-SAM
is `cpsam_v2`.

## References

1. G. Pinzón, E. Andò, A. Tengattini, G. Viggiani, "X-ray tomography analysis of particle morphology influence on granular deformation processes," *Open Geomechanics*, vol. 6, p. A2, 2025.
2. G. Pinzón, E. Andò, A. Tengattini, G. Viggiani, "4D image data and experimental results for granular deformation processes," Zenodo record 8014905, 2023.
3. M. Wiebicke, E. Andò, I. Herle, G. Viggiani, "On the metrology of interparticle contacts in sand from x-ray tomography images," *Meas. Sci. Technol.*, vol. 28, no. 12, 124007, 2017.
4. O. Stamati, E. Andò, E. Roubin, et al., "spam: Software for Practical Analysis of Materials," *JOSS*, vol. 5, no. 51, 2286, 2020.
5. S. Burgmann, M. Godehardt, K. Schladitz, W. Breit, "Separation of sand and gravel particles in 3D images using the adaptive h-extrema transform," *Powder Technology*, vol. 404, 117468, 2022.
6. A. Alshembari, M. Kronenberger, S. Burgmann, K. Schladitz, W. Breit, "Separation of sand and gravel particles in volume images using a random forest," *Materials Today Communications*, vol. 41, 110957, 2024.
7. T. Wang, W. Fei, K. A. Ehinger, T. W. Drummond, G. A. Narsilio, "Improved level set method for particle reconstruction from X-ray computed tomography images," *Powder Technology*, vol. 455, 120743, 2025.
8. K. Gotkowski, S. Gupta, J. R. A. Godinho, C. G. S. Tochtrop, K. H. Maier-Hein, F. Isensee, "ParticleSeg3D: A scalable out-of-the-box deep learning segmentation solution for individual particle characterization from micro CT images in mineral processing and recycling," *Powder Technology*, vol. 434, 119286, 2024.
9. M. Pachitariu, M. Rariden, C. Stringer, "Cellpose-SAM: superhuman generalization for cellular segmentation," bioRxiv, doi:10.1101/2025.04.28.651001, 2025.
10. C. Stringer, T. Wang, M. Michaelos, M. Pachitariu, "Cellpose: a generalist algorithm for cellular segmentation," *Nature Methods*, vol. 18, pp. 100–106, 2021.
11. B. Wang, Y. Zhang, P. D. Lösel, A. Kingston, M. Knackstedt, "ReplaySAM: Zero-shot 3D particle-pack segmentation with SAM 2," arXiv:2611.30016, 2026.
12. P. D. Lösel, A. Barron, Y. Zhang, M. Fabian, B. Young, N. Francois, A. M. Kingston, "Self-Validated Learning for particle separation: A correctness-based self-training framework without human labels," arXiv:2508.16224, 2025.
13. D. Mair, G. Witz, A. Do Prado, P. Garefalakis, A. Wild, F. Ville, B. Schuster, M. Horn, J. Österle, S. C. Fabbri, C. Litty, S. Achleitner, S. Leistner, C. Hiller, F. Schlunegger, "ImageGrains 2.0: Improved precision and generalization for grain segmentation," *Earth Surface Dynamics*, vol. 14, no. 4, pp. 527–551, 2026, doi:10.5194/esurf-14-527-2026.
14. N. Wang, Z. Xia, Y. Li, S. Zhang, S. Tang, Z. Fan, X. Fang, H. Tao, G. Ke, Y. Hong, "EM3M: An electron micrograph dataset for microstructural segmentation and generation," arXiv:2508.16239, 2025 (accepted at ECCV 2026).
15. N. Ravi et al., "SAM 2: Segment anything in images and videos," arXiv:2408.00714, 2024.
16. F. V. Dias, Z. K. G. Patrocínio Jr., N. Passat, Y. Kenmochi, S. J. F. Guimarães, "BA-TOS: Boundary-Aware Tree-of-Shapes Markers for 3D Grain Instance Segmentation in Micro-CT," SIBGRAPI 2026 (accepted).
17. C. Ballester, V. Caselles, P. Monasse, "The tree of shapes of an image," *ESAIM: COCV*, vol. 9, pp. 1–18, 2003.
18. B. Perret, G. Chierchia, J. Cousty, S. J. F. Guimarães, Y. Kenmochi, L. Najman, "Higra: Hierarchical graph analysis," *SoftwareX*, vol. 10, 100335, 2019.
