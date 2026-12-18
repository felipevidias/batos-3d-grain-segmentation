# Contribution map: the problem, the other solutions, where this work contributes, what to improve

F. V. Dias, 2026-12-15. Answer to the advisor's request: "go back to the problem, see which other solutions exist,
say where this work contributes and what to improve." Numbers come only from this repository (`results/`, `docs/`);
the source of each number is given in brackets. Literature is cited by number (list at the end).

## 1. The problem, restated

The scientific goal is not a segmentation. It is a set of **per-particle measurements** taken from granular
micro-CT: grain volume, shape (sphericity, elongation, orientation), the contact network, and the displacement and
rotation of each grain between scans [1, 2, 3]. Segmentation is the **measuring instrument**, and its errors should
be counted in the units of those measurements.

In those units, an error costs more than "one false negative":

- a **merge** of two grains produces one object with roughly double the volume, a wrong shape and a wrong centroid.
  It also deletes their shared contact and gives the merged object the union of both contact sets. Tracking
  between scans then fails for both grains;
- a **split** creates a spurious grain, a spurious contact, and two half-volume entries in the size distribution;
- a **systematic boundary shift** of one voxel biases every volume. At our resolution this is about +10 % (§2,
  Cellpose-SAM row), even when detection F1 is ~1.0.

The instrument therefore has to be judged on detection (F1 at IoU 0.25/0.50/0.75), on shape and boundary errors
per matched grain, and on contacts, in separate tables. This is the protocol used in this work
(`results/cellpose/REPORT.md`).

## 2. Solution space

| family | how grains are separated | known failure | evidence |
|---|---|---|---|
| **Threshold + EDT + watershed** (spam [4]; adaptive h-extrema [5]; the "advanced watershed" of the ANU group, as described in [11, 12]) | binarise, distance transform, one marker per EDT maximum after h-suppression or a radius rule, then watershed | **marker generation**: over/under-splitting of elongated or very unequal grains; h and radii are voxel constants set by hand; depends on the binarisation | [5] adapts h locally because one global h fails. Ours: h-maxima WS with h = 0.5 r on crop04 gives F1@0.50 0.840 (39 splits, contact recall 0.736) [`docs/EXPERIMENT_LOG.md`, 2026-12-09] |
| **Post-watershed correction** (random-forest merge decisions [6]; level-set refinement [7]) | over-segment, then merge or refine boundaries | needs training labels [6] or extra parameters [7]; corrects the marker problem after the fact | as reported in [6, 7] |
| **Supervised 3D networks** (ParticleSeg3D [8]) | nnU-Net predicts border + core; instances from cores; inputs rescaled to a normalised particle size | needs a GPU, annotated training volumes and retraining for new materials and resolutions | as reported in [8]; not yet run here |
| **Promptable / foundation models** (Cellpose-SAM [9, 10]; ReplaySAM [11]; SAM in the Self-Validated Learning study [12]; ImageGrains 2.0 [13]; EM3M [14]) | learned flows (Cellpose), or SAM/SAM2 [15] prompted at **EDT maxima** (ReplaySAM, training-free) | ReplaySAM: Dice 0.942 / 0.933 on quartz / iron ore, but 0.803 on a synthetic pack where expert watershed gets 0.971; small particles Dice 0.46; thresholds in voxels; 24–41 GPU-hours per volume [11]. SAM matches 74 % of small particles vs 89 % for advanced watershed, which runs on CPU and is 10× faster [12]. The Cellpose size model fails under large size diversity and needs fine-tuning [13, 14] | **Ours, Cellpose-SAM, fixed default config, 52 held-out crops of 6 specimens:** crop-macro F1@0.50 0.998 ± 0.004, pooled FN 1 of 8,614 grains, 30 s/crop on GPU; ~1-voxel dilation (volume +9.8 %); no micro-CT in its training list [`results/cellpose/REPORT.md`] |
| **Hierarchical morphology** (this work) | BA-TOS [16]: Tree-of-Shapes [17, 18] minima as markers + distance watershed. BA-TOS-SF: the same with scale-free constants. 6b: intensity ToS shapes as the objects. 6c: the distance hierarchy as the object | BA-TOS: voxel constants, collapse on new specimens. 6b: intensity contrast does not separate touching grains | BA-TOS frozen 0.538 → SF 0.912 on the held-out set. 6b: only 279 / 2,808 grains (10 %) are a ToS shape at IoU ≥ 0.5, and 87 % of contacts have no grey-level neck. 6c on crop04: 0.958, oracle 1.000 (§4) |

Two observations come out of the table. First, every family, including the training-free foundation-model
pipelines [11], still makes its markers or prompts from **EDT maxima with a radius or h suppression** in voxels.
Second, the strongest detector we measured (Cellpose-SAM) is not the strongest **instrument**: its boundary bias
moves every volume by about 10 %.

## 3. Open gaps named by the literature itself

1. **Small particles and low resolution.** ReplaySAM reports Dice 0.46 on small particles [11], and SAM matches
   74 % of small particles against 89 % for watershed [12]. Every method degrades when a grain is a few voxels wide.
2. **Marker and prompt generation.** The same step (EDT maxima + suppression) feeds the watershed [4, 5] and the
   SAM prompts [11]. Its errors propagate to every downstream model.
3. **Voxel constants and dependence on binarisation.** h values, radii, minimum sizes and prompt thresholds are
   given in voxels [5, 11], so they must be re-set whenever resolution or material changes. EDT-based methods
   inherit every error of the threshold.
4. **GPU cost.** 24–41 GPU-hours per volume for ReplaySAM [11]. ParticleSeg3D needs a GPU for training and
   inference [8]. [12] argues for CPU methods for this reason.
5. **Contacts and label-free validation.** Contacts are measured after segmentation and depend on it [3]. Without
   ground truth, no method gives a per-grain confidence that would tell the user which grains to trust.

## 4. Where this work contributes

1. **Scale-free marker generation without voxel constants (BA-TOS-SF).** All lengths, volumes and counts follow
   from one GT-free scale, r_granulo (argmax of the pattern spectrum of the specimen foreground). r_granulo / GT
   inscribed radius is 0.94–0.98 on all six specimens (Pearson 0.998, n = 52), against 0.46–0.95 for the previous
   estimator. On synthetic rescalings (factors 0.7 / 1 / 1.4 / 2) F1@0.50 is 0.975 / 0.989 / 0.995 / 0.938; the
   fixed-constant version gets 0.999 / 0.976 / 0.750 / 0.239 [`results/v3_scale_test`, `results/test_v3/REPORT.md`].
   The markers are not tied to the watershed, so SF can also serve as a **prompt generator** for SAM2 / ReplaySAM
   (gap 2).
2. **Root-cause diagnosis of a published method, with pre-registered external validation.** BA-TOS's failure on
   crop05 (F1 0.012) is a flattening artefact: the offset is taken over exterior-air zero plateaux. A one-line,
   GT-free fix restores 0.992 / 0.913 and leaves crop04 unchanged [`docs/CROP05_ROOT_CAUSE.md`]. After the design
   was frozen, SF was run once on 52 never-seen crops of 6 specimens: crop-macro F1@0.50 **0.538 → 0.912**, external
   specimens 0.435 → 0.890, pooled 0.700 → 0.921, no crash and the gate never fires [`results/test_v3/REPORT.md`].
3. **An audit of 96 constants.** One-at-a-time sensitivity of all 96 method parameters on 12 crops: 25 are
   influential, and 2 perturbations break the pipeline [`results/sensitivity/FULL_RANKING.md`]. This is the evidence
   behind gap 3, measured on our own method.
4. **An honest benchmark against Cellpose-SAM.** Cellpose-SAM is better at detection: 0.998 vs 0.896 test crop-macro
   (no-marker mode). It is also better on contacts (recall 0.998 vs 0.801) and under noise (≥ 0.977 on three
   robustness crops, while SF falls to 0.127 at 5 % noise on crop04). We report this. We also show that the ranking depends on protocol: in strict mode, where
   face-truncated grains count, pooled F1 is 0.586 vs 0.776. Cellpose-SAM carries a systematic ~1-voxel dilation
   (volume +9.8 %, HD95 1.08), and SF has heavier tails (HD95 6.5). SF runs on CPU with no training
   (397 s/crop; Cellpose-SAM takes 30 s on GPU) [`results/cellpose/REPORT.md`].
5. **Proof that intensity hierarchies cannot partition contacts (6b).** On the 12 dev crops, with three
   flattenings, no tuned parameter and oracle access: only 279 / 2,808 grains (10 %) exist as a ToS shape at
   IoU ≥ 0.5, none at 0.75. 87 % of contacts have no grey-level neck, and ToS contact recall is ≤ 0.006. A contact
   is as bright as the texture inside a grain [`docs/TOS_SHAPES.md`]. This is a negative result, and it shows that
   the ToS belongs in marker selection, not in the partition.
6. **The distance hierarchy as the object (6c).** A hierarchy built on the distance transform gives instances, the
   contact surfaces (from the lowest common ancestor) and a per-node persistence. That persistence can serve as a
   per-grain confidence (gap 5). The oracle ceiling is 1.000 (contacts P 0.984 / R 0.998). The GT-free method gets
   **0.958** on crop04 (0 FP, 22 FN, mIoU 0.932, contacts P 0.981 / R 0.905). The h-maxima watershed gets 0.840 and SF
   gets 0.980 on the same crop. *Single crop; not yet aggregated* [`docs/EXPERIMENT_LOG.md`, 2026-12-09].
7. **CPU only, no training,** for every method above.

## 5. What to improve (in order)

1. **Finish 6c.** Run it on all 12 dev crops and on the ×2 synthetic scale, then freeze it and run it once on
   **test set 2**, which has not been seen yet. The 22 FN on crop04 come from the face rule; that is the first item
   to fix on dev.
2. **Resolution sweep.** Downsample to r = 8, 6, 5, 4, 3 voxels and compare Cellpose-SAM, SF and 6c (gap 1). SF
   already falls to 0.662 at 0.5× on crop04, and Cellpose-SAM stays ≥ 0.98. The open question is where each method
   breaks.
3. **Data with internal structure.** Iron ore, the ANU / Biomedisa synthetic packs [11, 12] and the synthetic pack generator of [19].
   On these, intensity is not a proxy for "inside a grain".
4. **Add ReplaySAM [11] and ParticleSeg3D [8] as baselines,** with the same evaluator and the same three tables. Also
   run ReplaySAM with SF markers as prompts.
5. **Contacts on full volumes** against the authors' ContactPoint files. On crops these files are a strict subset
   of GT 6-adjacency (recall 1.000, precision 0.62–0.67).
6. **Noise robustness of SF.** The mechanism is known (ToS marker collapse, 396 → 5 markers) but not yet fixed.
7. **Topological guarantees** for the distance-hierarchy partition (well-composedness, one component per grain,
   contact-surface consistency), with the coauthors.
8. **Grain tracking from scan 00 to scan 01.** This is the measurement the segmentation is for (§1).

## 6. Thesis statement for the journal version

Per-particle measurement from granular micro-CT is limited less by detection, which learned models such as
Cellpose-SAM now nearly saturate, than by how the separation between touching grains is decided: the marker or
prompt step. That step is shared by watershed and foundation-model pipelines, and in both it rests on voxel
constants and has no notion of contact. We show that intensity hierarchies cannot supply this separation (87 % of
contacts have no grey-level neck). We also show that the remaining failures of a published hierarchical method came
from a diagnosable artefact and from voxel constants. Replacing them with a single GT-free scale raises held-out
F1@0.50 from 0.54 to 0.91 on six specimens, on CPU and without training. Finally, we formulate segmentation as the
selection of nodes in a **distance hierarchy**. A single structure then yields the instances, their contact surfaces
and a per-grain confidence, with an oracle ceiling of 1.000 and 0.958 GT-free on a first crop. These outputs can be
used directly or as prompts for foundation models.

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
13. D. Mair, G. Witz, A. Do Prado, P. Garefalakis, A. Wild, F. Ville, B. Schuster, M. Horn, J. Österle, S. C. Fabbri, C. Litty, S. Achleitner, S. Leistner, C. Hiller, F. Schlunegger, "ImageGrains 2.0: Improved precision and generalization for grain segmentation," *Earth Surface Dynamics*, vol. 14, no. 4, pp. 527–551, 2026, doi:10.5194/esurf-14-527-2026 (preprint egusphere-2025-6346).
14. N. Wang, Z. Xia, Y. Li, S. Zhang, S. Tang, Z. Fan, X. Fang, H. Tao, G. Ke, Y. Hong, "EM3M: An electron micrograph dataset for microstructural segmentation and generation," arXiv:2508.16239, 2025 (accepted at ECCV 2026).
15. N. Ravi et al., "SAM 2: Segment anything in images and videos," arXiv:2408.00714, 2024.
16. F. V. Dias, Z. K. G. Patrocínio Jr., N. Passat, Y. Kenmochi, S. J. F. Guimarães, "BA-TOS: Boundary-Aware Tree-of-Shapes Markers for 3D Grain Instance Segmentation in Micro-CT," SIBGRAPI 2026 (accepted).
17. C. Ballester, V. Caselles, P. Monasse, "The tree of shapes of an image," *ESAIM: COCV*, vol. 9, pp. 1–18, 2003.
18. B. Perret, G. Chierchia, J. Cousty, S. J. F. Guimarães, Y. Kenmochi, L. Najman, "Higra: Hierarchical graph analysis," *SoftwareX*, vol. 10, 100335, 2019.
19. B. Wang, A. M. Kingston, P. D. Lösel, W. Creemers, "Synthetic particle pack generation for augmentation and testing in geological tomographic segmentation," *Tomography of Materials and Structures*, vol. 9, 100072, 2025.
