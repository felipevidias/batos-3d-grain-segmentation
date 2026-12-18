"""Face-merge metric: an extra column next to evaluate_v2, not a change to it (Phase 6c fix F3, 2026-12-17).

evaluate_v2 removes excluded reference grains (face-touching or < 1000 voxels) from the IoU domain, so an instance that
swallows a valid grain together with a face-cut neighbour still matches the valid grain. This module counts those merges.
evaluate_v2.py itself is SHA-256-pinned by the frozen v3 config (configs/batos_paper_v3_scalefree.yaml) and is not edited;
`evaluate_with_face_merges` returns evaluate_v2's row unchanged plus the face-merge columns.

Definition: for each predicted instance, count the GT grains (all of them: valid, face-cut and < 1000 voxels) that it
overlaps by >= 50 % of the grain's in-crop volume. An instance with >= 2 such grains is a face-merge. Columns:
  face_merge_instances           instances with >= 2 GT grains each covered >= 50 %
  face_merge_instances_excluded  ... of which at least one of those grains is excluded by evaluate_v2
  face_merge_gt_grains           GT grains covered >= 50 % by a face-merge instance
  face_merge_gt_valid            ... of which valid
  face_merge_gt_volume_fraction  in-crop voxels of those grains / in-crop voxels of all GT grains
Each GT grain is covered >= 50 % by at most one instance, so no grain is counted twice.
"""
from __future__ import annotations

from typing import Any

import numpy as np

from batos_v2.evaluate_v2 import evaluate, reference_protocol


def face_merges(pred: np.ndarray, gt: np.ndarray, min_gt_voxels: int = 1000, exclude_face_touching: bool = True) -> dict:
    pred = np.asarray(pred).astype(np.int64, copy=False)
    gt = np.asarray(gt).astype(np.int64, copy=False)
    if pred.shape != gt.shape:
        raise ValueError(f"shape mismatch {pred.shape} vs {gt.shape}")
    if (pred < 0).any() or (gt < 0).any():
        raise ValueError("negative labels")
    excluded = set(int(x) for x in reference_protocol(gt, min_gt_voxels, exclude_face_touching)["excluded_ids"])
    ng = np.bincount(gt.ravel())
    k = (pred > 0) & (gt > 0)
    base = int(ng.size)
    u, n = np.unique(pred[k] * base + gt[k], return_counts=True)
    p, g = u // base, u % base
    big = n >= 0.5 * ng[g]
    p, g = p[big], g[big]
    ids, cnt = np.unique(p, return_counts=True)
    merged = set(ids[cnt >= 2].tolist())
    sel = np.isin(p, list(merged))
    mg, mp = g[sel], p[sel]
    exc = np.array([int(x) in excluded for x in mg], dtype=bool)
    total = float(ng[1:].sum())
    return {"face_merge_instances": len(merged),
            "face_merge_instances_excluded": int(len(set(mp[exc].tolist()))),
            "face_merge_gt_grains": int(len(mg)),
            "face_merge_gt_valid": int((~exc).sum()),
            "face_merge_gt_volume_fraction": float(ng[mg].sum() / total) if total else 0.0}


def evaluate_with_face_merges(pred: np.ndarray, gt: np.ndarray, markers: np.ndarray | None = None,
                              **kw) -> tuple[dict[str, Any], Any, Any]:
    """evaluate_v2.evaluate(...) unchanged, its metrics row extended with the face-merge columns."""
    row, table, morph = evaluate(pred, gt, markers, **kw)
    fm = face_merges(pred, gt, kw.get("min_gt_voxels", 1000), kw.get("exclude_face_touching", True))
    clash = set(fm) & set(row)
    if clash:
        raise RuntimeError(f"column clash with evaluate_v2: {clash}")
    return row | fm, table, morph
