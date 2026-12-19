#!/usr/bin/env python3
"""F9 (technical report): grain contacts of the distance-tree method on the test crops.
  f09a  3-D contact graphs of the crops with the lowest, the median and the highest distance-tree contact recall
        (reference = 6-adjacent pairs of valid GT grains; recall per crop from results/nocore/four_methods/per_crop.csv,
        6c-v3 original). Nodes at GT grain centroids; edges: recovered, missed, false (a predicted contact between two
        matched instances whose GT grains do not touch).
  f09b  one slice of a test crop: distance-tree labels with the authors' contact points (Contacts/ContactPoint/<scan>.txt,
        Z Y X in full-volume voxels, the points within 1.5 voxels of the slice) and the GT contact pairs.
The per-pair classification here is for display; every reported contact number comes from the evaluation tables.
Outputs: paper/figs/report/f09a_contact_graphs.png, f09b_author_contacts.png, results/report/f09_numbers.json
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import pandas as pd  # noqa: E402

from common import (DT, GREY, INK, MUTED, NUM, REPO, all_crops, fill, gray, labels, match_iou, ndi, np, plt,  # noqa: E402
                    random_cmap, save, show_gray)
from shape_contacts_cellpose_v3 import adjacency, valid_labels  # noqa: E402

REC, MISS, FALSE = "#9dc8f7", "#ec4647", INK


def classify(c: dict) -> dict:
    gt = labels("gt", c)
    pr = labels("dt", c)
    valid = set(int(v) for v in valid_labels(gt))
    ref = {p for p in adjacency(gt) if p[0] in valid and p[1] in valid}
    m = match_iou(pr, gt, valid)
    p2g = {p: g for g, (p, iou) in m.items() if iou > 0.5}
    found, false = set(), set()
    for a, b in adjacency(pr):
        if a in p2g and b in p2g:
            q = tuple(sorted((p2g[a], p2g[b])))
            (found if q in ref else false).add(q)
    ids = sorted(valid)
    cms = ndi.center_of_mass(np.ones_like(gt), gt, ids)
    return {"ref": ref, "found": found & ref, "missed": ref - found, "false": false, "centre": dict(zip(ids, cms))}


def graphs(C) -> dict:
    pc = pd.read_csv(REPO / "results/nocore/four_methods/per_crop.csv")
    t = pc[(pc.method == "6c-v3") & (pc.condition == "original") & (pc.set == "test")].copy()
    t["rec"] = t.gt6_tp_rec / t.gt6_n_ref
    t = t.sort_values("rec").reset_index(drop=True)
    picks = [("lowest", t.iloc[0]), ("median", t.iloc[len(t) // 2]), ("highest", t.iloc[-1])]
    fig = plt.figure(figsize=(7.2, 2.9))
    out = {}
    for k, (name, r) in enumerate(picks):
        cl = classify(C[r.crop_id])
        ax = fig.add_subplot(1, 3, k + 1, projection="3d")
        P = cl["centre"]
        for key, col, lw, ls in (("found", REC, 0.5, "-"), ("false", FALSE, 1.2, "-"), ("missed", MISS, 1.4, "-")):
            for a, b in cl[key]:
                (za, ya, xa), (zb, yb, xb) = P[a], P[b]
                ax.plot([xa, xb], [ya, yb], [za, zb], color=col, lw=lw, ls=ls)
        xyz = np.array(list(P.values()))
        ax.scatter(xyz[:, 2], xyz[:, 1], xyz[:, 0], s=2, c=MUTED, depthshade=False)
        ax.set_xlim(0, 200), ax.set_ylim(0, 200), ax.set_zlim(0, 200)
        ax.set_box_aspect((1, 1, 1))
        ax.view_init(elev=22, azim=-58)
        ax.set_xticks([]), ax.set_yticks([]), ax.set_zticks([])
        for a in (ax.xaxis, ax.yaxis, ax.zaxis):
            a.pane.set_visible(False)
        ax.set_title(f"{name} recall: {r.crop_id}\nrecall {r.rec:.3f} ({int(r.gt6_tp_rec)} / {int(r.gt6_n_ref)}), "
                     f"precision {r.gt6_tp_prec / r.gt6_n_cand:.3f}", fontsize=6.5)
        out[name] = {"crop_id": r.crop_id, "recall_table": float(r.rec), "ref": len(cl["ref"]), "found": len(cl["found"]),
                     "missed": len(cl["missed"]), "false": len(cl["false"])}
    from matplotlib.lines import Line2D
    fig.legend(handles=[Line2D([], [], color=REC, lw=1.5, label="recovered"), Line2D([], [], color=MISS, lw=1.5, label="missed"),
                        Line2D([], [], color=FALSE, lw=1.5, label="false")], loc="lower center", ncol=3, frameon=False,
               fontsize=7)
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    save(fig, "f09a_contact_graphs")
    return out


def authors(C) -> dict:
    cid, z = "EFRGP01_00_test01", 100
    c = C[cid]
    pts = pd.read_csv(GREY / "EFR" / "Contacts" / "ContactPoint" / f"{c['scan']}.txt", sep=r"\s+", comment="#", header=None,
                      names=["a", "b", "z", "y", "x"])
    pts = pts.assign(z=pts.z - c["z"], y=pts.y - c["y"], x=pts.x - c["x"])
    inside = pts[(pts.z >= 0) & (pts.z < 200) & (pts.y >= 0) & (pts.y < 200) & (pts.x >= 0) & (pts.x < 200)]
    near = inside[(inside.z - z).abs() <= 1.5]
    gt, pr = labels("gt", c), labels("dt", c)
    g = gray(c)[z]
    # check: the authors' pair ids are GT labels touching each other near the point
    ok = 0
    for r in near.itertuples():
        zz, yy, xx = int(round(r.z)), int(round(r.y)), int(round(r.x))
        blk = gt[max(zz - 2, 0):zz + 3, max(yy - 2, 0):yy + 3, max(xx - 2, 0):xx + 3]
        ok += int(r.a in blk and r.b in blk)
    fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.6))
    show_gray(axs[0], g, 13000, 54000)
    axs[0].set_title(f"{cid}, z = {z}: raw grey with the authors' contact points\n(Contacts/ContactPoint, |dz| <= 1.5)", fontsize=7)
    fill(axs[1], pr[z], random_cmap(int(pr.max()), 5), 0.55, g, 13000, 54000)
    axs[1].set_title("distance-tree labels with the same points", fontsize=7)
    for ax in axs:
        ax.scatter(near.x, near.y, s=16, marker="x", c="#f2a600", linewidths=1.3)
    fig.tight_layout()
    save(fig, "f09b_author_contacts")
    return {"crop_id": cid, "z": z, "points_in_crop": int(len(inside)), "points_on_slice": int(len(near)),
            "points_with_both_gt_ids_within_2_voxels": ok}


if __name__ == "__main__":
    C = all_crops(["test"])
    res = {"graphs": graphs(C), "authors": authors(C)}
    NUM.mkdir(parents=True, exist_ok=True)
    (NUM / "f09_numbers.json").write_text(json.dumps(res, indent=1), encoding="utf-8")
    print(json.dumps(res, indent=1))
