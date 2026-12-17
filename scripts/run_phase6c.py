#!/usr/bin/env python3
r"""Phase 6c campaign driver: prep (batos_v4.prep) and 6c (batos_v4.edt_shapes, face rule = flag) on a set of crops.

Sets: dev (12), test (52 held-out, data/metadata/crops_test.json), synth_shapes (crops_synth_shapes manifest).
GT is never read. Resume-safe: a crop with prep.json / run.json is skipped, an unfinished output folder is deleted
and redone. Dev crops finished on 2026-12-03 (runs/edt_shapes/v4edt) are kept and not rerun: the face rule only
changes which instances are written, and the evaluator reads their labels_all.tif (same labels, before the rule).
Memory: at most --workers processes and at most --ram-gb of summed expected peak (measured peaks, 200^3 crop:
prep 3.7 GB, 6c without baselines 4.4 GB; other sizes: 1.8 GB fixed openrec cost + volume share for prep, volume
share for 6c; measured openrec peak of a 128^3 pack 2.2 GB).
Batos env: python -I scripts\run_phase6c.py --set dev test --workers 6 --ram-gb 14
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import shutil
import subprocess
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
PY = sys.executable
RUNS = Path(r"C:\BA_TOS_DATA\runs")
KEPT = RUNS / "edt_shapes" / "v4edt"
OUT = RUNS / "edt_shapes" / "v4edt_keepface"
SYNTH = Path(r"C:\BA_TOS_DATA\crops_synth_shapes\manifest.json")
PEAK_GB = {"prep": 3.7, "6c": 4.4}  # 200^3


def crops(sets) -> list[dict]:
    """crop_id, gray, gt, set, n_vox, prep (folder), sf (v3 run folder), out (6c folder root)."""
    out = []
    for s in sets:
        if s in ("dev", "test"):
            f = REPO / "data/metadata" / ("crops_sibgrapi.json" if s == "dev" else "crops_test.json")
            sf = RUNS / ("v3_scale_test/runs/v3/x1" if s == "dev" else "test_protocol/v3")
            prep = RUNS / ("tos_shapes/prep" if s == "dev" else "edt_shapes/prep_test")
            out += [{"crop_id": c["crop_id"], "gray": c["gray_crop_path"], "gt": c["gt_path"], "set": s,
                     "scan": c["scan"], "n_vox": 200 ** 3, "prep": prep, "sf": sf / c["crop_id"], "out": OUT}
                    for c in json.loads(f.read_text(encoding="utf-8"))["crops"]]
        elif s == "synth_shapes":
            root = RUNS / "synth_shapes"
            out += [dict(c, set=s, n_vox=128 ** 3, prep=root / "prep", sf=root / "sf" / c["crop_id"],
                         out=root / "6c", scan=c["condition"])
                    for c in json.loads(SYNTH.read_text(encoding="utf-8"))["crops"]]
        else:
            raise ValueError(s)
    return out


def result_dir(c: dict) -> Path | None:
    """Finished 6c output of a crop: the keep-face run, else the kept 2026-12-03 run (dev only)."""
    for d in (c["out"] / c["crop_id"], KEPT / c["crop_id"]):
        if (d / "run.json").exists() and (c["set"] != "synth_shapes" or d.parent != KEPT):
            return d
    return None


class Budget:
    """Admission by summed expected peak memory."""

    def __init__(self, gb: float):
        self.free, self.cv = gb, threading.Condition()

    def run(self, gb: float, fn):
        with self.cv:
            self.cv.wait_for(lambda: self.free >= gb)
            self.free -= gb
        try:
            return fn()
        finally:
            with self.cv:
                self.free += gb
                self.cv.notify_all()


def log(m: str) -> None:
    print(f"[{dt.datetime.now():%H:%M:%S}] {m}", flush=True)


def call(module: str, args: list, logf: Path) -> None:
    logf.parent.mkdir(parents=True, exist_ok=True)
    with open(logf, "w", encoding="utf-8") as f:
        subprocess.run([PY, "-I", "-m", module, *map(str, args)], check=True, cwd=str(REPO / "src"), stdout=f,
                       stderr=subprocess.STDOUT)


def one(c: dict, bud: Budget) -> str:
    cid, scale = c["crop_id"], max(c["n_vox"] / 200 ** 3, 0.09)
    logs = c["out"].parent / "logs"
    if result_dir(c) is not None:
        return "kept"
    try:
        p = c["prep"] / cid
        if not (p / "prep.json").exists():
            if p.exists():
                shutil.rmtree(p)
            t = time.time()
            bud.run(1.8 + (PEAK_GB["prep"] - 1.8) * scale, lambda: call("batos_v4.prep", [
                "--crop-id", cid, "--gray", c["gray"], "--scale-json", c["sf"] / "00_scale" / "scale.json",
                "--out", c["prep"]], logs / f"{cid}_prep.log"))
            log(f"{cid} prep {time.time() - t:.0f}s (incl. wait)")
        r = json.loads((p / "prep.json").read_text(encoding="utf-8"))["r_granulo"]
        d = c["out"] / cid
        if d.exists():
            shutil.rmtree(d)
        bud.run(PEAK_GB["6c"] * scale, lambda: call("batos_v4.edt_shapes", [
            "--crop-id", cid, "--openrec", p / "openrec_flat.tif", "--gray", c["gray"], "--r-granulo", r,
            "--sf-markers", c["sf"] / "e11/watershed/normalized_markers/tos_e11_min.tif", "--out", c["out"],
            "--no-baselines"], logs / f"{cid}_6c.log"))
        rec = json.loads((d / "run.json").read_text(encoding="utf-8"))
        log(f"{cid} 6c {rec['seconds_total']}s r {r:g} instances {rec['n_instances']} peak {rec['peak_memory_mb']} MB")
        return "ok"
    except (subprocess.CalledProcessError, FileNotFoundError) as e:
        log(f"{cid} FAILED: {e}")
        return "failed"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--set", nargs="+", default=["dev"], dest="sets")
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--ram-gb", type=float, default=14.0)
    a = ap.parse_args(argv)
    cs = [c for c in crops(a.sets) if not a.only or c["crop_id"] in a.only]
    log(f"{len(cs)} crops, {a.workers} workers, {a.ram_gb} GB")
    bud = Budget(a.ram_gb)
    with ThreadPoolExecutor(a.workers) as ex:
        res = list(ex.map(lambda c: one(c, bud), cs))
    log(f"finished: {res.count('ok')} run, {res.count('kept')} kept, {res.count('failed')} failed")
    return 1 if "failed" in res else 0


if __name__ == "__main__":
    raise SystemExit(main())
