#!/usr/bin/env python3
r"""E3 dark-core ablation, step 2: frozen BA-TOS-SF (v3) and 6c-v2 on the core-free crops (scripts/make_nocore_crops.py).

Methods unchanged: SF = batos_v3.pipeline.run_crop(..., "v3") after run_test_v3.check_freeze() (as scripts/run_synth_shapes_sf.py:
EMPTY / FAILED.json recorded, intermediate TIFFs pruned); 6c-v2 = batos_v4.prep with the scale.json that SF wrote for the same
core-free crop (as the original pipeline: 6c prep reads SF's GT-free r_granulo) and batos_v4.edt_shapes with the frozen 6c-v2
arguments, after checking the SHA-256 of configs/batos_6c_v2.yaml. GT is never read.
Outputs: C:\BA_TOS_DATA\runs\nocore\{sf,prep,6c\a0.1_b8_s0.93_m0.1vg}\<crop>; logs in runs\nocore\logs.
Resume-safe per stage (SF: DONE/EMPTY/FAILED.json, prep: prep.json, 6c: run.json; partial folders redone).
Memory: at most --workers crops at once and summed expected peak <= --ram-gb (measured peaks at 200^3: SF 3.65 GB, prep 3.7 GB,
6c-v2 5.7 GB).
Batos env: python -I scripts\run_nocore.py --set dev test --workers 3 --ram-gb 11
"""
from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "scripts"), str(REPO / "src")]
from run_phase6c import PY, RUNS, Budget, call, log  # noqa: E402

ROOT = RUNS / "nocore"
VARIANT = "a0.1_b8_s0.93_m0.1vg"
META = {"dev": REPO / "data/metadata/crops_nocore.json", "test": REPO / "data/metadata/crops_test_nocore.json"}
PEAK = {"sf": 3.7, "prep": 3.7, "6c": 5.7}
V2_ARGS = ["--selector", "height", "--alpha", "0.1", "--beta", "8", "--convexity", "0.93", "--min-instance", "0.1vg",
           "--face-rule", "flag", "--no-baselines"]


def crops(sets: list[str]) -> list[dict]:
    out = []
    for s in sets:
        for c in json.loads(META[s].read_text(encoding="utf-8"))["crops"]:
            out.append({"crop_id": c["crop_id"], "set": s, "gray": c["gray_crop_path"], "gt": c["gt_path"], "scan": c["scan"]})
    return out


# 2026-12-18 19:50: another session added opt-in flags (--mask/--face-fg, 6c-v3 candidate) to the working copy of
# src/batos_v4/edt_shapes.py. From then on 6c-v2 runs from a detached worktree of tag batos-6c-v2 (bytes = the frozen SHA-256);
# prep.py is unchanged in the main repo (frozen SHA-256 holds there) and still runs from it.
FROZEN_WT = Path(r"C:\BA_TOS_DATA\worktrees\batos-6c-v2")
CODE_ROOT = {"src/batos_v4/edt_shapes.py": FROZEN_WT, "src/batos_v4/prep.py": REPO}


def check_6c_v2() -> None:
    cfg = yaml.safe_load((REPO / "configs/batos_6c_v2.yaml").read_text(encoding="utf-8"))
    bad = [k for k, v in cfg["code"]["sha256"].items()
           if hashlib.sha256((CODE_ROOT[k] / k).read_bytes()).hexdigest() != v]
    if bad:
        raise SystemExit(f"6c-v2 code changed since the freeze: {bad}")


def call_frozen_6c(args: list, logf: Path) -> None:
    """python -I, frozen worktree src first on sys.path; fails if batos_v4.edt_shapes resolves anywhere else."""
    src = FROZEN_WT / "src"
    code = ("import sys, runpy, importlib.util as u; sys.path.insert(0, sys.argv.pop(1)); "
            "f = u.find_spec('batos_v4.edt_shapes').origin; print('edt_shapes from', f, flush=True); "
            f"assert f.lower().startswith({str(src).lower()!r}), f; "
            "sys.argv[0] = f; runpy.run_module('batos_v4.edt_shapes', run_name='__main__', alter_sys=True)")
    logf.parent.mkdir(parents=True, exist_ok=True)
    with open(logf, "w", encoding="utf-8") as f:
        subprocess.run([PY, "-I", "-c", code, str(src), *map(str, args)], check=True, cwd=str(REPO), stdout=f,
                       stderr=subprocess.STDOUT)


def sf_one(cid: str, gray: str) -> int:
    """SF on one crop, in its own process (run_synth_shapes_sf.one semantics)."""
    from run_synth_shapes_sf import one
    one({"crop_id": cid, "gray": gray, "sf": str(ROOT / "sf" / cid)})  # a stage failure is recorded as FAILED.json (scored empty)
    return 0


class GuardedBudget(Budget):
    """Budget plus a live check: a stage starts only when system available RAM >= its peak + reserve, so concurrency drops
    (3 -> 2 -> 1) instead of the run stopping when other processes take memory. Running stages are never interrupted."""

    def __init__(self, gb: float, reserve_gb: float):
        super().__init__(gb)
        self.reserve = reserve_gb

    def run(self, gb: float, fn):
        import psutil
        waited = False
        with self.cv:
            while not (self.free >= gb and psutil.virtual_memory().available / 2 ** 30 >= gb + self.reserve):
                if self.free >= gb and not waited:
                    log(f"memory guard: waiting ({psutil.virtual_memory().available / 2 ** 30:.1f} GB available, "
                        f"need {gb + self.reserve:.1f})")
                    waited = True
                self.cv.wait(timeout=20)
            self.free -= gb
        try:
            return fn()
        finally:
            with self.cv:
                self.free += gb
                self.cv.notify_all()


def chain(c: dict, bud: Budget) -> str:
    cid = c["crop_id"]
    logs = ROOT / "logs"
    sf = ROOT / "sf" / cid
    try:
        if not any((sf / n).exists() for n in ("DONE", "EMPTY", "FAILED.json")):
            t = time.time()
            def run_sf():
                with open(logs / f"{cid}_sf.log", "w", encoding="utf-8") as fh:
                    subprocess.run([PY, "-I", str(REPO / "scripts" / "run_nocore.py"), "sf-one", cid, c["gray"]], check=True,
                                   cwd=str(REPO), stdout=fh, stderr=subprocess.STDOUT)
            bud.run(PEAK["sf"], run_sf)
            log(f"{cid} SF {time.time() - t:.0f}s {[n for n in ('DONE', 'EMPTY', 'FAILED.json') if (sf / n).exists()]}")
        scale = sf / "00_scale" / "scale.json"
        if not scale.exists():
            raise FileNotFoundError(f"{scale} missing (SF scale stage failed)")
        prep = ROOT / "prep"
        if not (prep / cid / "prep.json").exists():
            if (prep / cid).exists():
                shutil.rmtree(prep / cid)
            bud.run(PEAK["prep"], lambda: call("batos_v4.prep", ["--crop-id", cid, "--gray", c["gray"], "--scale-json", scale,
                                                                 "--out", prep], logs / f"{cid}_prep.log"))
        r = json.loads((prep / cid / "prep.json").read_text(encoding="utf-8"))["r_granulo"]
        out = ROOT / "6c" / VARIANT
        if not (out / cid / "run.json").exists():
            if (out / cid).exists():
                shutil.rmtree(out / cid)
            args = ["--crop-id", cid, "--openrec", prep / cid / "openrec_flat.tif", "--gray", c["gray"], "--r-granulo", r,
                    "--sf-markers", sf / "e11/watershed/normalized_markers/tos_e11_min.tif", "--out", out] + V2_ARGS
            bud.run(PEAK["6c"], lambda: call_frozen_6c(args, logs / f"{cid}_6c.log"))
            rec = json.loads((out / cid / "run.json").read_text(encoding="utf-8"))
            log(f"{cid} 6c-v2 {rec['seconds_total']}s r {r:g} instances {rec['n_instances']} peak {rec['peak_memory_mb']} MB")
        return "ok"
    except (subprocess.CalledProcessError, FileNotFoundError) as e:
        log(f"{cid} FAILED: {e}")
        return "failed"


def main(argv=None) -> int:
    if argv is None and sys.argv[1:2] == ["sf-one"]:
        return sf_one(sys.argv[2], sys.argv[3])
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--set", nargs="+", default=["dev", "test"], dest="sets", choices=["dev", "test"])
    ap.add_argument("--only", nargs="*")
    ap.add_argument("--workers", type=int, default=3)
    ap.add_argument("--ram-gb", type=float, default=11.0)
    ap.add_argument("--reserve-gb", type=float, default=2.0, help="keep this much system RAM free when admitting a stage")
    a = ap.parse_args(argv)
    from run_test_v3 import check_freeze
    check_freeze()
    check_6c_v2()
    cs = [c for c in crops(a.sets) if not a.only or c["crop_id"] in a.only]
    (ROOT / "logs").mkdir(parents=True, exist_ok=True)
    log(f"{len(cs)} crops, {a.workers} workers, {a.ram_gb} GB, reserve {a.reserve_gb} GB")
    bud = GuardedBudget(a.ram_gb, a.reserve_gb)
    with ThreadPoolExecutor(a.workers) as ex:
        res = list(ex.map(lambda c: chain(c, bud), cs))
    log(f"finished: {res.count('ok')} ok, {res.count('failed')} failed")
    return 1 if "failed" in res else 0


if __name__ == "__main__":
    raise SystemExit(main())
