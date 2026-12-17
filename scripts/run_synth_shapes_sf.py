#!/usr/bin/env python3
r"""Phase 6c E2: frozen BA-TOS-SF (batos_v3.pipeline, preset v3) on the synthetic shape packs, as scripts/run_test_v3.py runs it
(frozen-hash check, EMPTY = recorded empty result, other stage failure = FAILED.json, no retry, intermediates pruned).
Several packs in parallel within --ram-gb (measured peak 2.3 GB per 128^3 pack, openrec stage). Finished packs are skipped, partial ones redone.
Batos env: python -I scripts\run_synth_shapes_sf.py --workers 6
"""

from __future__ import annotations

import argparse
import json
import shutil
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))
sys.path.insert(0, str(REPO / "scripts"))
from run_phase6c import crops, log  # noqa: E402
from run_test_v3 import KEEP, check_freeze  # noqa: E402

PEAK_GB = 2.3


def one(c: dict) -> str:
    from batos_v3.pipeline import StageError, run_crop
    out = Path(c["sf"])
    if any((out / n).exists() for n in ("DONE", "EMPTY", "FAILED.json")):
        return "kept"
    if out.exists():
        shutil.rmtree(out)
    t = time.time()
    status = "ok"
    try:
        rec = run_crop(c["crop_id"], Path(c["gray"]), out, "v3")
        log(f"{c['crop_id']} SF {time.time() - t:.0f}s r {rec.get('r_granulo')} gate {(rec.get('gate') or {}).get('gate_triggered')} "
            f"markers {rec.get('tos_markers')} {'EMPTY' if rec.get('empty_result') else ''}")
    except StageError as e:
        out.mkdir(parents=True, exist_ok=True)
        (out / "FAILED.json").write_text(json.dumps({"error": str(e), "seconds": round(time.time() - t, 1)}), encoding="utf-8")
        log(f"{c['crop_id']} SF FAILED: {e}")
        status = "failed"
    for p in out.rglob("*.tif"):
        if not any(p.as_posix().endswith(k) for k in KEEP):
            p.unlink()
    return status


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--ram-gb", type=float, default=14.0)
    ap.add_argument("--only", nargs="*")
    a = ap.parse_args(argv)
    check_freeze()
    cs = [c for c in crops(["synth_shapes"]) if not a.only or c["crop_id"] in a.only]
    n = max(1, min(a.workers, int(a.ram_gb // PEAK_GB)))
    log(f"{len(cs)} packs, {n} workers")
    with ProcessPoolExecutor(n) as ex:
        res = list(ex.map(one, cs))
    log("finished: " + ", ".join(f"{res.count(k)} {k}" for k in ("ok", "kept", "failed")))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
