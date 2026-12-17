#!/usr/bin/env python3
r"""Phase 6c driver: batos_v4.edt_shapes on the 12 dev crops and the 36 synthetic scale crops (no test crop is read).

Inputs per crop: the openrec-flattened image and r_granulo rebuilt by batos_v4.prep in Phase 6b
(C:\BA_TOS_DATA\runs\tos_shapes\prep\<crop>), the raw grey crop (for the v3 specimen mask) and the frozen SF ToS-MIN
markers (attribute only). One process per crop. Then: scripts/evaluate_edt_shapes.py.
Batos env: python -I scripts\run_edt_shapes.py --workers 2
Keeps the 2026-12-03 face rule (reject); the campaign of 2026-12-17 uses scripts\run_phase6c.py (flag).
Literal (unpruned) shape space: --shape-space all --out C:\BA_TOS_DATA\runs\edt_shapes\v4edt_all
"""

from __future__ import annotations

import argparse
import datetime as dt
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
from evaluate_tos_shapes import crops, sf_dir  # noqa: E402

PY = sys.executable
PREP = Path(r"C:\BA_TOS_DATA\runs\tos_shapes\prep")
OUT = Path(r"C:\BA_TOS_DATA\runs\edt_shapes\v4edt")


def log(msg: str) -> None:
    print(f"[{dt.datetime.now():%H:%M:%S}] {msg}", flush=True)


def one(c: dict, out: Path = OUT, shape_space: str = "pruned") -> str:
    cid = c["crop_id"]
    if (out / cid / "run.json").exists():
        return "ok"
    try:
        r = json.loads((PREP / cid / "prep.json").read_text(encoding="utf-8"))["r_granulo"]
        subprocess.run([PY, "-I", "-m", "batos_v4.edt_shapes", "--crop-id", cid, "--openrec",
                        str(PREP / cid / "openrec_flat.tif"), "--gray", c["gray"], "--r-granulo", str(r),
                        "--sf-markers", str(sf_dir(c) / "e11/watershed/normalized_markers/tos_e11_min.tif"),
                        "--out", str(out), "--shape-space", shape_space, "--face-rule", "reject"], check=True, cwd=str(REPO / "src"), stdout=subprocess.DEVNULL)
        log(f"{cid} done (r_granulo {r:g})")
        return "ok"
    except (subprocess.CalledProcessError, FileNotFoundError) as e:
        log(f"{cid} FAILED: {e}")
        return "failed"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--sets", nargs="+", default=["dev", "synth"])
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--shape-space", choices=["pruned", "all"], default="pruned")
    ap.add_argument("--out", type=Path, default=OUT)
    a = ap.parse_args(argv)
    cs = crops(a.sets)
    log(f"{len(cs)} crops")
    with ThreadPoolExecutor(a.workers) as ex:
        res = list(ex.map(lambda c: one(c, a.out, a.shape_space), cs))
    log(f"finished: {res.count('ok')} ok, {res.count('failed')} failed")
    return 0 if "failed" not in res else 1


if __name__ == "__main__":
    raise SystemExit(main())
