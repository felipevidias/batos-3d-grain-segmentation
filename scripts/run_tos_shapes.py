#!/usr/bin/env python3
"""Phase 6b driver: ToS-shape instances on the 12 dev crops and the 36 synthetic scale crops (no test crop is read).

Per crop: batos_v4.prep (fixflat selector + openrec-flattened image, rebuilt with the frozen v3 calls and r_granulo
from the frozen v3 run), then batos_v4.tos_shapes on
  v4         : the fixflat selector (Phase 6b specification)
  v4_openrec : the openrec-flattened image (the input of the lambda step; deviation, added because the fixflat ToS
               has no shape matching any GT grain at IoU >= 0.5 on EFRGP01_00_crop04)
Each stage runs in its own process (memory isolation). Then: scripts/evaluate_tos_shapes.py --variant <v>.
Batos env: python -I scripts\\run_tos_shapes.py --workers 3
"""

from __future__ import annotations

import argparse
import datetime as dt
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
from evaluate_tos_shapes import RUNS, crops, sf_dir  # noqa: E402

PY = sys.executable
ENV_SRC = str(REPO / "src")
VARIANTS = {"v4": "selector.tif", "v4_openrec": "openrec_flat.tif"}


def log(msg: str) -> None:
    print(f"[{dt.datetime.now():%H:%M:%S}] {msg}", flush=True)


def one(c: dict) -> str:
    import json
    cid = c["crop_id"]
    prep_dir = RUNS / "prep"
    scale = sf_dir(c) / "00_scale" / "scale.json"
    try:
        subprocess.run([PY, "-I", "-m", "batos_v4.prep", "--crop-id", cid, "--gray", c["gray"], "--scale-json",
                        str(scale), "--out", str(prep_dir)], check=True, cwd=ENV_SRC, stdout=subprocess.DEVNULL)
        r = json.loads((prep_dir / cid / "prep.json").read_text(encoding="utf-8"))["r_granulo"]
        for v, img in VARIANTS.items():
            if (RUNS / v / cid / "run.json").exists():
                continue
            subprocess.run([PY, "-I", "-m", "batos_v4.tos_shapes", "--crop-id", cid, "--selector",
                            str(prep_dir / cid / img), "--r-granulo", str(r), "--out", str(RUNS / v)],
                           check=True, cwd=ENV_SRC, stdout=subprocess.DEVNULL)
        log(f"{cid} done (r_granulo {r:g})")
        return "ok"
    except subprocess.CalledProcessError as e:
        log(f"{cid} FAILED: {e}")
        return "failed"


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--sets", nargs="+", default=["dev", "synth"])
    ap.add_argument("--workers", type=int, default=3)
    a = ap.parse_args(argv)
    cs = crops(a.sets)
    log(f"{len(cs)} crops")
    with ThreadPoolExecutor(a.workers) as ex:
        res = list(ex.map(one, cs))
    log(f"finished: {res.count('ok')} ok, {res.count('failed')} failed")
    return 0 if "failed" not in res else 1


if __name__ == "__main__":
    raise SystemExit(main())
