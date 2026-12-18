"""Phase 6b input: regenerate the specimen-only flattened selector (fixflat image) exactly as BA-TOS-SF (v3) builds it.

The 2026-11-23 cleanup deleted the flattened images of the v3 runs, so they are rebuilt here with the same frozen
calls as batos_v3.pipeline stages 0-2 (GT never read):
  r_granulo from the v3 run's 00_scale/scale.json (re-estimated with batos_v3.scale if absent),
  openrec radius = max(8, round(1.5 r_granulo)) (openrec_lowmem above 15, bit-identical),
  flatten = batos_v2.flatten_fixed --variant A --lambda-xy s, s = r_granulo / R_REF.
Output: <out>/<crop_id>/{selector.tif (uint8), openrec_flat.tif, prep.json}.
"""

from __future__ import annotations

import argparse
import json
import shutil
import subprocess
import sys
from pathlib import Path

from batos_v3 import constants
from batos_v3.pipeline import SCRIPT, LOWMEM_ABOVE, one

PY = sys.executable


def prep(crop_id: str, gray: Path, scale_json: Path, out: Path) -> dict:
    d = out / crop_id
    if (d / "prep.json").exists():
        return json.loads((d / "prep.json").read_text(encoding="utf-8"))
    d.mkdir(parents=True, exist_ok=True)
    if not scale_json.exists():
        scale_json = d / "scale.json"
        subprocess.run([PY, "-I", "-m", "batos_v3.scale", str(gray), "--out-json", str(scale_json),
                        "--specimen-tif", str(d / "specimen.tif")], check=True)
    sc = json.loads(scale_json.read_text(encoding="utf-8"))
    r = float(sc["r_granulo"])
    s = r / constants.R_REF
    radius = int(max(8, round(1.5 * r)))
    tmp = d / "_tmp"
    impl = "openrec_lowmem" if radius > LOWMEM_ABOVE else "openrec"
    subprocess.run([PY, "-I", str(SCRIPT[impl]), str(gray), "--out-dir", str(tmp / "openrec"), "--prefix", crop_id,
                    "--radius", str(radius)], check=True, stdout=subprocess.DEVNULL)
    flat = one(tmp / "openrec", "*_flatten_openrec_r*_8u.tif")
    subprocess.run([PY, "-I", "-m", "batos_v2.flatten_fixed", str(flat), "--out-dir", str(tmp / "flatten"),
                    "--prefix", flat.stem, "--lambda-xy", str(s), "--variant", "A"], check=True,
                   stdout=subprocess.DEVNULL)
    sel = one(tmp / "flatten", f"{flat.stem}_flatten_lambda*_8u.tif")
    info = json.loads((tmp / "flatten" / "flatten_fixed_info.json").read_text(encoding="utf-8"))
    shutil.move(str(sel), d / "selector.tif")
    shutil.move(str(flat), d / "openrec_flat.tif")
    shutil.rmtree(tmp)
    rec = {"crop_id": crop_id, "gray": str(gray), "scale_json": str(scale_json), "r_granulo": r, "s": s,
           "openrec_radius": radius, "openrec_impl": impl, "lambda_xy": s, "bg_ref": info["bg_ref"],
           "selector": str(d / "selector.tif"), "openrec_flat": str(d / "openrec_flat.tif")}
    (d / "prep.json").write_text(json.dumps(rec, indent=1), encoding="utf-8")
    return rec


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--crop-id", required=True)
    ap.add_argument("--gray", type=Path, required=True)
    ap.add_argument("--scale-json", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    print(json.dumps(prep(a.crop_id, a.gray, a.scale_json, a.out)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
