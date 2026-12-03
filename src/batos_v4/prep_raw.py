"""Phase 6b raw variant input: the specimen-only normalised raw crop (no openrec, no lambda flatten).

raw_spec = robust p1-p99 stretch of the raw grey crop with the percentiles computed on specimen voxels only
(batos_v3.scale.robust_u8(gray, gray[specimen]), the same stretch as v3 scale pass 2), uint8; voxels outside the
specimen are set to 0. Specimen = the v3 GT-free specimen mask (batos_v3.scale.estimate). GT is never read.
Output: <out>/<crop_id>/raw_spec.tif and raw_spec.json.
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import tifffile

from batos_v3.scale import estimate, robust_u8


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--crop-id", required=True)
    ap.add_argument("--gray", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    a = ap.parse_args(argv)
    d = a.out / a.crop_id
    d.mkdir(parents=True, exist_ok=True)
    gray = np.squeeze(tifffile.imread(a.gray))
    res, spec = estimate(gray)
    u8 = robust_u8(gray, gray[spec])
    u8[~spec] = 0
    tifffile.imwrite(d / "raw_spec.tif", u8, compression="zlib")
    p1, p99 = np.percentile(gray[spec].astype(np.float32), [1, 99])
    info = {"crop_id": a.crop_id, "gray": str(a.gray), "specimen_fraction": float(spec.mean()),
            "p1_specimen": float(p1), "p99_specimen": float(p99), "r_granulo": res["r_granulo"]}
    (d / "raw_spec.json").write_text(json.dumps(info, indent=1), encoding="utf-8")
    print(json.dumps(info))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
