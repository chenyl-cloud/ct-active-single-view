"""Trusted import of five measured MAT structs. The selector never runs this module."""
import argparse
import hashlib
import json
import os
from io import BytesIO
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np
from scipy.io import loadmat

from .acquire import DISCS, MEASUREMENTS


def put(path, data):
    if path.exists():
        if path.read_bytes() != data:
            raise ValueError(f"conflicting existing file: {path}")
        return
    with NamedTemporaryFile(dir=path.parent, delete=False) as temp:
        temp.write(data)
    os.replace(temp.name, path)


def ingest(target):
    os.umask(0o077)
    target.mkdir(parents=True, exist_ok=True)
    for disc in DISCS:
        source = Path("data/raw/teaching") / f"htc2022_{disc}_full.mat"
        raw = source.read_bytes()
        if hashlib.md5(raw).hexdigest() != MEASUREMENTS[disc]:
            raise ValueError(f"unverified input: {source}")
        scan = loadmat(BytesIO(raw), variable_names=["CtDataFull"], simplify_cells=True)["CtDataFull"]
        p = scan["parameters"]
        angles = np.asarray(p["angles"], dtype=float)
        array = np.asarray(scan["sinogram"], dtype="<f8", order="C")
        if (scan["type"].lower() != "2d" or p["distanceUnit"] != "mm"
                or p["projectName"] != f"htc2022_{disc}_"
                or array.shape != (len(angles), p["numDetectorsPost"])
                or len(angles) != p["numberImages"] or not np.isfinite(array).all()
                or not np.array_equal(angles, np.arange(0., 360.5, .5))):
            raise ValueError(f"unexpected teaching measurement layout: {source}")
        mag = p["distanceSourceDetector"] / p["distanceSourceOrigin"]
        if not np.allclose([mag, mag * p["effectivePixelSizePost"]],
                           [p["geometricMagnification"], p["pixelSizePost"]]):
            raise ValueError("inconsistent magnification / detector pitch")
        content = array.tobytes(order="C")
        meta = {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in p.items()}
        meta.update(disc=disc, mat_struct="CtDataFull", type=scan["type"],
                    mat_header=raw[:116].rstrip(b" \0").decode("latin1"),
                    shape=list(array.shape), dtype="<f8", layout="angle,detector",
                    angle_unit="degree (HelTomo deg2rad; MAT has no angle-unit field)",
                    sha256_mat=hashlib.sha256(raw).hexdigest(),
                    sha256_rows=hashlib.sha256(content).hexdigest())
        put(target / f"{disc}.f64", content)
        put(target / f"{disc}.json", (json.dumps(meta, indent=2) + "\n").encode())
        print(json.dumps(meta), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--target", type=Path, default=Path("data/processed/teaching"))
    ingest(parser.parse_args().target)
