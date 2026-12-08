"""Shared teaching design and immutable, atomically published phase files."""
import hashlib
import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile

import numpy as np

SOURCE = Path(__file__).resolve().parent
CFG = json.loads((SOURCE / "design.json").read_text())
ROOT = Path(os.environ.get("CT_G2_RUN", "runs/G2-001"))
DATA = Path("data/processed/teaching")


def arcs():
    for disc in CFG["discs"]:
        for start in CFG["starts_deg"]:
            yield disc, start, ROOT / f"{disc}-{start:03d}"


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            h.update(block)
    return h.hexdigest()


def json_default(x):
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, np.generic):
        return x.item()
    raise TypeError(type(x).__name__)


def put_bytes(path, content):
    path.parent.mkdir(exist_ok=True, parents=True)
    if path.exists():
        if path.read_bytes() != content:
            raise FileExistsError(f"sealed file differs: {path}")
        return
    with NamedTemporaryFile(dir=path.parent, delete=False) as f:
        f.write(content)
        f.flush()
        os.fsync(f.fileno())
    os.replace(f.name, path)


def put(path, obj):
    put_bytes(path, (json.dumps(obj, default=json_default, ensure_ascii=False,
                                indent=2, allow_nan=False) + "\n").encode())


def read(path):
    return json.loads(path.read_text())


def archive(path, **arrays):
    if path.exists():
        raise FileExistsError(path)
    with NamedTemporaryFile(dir=path.parent, delete=False) as f:
        np.savez_compressed(f, **arrays)
        f.flush()
        os.fsync(f.fileno())
    os.replace(f.name, path)


def seal(name, paths):
    manifest = {str(p.relative_to(ROOT)): sha(p) for p in sorted(paths)}
    put(ROOT / name, manifest)
    return manifest


def verify(name):
    manifest = read(ROOT / name)
    for rel, digest in manifest.items():
        if sha(ROOT / rel) != digest:
            raise ValueError(f"changed input: {rel}")
    return manifest
