"""Trusted G3 import of exactly 21 full measurement MAT members. References stay zipped."""
from hashlib import md5, sha256
from io import BytesIO
import json
import os
from pathlib import Path, PurePosixPath
from zipfile import ZipFile

import numpy as np
from scipy.io import loadmat

from g2.common import put, put_bytes, sha


ARCHIVE = Path("data/raw/holdout/htc2022_test_data.zip")
TARGET = Path("data/processed/holdout")
MANIFEST = Path("runs/G3-001/ingest.json")
OFFICIAL_MD5 = "d3ec3cac33ee3872329a466b19ae8146"
OFFICIAL_BYTES = 109762897
DISCS = tuple(f"{level:02d}{letter}" for level in range(1, 8) for letter in "abc")


def verified_archive(path):
    if path.stat().st_size != OFFICIAL_BYTES:
        raise ValueError("official v1.4.0 ZIP size mismatch")
    observed_md5, fingerprint = md5(), sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1 << 20), b""):
            observed_md5.update(chunk)
            fingerprint.update(chunk)
    if observed_md5.hexdigest() != OFFICIAL_MD5:
        raise ValueError("official v1.4.0 ZIP digest mismatch")
    return fingerprint.hexdigest()


def members(archive):
    expected = {
        f"htc2022_{disc}_{suffix}.mat": (disc, role)
        for disc in DISCS
        for suffix, role in [("full","measurement_member"), ("recon_fbp_seg","reference_member")]
    }
    result = {disc:{} for disc in DISCS}
    for item in archive.infolist():
        path = PurePosixPath(item.filename)
        if (item.is_dir() or path.name not in expected or "__MACOSX" in path.parts):
            continue
        disc, role = expected[path.name]
        if role in result[disc]:
            raise ValueError(f"duplicate archive member for {disc}: {role}")
        result[disc][role] = item.filename
    for disc, pair in result.items():
        if set(pair) != {"measurement_member","reference_member"}:
            raise ValueError(f"missing official members for {disc}: {sorted(pair)}")
    return result


def import_measurement(raw, disc):
    full = loadmat(BytesIO(raw),variable_names=["CtDataFull"],simplify_cells=True)["CtDataFull"]
    p = full["parameters"]
    angles = np.asarray(p["angles"],dtype=float)
    sino = np.asarray(full["sinogram"],dtype="<f8",order="C")
    if (full["type"].lower() != "2d" or p["distanceUnit"] != "mm"
            or p["projectName"].lower() != f"htc2022_{disc}_"
            or sino.shape != (721,560) or p["numDetectorsPost"] != 560
            or p["numberImages"] != len(angles) or not np.isfinite(sino).all()
            or not np.array_equal(angles,np.arange(0.,360.5,.5))):
        raise ValueError(f"unexpected held-out dimensions, orientation, or angle grid: {disc}")
    geo = [p[k] for k in ("distanceSourceOrigin","distanceSourceDetector","pixelSizePost","effectivePixelSizePost")]
    baseline = json.loads(Path("data/processed/teaching/solid_disc.json").read_text())
    expected = [baseline[k] for k in ("distanceSourceOrigin","distanceSourceDetector","pixelSizePost","effectivePixelSizePost")]
    if not np.allclose(geo,expected,rtol=1e-6,atol=1e-8):
        raise ValueError(f"geometry differs from audited teaching geometry: {disc}: {geo}")
    mag = p["distanceSourceDetector"]/p["distanceSourceOrigin"]
    if not np.allclose([mag,mag*p["effectivePixelSizePost"]],[p["geometricMagnification"],p["pixelSizePost"]]):
        raise ValueError(f"inconsistent detector pitch or magnification: {disc}")
    rows = sino.tobytes(order="C")
    meta = {k:(v.tolist() if isinstance(v,np.ndarray) else v) for k,v in p.items()}
    meta.update(disc=disc,mat_struct="CtDataFull",type=full["type"],
                mat_header=raw[:116].rstrip(b" \0").decode("latin1"),shape=list(sino.shape),
                dtype="<f8",layout="angle,detector",angle_unit="degree (HelTomo deg2rad; MAT has no angle-unit field)",
                sha256_mat=sha256(raw).hexdigest(),sha256_rows=sha256(rows).hexdigest())
    put_bytes(TARGET/f"{disc}.f64",rows)
    meta_path=TARGET/f"{disc}.json"
    put(meta_path,meta)
    return dict(sha256_mat=meta["sha256_mat"],sha256_rows=meta["sha256_rows"],
                sha256_metadata=sha(meta_path),shape=list(sino.shape),source_mm=geo[:2],pitch_mm=geo[2:])


def main():
    os.umask(0o077)
    archive_sha256=verified_archive(ARCHIVE)
    with ZipFile(ARCHIVE) as archive:
        discs=members(archive)
        for disc,entry in discs.items():
            # Resolve names via central directory only; this path decompresses only full sinograms.
            raw=archive.read(entry["measurement_member"])
            entry.update(import_measurement(raw,disc))
            print(f"imported full measurement for {disc}",flush=True)
    put(MANIFEST,dict(version="v1.4.0",doi="10.5281/zenodo.8041800",
        source="https://zenodo.org/records/8041800/files/htc2022_test_data.zip?download=1",
        license="CC BY 4.0",archive_path=ARCHIVE.as_posix(),archive_md5=OFFICIAL_MD5,
        archive_sha256=archive_sha256,archive_bytes=ARCHIVE.stat().st_size,
        measurement_members_decoded=len(discs),reference_members_decoded=0,
        image_members_decoded=0,discs=discs))
    print("all 21 holdout measurements verified; published ingest manifest")


if __name__=="__main__":
    main()
