"""Fetch or verify the explicitly named teaching files from the project root."""
import argparse
import hashlib
import json
import os
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import urlopen

DISCS = ("ta", "tb", "tc", "td", "solid_disc")
# Official member MD5 values from the individual-file release, Zenodo 6984868.
MEASUREMENTS = dict(zip(DISCS, (
    "38760f0591b7755f94b15ab425e83ce0", "f5afe814bbd436a167eb8757c5572d52",
    "50e1fff06259ce14f88eb8c6927759ec", "b986c79ccd4513fa3271346ecee2b37d",
    "95adda8bc3840046beb6ccc06b0872c7")))
SEGMENTATIONS = dict(zip(DISCS, (
    "46267ca3d14810ce2f2266e78011aaf1", "6b280d70915db68531414a81aa9892ee",
    "fe8f4b9741f0d645f7ed6146e96b1d07", "d2f90d7c92fa3c33fe0d5bc8e98bdd50",
    "40a44698ecf1ef4fb926911146dc1413")))
SOURCE = ("https://raw.githubusercontent.com/matthi99/limited-angle-challenge-uibk-alg1/"
          "8ed641ffee7251ba7074dd207e90b303ae280e02/Examples/")


def approved_files():
    for disc in DISCS:
        yield "teaching", f"htc2022_{disc}_full.mat", MEASUREMENTS[disc]
        yield "scoring", f"htc2022_{disc}_full_recon_fbp_seg.mat", SEGMENTATIONS[disc]
    # One unsegmented, known-orientation image for the geometry calibrator.
    yield "calibration", "htc2022_ta_full_recon_fbp.mat", "0a231d011edadd0f86231c6977528e5b"


def acquire(offline=False):
    os.umask(0o077)
    for role, name, expected in approved_files():
        directory = Path("data/raw") / role
        if not offline:
            directory.mkdir(parents=True, exist_ok=True)
        path = directory / name
        url = SOURCE + name
        if path.exists():
            data = path.read_bytes()
            action = "verify_cached"
        elif offline:
            raise FileNotFoundError(path)
        else:
            with urlopen(url, timeout=45) as response:
                data = response.read(2_500_001)
            if len(data) > 2_500_000:
                raise ValueError(f"unexpected size for {name}")
            action = "download"
        digest = hashlib.md5(data).hexdigest()
        if digest != expected:
            raise ValueError(f"{name}: MD5 {digest}, expected {expected}")
        if action == "download":
            with NamedTemporaryFile(dir=directory, delete=False) as temp:
                temp.write(data)
            os.replace(temp.name, path)
        print(json.dumps(dict(action=action, role=role, path=str(path), url=url, bytes=len(data),
                              official_md5=expected, actual_md5=digest,
                              sha256=hashlib.sha256(data).hexdigest())), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--offline", action="store_true")
    acquire(parser.parse_args().offline)
