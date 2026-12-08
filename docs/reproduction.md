# Reproducing the experiments

Use a fresh checkout on Linux or WSL 2. The reference environment was Ubuntu 22.04 with Python 3.10. The restricted replay requires a kernel with Landlock ABI 4 or later. The full run also requires Bash, GNU coreutils, and `strace`. Execute the commands from the repository root.

## Verify a checkout

```bash
set -euo pipefail
sha256sum --strict --check --quiet SHA256SUMS
python3.10 -m venv .venv
.venv/bin/python -m pip install -r g1/requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
.venv/bin/python -m unittest discover -s tests -v
```

These checks require the packaged tables and source only. The root manifest covers the distribution. The historical manifests under `results/` cover the original full run archives. [Verification levels](validation.md#verification-levels)

## Teaching data and geometry

Download `htc2022_teaching_data.zip` from the [versioned dataset record](https://doi.org/10.5281/zenodo.8041800) into `data/downloads/`. Create the directory with `mkdir -p data/downloads` before saving the archive. The raw teaching inventory contains the 11 verified members. Complete the geometry check before adding the competition archive, or use a separate checkout for the holdout experiment.

```bash
printf '%s  %s\n' 185a0ad518e4c6cd9c4153f6060ef327 data/downloads/htc2022_teaching_data.zip | md5sum -c
.venv/bin/python -B - <<'PY'
from hashlib import md5
from pathlib import Path, PurePosixPath
from zipfile import ZipFile

from g1.acquire import approved_files
from g2.common import put_bytes

with ZipFile("data/downloads/htc2022_teaching_data.zip") as archive:
    members = {}
    for entry in archive.infolist():
        member = PurePosixPath(entry.filename)
        if not entry.is_dir() and "__MACOSX" not in member.parts:
            members.setdefault(member.name, []).append(entry)

    verified = []
    for role, name, expected in approved_files():
        entry, = members[name]
        payload = archive.read(entry)
        if md5(payload).hexdigest() != expected:
            raise ValueError(f"Invalid checksum for {name}")
        verified.append((Path("data/raw") / role / name, payload))

for destination, payload in verified:
    put_bytes(destination, payload)
PY
.venv/bin/python -B -m g1.acquire --offline
.venv/bin/python -B -m g1.ingest
bash g1/run_checks.sh runs/G1-reproduction data/processed/g1-reproduction
```

To use the pinned teaching mirror, run `.venv/bin/python -B -m g1.acquire` in place of extracting the teaching archive. The same per-member MD5 checks apply. [Input integrity](data.md) · [Geometry benchmarks](../results/G1-001/README.md)

## Teaching experiment

The following commands score the teaching replays using leave-one-disc-out calibration. The held-out workflow uses the distributed all-teaching parameter record. Run either experiment in a new checkout or with a fresh run directory.

```bash
r=runs/G2-001
mkdir -p "$r/logs"
cp g2/design.json "$r/design-initial.json"
.venv/bin/python -B -m g2.capture
.venv/bin/python -B -m g2.select
.venv/bin/python -B - <<'PY'
from g1.replay import stamp
from g2.common import ROOT, put

put(ROOT / "pre-exposure-checkpoint.json", {"utc": stamp(), "extra_exposures": 0})
PY
strace -f -qq -y -s 160 -e trace=openat,pread64 -o "$r/logs/replay.strace" \
  .venv/bin/python -B -m g2.reveal
.venv/bin/python -B -m g2.audit
.venv/bin/python -B -m g2.score
.venv/bin/python -B -m g2.statistics
```

[Teaching-set comparison](../results/G2-001/REPRODUCE.md) · [Scoring specification](../g2/scoring-rules.md)

## Held-out experiment

Save the verified `htc2022_test_data.zip` in `data/raw/holdout/`. Keep it as a ZIP so the scorer can select the full-angle reference members. The score lock for a new run is distributed in `config/`.

```bash
r=runs/G3-001
mkdir -p "$r/logs" runs/G2-001 data/raw/holdout
cp config/frozen-method.json runs/G2-001/method-freeze-draft.json
cp config/scoring-source-lock.json "$r/"
printf '%s  %s\n' d3ec3cac33ee3872329a466b19ae8146 data/raw/holdout/htc2022_test_data.zip | md5sum -c
.venv/bin/python -B -m g3.ingest

strace -f -qq -yy -s 0 -e trace=openat,pread64 -o "$r/logs/capture.strace" \
  .venv/bin/python -B -m g3.replay capture
strace -f -qq -yy -s 0 -e trace=openat,pread64 -o "$r/logs/selection.strace" \
  .venv/bin/python -B -m g3.replay select
strace -f -qq -yy -s 0 -e trace=openat,pread64 -o "$r/logs/replay.strace" \
  .venv/bin/python -B -m g3.replay replay
.venv/bin/python -B -m g3.check_replay
.venv/bin/python -B -m g3.score prepare
.venv/bin/python -B -m g3.score score
.venv/bin/python -B -m g3.closeout
.venv/bin/python -B -m g3.report
```

Use ledger sequence numbers and the kernel trace to verify ordering. Compare the regenerated scores, counts, and bootstrap intervals with the packaged reference tables. Timing, resource usage, trace locations, and timestamps are run-specific. For optional figure regeneration, install NumPy, Pillow, ReportLab, and pypdfium2 in the renderer's Python environment. After a teaching run, generate its figure inputs with `.venv/bin/python -B -m g2.validate_models`. The held-out closeout creates the holdout figure inputs. Invoke the stage's `render_case.py` with `python -I -B` and pass a local Chinese TrueType font with `--font`. [Held-out comparison](../results/G3-001/REPRODUCE.md) · [Table schema](results-format.md)
