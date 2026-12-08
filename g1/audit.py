"""Summarize the actual syscalls, verified input inventory and isolated grid timings."""
import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import re
from statistics import median

from .acquire import DISCS, approved_files


def read_calls(trace):
    pending = {}
    with gzip.open(trace, "rt") as source:
        for line in source:
            pid, body = line.strip().split(maxsplit=1)
            if body.endswith(" <unfinished ...>"):
                pending[pid] = body.removesuffix(" <unfinished ...>")
            elif body.startswith("<... ") and " resumed>" in body:
                yield pending.pop(pid) + body.split(" resumed>", 1)[1]
            else:
                yield body
    if pending:
        raise ValueError(f"incomplete strace records in {trace}")


def audit(out, rows):
    raw = Path("data/raw").resolve()
    slots = dict(((role, name), digest) for role, name, digest in approved_files())
    expected = {raw / role / name for role, name in slots}
    members = list(raw.rglob("*"))
    if any(p.is_symlink() for p in members) or {p for p in members if p.is_file()} != expected:
        raise ValueError("unexpected file or symlink in G1 raw store")
    acquired = [json.loads(s) for s in (out / "verify.stdout").read_text().splitlines()]
    if ({Path(r["path"]).resolve() for r in acquired} != expected or len(acquired) != len(expected)
            or any(r["actual_md5"] != r["official_md5"] for r in acquired)):
        raise ValueError("inventory did not match file-level official checksums")
    mat_records = [json.loads(s) for s in (out / "ingest.stdout").read_text().splitlines()]
    if sorted(r["disc"] for r in mat_records) != sorted(DISCS):
        raise ValueError("missing or duplicate teaching disc")
    raw_rows = {rows.resolve() / f"{disc}{ext}" for disc in DISCS for ext in (".f64", ".json")}
    openings = {}
    preads = Counter()
    denied = Counter()
    for stage in ("verify", "ingest", "access", "geometry"):
        opened = set()
        for line in read_calls(out / f"{stage}.strace.gz"):
            if line.startswith("openat("):
                # Kernel-resolved path of a successfully opened fd.
                result = re.search(r" = \d+<([^>]+)>", line)
                if result:
                    path = Path(result[1])
                    if re.search(r"htc2022_(test_data|0?[1-7][abc])", path.name, re.I):
                        raise ValueError(f"forbidden competition payload: {path}")
                    if raw in path.parents and path.suffix:
                        if path not in expected or ("scoring" in path.parts and stage != "verify"):
                            raise ValueError(f"unexpected {stage} access: {path}")
                        opened.add(str(path.relative_to(raw)))
                    if path in raw_rows:
                        opened.add("row_store/" + path.name)
                elif stage == "access" and "EACCES" in line:
                    filename = re.search(r', "([^"]+)"', line)
                    if filename and filename[1].startswith("data/"):
                        denied[filename[1]] += 1
            if stage == "access" and line.startswith("pread64(") and "solid_disc.f64>" in line:
                call = re.search(r", (\d+), (\d+)\)\s*=\s*(\d+)", line)
                if not call or int(call[1]) != 4480 or int(call[3]) != 4480 or int(call[2]) % 4480:
                    raise ValueError(f"unexpected measured read: {line}")
                preads[int(call[2]) // 4480] += 1
        openings[stage] = sorted(opened)
    expected_reads = Counter({index: 3 for index in range(121)})
    expected_reads[360] = 1
    if preads != expected_reads:
        raise ValueError(f"kernel byte reads do not match one-row budget: {preads}")
    if len(denied) != 4 or any(value != 3 for value in denied.values()):
        raise ValueError(f"four private-path probes per worker expected: {denied}")
    geometry = json.loads((out / "geometry.json").read_text())
    if not all(geometry["checks"].values()):
        raise ValueError("geometry check missing or failed")
    grid = [json.loads(s) for s in (out / "grid.jsonl").read_text().splitlines()]
    grid_medians = []
    for n in (128, 256, 512):
        group = [g for g in grid if g["n"] == n]
        if len(group) != 3:
            raise ValueError(f"expected three isolated timings for {n}")
        g = {k: median(x[k] for x in group) for k in group[0]}
        g["maximum_observed_rss_mib"] = max(x["peak_process_rss_mib"] for x in group)
        grid_medians.append(g)
    print(json.dumps(dict(teaching_measurements=len(mat_records), acquisition_files=len(acquired),
                          successful_private_opens=openings, competition_payload_opens_in_traces=0,
                          denied_selector_direct_opens=dict(denied),
                          initial_row_reads=sum(preads[i] for i in range(121)),
                          extra_rows={"360": preads[360]}, extra_offset_bytes=360*4480,
                          extra_read_bytes=4480, grid_medians=grid_medians), indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    parser.add_argument("rows", type=Path)
    args = parser.parse_args()
    audit(args.out, args.rows)
