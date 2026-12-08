"""Reconcile sealed choices, ordered broker events, kernel read offsets, and saved residuals."""
import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import re
import sqlite3

import numpy as np

from .common import CFG, ROOT, SOURCE, arcs, put, read, sha, verify
from .score import write_table


def trace_lines(name):
    """Join strace lines from interrupted syscalls before checking their arguments."""
    path = ROOT/"logs"/(name+".strace")
    opener = open
    if not path.exists():
        path = path.with_suffix(".strace.gz")
        opener = gzip.open
    unfinished = {}
    with opener(path,"rt",errors="replace") as f:
        for line in f:
            fields = line.strip().split(maxsplit=1)
            if len(fields)!=2:
                continue
            pid,body=fields
            if body.endswith("<unfinished ...>"):
                unfinished[pid]=body.split("<unfinished ...>")[0]
            elif body.startswith("<... ") and " resumed>" in body:
                yield unfinished.pop(pid,"")+body.split(" resumed>",1)[1]
            else:
                yield body


def kernel_reads(name, expected_paths):
    data_paths=set()
    reads=[]
    project_prefix=str(Path.cwd())+"/"
    for line in trace_lines(name):
        if line.startswith("openat("):
            match=re.search(r', "([^"]+)", ',line)
            if match:
                path=match[1].removeprefix(project_prefix)
                if path.startswith("data/") or "htc2022_" in Path(path).name:
                    data_paths.add(path)
        elif line.startswith("pread64(") and "/data/processed/teaching/" in line:
            disc=re.match(r"pread64\(\d+<[^>]+/data/processed/teaching/([a-z_]+)\.f64>,",line)
            numbers=re.search(r", (\d+), (\d+)\) += (\d+)$",line)
            if not disc or not numbers:
                raise ValueError("incomplete trace of measured projection read")
            size, offset, result=map(int,numbers.groups())
            if size!=4480 or result!=4480 or offset%4480:
                raise ValueError("unexpected measured pread extent")
            reads.append((disc[1],offset//4480))
    if data_paths!=set(expected_paths):
        raise ValueError(f"{name} reached unexpected project datasets: {data_paths ^ set(expected_paths)}")
    return reads,sorted(data_paths)


def independent_rho(row, bounds, sigma):
    if not np.isfinite(bounds).all():
        return None
    a,b=bounds
    v=b-a
    length=float(v@v)
    t=float(np.clip((row-a)@v/length,0,1)) if length>1e-20 else 0.
    return float(np.linalg.norm(row-a-t*v)/(np.sqrt(len(row))*sigma))


def check_residuals(model, segments, raw, ch, row, local_angle):
    count=0
    for c in model["regions"]:
        r=raw[ch["case"],c["id"]]
        if ch["strategy"]=="zero":
            expected=np.array(c["old_rms"])/model["sigma"]
        else:
            expected=[independent_rho(row,segments[c["id"]-1,h,:,local_angle],model["sigma"])
                      for h in (0,1)]
        for field,value in zip(("rho_plus","rho_minus"),expected):
            observed=r[field]
            if (observed is None)!=(value is None):
                raise ValueError("residual feasibility mismatch")
            if value is not None and not np.isclose(observed,value,rtol=1e-12,atol=2e-12):
                raise ValueError("residual recomputation mismatch")
            count+=int(value is not None)
        difference=None if None in expected else expected[1]-expected[0]
        if (difference is None)!=(r["difference"] is None) or (
                difference is not None and not np.isclose(difference,r["difference"],rtol=1e-12,atol=4e-12)):
            raise ValueError("decision score mismatch")
    return count


def main(output):
    for name in ["initial-seal.json","choice-seal.json","measurement-seal.json"]:
        verify(name)
    marker=read(ROOT/"replay-start.json")
    if marker["choice_seal_sha256"]!=sha(ROOT/"choice-seal.json"):
        raise ValueError("wrong choice seal at replay start")
    history=read(ROOT/"pre-exposure-checkpoint.json")
    if not history["utc"]<=marker["utc"] or history["extra_exposures"]!=0:
        raise ValueError("missing pre-exposure checkpoint")
    counters=Counter()
    exposures=[]
    expected_reads=[]
    last_extra=None
    abis=set()
    wall_clock_reversals=[]
    for disc,start,out in arcs():
        info=read(out/"input.json")
        choices=read(out/"choices.json")
        model=read(out/"model.json")
        raw={(r["case"],r["candidate"]):r for r in read(out/"raw-scores.json")}
        with np.load(out/"nominal-predictions.npz") as archive:
            segments=archive["segments"]
        choice_digest=sha(out/"choices.json")
        url="file:"+str(out/"replay.sqlite")+"?mode=ro&immutable=1"
        with sqlite3.connect(url,uri=True) as db:
            ncases,=db.execute("SELECT COUNT(*) FROM cases").fetchone()
            if ncases!=len(choices):
                raise ValueError("unexpected broker case count")
            for ch in choices:
                case=ch["case"]
                rec=read(out/"replays"/(case+".json"))
                events=db.execute("SELECT event,utc,details,seq FROM events WHERE case_id=? ORDER BY seq",(case,)).fetchall()
                cfg,initial,idx=db.execute("SELECT config,initial_read,selected FROM cases WHERE id=?",(case,)).fetchone()
                cfg=json.loads(cfg)
                if (idx!=ch["index"] or initial!=1 or cfg["disc"]!=disc or cfg["strategy"]!=ch["strategy"]
                        or cfg["candidate"]!=str(ch["top"] or "none") or cfg["initial_start"]!=start
                        or cfg["initial_span"]!=CFG["initial_span"] or cfg["reach_min"]!=CFG["reach_deg"][0]
                        or cfg["reach_max"]!=CFG["reach_deg"][1] or rec["choice_sha256"]!=choice_digest
                        or rec["case"]!=case or rec["index"]!=idx):
                    raise ValueError(f"sealed case disagrees with broker binding: {case}")
                kinds=[r[0] for r in events]
                wanted=["initial_read"]+(["choice_committed","extra_read"] if idx is not None else [])
                times=[r[1] for r in events]
                seqs=[r[3] for r in events]
                if (kinds!=wanted or seqs!=sorted(set(seqs)) or
                        marker["utc"]>min(*times,rec["verified_before_worker_utc"])
                        or rec["broker_events"]!=[list(pair) for pair in zip(kinds,times)]):
                    raise ValueError(f"event chronology mismatch: {case}")
                # UTC is adjustable. Keep any reversal visible; the transaction sequence
                # and the ordered kernel offsets establish which measurement followed selection.
                observations=[rec["verified_before_worker_utc"], *times]
                if observations!=sorted(observations):
                    wall_clock_reversals.append(dict(case=case,utc=observations,ledger_seq=seqs))
                old=json.loads(events[0][2])
                if old!={"indices":info["initial"],"rows":len(info["initial"]),"sha256":info["sha256_initial"]}:
                    raise ValueError("initial measurement mismatch")
                expected_reads.extend((disc,k) for k in old["indices"])
                row_path=out/"replays"/(case+".f64")
                row=None
                angle_position=None
                if idx is not None:
                    if idx not in info["eligible"] or idx in info["initial"] or info["angles"][idx]!=ch["deg"]:
                        raise ValueError("unreachable or already measured angle")
                    actual=json.loads(events[-1][2])
                    commit=json.loads(events[-2][2])
                    if (actual["sha256"]!=sha(row_path) or rec["sha256"]!=actual["sha256"] or
                            actual["index"]!=idx or commit["index"]!=idx or actual["rows"]!=1 or
                            actual["read_no"]!=1 or commit["read_no"]!=1):
                        raise ValueError("chosen and read row disagree")
                    expected_reads.append((disc,idx))
                    row=np.fromfile(row_path,dtype="<f8")
                    if row.shape!=(info["geometry"]["numDetectorsPost"],) or not np.isfinite(row).all():
                        raise ValueError("malformed saved row")
                    angle_position=info["eligible"].index(idx)
                    last_extra=times[-1]
                elif row_path.exists() or rec["sha256"] is not None:
                    raise ValueError("unexpected measured row in zero-exposure case")
                if rec["landlock_abi"] is None or rec["landlock_abi"]<4:
                    raise ValueError("worker isolation ABI missing")
                abis.add(rec["landlock_abi"])
                counters["residuals"]+=check_residuals(model,segments,raw,ch,row,angle_position)
                counters["candidate_rows"]+=len(model["regions"])
                counters.update(kinds)
                reason=None if idx is not None else ("no_candidate" if ch["top"] is None else "zero_baseline")
                exposures.append(dict(disc=disc,start=start,offset=ch["offset"],strategy=ch["strategy"],
                    case=case,choice_sha256=choice_digest,initial_utc=times[0],commit_utc=times[1] if idx is not None else None,
                    extra_utc=times[-1] if idx is not None else None,selected_index=idx,selected_deg=ch["deg"],
                    ledger_seq=seqs,extra_rows=int(idx is not None),skip=reason,raw_sha256=rec["sha256"]))
    allowed=[f"data/processed/teaching/{d}.{s}" for d in CFG["discs"] for s in ("json","f64")]
    actual_reads,paths=kernel_reads("replay",allowed)
    if actual_reads!=expected_reads:
        raise ValueError(f"kernel offsets disagree with broker sequence: {len(actual_reads)} vs {len(expected_reads)}")
    write_table(output/"exposures.tsv",exposures)
    put(output/"replay-audit.json",dict(choice_seal=sha(ROOT/"choice-seal.json"),
        measurement_seal=sha(ROOT/"measurement-seal.json"),replay_start=marker["utc"],last_extra_utc=last_extra,
        cases=len(exposures),zero_exposure=len(exposures)-counters["extra_read"],events=dict(counters),
        kernel_measurement_reads=len(actual_reads),initial_kernel_rows=len(actual_reads)-counters["extra_read"],
        row_bytes=4480,full_kernel_sequence_matches=True,teaching_inputs_opened=paths,
        wall_clock_reversals=wall_clock_reversals,worker_landlock_abis=sorted(abis)))
    print(f"{len(exposures)} cases; {counters['extra_read']} extra rows; "
          f"{len(actual_reads)} kernel offsets; {counters['residuals']} finite residuals verified")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--output",type=Path,default=ROOT)
    main(parser.parse_args().output)
