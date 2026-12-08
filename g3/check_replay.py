"""Independently check ordered holdout kernel reads, durable transactions and saved residuals.

This audit never opens the acquisition archive, the holdout row stores, or reference images.
"""
import argparse
from collections import Counter
import gzip
import hashlib
import json
from pathlib import Path
import re
import sqlite3

import numpy as np

from g2.audit import check_residuals
from g2.common import CFG, put, read, sha
from g2.score import write_table

RUN = Path("runs/G3-001")
DISCS = [f"{level:02d}{specimen}" for level in range(1,8) for specimen in "abc"]


def conditions():
    for disc in DISCS:
        for start in CFG["starts_deg"]:
            yield disc,start,RUN/f"{disc}-{start:03d}"


def trace_records(stage):
    path=RUN/"logs"/f"{stage}.strace"
    open_file=open
    if not path.exists():
        path=path.with_suffix(".strace.gz")
        open_file=gzip.open
    partial={}
    with open_file(path,"rt",errors="replace") as stream:
        for number,line in enumerate(stream,1):
            fields=line.rstrip().split(maxsplit=1)
            if len(fields)!=2:
                continue
            pid,body=fields
            if body.endswith("<unfinished ...>"):
                partial[pid]=body.split("<unfinished ...>")[0]
                continue
            if body.startswith("<... ") and " resumed>" in body:
                body=partial.pop(pid,"")+body.split(" resumed>",1)[1]
            yield number,body


def kernel_sequence(stage):
    last_journal={}
    forbidden=("htc2022_test_data.zip","full_recon","/raw/holdout/","/raw/scoring/","/raw/teaching/")
    for number,body in trace_records(stage):
        if body.startswith("openat(") and any(name in body for name in forbidden):
            raise ValueError(f"{stage} touched restricted input at line {number}")
        if body.startswith("openat(") and "replay.sqlite-journal" in body and "O_CREAT" in body:
            condition=re.search(r"/(\d{2}[abc]-\d{3})/replay\.sqlite-journal",body)
            if condition:
                last_journal[condition[1]]=number
        if not body.startswith("pread64(") or "/data/processed/holdout/" not in body:
            continue
        m=re.match(r"pread64\(\d+<[^>]+/data/processed/holdout/(\d{2}[abc])\.f64>,",body)
        tail=re.search(r", (\d+), (\d+)\) += (\d+)$",body)
        if not m or not tail or (tail[1],tail[3])!=("4480","4480") or int(tail[2])%4480:
            raise ValueError(f"unexpected holdout read at {stage}:{number}")
        yield m[1],int(tail[2])//4480,number,last_journal


def compare_kernel(stage,expected):
    rows=iter(kernel_sequence(stage))
    count,journal_before_extra=0,0
    last_initial=0
    for disc,condition,index,extra in expected:
        actual=next(rows,None)
        if actual is None or actual[:2]!=(disc,index):
            raise ValueError(f"{stage}, read {count+1}, expected {disc}/{index}, got {actual}")
        _,_,line,journal=actual
        if extra:
            if not last_initial<journal.get(condition,0)<line:
                raise ValueError(f"{condition}: missing preceding journal activity")
            journal_before_extra+=1
        else:
            last_initial=line
        count+=1
    if next(rows,None) is not None:
        raise ValueError(f"unexpected further reads in {stage}")
    return dict(ordered_measured_preads=count,extra_with_prior_journal=journal_before_extra)


def audit(destination):
    expected_replay,expected_initial=[],[]
    summary=Counter()
    exposures=[]
    wall_clock=[]
    for disc,start,directory in conditions():
        info=read(directory/"input.json")
        model=read(directory/"model.json")
        choices=read(directory/"choices.json")
        if len(choices)!=45 or {(r["strategy"],r["offset"]) for r in choices}!={
                (s,o) for s in CFG["strategies"] for o in CFG["offsets"]}:
            raise ValueError("incomplete scheduled condition")
        aliases=set(info["initial"])
        angles=info["angles"]
        if [angles[i]%360 for i in info["initial"]]!=list(np.arange(start,start+60.1,.5)):
            raise ValueError("changed initial geometry")
        if len(info["eligible"])!=14 or aliases.intersection(info["eligible"]):
            raise ValueError("wrong holdout angle budget")
        with np.load(directory/"initial.npz") as f:
            block=f["sinogram"]
            if block.shape!=(121,560) or hashlib.sha256(block.tobytes()).hexdigest()!=info["sha256_initial"]:
                raise ValueError("sealed initial measurements mismatch")
        expected_initial.extend((disc,directory.name,i,False) for i in info["initial"])
        raw={(r["case"],r["candidate"]):r for r in read(directory/"raw-scores.json")}
        if len(raw)!=len(choices)*len(model["regions"]):
            raise ValueError("missing candidate residuals")
        with np.load(directory/"nominal-predictions.npz") as f:
            segments=f["segments"]
        db_uri="file:"+str(directory/"replay.sqlite")+"?mode=ro&immutable=1"
        with sqlite3.connect(db_uri,uri=True) as db:
            if db.execute("select count(*) from cases").fetchone()[0]!=45:
                raise ValueError("unexpected case count in ledger")
            for ch in choices:
                case,index=ch["case"],ch["index"]
                rec=read(directory/"replays"/(case+".json"))
                cfg,initial,chosen=db.execute("select config,initial_read,selected from cases where id=?",(case,)).fetchone()
                config=json.loads(cfg)
                events=db.execute("select seq,event,utc,details from events where case_id=? order by seq",(case,)).fetchall()
                kinds=[r[1] for r in events]
                needed=["initial_read"] if index is None else ["initial_read","choice_committed","extra_read"]
                if (kinds!=needed or not initial or chosen!=index or config["disc"]!=disc or config["strategy"]!=ch["strategy"]
                        or config["initial_start"]!=start or rec["index"]!=index or rec["landlock_abi"]<4):
                    raise ValueError(f"choice or event sequence mismatch: {case}")
                prior=json.loads(events[0][3])
                if prior["indices"]!=info["initial"] or prior["sha256"]!=info["sha256_initial"]:
                    raise ValueError("different old measurements in replay")
                expected_replay.extend((disc,directory.name,i,False) for i in prior["indices"])
                row_path=directory/"replays"/(case+".f64")
                row=None
                grid_index=None
                if index is None:
                    if row_path.exists() or ch["strategy"]!="zero" and model["regions"]:
                        raise ValueError("zero-exposure status inconsistent with case")
                else:
                    if index not in info["eligible"] or angles[index]!=ch["deg"]:
                        raise ValueError("measured angle does not match frozen selection")
                    commit=json.loads(events[1][3])
                    extra=json.loads(events[2][3])
                    if (commit["index"]!=index or extra["index"]!=index or extra["read_no"]!=1 or extra["rows"]!=1
                            or row_path.stat().st_size!=4480 or extra["sha256"]!=sha(row_path) or rec["sha256"]!=extra["sha256"]):
                        raise ValueError("measurement and committed choice differ")
                    expected_replay.append((disc,directory.name,index,True))
                    row=np.fromfile(row_path,dtype="<f8")
                    grid_index=info["eligible"].index(index)
                seqs=[e[0] for e in events]
                utc=[e[2] for e in events]
                if utc!=sorted(utc):
                    wall_clock.append(dict(case=case,sequence=seqs,utc=utc))
                summary["finite_residuals"]+=check_residuals(model,segments,raw,ch,row,grid_index)
                summary.update(kinds)
                summary["candidate_decisions"]+=len(model["regions"])
                exposures.append(dict(disc=disc,start=start,case=case,strategy=ch["strategy"],offset=ch["offset"],
                                      index=index,angle=ch["deg"],extra_rows=int(index is not None),
                                      ledger_seq=seqs,utc=utc,raw_sha256=rec["sha256"]))
    kernel={s:compare_kernel(s,records) for s,records in [("capture",expected_initial),("replay",expected_replay)]}
    if list(kernel_sequence("selection")):
        raise ValueError("selection accessed measured row stores")
    write_table(destination/"exposures.tsv",exposures)
    put(destination/"replay-audit.json",dict(cases=len(exposures),events=dict(summary),kernel=kernel,
        zero_exposure=len(exposures)-summary["extra_read"],ledger_clock_reversals=wall_clock,
        choice_sha256=sha(RUN/"choice-seal.json"),measurement_sha256=sha(RUN/"measurement-seal.json")))


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--output",type=Path,default=RUN)
    audit(parser.parse_args().output)
