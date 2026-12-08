"""Reopen each independent case using its sealed choice, then compare the received row."""
import hashlib
from pathlib import Path
import sqlite3
import tempfile
from time import perf_counter

import numpy as np

from g1.replay import Case, launch_selector, stamp
from .common import CFG, DATA, ROOT, arcs, put, put_bytes, read, seal, sha, verify
from .hypotheses import distance_to_segment

WORKER = '''
def run(client):
    import hashlib
    meta, data = client.initial()
    if hashlib.sha256(data.tobytes()).hexdigest() != EXPECTED:
        raise ValueError("different initial measurements")
    if INDEX is None:
        return None
    if INDEX not in meta["eligible"]:
        raise ValueError("index outside acquired reachable set")
    _, row = client.reveal(INDEX)
    return row.tobytes().hex()
'''


def record_row(out, case, info, ch, prog, ledger, choice_hash):
    logdir=out/"replays"
    logdir.mkdir(exist_ok=True)
    path=logdir/(case.case_id+".json")
    raw=logdir/(case.case_id+".f64")
    if path.exists():
        record=read(path)
        if record["choice_sha256"]!=choice_hash or (record["sha256"] and sha(raw)!=record["sha256"]):
            raise ValueError(f"recovery fingerprint: {case.case_id}")
        return record, np.fromfile(raw,dtype="<f8") if raw.exists() else None
    checked=stamp()
    start=perf_counter()
    program="EXPECTED = "+repr(info["sha256_initial"])+"\nINDEX = "+repr(ch["index"])+"\n"+WORKER
    prog.write_text(program)
    # Recover a durable row if interrupted after it was saved but before the JSON commit.
    if ledger.exists():
        with sqlite3.connect(ledger) as db:
            prior=db.execute("SELECT selected FROM cases WHERE id=?",(case.case_id,)).fetchone()
        if prior and prior[0] is not None:
            if not raw.exists():
                raise RuntimeError(f"spent exposure without durable returned row: {case.case_id}")
    if not raw.exists():
        result=launch_selector(prog,DATA,ledger,case)
        if result["landlock_abi"]<4:
            raise ValueError("unexpected isolation ABI")
        if ch["index"] is not None:
            buf=bytes.fromhex(result["result"])
            if len(buf)!=info["geometry"]["numDetectorsPost"]*8:
                raise ValueError("invalid returned row size")
            put_bytes(raw,buf)
        elif result["result"] is not None:
            raise ValueError("unexpected additional projection")
        abi=result["landlock_abi"]
    else:
        abi=None
    digest=sha(raw) if raw.exists() else None
    with sqlite3.connect(ledger) as db:
        events=db.execute("SELECT event,details,utc FROM events WHERE case_id=? ORDER BY seq",
                          (case.case_id,)).fetchall()
    kinds=[x[0] for x in events]
    wanted=["initial_read"] + (["choice_committed","extra_read"] if ch["index"] is not None else [])
    if kinds!=wanted:
        raise ValueError(f"unexpected event history: {case.case_id} {kinds}")
    if digest:
        import json
        event=json.loads(events[-1][1])
        if event["index"]!=ch["index"] or event["sha256"]!=digest or event["rows"]!=1:
            raise ValueError("actual row differs from prior choice")
    record=dict(case=case.case_id,choice_sha256=choice_hash,verified_before_worker_utc=checked,
                broker_events=list(zip(kinds,[q[2] for q in events])),index=ch["index"],
                sha256=digest,seconds=perf_counter()-start,landlock_abi=abi)
    put(path,record)
    return record,np.fromfile(raw,dtype="<f8") if digest else None


def main():
    verify("choice-seal.json")
    seal_hash=sha(ROOT/"choice-seal.json")
    marker=ROOT/"replay-start.json"
    if not marker.exists():
        put(marker,dict(choice_seal_sha256=seal_hash,utc=stamp()))
    if read(marker)["choice_seal_sha256"]!=seal_hash:
        raise ValueError("sealed selection changed")
    outputs=[marker,ROOT/"choice-seal.json"]
    with tempfile.TemporaryDirectory(dir=ROOT) as tmp:
        for disc,start,out in arcs():
            info=read(out/"input.json")
            model=read(out/"model.json")
            choices=read(out/"choices.json")
            seg=np.load(out/"nominal-predictions.npz")["segments"]
            ledger=out/"replay.sqlite"
            result=out/"raw-scores.json"
            if not result.exists():
                rows=[]
                for ch in choices:
                    case=Case(ch["case"],disc,str(ch["top"] or "none"),ch["strategy"],
                              start,CFG["initial_span"],*CFG["reach_deg"])
                    rec,measured=record_row(out,case,info,ch,Path(tmp)/"worker.py",ledger,sha(out/"choices.json"))
                    for c in model["regions"]:
                        rho=[None,None]
                        if ch["strategy"]=="zero":
                            rho=[r/model["sigma"] for r in c["old_rms"]]
                        else:
                            j=info["eligible"].index(ch["index"])
                            for h in (0,1):
                                segment=seg[c["id"]-1,h,:,j]
                                if np.isfinite(segment).all():
                                    rho[h]=float(distance_to_segment(measured,segment)/model["sigma"])
                        diff=float(rho[1]-rho[0]) if None not in rho else None
                        rows.append(dict(case=ch["case"],candidate=c["id"],fit=c["fit"],rho_plus=rho[0],
                                         rho_minus=rho[1],difference=diff))
                put(result,rows)
                print(f"{out.name} finished {len(choices)} cases, {len(rows)} candidate scores",flush=True)
            outputs.extend([result,ledger,*sorted((out/"replays").iterdir())])
    seal("measurement-seal.json",outputs)


if __name__=="__main__":
    main()
