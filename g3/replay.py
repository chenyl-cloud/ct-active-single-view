"""Transport the G2-frozen selection and residual algorithms to the 21 HTC holdouts."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict
import fcntl
import hashlib
import json
import multiprocessing as mp
import os
from pathlib import Path
import socket
import sqlite3
import tempfile
from time import perf_counter

import numpy as np

from g1.replay import Broker, Case, ReplayClient, restrict_selector, stamp
from g2.common import CFG, archive, put, put_bytes, read, sha
from g2.hypotheses import distance_to_segment
from g2.select import arc as frozen_select

ROOT = Path("runs/G3-001")
DATA = Path("data/processed/holdout")
DISCS = tuple(f"{i:02d}{letter}" for i in range(1, 8) for letter in "abc")
CHOICE_FILES = ("model.json", "candidates.npz", "nominal-predictions.npz", "choices.json")
INITIAL_FILES = ("initial.sqlite", "input.json", "initial.npz")
FROZEN = Path("runs/G2-001/method-freeze-draft.json")
FREEZE_SHA = "ffa17773dd07825247c77e465b7fd9bfcfe8fd5e8afe8d0c386f7f31a304d3fe"


def arcs():
    for disc in DISCS:
        for start in CFG["starts_deg"]:
            yield disc, start, ROOT / f"{disc}-{start:03d}"


def verified_inputs():
    if sha(FROZEN) != FREEZE_SHA:
        raise ValueError("Teaching-set calibration does not match the release digest")
    frozen = read(FROZEN)
    if CFG != frozen["design"]:
        raise ValueError("frozen design changed")
    for name, digest in {**frozen["selection_sources"], **frozen["g1_implementation"]}.items():
        if sha(Path(name)) != digest:
            raise ValueError(f"frozen implementation changed: {name}")
    ingest = read(ROOT / "ingest.json")
    if ingest["archive_md5"] != "d3ec3cac33ee3872329a466b19ae8146" or set(ingest["discs"]) != set(DISCS):
        raise ValueError("complete official 21-disc import required")
    result = {}
    for disc in DISCS:
        meta = read(DATA / f"{disc}.json")
        if meta["sha256_rows"] != ingest["discs"][disc]["sha256_rows"]:
            raise ValueError(f"processed measurement binding differs: {disc}")
        angles = np.asarray(meta["angles"])
        if (meta["numDetectorsPost"] != 560 or not np.array_equal(angles, np.arange(0, 360.5, .5))
                or (DATA / f"{disc}.f64").stat().st_size != 8 * 560 * len(angles)):
            raise ValueError(f"unexpected acquisition or geometry layout: {disc}")
        result[disc] = meta
    return result


def phase_seal(name, paths):
    put(ROOT / name, {p.relative_to(ROOT).as_posix():sha(p) for p in sorted(paths)})


def verify_seal(name):
    manifest = read(ROOT / name)
    for rel, digest in manifest.items():
        if sha(ROOT / rel) != digest:
            raise ValueError(f"sealed evidence changed: {rel}")
    return sha(ROOT / name)


class HoldoutBroker(Broker):
    """Use G1 transactions, measured preads and IPC framing; bind the case to the G3 roster."""
    def __init__(self, case, meta, ledger, locked_index=None, raw=None):
        if case.disc not in DISCS or case.initial_start not in CFG["starts_deg"]:
            raise ValueError("invalid holdout identity or start")
        self.case = case
        self.path = DATA / f"{case.disc}.f64"
        self.meta = meta
        self.bins = meta["numDetectorsPost"]
        self.geometry = {k:meta[k] for k in (
            "distanceUnit","angle_unit","distanceSourceOrigin","distanceSourceDetector",
            "pixelSizePost","effectivePixelSizePost","numDetectorsPost","layout")}
        angles = np.asarray(meta["angles"])
        self.initial = np.flatnonzero((angles>=case.initial_start) &
                                      (angles<=case.initial_start+case.initial_span)).tolist()
        reachable = (angles>=case.reach_min) & (angles<=case.reach_max)
        allowed = np.flatnonzero(reachable & (angles % CFG["new_grid_deg"]==0))
        self.eligible = [int(i) for i in allowed if i not in self.initial]
        if len(self.initial)!=121 or len(self.eligible)!=14:
            raise ValueError("missing angles in frozen grid")
        if locked_index is not None and locked_index not in self.eligible:
            raise ValueError("sealed choice does not select an eligible real view")
        self.locked_index = locked_index
        self.raw = raw
        self.db = sqlite3.connect(ledger, timeout=20)
        self.db.execute("PRAGMA synchronous=FULL")
        self.db.executescript("""
            CREATE TABLE IF NOT EXISTS cases(
                id TEXT PRIMARY KEY, config TEXT NOT NULL, initial_read INTEGER DEFAULT 0, selected INTEGER
            );
            CREATE TABLE IF NOT EXISTS events(
                seq INTEGER PRIMARY KEY, utc TEXT NOT NULL, case_id TEXT NOT NULL, event TEXT NOT NULL,
                details TEXT NOT NULL
            );
        """)
        config = json.dumps({**asdict(case), "input_sha256":meta["sha256_rows"]},sort_keys=True)
        with self.db:
            self.db.execute("INSERT OR IGNORE INTO cases(id,config) VALUES(?,?)",(case.case_id,config))
            stored, = self.db.execute("SELECT config FROM cases WHERE id=?", (case.case_id,)).fetchone()
            if stored != config:
                raise ValueError("case identity already used for a different configuration")

    def request(self, req):
        if req.get("op")=="reveal" and (self.locked_index is None or req.get("index")!=self.locked_index):
            with self.db:
                self.record("deny",reason="not_locked_choice")
            raise PermissionError("not_locked_choice")
        return super().request(req)

    def rows(self, indices):
        data=super().rows(indices)
        if self.raw is not None and len(indices)==1:
            # Preserve the exact pread before confirming successful exposure to the worker.
            put_bytes(self.raw,data)
        return data


def capture(datasets):
    for disc,start,out in arcs():
        out.mkdir(exist_ok=True)
        if (out/"initial.npz").exists() and (out/"input.json").exists():
            continue
        case=Case(out.name+"-initial",disc,"all","initial_only",start,CFG["initial_span"],*CFG["reach_deg"])
        broker=HoldoutBroker(case,datasets[disc],out/"initial.sqlite")
        try:
            head,buf=broker.request({"op":"initial"})
            put(out/"input.json",dict(disc=disc,start=start,initial=head["indices"],eligible=head["eligible"],
                angles=head["angles_deg"],geometry=head["geometry"],sha256_initial=hashlib.sha256(buf).hexdigest()))
            archive(out/"initial.npz",sinogram=np.frombuffer(buf,dtype="<f8").reshape(-1,head["bins"]))
        finally:
            broker.db.close()
    paths=[out/f for _,_,out in arcs() for f in INITIAL_FILES]
    phase_seal("initial-seal.json",[ROOT/"ingest.json",*paths])


def select_one(out):
    if (out/"choices.json").exists():
        if any(not (out/f).exists() for f in CHOICE_FILES):
            raise ValueError("incomplete published selection")
        return
    # Distinguish an interrupted unpublished computation from a successfully selected case.
    with tempfile.TemporaryDirectory(dir=out,prefix="select-work.") as prefix:
        stage=Path(prefix)
        for name in ["initial.npz","input.json"]:
            os.link(out/name,stage/name)
        frozen_select(stage)
        for name in CHOICE_FILES:
            os.replace(stage/name,out/name)


def choose(jobs):
    verify_seal("initial-seal.json")
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        list(pool.map(select_one,[out for _,_,out in arcs()]))
    paths=[out/name for _,_,out in arcs() for name in CHOICE_FILES]
    phase_seal("choice-seal.json",[ROOT/"initial-seal.json",*paths])


def restricted_case(channel, feedback, old_digest, index):
    """Fresh child of a clean forkserver, with only its case-bound data channel."""
    try:
        with channel, channel.makefile("rwb") as stream:
            abi=restrict_selector()
            client=ReplayClient(stream)
            meta, old=client.initial()
            if hashlib.sha256(old.tobytes()).hexdigest()!=old_digest:
                raise ValueError("initial input differs from sealed choice input")
            digest=None
            if index is not None:
                if index not in meta["eligible"]:
                    raise ValueError("chosen index outside eligible set")
                head,view=client.reveal(index)
                if head["indices"]!=[index] or view.shape!=(1,meta["bins"]):
                    raise ValueError("invalid single projection")
                digest=hashlib.sha256(view.tobytes()).hexdigest()
        feedback.send((abi,digest))
    finally:
        feedback.close()


def transact(ctx,broker,info,index):
    parent, child=socket.socketpair()
    receiver, sender=ctx.Pipe(duplex=False)
    proc=ctx.Process(target=restricted_case,args=(child,sender,info["sha256_initial"],index))
    with parent,child,receiver,sender:
        proc.start()
        child.close()
        sender.close()
        try:
            with parent.makefile("rwb") as stream:
                broker.serve(stream)
            proc.join()
            if proc.exitcode!=0:
                raise RuntimeError(f"restricted worker exit {proc.exitcode}")
            return receiver.recv()
        finally:
            if proc.is_alive():
                proc.terminate()
                proc.join()
            proc.close()


def replay_one(ctx,disc,start,out,meta,choice_hash,info,ch):
    case=Case(ch["case"],disc,str(ch["top"] or "none"),ch["strategy"],start,CFG["initial_span"],*CFG["reach_deg"])
    directory=out/"replays"
    directory.mkdir(exist_ok=True)
    index=ch["index"]
    detail=directory/(case.case_id+".json")
    raw=directory/(case.case_id+".f64")
    if detail.exists():
        rec=read(detail)
        if (rec["choice_sha256"]!=choice_hash or rec["index"]!=index or
                (rec["sha256"] is None)!= (not raw.exists()) or (raw.exists() and sha(raw)!=rec["sha256"])):
            raise ValueError("prior replay does not match choice or saved raw")
        return np.fromfile(raw,dtype="<f8") if raw.exists() else None
    began=perf_counter()
    checked=stamp()
    broker=HoldoutBroker(case,meta,out/"replay.sqlite",index,raw)
    try:
        def history():
            return broker.db.execute("SELECT event,utc,details FROM events WHERE case_id=? ORDER BY seq",
                                     (case.case_id,)).fetchall()
        events=history()
        wanted=["initial_read"] + (["choice_committed","extra_read"] if index is not None else [])
        if events:
            # Recovery only inspects evidence already saved. Never replay a spent case.
            if [e[0] for e in events]!=wanted or raw.exists()!=(index is not None):
                raise RuntimeError(f"partial transaction requires explicit review: {case.case_id}")
            abi=None
            returned_digest=sha(raw) if raw.exists() else None
            checked=None
        else:
            if raw.exists():
                raise ValueError("unexpected row without corresponding ledger")
            abi,returned_digest=transact(ctx,broker,info,index)
            if abi<4:
                raise ValueError("worker isolation unavailable")
        events=history()
        if [e[0] for e in events]!=wanted:
            raise ValueError("registered exposure history differs from frozen choice")
        if json.loads(events[0][2])["sha256"]!=info["sha256_initial"]:
            raise ValueError("replay initial digest mismatch")
        if index is not None:
            commit=json.loads(events[1][2])
            extra=json.loads(events[2][2])
            if (commit["index"]!=index or extra["index"]!=index or extra["rows"]!=1 or
                    extra["sha256"]!=returned_digest or returned_digest!=sha(raw)):
                raise ValueError("saved row conflicts with committed index or digest")
        elif raw.exists() or returned_digest is not None:
            raise ValueError("unexpected measurement in baseline")
        put(detail,dict(case=case.case_id,choice_sha256=choice_hash,verified_before_worker_utc=checked,
            broker_events=[[e[0],e[1]] for e in events],index=index,sha256=returned_digest,
            seconds=perf_counter()-began,landlock_abi=abi))
        return np.fromfile(raw,dtype="<f8") if index is not None else None
    finally:
        broker.db.close()


def residuals(ch,model,info,segments,view):
    """G2 normalized residuals against the original fixed target, regardless of cue shift."""
    for c in model["regions"]:
        if ch["strategy"]=="zero":
            rho=[v/model["sigma"] for v in c["old_rms"]]
        else:
            j=info["eligible"].index(ch["index"])
            rho=[]
            for h in (0,1):
                s=segments[c["id"]-1,h,:,j]
                rho.append(float(distance_to_segment(view,s)/model["sigma"]) if np.isfinite(s).all() else None)
        score=float(rho[1]-rho[0]) if None not in rho else None
        yield dict(case=ch["case"],candidate=c["id"],fit=c["fit"],rho_plus=rho[0],
                   rho_minus=rho[1],difference=score)


def replay(datasets):
    verify_seal("initial-seal.json")
    choice_digest=verify_seal("choice-seal.json")
    marker=ROOT/"replay-start.json"
    if not marker.exists():
        put(marker,dict(utc=stamp(),choice_seal_sha256=choice_digest,freeze_sha256=FREEZE_SHA))
    if read(marker)["choice_seal_sha256"]!=choice_digest:
        raise ValueError("sealed choices changed")
    paths=[marker,ROOT/"choice-seal.json"]
    mp.set_forkserver_preload(["g3.replay"])
    ctx=mp.get_context("forkserver")
    for disc,start,out in arcs():
        info=read(out/"input.json")
        choices=read(out/"choices.json")
        model=read(out/"model.json")
        result=out/"raw-scores.json"
        ch_hash=sha(out/"choices.json")
        if not result.exists():
            rows=[]
            with np.load(out/"nominal-predictions.npz") as f:
                segments=f["segments"]
            for ch in choices:
                measurement=replay_one(ctx,disc,start,out,datasets[disc],ch_hash,info,ch)
                rows.extend(residuals(ch,model,info,segments,measurement))
            put(result,rows)
            print(f"{out.name}: {len(choices)} replays",flush=True)
        paths.extend([out/"replay.sqlite",result,*sorted((out/"replays").iterdir())])
    phase_seal("measurement-seal.json",paths)


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument("phase",choices=["capture","select","replay"])
    parser.add_argument("--jobs",type=int,default=4)
    args=parser.parse_args()
    if not 1<=args.jobs<=4:
        parser.error("jobs must be in [1, 4]")
    # The mutable SQLite ledgers have exactly one controller across all three stages.
    with (ROOT/".replay-controller.lock").open("a+b") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if args.phase=="select":
            choose(args.jobs)
        else:
            datasets=verified_inputs()
            if args.phase=="capture":
                capture(datasets)
            else:
                replay(datasets)


if __name__=="__main__":
    main()
