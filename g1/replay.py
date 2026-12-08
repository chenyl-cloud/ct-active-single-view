"""Trusted row broker and restricted two-operation selector client (Ubuntu x86-64)."""
import ctypes
from dataclasses import asdict, dataclass
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import socket
import sqlite3
import subprocess
import sys

import numpy as np

from .acquire import DISCS


@dataclass(frozen=True)
class Case:
    # Assigned by the trusted replay controller, never by the selector.
    case_id: str
    disc: str
    candidate: str
    strategy: str
    initial_start: float
    initial_span: float
    reach_min: float
    reach_max: float


def stamp():
    return datetime.now(timezone.utc).isoformat(timespec="microseconds")


class Broker:
    def __init__(self, data, ledger, case):
        if case.disc not in DISCS:
            raise ValueError("teaching discs only")
        if not (0 <= case.initial_start < 360 and 0 <= case.initial_span < 360
                and 0 <= case.reach_min <= case.reach_max <= 360):
            raise ValueError("invalid angle bounds")
        self.case = case
        self.meta = json.loads((data / f"{case.disc}.json").read_text())
        self.path = data / f"{case.disc}.f64"
        self.bins = self.meta["numDetectorsPost"]
        self.geometry = {k: self.meta[k] for k in (
            "distanceUnit", "angle_unit", "distanceSourceOrigin", "distanceSourceDetector",
            "pixelSizePost", "effectivePixelSizePost", "numDetectorsPost", "layout")}
        angles = self.meta["angles"]
        seen = set()
        self.initial = []
        self.eligible = []
        for index, angle in enumerate(angles):
            direction = angle % 360
            if direction in seen:
                continue
            seen.add(direction)
            in_arc = (direction - case.initial_start) % 360 <= case.initial_span
            reachable = case.reach_min <= direction <= case.reach_max
            if in_arc:
                if not reachable:
                    raise ValueError("initial arc outside assumed mechanical range")
                self.initial.append(index)
            elif reachable:
                self.eligible.append(index)
        if not self.initial or not self.eligible:
            raise ValueError("empty measured initial arc or candidate set")
        self.db = sqlite3.connect(ledger, timeout=20)
        self.db.execute("PRAGMA synchronous=FULL")
        self.db.executescript("""
            CREATE TABLE IF NOT EXISTS cases (
                id TEXT PRIMARY KEY, config TEXT NOT NULL, initial_read INTEGER DEFAULT 0,
                selected INTEGER
            );
            CREATE TABLE IF NOT EXISTS events (
                seq INTEGER PRIMARY KEY, utc TEXT NOT NULL, case_id TEXT NOT NULL,
                event TEXT NOT NULL, details TEXT NOT NULL
            );
        """)
        config = json.dumps({**asdict(case), "input_sha256": self.meta["sha256_rows"]}, sort_keys=True)
        with self.db:
            self.db.execute("INSERT OR IGNORE INTO cases(id,config) VALUES(?,?)", (case.case_id, config))
            stored, = self.db.execute("SELECT config FROM cases WHERE id=?", (case.case_id,)).fetchone()
            if stored != config:
                raise ValueError("case identity already bound to another configuration")

    def record(self, event, **details):
        self.db.execute("INSERT INTO events(utc,case_id,event,details) VALUES(?,?,?,?)",
                        (stamp(), self.case.case_id, event, json.dumps(details, sort_keys=True)))

    def rows(self, indices):
        width = self.bins * 8
        data = bytearray()
        # No MAT decompression in the broker. Each pread requests exactly one assigned row.
        with self.path.open("rb", buffering=0) as file:
            for index in indices:
                row = os.pread(file.fileno(), width, index * width)
                if len(row) != width:
                    raise OSError("incomplete measured row")
                data.extend(row)
        return data

    def request(self, req):
        if req == {"op": "initial"}:
            data = self.rows(self.initial)
            with self.db:
                self.record("initial_read", indices=self.initial, rows=len(self.initial),
                            sha256=hashlib.sha256(data).hexdigest())
                self.db.execute("UPDATE cases SET initial_read=1 WHERE id=?", (self.case.case_id,))
            return dict(indices=self.initial, eligible=self.eligible, angles_deg=self.meta["angles"],
                        geometry=self.geometry, bins=self.bins), data
        if not isinstance(req, dict) or set(req) != {"op", "index"} or req["op"] != "reveal":
            with self.db:
                self.record("deny", reason="unknown_operation")
            raise PermissionError("unknown_operation")
        index = req["index"]
        with self.db:
            self.db.execute("BEGIN IMMEDIATE")
            initial, chosen = self.db.execute("SELECT initial_read,selected FROM cases WHERE id=?",
                                              (self.case.case_id,)).fetchone()
            reason = None
            if type(index) is not int or index not in self.eligible:
                reason = "ineligible_index"
            elif not initial:
                reason = "initial_required"
            elif chosen is not None:
                reason = "budget_spent"
            if reason:
                self.record("deny", index=index, reason=reason)
            else:
                self.db.execute("UPDATE cases SET selected=? WHERE id=?", (index, self.case.case_id))
                self.record("choice_committed", index=index, degrees=self.meta["angles"][index], read_no=1)
        if reason:
            raise PermissionError(reason)
        # Commit before any measurement I/O. A crash or failure here consumes the slot.
        try:
            data = self.rows([index])
        except OSError as error:
            with self.db:
                self.record("read_failed", index=index, read_no=1, errno=error.errno)
            raise
        with self.db:
            self.record("extra_read", index=index, degrees=self.meta["angles"][index], read_no=1,
                        rows=1, sha256=hashlib.sha256(data).hexdigest())
        return dict(indices=[index], bins=self.bins), data

    def serve(self, stream):
        while line := stream.readline(4097):
            if len(line) > 4096 or not line.endswith(b"\n"):
                raise ValueError("invalid request framing")
            try:
                meta, data = self.request(json.loads(line))
                header = dict(ok=True, bytes=len(data), **meta)
            except (PermissionError, ValueError) as error:
                header, data = dict(ok=False, error=str(error)), b""
            stream.write(json.dumps(header).encode() + b"\n")
            stream.write(data)
            stream.flush()


class ReplayClient:
    def __init__(self, stream):
        self._stream = stream

    def _call(self, request):
        self._stream.write(json.dumps(request).encode() + b"\n")
        self._stream.flush()
        header = json.loads(self._stream.readline())
        if not header["ok"]:
            raise PermissionError(header["error"])
        raw = self._stream.read(header["bytes"])
        return header, np.frombuffer(raw, dtype="<f8").reshape(len(header["indices"]), header["bins"])

    def initial(self):
        return self._call({"op": "initial"})

    def reveal(self, selected_index):
        return self._call({"op": "reveal", "index": selected_index})


def restrict_selector():
    """Deny filesystem I/O and TCP connect/bind after importing the numeric runtime."""
    if platform.system() != "Linux" or platform.machine() != "x86_64":
        raise RuntimeError("restricted worker requires Linux x86_64 and Landlock ABI >= 4")
    libc = ctypes.CDLL(None, use_errno=True)
    def checked(result):
        if result < 0:
            err = ctypes.get_errno()
            raise OSError(err, os.strerror(err))
        return result
    abi = checked(libc.syscall(444, 0, 0, 1))
    if abi < 4:
        raise RuntimeError("Landlock ABI >= 4 required")
    # Handle the filesystem rights through TRUNCATE and both TCP rights. No allow rules.
    attrs = (ctypes.c_uint64 * 2)((1 << 15) - 1, 3)
    fd = checked(libc.syscall(444, ctypes.byref(attrs), ctypes.sizeof(attrs), 0))
    try:
        checked(libc.prctl(38, 1, 0, 0, 0))  # PR_SET_NO_NEW_PRIVS
        checked(libc.syscall(446, fd, 0))
    finally:
        os.close(fd)
    return abi


def launch_selector(module_path, data, ledger, case):
    """Trusted entry point. The worker receives one case-bound, connected socket."""
    broker = Broker(data, ledger, case)
    try:
        parent, child = socket.socketpair()
        with parent, child:
            proc = subprocess.Popen([sys.executable, "-B", "-m", "g1.replay",
                                     str(child.fileno()), str(module_path)],
                                    stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                                    pass_fds=(child.fileno(),),
                                    env={"LANG": "C.UTF-8", "OPENBLAS_NUM_THREADS": "1",
                                         "OMP_NUM_THREADS": "1"})
            child.close()
            try:
                with parent.makefile("rwb") as stream:
                    broker.serve(stream)
                stdout, _ = proc.communicate()
                if proc.returncode:
                    raise RuntimeError(f"selector exited with {proc.returncode}")
                return json.loads(stdout)
            finally:
                if proc.poll() is None:
                    proc.kill()
                proc.wait()
    finally:
        broker.db.close()


def worker(fd, strategy_path):
    program = compile(Path(strategy_path).read_bytes(), str(strategy_path), "exec")
    with socket.socket(fileno=fd) as channel, channel.makefile("rwb") as stream:
        abi = restrict_selector()
        namespace = {"__name__": "selector", "np": np}
        exec(program, namespace)
        result = namespace["run"](ReplayClient(stream))
    print(json.dumps(dict(landlock_abi=abi, result=result)), flush=True)


if __name__ == "__main__":
    worker(int(sys.argv[1]), sys.argv[2])
