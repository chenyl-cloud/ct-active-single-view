"""Run one measured I/O fixture with competing workers, then reopen its ledger."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
import hashlib
import json
from pathlib import Path
import sqlite3

import numpy as np
from scipy.io import loadmat

from .replay import Broker, Case, launch_selector


def check(output, data):
    case = Case("G1-001-io", "solid_disc", "fixed-fixture", "fixed-180-degree-io",
                initial_start=0, initial_span=60, reach_min=0, reach_max=270)
    ledger = output / "replay.sqlite"
    if ledger.exists():
        raise FileExistsError("use a fresh output directory for an independent replay")
    try:
        Broker(data, ledger, replace(case, disc="not_on_training_list"))
        raise AssertionError("invalid specimen admitted")
    except ValueError as err:
        assert str(err) == "teaching discs only"
    broker = Broker(data, ledger, case)
    try:
        for request, reason in (({"op": "raw"}, "unknown_operation"),
                                ({"op": "reveal", "index": 360}, "initial_required")):
            try:
                broker.request(request)
                raise AssertionError(request)
            except PermissionError as err:
                assert str(err) == reason
    finally:
        broker.db.close()
    def launch():
        return launch_selector(Path("g1/probe_selector.py"), data, ledger, case)
    with ThreadPoolExecutor(max_workers=2) as executor:
        workers = [executor.submit(launch) for _ in range(2)]
        results = [task.result() for task in workers]
    results.append(launch())  # fresh worker/broker, identical persisted assignment
    assert results[-1]["result"]["denied"] == "budget_spent"
    conn = sqlite3.connect(ledger)
    try:
        config, idx = conn.execute("SELECT config,selected FROM cases").fetchone()
        events = [dict(seq=seq, utc=utc, case_id=case_id, event=event, **json.loads(details))
                  for seq, utc, case_id, event, details in
                  conn.execute("SELECT seq,utc,case_id,event,details FROM events ORDER BY seq")]
    finally:
        conn.close()
    assert idx == 360
    stages = [e["event"] for e in events if e["event"] in {"choice_committed", "extra_read"}]
    assert stages == ["choice_committed", "extra_read"]
    # Independent comparator reads the publisher's MAT in the trusted verification process.
    mat = loadmat("data/raw/teaching/htc2022_solid_disc_full.mat", simplify_cells=True)
    raw = np.asarray(mat["CtDataFull"]["sinogram"], dtype="<f8", order="C")
    expected_initial = hashlib.sha256(raw[:121].tobytes()).hexdigest()
    expected_extra = hashlib.sha256(raw[360].tobytes()).hexdigest()
    assert all(t["result"]["initial_sha256"] == expected_initial for t in results)
    assert [t["result"]["extra_sha256"] for t in results if "extra_sha256" in t["result"]] == [expected_extra]
    for item in results:
        assert all(reason == "ineligible_index" for reason in item["result"]["invalid"].values())
    (output / "access-events.jsonl").write_text("".join(json.dumps(e) + "\n" for e in events))
    print(json.dumps(dict(case=json.loads(config), workers=results, event_count=len(events),
                          extra_reads=1, extra_sha256=expected_extra), indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("output", type=Path)
    p.add_argument("--data", type=Path, default=Path("data/processed/teaching"))
    a = p.parse_args()
    check(a.output, a.data)
