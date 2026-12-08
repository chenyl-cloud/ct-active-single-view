"""Trusted initial-only extraction through the G1 broker; no extra operation here."""
import hashlib

import numpy as np

from g1.replay import Broker, Case
from .common import CFG, DATA, ROOT, archive, arcs, put, seal


def main():
    paths = []
    for disc, start, out in arcs():
        out.mkdir(parents=True, exist_ok=True)
        ledger = out / "initial.sqlite"
        target = out / "initial.npz"
        info = out / "input.json"
        paths.extend([ledger, target, info])
        if target.exists() and info.exists():
            continue
        case = Case(out.name + "-initial", disc, "all", "initial_only", start,
                    CFG["initial_span"], *CFG["reach_deg"])
        broker = Broker(DATA, ledger, case)
        try:
            head, payload = broker.request({"op": "initial"})
        finally:
            broker.db.close()
        angles = np.asarray(head["angles_deg"])
        eligible = [i for i in head["eligible"] if angles[i] % CFG["new_grid_deg"] == 0]
        put(info, dict(disc=disc, start=start, initial=head["indices"], eligible=eligible,
                       angles=angles, geometry=head["geometry"],
                       sha256_initial=hashlib.sha256(payload).hexdigest()))
        archive(target, sinogram=np.frombuffer(payload, dtype="<f8").reshape(-1, head["bins"]))
    seal("initial-seal.json", paths)


if __name__ == "__main__":
    main()
