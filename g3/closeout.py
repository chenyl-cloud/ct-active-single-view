"""Verify published holdout denominators and package the prespecified first case from seals."""
import argparse
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import maximum_bipartite_matching

from g1.fan import FanBeam, Geometry
from g2.common import CFG, put, read, sha
from g2.validate_models import example
from .replay import DISCS, ROOT, arcs


def check_matches(row, reference):
    count = row["candidates"]
    holes = reference["hole_ids"]
    iou = np.asarray(reference["starts"][str(row["start"])]["mask_iou"]).reshape(count, len(holes))
    positive = np.asarray(row["positive"], dtype=int)
    if len(set(positive)) != len(positive) or np.any((positive < 1) | (positive > count)):
        raise ValueError("invalid candidate ID")
    if positive.size and holes:
        allowed = csr_matrix(iou[positive-1] >= CFG["matching_iou"])
        optimum = np.count_nonzero(maximum_bipartite_matching(allowed, perm_type="column") != -1)
    else:
        optimum = 0
    matches = row["matches"]
    found = {m["hole"] for m in matches}
    if len(found) != optimum or len(matches) != optimum or len({m["candidate"] for m in matches}) != optimum:
        raise ValueError("maximum cardinality mismatch")
    for m in matches:
        value = iou[m["candidate"]-1, m["hole"]-1]
        if m["candidate"] not in positive or m["hole"] not in holes or value < CFG["matching_iou"] or value != m["iou"]:
            raise ValueError("incorrect match")
    missing = sorted(set(holes)-found)
    if (missing != row["missed_holes"] or row["holes"] != len(holes) or row["tp"] != optimum
            or row["fp"] != len(positive)-optimum or row["fn"] != len(missing)
            or row["recall"] != (optimum/len(holes) if holes else None)):
        raise ValueError("incorrect unconditional disc denominator")
    if count == 0 and (row["exposures"] or row["positive"] or row["top_reason"] != "no_candidate"):
        raise ValueError("incorrect empty replay")


def first_example(target, cases):
    for disc,start,out in arcs():
        choices = read(out/"choices.json")
        selected = next(c for c in choices if c["offset"] == "nominal" and c["strategy"] == "multi")
        if selected["fixed_fit"] != "ambiguous" or selected["index"] is None:
            continue
        info = read(out/"input.json")
        model = read(out/"model.json")
        grid = np.asarray(info["angles"])[info["eligible"]]
        op = FanBeam(Geometry.from_mat_fields(info["geometry"]), CFG["n"])
        with np.load(out/"candidates.npz") as f:
            images = {k:f[k] for k in ("image","cores","masks","top_explanations")}
        with np.load(out/"nominal-predictions.npz") as f:
            nominal = f["segments"][0]
        segments = {(0,h):nominal[h] for h in (0,1)}
        representatives = {(0,h):op.forward(im,grid) for h,im in enumerate(images["top_explanations"])}
        example(target,out,info,model,op,grid,segments,representatives,{(1,0,0):0},choices,cases,images)
        return selected["case"]
    return None


def close(output):
    ev = ROOT/"evaluation"
    seal = read(ROOT/"score-seal.json")
    for name,digest in seal["evaluation"].items():
        if sha(ev/name) != digest:
            raise ValueError("score evidence changed")
    records = read(ev/"cases.json")
    references = read(ev/"reference-audit.json")
    cases = {c["case"]:c for c in records}
    count = len(DISCS)*len(CFG["starts_deg"])*len(CFG["offsets"])*len(CFG["strategies"])
    if len(records) != count or len(cases) != count or set(references) != set(DISCS):
        raise ValueError("incomplete score roster")
    for row in records:
        check_matches(row, references[row["disc"]])
    audit = read(ROOT/"replay-audit.json")
    n_exposed = sum(r["exposures"] for r in records)
    if audit["cases"] != count or audit["events"]["extra_read"] != n_exposed:
        raise ValueError("public evaluation does not match the exposure audit")
    freeze = read(Path("runs/G2-001/method-freeze-draft.json"))["parameters_all_five"]
    if read(ev/"thresholds.json") != freeze:
        raise ValueError("thresholds differ from frozen values")
    chosen = first_example(output/"example", cases)
    put(output/"closeout.json", dict(score_seal=sha(ROOT/"score-seal.json"), cases=count,
        independently_checked_match_cardinalities=count, extra_rows=n_exposed,
        no_candidate_cases=sum(r["candidates"]==0 for r in records), example=chosen,
        holes={d:len(ref["hole_ids"]) for d,ref in references.items()},
        nominal_top1_references=dict(Counter(r["top_truth"] or "no_candidate" for r in records
            if r["strategy"]=="gap" and r["offset"]=="nominal"))))


if __name__=="__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=ROOT)
    close(parser.parse_args().output)
