"""Check scored denominators and matches independently and assemble the G2 freeze proposal."""
import argparse
from collections import Counter, defaultdict
import csv
from functools import lru_cache
from pathlib import Path

import numpy as np

from .audit import kernel_reads
from .common import CFG, ROOT, SOURCE, arcs, put, read, sha
from .score import CLASSES, write_table


def optimum(iou, ids):
    """Independent small-instance DP: maximize number of distinct holes, then total IoU."""
    @lru_cache(None)
    def solve(k, used):
        if k==len(ids):
            return 0,0.
        best=solve(k+1,used)
        for h,score in enumerate(iou[ids[k]-1]):
            mask=1<<h
            if score>=CFG["matching_iou"] and not used&mask:
                n,s=solve(k+1,used|mask)
                best=max(best,(n+1,s+score))
        return best
    return solve(0,0)


def close(output):
    ev=ROOT/"evaluation"
    cases=read(ev/"cases.json")
    refs=read(ev/"reference-audit.json")
    thresholds=read(ev/"thresholds.json")
    replicated=read(ROOT/"rescoring-check.json")
    for name,digest in replicated["same_bytes"].items():
        if sha(ev/name)!=digest:
            raise ValueError("scoring output changed")
    lock=read(ROOT/"scoring-source-lock.json")
    for name,digest in lock["source_sha256"].items():
        if sha(SOURCE/name)!=digest:
            raise ValueError("frozen scorer changed")
    source_sha={}
    for line in (ROOT/"selection-source.sha256").read_text().splitlines():
        digest,path=line.split()
        if sha(path)!=digest:
            raise ValueError("selector changed")
        source_sha[path]=digest
    ref_start=read(ROOT/"reference-start.json")
    audit=read(ROOT/"replay-audit.json")
    if (ref_start["measurement_seal"]!=sha(ROOT/"measurement-seal.json") or
            ref_start["scoring_source_lock"]!=sha(ROOT/"scoring-source-lock.json") or
            ref_start["replay_audit"]!=sha(ROOT/"replay-audit.json") or
            not max(audit["last_extra_utc"],lock["utc"])<ref_start["utc"]):
        raise ValueError("unexpected ordering of measurement, code freeze and reference access")
    expected={r["source"] for r in refs.values()}
    opened={}
    for stage in ["scoring","rescoring"]:
        _,opened[stage]=kernel_reads(stage,expected)
    no_candidates=Counter()
    positive_core=Counter()
    fit_counts=Counter()
    fallback=Counter()
    no_expected=Counter()
    total_models=Counter()
    for disc,start,out in arcs():
        model=read(out/"model.json")
        for c in model["regions"]:
            fit_counts[c["fit"]]+=1
            positive_core[refs[disc]["starts"][str(start)]["labels"][str(c["id"])]["truth"]]+=1
        for ch in read(out/"choices.json"):
            if ch["index"] is not None:
                total_models[ch["strategy"]]+=1
                if ch["expected_sep"] is None:
                    no_expected[ch["strategy"]]+=1
            if ch["fallback"]:
                fallback[(ch["strategy"],ch["fallback"])]+=1
    groups=defaultdict(list)
    seen=set()
    for row in cases:
        key=row["case"]
        if key in seen:
            raise ValueError("duplicate replay id")
        seen.add(key)
        group=(row["disc"],row["start"],row["offset"])
        groups[group].append(row)
        ref=refs[row["disc"]]
        nholes=len(ref["hole_ids"])
        n=row["candidates"]
        matrix=np.asarray(ref["starts"][str(row["start"])]["mask_iou"]).reshape(n,nholes)
        ids=row["positive"]
        selected=row["matches"]
        optimal_count,optimal_sum=optimum(matrix,ids)
        if (optimal_count!=len(selected) or not np.isclose(optimal_sum,sum(m["iou"] for m in selected))
                or len({m["hole"] for m in selected})!=optimal_count
                or len({m["candidate"] for m in selected})!=optimal_count):
            raise ValueError("one-to-one matching disagrees with independent optimum")
        for m in selected:
            if (m["candidate"] not in ids or m["hole"] not in ref["hole_ids"] or
                    not np.isclose(m["iou"],matrix[m["candidate"]-1,m["hole"]-1]) or m["iou"]<CFG["matching_iou"]):
                raise ValueError("invalid matched pair")
        if row["tp"]!=optimal_count or row["fn"]!=nholes-optimal_count or row["fp"]!=len(ids)-optimal_count:
            raise ValueError("unconditional count mismatch")
        if row["holes"]!=nholes or row["recall"]!=(optimal_count/nholes if nholes else None):
            raise ValueError("whole-disc denominator mismatch")
        if n==0:
            if ids or selected or row["fp"]!=0 or row["exposures"]!=0 or row["fn"]!=nholes:
                raise ValueError("zero-candidate case was not retained correctly")
            no_candidates[row["disc"]]+=1
    top={}
    for key,rows in groups.items():
        if len(rows)!=len(CFG["strategies"]) or len({r["strategy"] for r in rows})!=len(rows):
            raise ValueError("incomplete paired strategy group")
        can_score=rows[0]["fixed_fit"]=="ambiguous" and rows[0]["top_truth"] in CLASSES
        if can_score:
            common=all(r["top_prediction"] in CLASSES for r in rows)
            top.update({r["case"]:common for r in rows})
    with (ev/"candidate-results.tsv").open() as file:
        detailed=[dict(row,common_across_five=top[row["case"]]) for row in csv.DictReader(file,delimiter="\t")
                  if row["candidate"]=="1" and row["case"] in top]
    assert len(detailed)==len(top)
    nominal_top=Counter(r["truth"] for r in detailed if r["offset"]=="nominal" and r["strategy"]=="gap")
    write_table(output/"eligible-top1.tsv",detailed)
    samples=list(csv.DictReader((ev/"threshold-training.tsv").read_text().splitlines(),delimiter="\t"))
    for removed,rules in thresholds.items():
        for mode,rule in rules.items():
            rows=[r for r in samples if r["mode"]==mode and r["disc"]!=removed]
            counts={c:sum(r["truth"]==c for r in rows) for c in CLASSES}
            training_discs={c:sorted({r["disc"] for r in rows if r["truth"]==c}) for c in CLASSES}
            if rule["counts"]!=counts or rule["class_discs"]!=training_discs:
                raise ValueError("wrong training fold")
    method=dict(
        status="Teaching-set calibration record",
        selection_sources=source_sha,selection_seal_sha256=sha(ROOT/"choice-seal.json"),
        g1_implementation={p:sha(p) for p in ["g1/fan.py","g1/replay.py","g1/acquire.py"]},
        design=CFG,scoring_code_sha256=lock["source_sha256"],
        measurement_seal_sha256=sha(ROOT/"measurement-seal.json"),
        parameters_all_five=thresholds["all_teaching"],
        threshold_evaluation="leave one disc out; fixed thresholds shared among all measured policies; zero calibrated separately",
        candidate_failure="retain empty proposals in each whole-disc replay",
        selector_failure="single or multi absent/tied score falls back to maximum gap; keep original policy identity",
        classification_failure="one old feasible class fixes initial decision; empty classes or in-band score abstain",
        matching="all enclosed 8-connected holes; IoU>=0.20; maximize cardinality then IoU; each replay separate",
        primary="shared initially ambiguous top-1, definite reference, five-way common decisions; disc macro mean of two class error rates",
        finite_model_bounds="enumerated 2-D location set; one bounded annular coefficient; numerical feasible upper and conservative zero lower",
        holdout_accessed=False)
    put(output/"method-freeze-draft.json",method)
    put(output/"scoring-audit.json",dict(verified_score_files=replicated["output_files"],
        independent_match_optima=len(cases),eligible_top1_rows=len(detailed),
        common_top1_rows=sum(top.values()),teaching_reference_files=opened,
        reference_start_utc=ref_start["utc"],reference_holes={d:len(v["hole_ids"]) for d,v in refs.items()},
        unique_fixed_core_labels=dict(positive_core),unique_fixed_core_fit=dict(fit_counts),
        no_candidate_replays=dict(no_candidates),policy_measured=dict(total_models),
        fallback=[dict(strategy=m,reason=r,cases=n) for (m,r),n in sorted(fallback.items())],
        undefined_expected_separation=dict(no_expected),
        wall_clock_reversals=len(audit["wall_clock_reversals"]),
        definite_top1_reference_counts_nominal={c:nominal_top[c] for c in CLASSES},
        missing_nominal_top1_reference_classes=[c for c in CLASSES if nominal_top[c]==0]))
    print(f"{len(cases)} independent matching optima; {len(detailed)} eligible top-1 rows; "
          f"{replicated['output_files']} byte-identical rescoring outputs")


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--output",type=Path,default=ROOT)
    close(parser.parse_args().output)
