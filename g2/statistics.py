"""Paired G2 teaching metrics. Resampling units are whole discs; no pooling of detections."""
import argparse
from itertools import combinations
from pathlib import Path

import numpy as np

from .common import CFG, ROOT, put, read
from .score import CLASSES, HOLE, MATERIAL, write_table

DISCS = CFG["discs"]
METHODS = CFG["strategies"]
OFFSETS = list(CFG["offsets"])


def average(values):
    values = [x for x in values if x is not None and np.isfinite(x)]
    return float(np.mean(values)) if values else None


def balanced(fn, fp):
    return (fn+fp)/2 if fn is not None and fp is not None else None


def per_disc(rows, value):
    return [average([value(r) for r in rows if r["disc"]==disc]) for disc in DISCS]


def primary_set(cases):
    groups = {}
    for r in cases:
        groups.setdefault((r["disc"],r["start"],r["offset"]), []).append(r)
    for group in groups.values():
        if len(group)!=len(METHODS) or {r["strategy"] for r in group}!=set(METHODS):
            raise ValueError("incomplete strategy pairing")
        for field in ["fixed_fit","top_truth","candidates","holes"]:
            if len({r[field] for r in group})!=1:
                raise ValueError(f"target changed across strategies: {field}")
        eligible = group[0]["fixed_fit"]=="ambiguous" and group[0]["top_truth"] in CLASSES
        common = eligible and all(r["top_prediction"] in CLASSES for r in group)
        for r in group:
            r.update(eligible=eligible, common=common)


def metric_parts(rows):
    eligible = [r for r in rows if r["eligible"]]
    common = [r for r in eligible if r["common"]]
    native = [r for r in eligible if r["top_prediction"] in CLASSES]
    errors = lambda r: float(r["top_truth"]!=r["top_prediction"])
    def error_vector(group, target):
        return per_disc([r for r in group if r["top_truth"]==target], errors)
    parts = {}
    summary = dict(cases=len(rows),no_candidate=sum(r["candidates"]==0 for r in rows),
                   reference_uncertain=sum(r["top_truth"]=="uncertain" for r in rows),
                   initial_decided=sum(r["fixed_fit"] in ("initial_hole","initial_material") for r in rows),
                   fit_failure=sum(r["fixed_fit"] in ("calibration_failure","outside") for r in rows),
                   eligible=len(eligible), native_decided=len(native), common_decided=len(common),
                   native_coverage=len(native)/len(eligible) if eligible else None,
                   common_coverage=len(common)/len(eligible) if eligible else None,
                   exposures=sum(r["exposures"] for r in rows),
                   fallbacks=sum(r["fallback"] is not None for r in rows))
    for name,group in [("common",common),("native",native),("abstain_error",eligible)]:
        fn = error_vector(group, HOLE)
        fp = error_vector(group, MATERIAL)
        parts[name] = (fn, fp)
        summary[name+"_positive_n"] = sum(r["top_truth"]==HOLE for r in group)
        summary[name+"_negative_n"] = sum(r["top_truth"]==MATERIAL for r in group)
        summary[name+"_positive_discs"] = sum(v is not None for v in fn)
        summary[name+"_negative_discs"] = sum(v is not None for v in fp)
        summary[name+"_fnr"] = average(fn)
        summary[name+"_fpr"] = average(fp)
        summary[name+"_ber"] = balanced(average(fn),average(fp))
    parts["recall"] = per_disc(rows,lambda r:r["recall"])
    parts["fp"] = per_disc(rows,lambda r:r["fp"])
    parts["miss"] = per_disc(rows,lambda r:r["fn"])
    summary["disc_mean_recall"] = average(parts["recall"])
    summary["disc_mean_fp"] = average(parts["fp"])
    summary["disc_mean_missed_holes"] = average(parts["miss"])
    return summary, parts


def resample(means, draws):
    values = np.asarray(means,dtype=float)[draws]
    denominator = np.isfinite(values).sum(axis=1)
    return np.divide(np.nansum(values,axis=1),denominator,
                     out=np.full(len(draws),np.nan),where=denominator>0)


def draw_metrics(p, draws):
    fn, fp = p["common"]
    return dict(common_ber=(resample(fn,draws)+resample(fp,draws))/2,
                disc_mean_recall=resample(p["recall"],draws),disc_mean_fp=resample(p["fp"],draws))


def delta_interval(a, b):
    diff = a-b
    valid = diff[1:][np.isfinite(diff[1:])]
    lo, hi = np.quantile(valid,[.025,.975]) if len(valid) else (None,None)
    return dict(delta=float(diff[0]) if np.isfinite(diff[0]) else None,
                q025=lo,q975=hi,valid_draws=len(valid),undefined_draws=len(diff)-1-len(valid))


def scope(rows, start, offset):
    return [r for r in rows if r["offset"]==offset and (start=="all" or r["start"]==start)]


def pair_shifts(cases, draws):
    lookup = {(r["disc"],r["start"],r["strategy"]):r for r in cases if r["offset"]=="nominal"}
    pairs = []
    for r in cases:
        if r["offset"]=="nominal":
            continue
        nominal = lookup[r["disc"],r["start"],r["strategy"]]
        a,b=r["angle"],nominal["angle"]
        diff=abs((a-b+180)%360-180) if a is not None and b is not None else None
        pairs.append(dict(disc=r["disc"],start=r["start"],offset=r["offset"],strategy=r["strategy"],
                          case=r["case"],nominal_case=nominal["case"],angle_deg=a,nominal_angle_deg=b,
                          angular_change_deg=diff,angle_changed=bool(diff) if diff is not None else None,
                          changed_top_decision=r["top_prediction"]!=nominal["top_prediction"],
                          delta_fn=r["fn"]-nominal["fn"],delta_fp=r["fp"]-nominal["fp"],
                          delta_recall=r["recall"]-nominal["recall"] if r["recall"] is not None else None))
    effects = []
    for method in METHODS:
        for offset in OFFSETS[1:]:
            group = [r for r in pairs if r["offset"]==offset and r["strategy"]==method]
            changed = [r for r in group if r["angle_changed"]]
            aggregate = dict(strategy=method,offset=offset,cases=len(group),
                             angle_pairs=sum(r["angle_changed"] is not None for r in group),
                             changed_angles=len(changed),changed_decisions=sum(r["changed_top_decision"] for r in group),
                             changed_lower_fn=sum(r["delta_fn"]<0 for r in changed),
                             changed_higher_fn=sum(r["delta_fn"]>0 for r in changed),
                             changed_lower_fp=sum(r["delta_fp"]<0 for r in changed),
                             changed_higher_fp=sum(r["delta_fp"]>0 for r in changed))
            for key in ["delta_recall","delta_fn","delta_fp"]:
                values = resample(per_disc(group,lambda r:r[key]), draws)
                interval = delta_interval(values,np.zeros_like(values))
                for field,v in interval.items():
                    aggregate[f"{key}_{field}"] = v
            effects.append(aggregate)
    return pairs, effects


def summarize(output):
    cases=read(output/"cases.json")
    primary_set(cases)
    rng=np.random.default_rng(CFG["bootstrap_seed"])
    draws=np.vstack([np.arange(len(DISCS)),rng.integers(0,len(DISCS),(CFG["bootstrap_draws"],len(DISCS)))])
    metrics, paired, strata=[],[],[]
    for start in ["all",*CFG["starts_deg"]]:
        for offset in OFFSETS:
            group=scope(cases,start,offset)
            samples={}
            for method in METHODS:
                rows=[r for r in group if r["strategy"]==method]
                summary, components=metric_parts(rows)
                metrics.append(dict(start=start,offset=offset,strategy=method,**summary))
                samples[method]=draw_metrics(components,draws)
                if start=="all":
                    for feature in ["edge","elongated","projection_overlap"]:
                        for flag in [False,True]:
                            subset=[r for r in rows if r[feature] is flag]
                            sub,_=metric_parts(subset)
                            strata.append(dict(offset=offset,strategy=method,feature=feature,
                                               present=flag,**sub))
            for base,method in combinations(METHODS,2):
                for metric, values in samples[method].items():
                    paired.append(dict(start=start,offset=offset,method=method,baseline=base,metric=metric,
                                       **delta_interval(values,samples[base][metric])))
    pairs,effects=pair_shifts(cases,draws)
    write_table(output/"metrics.tsv",metrics)
    write_table(output/"paired-bootstrap.tsv",paired)
    write_table(output/"strata.tsv",strata)
    write_table(output/"offset-pairs.tsv",pairs)
    write_table(output/"offset-effects.tsv",effects)
    # Copy a compact machine-readable summary for the narrative and review.
    put(output/"summary.json",dict(bootstrap_unit="disc",bootstrap_seed=CFG["bootstrap_seed"],
        draws=CFG["bootstrap_draws"],nominal=[r for r in metrics if r["offset"]=="nominal" and r["start"]=="all"],
        nominal_pairs=[r for r in paired if r["offset"]=="nominal" and r["start"]=="all"],
        offsets=effects))
    print(f"{len(metrics)} metric rows; {len(paired)} paired intervals; {len(strata)} stratum rows; "
          f"{len(pairs)} paired offsets",flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--output",type=Path,default=ROOT/"evaluation")
    summarize(parser.parse_args().output)
