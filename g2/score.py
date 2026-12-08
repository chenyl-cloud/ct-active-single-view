"""Independent scorer. The only external data opened here are the five teaching masks."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path

import numpy as np
from scipy import ndimage
from scipy.io import loadmat
from scipy.optimize import linear_sum_assignment

from g1.acquire import SEGMENTATIONS
from .common import CFG, ROOT, SOURCE, arcs, put, put_bytes, read, sha, verify

HOLE, MATERIAL = "hole", "material"
UNCERTAIN = "uncertain"
CLASSES = (HOLE, MATERIAL)


def write_table(path, rows):
    if not rows:
        raise ValueError(f"empty table: {path}")
    stream = io.StringIO(newline="")
    writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for row in rows:
        formatted = {}
        for key, value in row.items():
            if value is None:
                value = "NA"
            elif isinstance(value, (list, dict)):
                value = json.dumps(value, ensure_ascii=False, separators=(",", ":"))
            formatted[key] = value
        writer.writerow(formatted)
    put_bytes(path, stream.getvalue().encode())


def reference(disc):
    path = Path("data/raw/scoring") / f"htc2022_{disc}_full_recon_fbp_seg.mat"
    raw = path.read_bytes()
    if hashlib.md5(raw).hexdigest() != SEGMENTATIONS[disc]:
        raise ValueError(f"reference checksum mismatch: {disc}")
    mat = loadmat(io.BytesIO(raw))
    images = [(k, v) for k, v in mat.items() if not k.startswith("_") and v.shape == (512, 512)]
    if len(images) != 1:
        raise ValueError(f"unexpected reference layout: {disc}")
    key, image = images[0]
    corners = image[np.ix_([0,-1], [0,-1])]
    values = np.unique(image)
    if len(values) != 2 or not (corners == corners[0, 0]).all():
        raise ValueError(f"binary reference or air convention: {disc}")
    air = image == corners[0, 0]
    labels, count = ndimage.label(air, structure=np.ones((3,3), dtype=bool))
    outside_ids = np.unique(np.r_[labels[0], labels[-1], labels[:,0], labels[:,-1]])
    outside_ids = outside_ids[outside_ids != 0]
    outside = np.isin(labels, outside_ids)
    inside_ids = np.setdiff1d(np.arange(1, count+1), outside_ids)
    lookup = np.zeros(count+1, dtype=np.int32)
    lookup[inside_ids] = np.arange(1, len(inside_ids)+1)
    holes = lookup[labels]
    sizes = np.bincount(holes.ravel(), minlength=len(inside_ids)+1)[1:]
    metadata = dict(source=str(path), sha256=hashlib.sha256(raw).hexdigest(), variable=key,
                    shape=list(image.shape), air_value=corners[0,0], binary_values=values,
                    exterior_pixels=int(outside.sum()), hole_sizes_pixels=sizes,
                    hole_ids=list(range(1,len(sizes)+1)))
    return holes, outside, metadata


def upsample(mask, shape):
    if tuple(2*n for n in mask.shape) != shape:
        raise ValueError("incompatible native masks")
    return mask.repeat(2, axis=0).repeat(2, axis=1)


def reference_cases(holes, outside, model, file):
    count = len(model["regions"])
    nholes = int(holes.max())
    with np.load(file) as archive:
        masks = upsample(archive["masks"], holes.shape)
        cores = archive["cores"]
    if masks.max() != count or len(cores) != count:
        raise ValueError("candidate identities changed")
    # Full contour IoU is separate from the truth label of the small fixed core.
    joint = np.bincount((masks.astype(np.int64)*(nholes+1)+holes).ravel(),
                        minlength=(count+1)*(nholes+1)).reshape(count+1, nholes+1)
    inter = joint[1:,1:]
    union = joint[1:,:].sum(axis=1)[:,None]+joint[:,1:].sum(axis=0)[None,:]-inter
    iou = inter/union if inter.size else np.empty((count, nholes))
    labels = {}
    for candidate in model["regions"]:
        c = candidate["id"]
        core = upsample(cores[c-1], holes.shape)
        if not core.any() or np.any(core & (masks != c)):
            raise ValueError("fixed core inconsistent with sealed proposal")
        counts = np.bincount(holes[core], minlength=nholes+1)[1:]
        pixels = int(core.sum())
        peak = int(counts.max(initial=0))
        exterior = int(np.count_nonzero(outside & core))
        if exterior:
            truth, reason = UNCERTAIN, "touches_exterior"
        elif peak >= CFG["reference_overlap"]*pixels:
            truth, reason = HOLE, "enclosed_hole_half_or_more"
        elif peak == 0:
            truth, reason = MATERIAL, "no_enclosed_hole_overlap"
        else:
            truth, reason = UNCERTAIN, "partial_overlap"
        labels[c] = dict(truth=truth, ref_reason=reason, core_pixels=pixels, exterior_pixels=exterior,
                         peak_hole_fraction=peak/pixels, hole_overlap_pixels=counts.tolist())
    return labels, iou


def matching(candidate_ids, iou):
    if not candidate_ids or iou.shape[1] == 0:
        return []
    selected = iou[np.asarray(candidate_ids)-1]
    ok = selected >= CFG["matching_iou"]
    # A single additional match outweighs any possible total IoU difference.
    benefit = np.where(ok, min(selected.shape)+1+selected, 0.)
    rr, cc = linear_sum_assignment(benefit, maximize=True)
    return [dict(candidate=int(candidate_ids[r]), hole=int(c+1), iou=float(selected[r,c]))
            for r,c in zip(rr,cc) if ok[r,c]]


def calibration(pool):
    """Reference-definite and initially ambiguous training records, one per measured view."""
    scores = np.array([x["difference"] for x in pool])
    truths = np.array([x["truth"] for x in pool], dtype=str)
    discs = np.array([x["disc"] for x in pool], dtype=str)
    vals = np.unique(scores)
    train_discs = {c:sorted(set(discs[truths == c])) for c in CLASSES}
    counts = {c:int(np.count_nonzero(truths == c)) for c in CLASSES}
    threshold, loss = 0., None
    procedure = "zero_missing_class"
    if all(counts.values()):
        grid = np.unique(np.r_[0., vals, vals[:-1]+np.diff(vals)/2,
                               np.nextafter(vals[0], -np.inf), np.nextafter(vals[-1], np.inf)])
        def risk(t):
            rates = []
            for c in CLASSES:
                error = scores <= t if c == HOLE else scores >= t
                rates.append(np.mean([error[(truths==c) & (discs==d)].mean() for d in train_discs[c]]))
            return float(np.mean(rates))
        loss, _, threshold = min((risk(float(t)), abs(float(t)), float(t)) for t in grid)
        procedure = "other_disc_macro_balanced_error"
    halfwidth = float(np.quantile(abs(scores-threshold), CFG["uncertain_quantile"])) if len(scores) else 0.
    return dict(threshold=threshold, halfwidth=halfwidth, counts=counts, class_discs=train_discs,
                calibration_loss=loss, procedure=procedure)


def classify(raw, rule):
    fit = raw["fit"]
    if fit in ("initial_hole", "initial_material"):
        return (HOLE if fit == "initial_hole" else MATERIAL), fit
    if fit != "ambiguous" or raw["difference"] is None:
        return UNCERTAIN, "infeasible_or_missing_residual"
    margin = raw["difference"]-rule["threshold"]
    if abs(margin) <= rule["halfwidth"]:
        return UNCERTAIN, "threshold_band"
    return (HOLE if margin > 0 else MATERIAL), "scored"


def assemble_inputs():
    references = {disc:reference(disc) for disc in CFG["discs"]}
    meta = {disc:ref[2] for disc,ref in references.items()}
    bundles, pool, coverage = [], {}, []
    for disc,start,out in arcs():
        model = read(out/"model.json")
        choices = read(out/"choices.json")
        raws = {(v["case"],v["candidate"]):v for v in read(out/"raw-scores.json")}
        holes, exterior, info = references[disc]
        labels, iou = reference_cases(holes, exterior, model, out/"candidates.npz")
        regions = model["regions"]
        count = len(regions)
        nholes = len(info["hole_ids"])
        if len(raws) != len(choices)*count:
            raise ValueError(f"missing or duplicated raw scores: {out.name}")
        for ch in choices:
            if ch["offset"] != "nominal":
                continue
            for c,ref in labels.items():
                raw = raws[ch["case"],c]
                if ref["truth"] not in CLASSES or raw["fit"]!="ambiguous" or raw["difference"] is None:
                    continue
                key = (disc,start,c,ch["index"])
                record = dict(disc=disc,start=start,candidate=c,index=ch["index"],
                              truth=ref["truth"],difference=raw["difference"],
                              mode="zero" if ch["strategy"]=="zero" else "measured")
                if key in pool and pool[key] != record:
                    raise ValueError("the same physical view gave different training inputs")
                pool[key] = record
        proposed = matching(list(labels), iou)
        coverage.append(dict(disc=disc,start=start,candidates=count,holes=nholes,covered=len(proposed),
                             proposal_recall=len(proposed)/nholes if nholes else None,
                             missed_proposals=nholes-len(proposed),matched=proposed))
        meta[disc].setdefault("starts", {})[str(start)] = dict(labels=labels, mask_iou=iou)
        bundles.append((disc,start,out,model,choices,raws,labels,iou))
    return bundles, list(pool.values()), coverage, meta


def score(output):
    if sha(ROOT/"design-initial.json") != sha(SOURCE/"design.json"):
        raise ValueError("design differs from pre-exposure seal")
    verify("initial-seal.json")
    verify("choice-seal.json")
    verify("measurement-seal.json")
    bundles, pool, coverage, refs = assemble_inputs()
    folds = {}
    for holdout in [*CFG["discs"],"all_teaching"]:
        folds[holdout] = {mode:calibration([r for r in pool if r["mode"]==mode and r["disc"]!=holdout])
                          for mode in ["measured","zero"]}
    details, cases = [], []
    for disc,start,out,model,choices,raws,labels,iou in bundles:
        regions = model["regions"]
        nholes = iou.shape[1]
        for ch in choices:
            mode = "zero" if ch["strategy"]=="zero" else "measured"
            rule = folds[disc][mode]
            rec = read(out/"replays"/(ch["case"]+".json"))
            if rec["index"] != ch["index"]:
                raise ValueError("unmatched reveal")
            info = dict(case=ch["case"],disc=disc,start=start,span=CFG["initial_span"],
                        offset=ch["offset"],strategy=ch["strategy"],angle=ch["deg"],index=ch["index"],
                        exposures=int(rec["sha256"] is not None),row_sha256=rec["sha256"],
                        cue_xy=ch["cue"],cue_fit=ch["cue_fit"],fixed_fit=ch["fixed_fit"],
                        expected_sep=ch["expected_sep"],fallback=ch["fallback"],threshold=rule["threshold"],
                        halfwidth=rule["halfwidth"],arc_cpu_wall_s=model["seconds"],arc_peak_rss_kib=model["peak_rss_kib"],
                        selection_offset_wall_s=ch["seconds_shared_offset"],replay_wall_s=rec["seconds"])
            positive, abstentions = [], 0
            top = None
            for c in regions:
                cid = c["id"]
                raw = raws[ch["case"],cid]
                ref = labels[cid]
                prediction, reason = classify(raw, rule)
                if prediction==HOLE:
                    positive.append(cid)
                abstentions += int(prediction==UNCERTAIN)
                detail = dict(**info, candidate=cid, core_center=c["center"],core_radius_mm=c["radius"],
                              diameter_mm=c["diameter"], edge=c["edge"], elongated=c["elongated"],
                              projection_overlap=c["projection_overlap"], fit=raw["fit"],
                              rho_plus=raw["rho_plus"],rho_minus=raw["rho_minus"],difference=raw["difference"],
                              truth=ref["truth"],ref_reason=ref["ref_reason"],ref_peak=ref["peak_hole_fraction"],
                              prediction=prediction,decision_reason=reason)
                details.append(detail)
                if cid==1:
                    top = detail
            matches = matching(positive, iou)
            found = {m["hole"] for m in matches}
            hits = len(matches)
            cases.append(dict(**info,top_truth=top["truth"] if top else None,
                          top_prediction=top["prediction"] if top else None,
                          top_reason=top["decision_reason"] if top else "no_candidate",
                          edge=top["edge"] if top else None,elongated=top["elongated"] if top else None,
                          projection_overlap=top["projection_overlap"] if top else None,
                          candidates=len(regions),holes=nholes,positive=positive,abstained=abstentions,
                          matches=matches,missed_holes=sorted(set(range(1,nholes+1))-found),
                          tp=hits,fn=nholes-hits,fp=len(positive)-hits,recall=hits/nholes if nholes else None))
    put(output/"reference-audit.json",refs)
    put(output/"thresholds.json",folds)
    put(output/"cases.json",cases)
    write_table(output/"threshold-training.tsv",pool)
    write_table(output/"candidate-results.tsv",details)
    write_table(output/"whole-disc.tsv",cases)
    write_table(output/"proposal-coverage.tsv",coverage)
    print(f"{len(refs)} teaching references; {len(bundles)} conditions; {len(cases)} replays; "
          f"{len(details)} candidate decisions; {len(pool)} unique training records", flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=ROOT/"evaluation")
    score(parser.parse_args().output)
