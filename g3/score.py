"""Single blinded G3 score using the frozen teaching thresholds and published test masks.

'prepare' commits all candidate decisions without opening the data archive. 'score'
obtains each named reference after the decision seal and publishes one evaluation.
"""
import argparse
from contextlib import contextmanager
import fcntl
import hashlib
import io
from pathlib import Path
import zipfile
import zlib

import numpy as np
from scipy import ndimage
from scipy.io import loadmat

from g1.replay import stamp
from g2 import statistics
from g2.common import CFG, put, put_bytes, read, sha
from g2.score import HOLE, UNCERTAIN, classify, matching, reference_cases, write_table
from .replay import FROZEN, FREEZE_SHA

RUN = Path("runs/G3-001")
PUBLISHED_MD5 = "d3ec3cac33ee3872329a466b19ae8146"
ROSTER = tuple(f"{level:02d}{letter}" for level in range(1, 8) for letter in "abc")
REQUIRED_SOURCES = {"g3/score.py", "g2/score.py", "g2/statistics.py", "g2/common.py", "g2/design.json"}


@contextmanager
def exclusive(root):
    with (root / "scorer.lock").open("a") as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        yield


def check_inputs(root):
    lock = read(root / "scoring-source-lock.json")
    if sha(FROZEN) != FREEZE_SHA or lock["freeze_sha256"] != FREEZE_SHA:
        raise ValueError("frozen G2 method mismatch")
    if not REQUIRED_SOURCES <= set(lock["sources"]):
        raise ValueError("incomplete scoring code lock")
    for path, digest in lock["sources"].items():
        if sha(path) != digest:
            raise ValueError(f"scoring source changed: {path}")
    frozen = read(FROZEN)
    for name, digest in frozen["scoring_code_sha256"].items():
        if sha(Path("g2") / name) != digest:
            raise ValueError(f"G2 scoring method differs: {name}")
    if frozen["design"] != CFG:
        raise ValueError("frozen design changed")
    ingest = read(root / "ingest.json")
    if set(ingest["discs"]) != set(ROSTER) or ingest["archive_md5"] != PUBLISHED_MD5:
        raise ValueError("unverified archive or unexpected held-out cohort")
    manifests = {}
    for name in ["initial-seal", "choice-seal", "measurement-seal"]:
        path = root / (name + ".json")
        manifest = read(path)
        for rel, digest in manifest.items():
            if sha(root / rel) != digest:
                raise ValueError(f"sealed data changed: {name} {rel}")
        manifests[name] = set(manifest)
    return frozen, ingest, manifests


def fingerprint(root):
    names = ["scoring-source-lock.json", "ingest.json", "initial-seal.json",
             "choice-seal.json", "measurement-seal.json"]
    return {name:sha(root / name) for name in names}


def gather_decisions(root, discs, rules, manifests=None):
    decisions = []
    for disc in discs:
        for start in CFG["starts_deg"]:
            dirname = f"{disc}-{start:03d}"
            out = root / dirname
            if manifests is not None:
                for name, files in (
                    ("choice-seal", ("model.json", "choices.json", "candidates.npz")),
                    ("measurement-seal", ("raw-scores.json",)),
                ):
                    if any(f"{dirname}/{f}" not in manifests[name] for f in files):
                        raise ValueError(f"missing sealed files for {dirname}")
            model = read(out / "model.json")
            regions = model["regions"]
            choices = read(out / "choices.json")
            expected = {(m, o) for m in CFG["strategies"] for o in CFG["offsets"]}
            if {(c["strategy"], c["offset"]) for c in choices} != expected or len(choices) != len(expected):
                raise ValueError(f"missing policy/offset: {dirname}")
            raw_rows = read(out / "raw-scores.json")
            raw = {(r["case"], r["candidate"]):r for r in raw_rows}
            if len(raw) != len(raw_rows) or len(raw) != len(choices)*len(regions):
                raise ValueError(f"duplicated or missing candidate scores: {dirname}")
            for choice in choices:
                name = choice["case"]
                record = out / "replays" / (name + ".json")
                if manifests is not None and record.relative_to(root).as_posix() not in manifests["measurement-seal"]:
                    raise ValueError(f"unsealed replay record: {name}")
                rec = read(record)
                if rec["index"] != choice["index"] or (choice["index"] is None) != (rec["sha256"] is None):
                    raise ValueError(f"unexpected exposure: {name}")
                mode = "zero" if choice["strategy"] == "zero" else "measured"
                rule = rules[mode]
                header = dict(case=name, disc=disc, start=start, span=CFG["initial_span"],
                    offset=choice["offset"], strategy=choice["strategy"], angle=choice["deg"],
                    index=choice["index"], exposures=int(rec["sha256"] is not None), row_sha256=rec["sha256"],
                    cue_xy=choice["cue"], cue_fit=choice["cue_fit"], fixed_fit=choice["fixed_fit"],
                    expected_sep=choice["expected_sep"], fallback=choice["fallback"],
                    threshold=rule["threshold"], halfwidth=rule["halfwidth"],
                    arc_cpu_wall_s=model["seconds"], arc_peak_rss_kib=model["peak_rss_kib"],
                    selection_offset_wall_s=choice["seconds_shared_offset"], replay_wall_s=rec["seconds"])
                candidates = []
                for region in regions:
                    cid = region["id"]
                    r = raw[name, cid]
                    prediction, reason = classify(r, rule)
                    candidates.append(dict(candidate=cid, core_center=region["center"], core_radius_mm=region["radius"],
                        diameter_mm=region["diameter"], edge=region["edge"], elongated=region["elongated"],
                        projection_overlap=region["projection_overlap"], fit=r["fit"],
                        rho_plus=r["rho_plus"], rho_minus=r["rho_minus"], difference=r["difference"],
                        prediction=prediction, decision_reason=reason))
                decisions.append(dict(header=header, candidates=candidates))
    names = {r["header"]["case"] for r in decisions}
    if len(names) != len(decisions):
        raise ValueError("reused case identity")
    return decisions


def prepare(root):
    frozen, _, manifests = check_inputs(root)
    inputs = fingerprint(root)
    decisions = gather_decisions(root, ROSTER, frozen["parameters_all_five"], manifests)
    path = root / "fixed-decisions.json"
    put(path, decisions)
    seal = dict(inputs=inputs, decisions_sha256=sha(path), draft_sha256=FREEZE_SHA,
                cases=len(decisions), candidate_decisions=sum(len(r["candidates"]) for r in decisions))
    put(root / "prediction-seal.json", seal)
    print(f"committed {seal['cases']} replay decisions and {seal['candidate_decisions']} candidate calls", flush=True)


def decode_reference(raw, source):
    """Mirror the frozen binary full-angle segmentation rule; preserve component IDs."""
    mat = loadmat(io.BytesIO(raw))
    images = [(k, v) for k, v in mat.items() if not k.startswith("_") and v.shape == (512,512)]
    if len(images) != 1:
        raise ValueError(f"unexpected 512x512 reference layout: {source}")
    key, image = images[0]
    corners = image[np.ix_([0,-1], [0,-1])]
    values = np.unique(image)
    if len(values) != 2 or not np.all(corners == corners[0,0]):
        raise ValueError(f"invalid binary reference: {source}")
    labels, components = ndimage.label(image == corners[0,0], structure=np.ones((3,3), dtype=bool))
    edge = np.unique(np.r_[labels[0], labels[-1], labels[:,0], labels[:,-1]])
    exterior_ids = edge[edge != 0]
    outside = np.isin(labels, exterior_ids)
    interior = np.setdiff1d(np.arange(1,components+1), exterior_ids)
    lookup = np.zeros(components+1, dtype=np.int32)
    lookup[interior] = np.arange(1,len(interior)+1)
    holes = lookup[labels]
    sizes = np.bincount(holes.ravel(), minlength=len(interior)+1)[1:]
    return holes, outside, dict(source=source, sha256=hashlib.sha256(raw).hexdigest(), variable=key,
        shape=list(image.shape), air_value=corners[0,0], binary_values=values,
        exterior_pixels=int(outside.sum()), hole_sizes_pixels=sizes, hole_ids=list(range(1,len(sizes)+1)))


def read_references(root, ingest, archive):
    refs = {}
    path = Path(ingest["archive_path"])
    entries = ingest["discs"]
    members = [entries[d]["reference_member"] for d in ROSTER]
    if len(set(members)) != len(ROSTER):
        raise ValueError("test discs must have distinct official full references")
    for disc, member in zip(ROSTER, members):
        name = Path(member).name
        expected = f"htc2022_{disc}_recon_fbp_seg.mat"
        if expected.casefold() != name.casefold():
            raise ValueError(f"member does not match its disc: {member}")
        # This cache enables same-lock recovery after a scoring-only interruption,
        # without rereading an official reference or changing its frozen decisions.
        cached = root / "reference-material" / name
        crc = archive.getinfo(member).CRC
        if cached.exists():
            raw = cached.read_bytes()
        else:
            raw = archive.read(member)
            put_bytes(cached, raw)
        if zlib.crc32(raw) != crc:
            raise ValueError(f"cached reference CRC mismatch: {member}")
        refs[disc] = decode_reference(raw, str(path) + "!" + member)
    return refs


def labelled_rows(root, records, refs):
    cases, details, proposal = [], [], []
    labels_by_arc = {}
    for disc, (holes, outside, meta) in refs.items():
        meta["starts"] = {}
        nholes = len(meta["hole_ids"])
        for start in CFG["starts_deg"]:
            out = root / f"{disc}-{start:03d}"
            model = read(out / "model.json")
            labels, iou = reference_cases(holes, outside, model, out / "candidates.npz")
            matches = matching(list(labels), iou)
            proposal.append(dict(disc=disc, start=start, candidates=len(labels), holes=nholes,
                covered=len(matches), proposal_recall=len(matches)/nholes if nholes else None,
                missed_proposals=nholes-len(matches), matched=matches))
            labels_by_arc[disc,start] = labels, iou
            meta["starts"][str(start)] = dict(labels=labels, mask_iou=iou)
    for record in records:
        header, candidates = record["header"], record["candidates"]
        labels, iou = labels_by_arc[header["disc"],header["start"]]
        positives = []
        abstained = 0
        top = None
        for c in candidates:
            cid = c["candidate"]
            ref = labels[cid]
            row = dict(**header, **c, truth=ref["truth"], ref_reason=ref["ref_reason"],
                       ref_peak=ref["peak_hole_fraction"])
            details.append(row)
            if c["prediction"] == HOLE:
                positives.append(cid)
            abstained += int(c["prediction"] == UNCERTAIN)
            if cid == 1:
                top = row
        matches = matching(positives, iou)
        hits = len(matches)
        nholes = iou.shape[1]
        found = {m["hole"] for m in matches}
        cases.append(dict(**header, top_truth=top["truth"] if top else None,
            top_prediction=top["prediction"] if top else None,
            top_reason=top["decision_reason"] if top else "no_candidate",
            edge=top["edge"] if top else None, elongated=top["elongated"] if top else None,
            projection_overlap=top["projection_overlap"] if top else None, candidates=len(candidates),
            holes=nholes, positive=positives, abstained=abstained, matches=matches,
            missed_holes=sorted(set(range(1,nholes+1))-found), tp=hits, fn=nholes-hits,
            fp=len(positives)-hits, recall=hits/nholes if nholes else None))
    return cases, details, proposal


def output_results(output, cases, details, proposal, refs, rules):
    put(output / "reference-audit.json", {disc:meta for disc,(_,_,meta) in refs.items()})
    put(output / "thresholds.json", rules)
    put(output / "cases.json", cases)
    write_table(output / "whole-disc.tsv", cases)
    write_table(output / "proposal-coverage.tsv", proposal)
    if details:
        write_table(output / "candidate-results.tsv", details)
    else:
        head = list(cases[0])[:list(cases[0]).index("top_truth")]
        columns = head + ["candidate","core_center","core_radius_mm","diameter_mm","edge","elongated",
            "projection_overlap","fit","rho_plus","rho_minus","difference","prediction","decision_reason",
            "truth","ref_reason","ref_peak"]
        put_bytes(output / "candidate-results.tsv", ("\t".join(columns)+"\n").encode())
    # The frozen statistics module only needs its disc roster substituted. It then
    # computes all classifiers, paired disc resamples, offsets and strata unchanged.
    original = statistics.DISCS
    try:
        statistics.DISCS = list(refs)
        statistics.summarize(output)
    finally:
        statistics.DISCS = original
    statistics.primary_set(cases)
    per_case = {r["case"]:r for r in cases}
    eligible = [dict(r, common_across_five=per_case[r["case"]]["common"]) for r in details
                if r["candidate"] == 1 and per_case[r["case"]]["eligible"]]
    if eligible:
        write_table(output / "eligible-top1.tsv", eligible)
    else:
        header = (output / "candidate-results.tsv").read_text().splitlines()[0]
        put_bytes(output / "eligible-top1.tsv", (header+"\tcommon_across_five\n").encode())


def score(root):
    frozen, ingest, _ = check_inputs(root)
    pred_path = root / "prediction-seal.json"
    seal = read(pred_path)
    decisions_path = root / "fixed-decisions.json"
    if (seal["inputs"] != fingerprint(root) or seal["draft_sha256"] != FREEZE_SHA or
            seal["decisions_sha256"] != sha(decisions_path)):
        raise ValueError("frozen decisions are no longer bound to this archive and these exposures")
    finished = root / "score-seal.json"
    if finished.exists():
        stored = read(finished)
        if stored["prediction_seal_sha256"] != sha(pred_path):
            raise ValueError("evaluation was already completed with a different prediction seal")
        for name,digest in stored["evaluation"].items():
            if sha(root / "evaluation" / name) != digest:
                raise ValueError(f"sealed score changed: {name}")
        print("evaluation already complete; output checksums verified", flush=True)
        return
    decisions = read(decisions_path)
    path = Path(ingest["archive_path"])
    if sha(path) != ingest["archive_sha256"]:
        raise ValueError("test archive changed since official checksum verification")
    begin = root / "reference-start.json"
    binding = dict(prediction_seal_sha256=sha(pred_path), fixed_decisions_sha256=sha(decisions_path),
                   measurement_seal_sha256=seal["inputs"]["measurement-seal.json"],
                   source_lock_sha256=seal["inputs"]["scoring-source-lock.json"],
                   archive_sha256=ingest["archive_sha256"])
    if not begin.exists():
        put(begin, dict(utc=stamp(), **binding))
    if any(read(begin)[key] != val for key,val in binding.items()):
        raise ValueError("interrupted score has different sealed inputs")
    with zipfile.ZipFile(path) as archive:
        refs = read_references(root, ingest, archive)
    output = root / "evaluation"
    cases, details, proposal = labelled_rows(root, decisions, refs)
    output_results(output, cases, details, proposal, refs, frozen["parameters_all_five"])
    files = {p.name:sha(p) for p in sorted(output.iterdir()) if p.is_file()}
    put(finished, dict(utc=stamp(), prediction_seal_sha256=sha(pred_path), reference_start_sha256=sha(begin),
                       evaluation=files, references=len(refs), cases=len(cases), candidates=len(details)))
    print(f"single G3 evaluation sealed: {len(refs)} discs, {len(cases)} cases, {len(details)} candidate calls",flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("phase", choices=["prepare","score"])
    parser.add_argument("--run", type=Path, default=RUN)
    args = parser.parse_args()
    with exclusive(args.run):
        if args.phase == "prepare":
            prepare(args.run)
        else:
            score(args.run)
