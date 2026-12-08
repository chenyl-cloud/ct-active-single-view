"""Choose on saved initial measurements only; this module has no measurement broker."""
import resource
from time import perf_counter

import numpy as np

from g1.fan import FanBeam, Geometry, directions
from .common import CFG, ROOT, archive, arcs, put, read, seal, sha, verify
from .features import candidates, reconstruct, support_fit
from .hypotheses import assemble, extra_predictions, fit, project, segment_distance, status


def best(scores):
    m = np.max(scores)
    return int(np.flatnonzero(np.isclose(scores,m,rtol=0,atol=CFG["tie_atol"]))[0])


def gaps(old, grid):
    delta = abs((grid[:,None]-old+180)%360-180)
    return delta.min(axis=1)


def classify_overlap(regions, old, g):
    # A candidate is obscured if another candidate's equivalent-radius footprint overlaps
    # its own on at least half of the old views. Physical occlusion is not asserted.
    a = np.deg2rad(old)
    profiles = []
    for c in regions:
        x,y = c["center"]
        depth = g.source_origin-x*np.sin(a)+y*np.cos(a)
        middle = g.source_detector*(x*np.cos(a)+y*np.sin(a))/depth
        profiles.append((middle, g.source_detector*c["diameter"]/(2*depth)))
    for i,c in enumerate(regions):
        overlap = np.zeros(len(old),dtype=bool)
        for j,(middle,r) in enumerate(profiles):
            if i != j:
                overlap |= abs(profiles[i][0]-middle)<=profiles[i][1]+r
        c.update(overlap_fraction=overlap.mean(), projection_overlap=overlap.mean()>=.5)


def select(info, regions, entries, segments, reps, sigma, center, radius):
    angles = np.asarray(info["angles"])
    grid = angles[info["eligible"]]
    gap = gaps(angles[info["initial"]],grid)
    lookup = {(e["candidate"],*e["shift"]):i for i,e in enumerate(entries)}
    results = []
    for offset,(x,y) in CFG["offsets"].items():
        began = perf_counter()
        gap_best=best(gap)
        scores = {"gap":gap}
        reasons = {}
        if regions:
            top = regions[0]
            idx = lookup[1,x,y]
            entry=entries[idx]
            point=np.array(entry["center"])
            if entry["valid"]:
                radial = point-center
                if top["boundary_gap_mm"] + np.linalg.norm(np.array(top["center"])-center)-np.linalg.norm(radial) <= CFG["edge_gap_mm"] and np.linalg.norm(radial)>1e-12:
                    axis=np.array([-radial[1],radial[0]])/np.linalg.norm(radial)
                elif top["elongated"]:
                    axis=np.array(top["major"])
                else:
                    axis=None
                if axis is not None:
                    align=[]
                    for angle in grid:
                        ray=point+info["geometry"]["distanceSourceOrigin"]*directions(angle)[1]
                        align.append(abs(np.dot(axis,ray))/np.linalg.norm(ray))
                    scores["tangent"]=np.array(align)
                else:
                    reasons["tangent"]="direction_unreliable"
                if (idx,0) in reps and (idx,1) in reps:
                    scores["single"]=np.sqrt(np.mean((reps[idx,0]-reps[idx,1])**2,axis=1))/sigma
                else:
                    reasons["single"]="infeasible_pair"
                family=[lookup[1,x+dx,y+dy] for dx,dy in CFG["location_family"]]
                plus=[segments[i,0] for i in family if (i,0) in segments]
                minus=[segments[i,1] for i in family if (i,1) in segments]
                if plus and minus:
                    scores["multi"]=np.minimum.reduce([segment_distance(p,m) for p in plus for m in minus])/sigma
                else:
                    reasons["multi"]="empty_class"
            else:
                reasons=dict.fromkeys(["single","multi","tangent"],"cue_outside")
        elapsed = perf_counter()-began
        for policy in CFG["strategies"]:
            reason=None
            j=None
            if not regions:
                reason="no_candidate"
            elif policy!="zero":
                curve=scores.get(policy)
                if curve is None or (policy in ("single","multi") and np.ptp(curve)<=CFG["tie_atol"]):
                    reason=reasons.get(policy,"all_angles_tied")
                    j=gap_best
                else:
                    j=best(curve)
            sep_curve=scores.get("multi" if policy=="multi" else "single")
            expected=sep_curve[j] if j is not None and sep_curve is not None else None
            results.append(dict(offset=offset, strategy=policy,
                case=f'{info["disc"]}-{info["start"]:03d}-{offset}-{policy}',
                top=1 if regions else None, cue=entries[lookup[1,x,y]]["center"] if regions else None,
                cue_fit=status(entries[lookup[1,x,y]]) if regions else "no_candidate",
                fixed_fit=status(entries[lookup[1,0,0]]) if regions else "no_candidate",
                index=None if j is None else info["eligible"][j], deg=None if j is None else grid[j],
                fallback=reason if j is not None else None, skip=reason if j is None else None,
                scores=None if policy not in scores else scores[policy].tolist(),
                expected_sep=expected, numerical_feasible_upper=expected if policy=="multi" else None,
                certified_lower=0. if policy=="multi" and expected is not None else None,
                seconds_shared_offset=elapsed))
    return results


def arc(out):
    start_time=perf_counter()
    info=read(out/"input.json")
    obs=np.load(out/"initial.npz")["sinogram"]
    if __import__("hashlib").sha256(obs.tobytes()).hexdigest()!=info["sha256_initial"]:
        raise ValueError("old measurement fingerprint")
    op=FanBeam(Geometry.from_mat_fields(info["geometry"]),CFG["n"])
    angles=np.array(info["angles"])
    old=angles[info["initial"]]
    geo,edge_error=support_fit(op,old,obs)
    xx,yy=np.meshgrid(op.x,op.y)
    support=np.hypot(xx-geo[0],yy-geo[1])<=geo[2]
    image,history=reconstruct(op,old,obs,support)
    regions,rejected,masks,cores=candidates(op,image,geo[:2],geo[2])
    classify_overlap(regions,old,op.geometry)
    entries,basis=assemble(op,image,support,regions)
    base,resp=project(op,image,basis,np.r_[old,angles[info["eligible"]]])
    old_rms=np.sqrt(np.mean((base[:len(old)]-obs)**2))
    d2=np.diff(obs,n=2,axis=1)
    sigma_raw=np.median(abs(d2-np.median(d2)))/(.67448975*np.sqrt(6))
    sigma=np.clip(sigma_raw,*CFG["sigma_clip"])
    tol=np.hypot(old_rms,CFG["tol_sigma"]*sigma)
    fit(entries,base,resp,obs,tol)
    seg,rep=extra_predictions(entries,base,resp,len(old))
    choices=select(info,regions,entries,seg,rep,sigma,geo[:2],geo[2])
    nominal=[i for i,e in enumerate(entries) if e["shift"]==[0,0]]
    saved=np.full((len(nominal),2,2,len(info["eligible"]),op.geometry.detectors),np.nan)
    for c,i in enumerate(nominal):
        regions[c]["fit"]=status(entries[i])
        regions[c]["old_rms"]=[f["rms"] for f in entries[i]["fit"]]
        for h in (0,1):
            if (i,h) in seg:
                saved[c,h]=seg[i,h]
    # Reconstruct the two nominal objects at their best old fits for case inspection.
    exemplars=np.empty((0,op.n,op.n))
    if nominal:
        i=nominal[0]
        exemplars=np.array([image+(basis[:,3*i+h]+entries[i]["fit"][h]["t"]*basis[:,3*i+2]
                                   ).toarray().reshape(image.shape) for h in (0,1)])
    archive(out/"candidates.npz",image=image,masks=masks,cores=cores,support=support,
            top_explanations=exemplars,old_prediction=base[:len(old)])
    archive(out/"nominal-predictions.npz",segments=saved)
    put(out/"model.json",dict(regions=regions,rejected=rejected,locations=entries,
        support=geo,edge_rmse_bins=edge_error,old_rms=old_rms,sigma=sigma,sigma_raw=sigma_raw,
        tolerance_rms=tol,sirt_history=history,seconds=perf_counter()-start_time,
        peak_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
    put(out/"choices.json",choices)
    print(f"{out.name} candidates={len(regions)} old_rms={old_rms:.5f} seconds={perf_counter()-start_time:.1f}",flush=True)


def main():
    verify("initial-seal.json")
    names=["choices.json","model.json","candidates.npz","nominal-predictions.npz"]
    paths=[]
    for _,_,out in arcs():
        paths+= [out/n for n in names]
        if not (out/"choices.json").exists():
            arc(out)
    seal("choice-seal.json",paths+[ROOT/"initial-seal.json",ROOT/"design-initial.json"])


if __name__=="__main__":
    main()
