"""Validation on sealed initial arrays; independently solve the finite projected segment problem."""
import argparse
from collections import Counter
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.optimize import lsq_linear

from g1.fan import FanBeam, Geometry, circle_lengths
from .common import CFG, ROOT, archive, arcs, put, read, verify
from .hypotheses import assemble, project


def feasible_distance(p, q, sigma):
    """Cross-check the analytic selector using bounded variable least squares."""
    p0,p1=p
    q0,q1=q
    ds=[]
    for a,b,c,d in zip(p0,p1,q0,q1):
        matrix=np.column_stack((b-a,c-d))
        solution=lsq_linear(matrix,c-a,bounds=(0.,1.),method="bvls",tol=1e-12,max_iter=50)
        if not solution.success or np.any(solution.x < -1e-12) or np.any(solution.x>1+1e-12):
            raise ArithmeticError("no feasible BVLS solution")
        ds.append(np.linalg.norm(matrix@solution.x-(c-a))/(np.sqrt(len(c))*sigma))
    return np.array(ds)


def clipped_projection(row, segment):
    start,end=segment
    v=end-start
    t=np.clip(np.dot(row-start,v)/np.dot(v,v),0,1) if v.any() else 0.
    return start+t*v


def example(target, out, info, model, op, grid, seg, reps, lookup, choices, cases, archive_data):
    target.mkdir(parents=True,exist_ok=True)
    policies={r["strategy"]:r for r in choices if r["offset"]=="nominal"}
    ch=policies["multi"]
    case=cases[ch["case"]]
    index=info["eligible"].index(ch["index"])
    row=np.fromfile(out/"replays"/(ch["case"]+".f64"),dtype="<f8")
    k=lookup[1,0,0]
    nearest=np.stack([clipped_projection(row,seg[k,h][:,index]) for h in (0,1)])
    regional=model["regions"][0]
    rho=np.sqrt(np.mean((row-nearest)**2,axis=1))/model["sigma"]
    raw=next(r for r in read(out/"raw-scores.json") if r["case"]==ch["case"] and r["candidate"]==1)
    if not np.allclose(rho,[raw["rho_plus"],raw["rho_minus"]],atol=1e-12):
        raise ValueError("example residual not reproduced")
    saved=np.stack([reps[k,h] for h in (0,1)])
    if not np.allclose(op.forward(archive_data["top_explanations"][0],grid),saved[0],atol=2e-12):
        raise ValueError("failed G1 image-to-view comparison")
    if not np.allclose(op.forward(archive_data["top_explanations"][1],grid),saved[1],atol=2e-12):
        raise ValueError("failed G1 image-to-view comparison")
    path=target/"case.npz"
    if not path.exists():
        archive(path,image=archive_data["image"],fixed_core=archive_data["cores"][0],
                component=(archive_data["masks"]==1),explanations=archive_data["top_explanations"],
                detector_mm=op.geometry.detector_mm,grid_deg=grid,old_fitted_projections=saved,
                single_curve=np.array(policies["single"]["scores"]),multi_curve=np.array(ch["scores"]),
                nominal_segment_endpoints=np.stack([seg[k,h] for h in (0,1)]),new_measurement=row,
                closest_plus_minus=nearest,x_mm=op.x,y_mm=op.y)
    summary=dict(case=ch["case"],disc=case["disc"],start=case["start"],candidate=1,
        choose="first fixed ambiguous top-1 in predeclared disc/start order; nominal multi-position policy",
        angle=ch["deg"],index=ch["index"],single_angle=policies["single"]["deg"],initial_span=CFG["initial_span"],
        core_xy_mm=regional["center"],core_radius_mm=regional["radius"],candidate_diameter_mm=regional["diameter"],
        pixel_mm=op.dx,mu_per_mm=CFG["mu"],sigma=model["sigma"],old_rms_plus_minus=regional["old_rms"],
        old_tolerance=model["tolerance_rms"],rho_plus=rho[0],rho_minus=rho[1],difference=rho[1]-rho[0],
        threshold=case["threshold"],halfwidth=case["halfwidth"],top_truth=case["top_truth"],
        top_prediction=case["top_prediction"],raw_row_sha256=case["row_sha256"],whole_disc_matches=case["matches"])
    put(target/"case.json",summary)


def control(geometry,output):
    first_angle,last_angle=CFG["reach_deg"]
    angles=np.arange(first_angle,last_angle+1,CFG["new_grid_deg"],dtype=float)
    # Uniform circular support and a centered isolated circular void. Source, detector
    # and object are rotationally symmetric about the isocenter across views.
    material=circle_lengths(geometry,angles,(0.,0.),35.)*CFG["mu"]
    with_hole=material-circle_lengths(geometry,angles,(0.,0.),3.)*CFG["mu"]
    separation=np.sqrt(np.mean((material-with_hole)**2,axis=1))
    spread=float(np.ptp(separation))
    if spread>1e-12 or np.max(np.ptp(with_hole,axis=0))>1e-12:
        raise ValueError("axisymmetric control varied across angles")
    p=output/"ideal-circle.npz"
    if not p.exists():
        archive(p,angles_deg=angles,detector_mm=geometry.detector_mm,material=material,
                with_centered_hole=with_hole,rms_difference=separation)
    return dict(angles=len(angles),range_deg=CFG["reach_deg"],angle_step=CFG["new_grid_deg"],
                background_radius_mm=35.,hole_radius_mm=3.,rms_difference=separation[0],
                angle_range_rms=spread,all_tied=True,additional_measurements=0)


def main(output):
    started=perf_counter()
    verify("choice-seal.json")
    cases={c["case"]:c for c in read(ROOT/"evaluation"/"cases.json")}
    first=None
    counts=Counter()
    maximum_old_error=maximum_upper_difference=maximum_single_difference=0.
    geometry=None
    for disc,start,out in arcs():
        info=read(out/"input.json")
        model=read(out/"model.json")
        regions=model["regions"]
        if not regions:
            continue
        choices=read(out/"choices.json")
        with np.load(out/"candidates.npz") as f:
            archive_data={key:f[key] for key in ["image","cores","support","masks","top_explanations"]}
        with np.load(out/"initial.npz") as f:
            obs=f["sinogram"]
        geometry=Geometry.from_mat_fields(info["geometry"])
        op=FanBeam(geometry,CFG["n"])
        entries,basis=assemble(op,archive_data["image"],archive_data["support"],regions)
        grid=np.array(info["angles"])[info["eligible"]]
        old=np.array(info["angles"])[info["initial"]]
        base,series=project(op,archive_data["image"],basis,np.r_[old,grid])
        cut=len(old)
        segments,reps,lookup={},{},{}
        sigma=model["sigma"]
        for k,(e,saved) in enumerate(zip(entries, model["locations"],strict=True)):
            if any(e[key]!=saved[key] for key in e):
                raise ValueError("location model binding changed")
            lookup[(e["candidate"],*e["shift"])]=k
            for h,fit in enumerate(saved["fit"]):
                old_pred=base[:cut]+series[k,h,:cut]
                vec=series[k,2,:cut]
                rms=np.sqrt(np.mean((old_pred+fit["t"]*vec-obs)**2))
                counts["valid_location_class_fits"]+=1
                maximum_old_error=max(maximum_old_error,abs(rms-fit["rms"]))
                if not np.isclose(rms,fit["rms"],atol=3e-13,rtol=1e-10):
                    raise ArithmeticError("old-fit residual mismatch")
                if (rms<=model["tolerance_rms"]) != (fit["bounds"] is not None):
                    raise ArithmeticError("feasibility mismatch")
                if fit["bounds"] is None:
                    continue
                for t in fit["bounds"]:
                    if not -1.-1e-12<=t<=1.+1e-12:
                        raise ArithmeticError("invalid nuisance coefficient")
                    if np.sqrt(np.mean((old_pred+t*vec-obs)**2))>model["tolerance_rms"]+1e-11:
                        raise ArithmeticError("endpoint violates old RMS")
                counts["feasible_intervals"]+=1
                extra=base[cut:]+series[k,h,cut:]
                v=series[k,2,cut:]
                segments[k,h]=np.stack([extra+t*v for t in fit["bounds"]])
                reps[k,h]=extra+fit["t"]*v
        cached={}
        for ch in choices:
            x,y=CFG["offsets"][ch["offset"]]
            k=lookup[1,x,y]
            if ch["strategy"]=="single" and ch["scores"] is not None:
                single=np.sqrt(np.mean((reps[k,0]-reps[k,1])**2,axis=1))/sigma
                maximum_single_difference=max(maximum_single_difference,float(np.max(abs(single-ch["scores"]))))
            if ch["strategy"]!="multi" or ch["scores"] is None:
                continue
            family=[lookup[1,x+i,y+j] for i,j in CFG["location_family"]]
            pairs=[]
            for i in family:
                for j in family:
                    if (i,0) in segments and (j,1) in segments:
                        if (i,j) not in cached:
                            cached[i,j]=feasible_distance(segments[i,0],segments[j,1],sigma)
                        pairs.append(cached[i,j])
            curve=np.min(pairs,axis=0)
            delta=float(np.max(abs(curve-ch["scores"])))
            maximum_upper_difference=max(maximum_upper_difference,delta)
            if delta>1e-8:
                raise ArithmeticError("alternate finite-position solver disagrees")
            counts["multi_curves_checked"]+=1
            counts["multi_angle_scores_checked"]+=len(curve)
        counts["independent_bvls_fits"]+=len(cached)*len(grid)
        if first is None and regions[0]["fit"]=="ambiguous":
            example(output/"example",out,info,model,op,grid,segments,reps,lookup,choices,cases,archive_data)
            first=out.name
    if maximum_single_difference>1e-10:
        raise ArithmeticError("single-position projection discrepancy")
    results=dict(first_example=first,counts=dict(counts),max_old_rms_abs_error=maximum_old_error,
        max_single_curve_abs_error=maximum_single_difference,
        max_multi_curve_abs_error=maximum_upper_difference,certified_separation_lower_bound=0.,
        scope="finite enumerated locations and one bounded annular coefficient per class; no continuous certificate",
        negative_control=control(geometry,output),seconds=perf_counter()-started)
    path=output/"finite-model-audit.json"
    if path.exists():
        results["seconds"]=read(path)["seconds"]
    put(path,results)
    print(counts,"max separation discrepancy",maximum_upper_difference,flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser()
    parser.add_argument("--output",type=Path,default=ROOT)
    main(parser.parse_args().output)
