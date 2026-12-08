"""Finite locations, two constrained affine image families per admissible location."""
import numpy as np
from scipy.sparse import coo_matrix

from .common import CFG
from .features import matrix


def positions(candidate):
    coords = {(0,0)}
    if candidate["id"] == 1:
        for x,y in CFG["offsets"].values():
            for dx,dy in CFG["location_family"]:
                coords.add((x+dx,y+dy))
    return sorted(coords)


def assemble(op, image, support, regions):
    xx, yy = np.meshgrid(op.x, op.y)
    entries, rows, cols, vals = [], [], [], []
    cap = CFG["mu_cap_ratio"]*CFG["mu"]
    for c in regions:
        u = np.asarray(c["major"])
        v = np.array([-u[1],u[0]])
        for x,y in positions(c):
            k = len(entries)
            center = np.asarray(c["center"])+(x*u+y*v)*c["diameter"]/4
            r = np.hypot(xx-center[0], yy-center[1])
            core = r <= c["radius"]+1e-12
            valid = (core.any() and not np.any(core & ~support)
                     and max(abs(center)) + c["radius"] < op.geometry.fov/2)
            entry = dict(candidate=c["id"], shift=[x,y], center=center.tolist(), valid=bool(valid))
            entries.append(entry)
            if not valid:
                continue
            # Both classes have the same bounded boundary adjustment, concentrated near the core.
            ring = (r > c["radius"]+1e-12) & (r <= c["radius"]+min(4., .3*c["diameter"]+.6)) & support
            pix = np.flatnonzero(core)
            for h,level in enumerate([CFG["hole_mu"],CFG["material_mu"]]):
                rows.append(pix)
                cols.append(np.full(len(pix),3*k+h))
                vals.append(level*CFG["mu"]-image.ravel()[pix])
            pix = np.flatnonzero(ring)
            amp = np.minimum.reduce([image.ravel()[pix], cap-image.ravel()[pix],
                                     np.full(len(pix),CFG["annulus_scale"]*CFG["mu"])])
            rows.append(pix)
            cols.append(np.full(len(pix),3*k+2))
            vals.append(amp)
    if not rows:
        return entries, coo_matrix((op.n**2,3*len(entries))).tocsr()
    basis = coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),
                       shape=(op.n**2,3*len(entries))).tocsr()
    basis.eliminate_zeros()
    return entries, basis


def project(op, image, basis, angles):
    # Each sparse view is assembled from the G1 Joseph weights and then discarded.
    nloc = basis.shape[1]//3
    base = np.empty((len(angles),op.geometry.detectors))
    response = np.empty((nloc,3,len(angles),op.geometry.detectors))
    for i,a in enumerate(angles):
        mat = matrix(op,a)
        base[i] = mat@image.ravel()
        if nloc:
            response[:,:,i,:] = (mat@basis).toarray().T.reshape(nloc,3,-1)
    original = op.forward(image, [angles[0]])[0]
    if not np.allclose(original,base[0],atol=2e-12,rtol=1e-12):
        raise ValueError("sparse operator differs from G1")
    return base, response


def interval(diff, direction, tolerance):
    a = np.mean(direction**2)
    b = np.mean(diff*direction)
    c = np.mean(diff**2)
    t = np.clip(-b/a,-1,1) if a > 1e-20 else 0.
    old = np.sqrt(max(0., a*t*t+2*b*t+c))
    bounds = None
    if old <= tolerance:
        if a <= 1e-20:
            bounds = [-1.,1.]
        else:
            delta = np.sqrt(max(0.,b*b-a*(c-tolerance*tolerance)))
            bounds = [max(-1.,(-b-delta)/a), min(1.,(-b+delta)/a)]
            if bounds[0] > bounds[1]+1e-10:
                raise ArithmeticError("quadratic feasibility inconsistent")
    return dict(rms=old, t=t, bounds=bounds, quadratic=[a,b,c])


def fit(entries, base, response, obs, tol):
    old = slice(0,len(obs))
    for k,e in enumerate(entries):
        if not e["valid"]:
            e["fit"] = []
            continue
        e["fit"] = [interval(base[old]+response[k,h,old]-obs, response[k,2,old],tol)
                    for h in (0,1)]


def status(entry):
    if not entry["valid"]:
        return "outside"
    p,m = [f["bounds"] is not None for f in entry["fit"]]
    return {(True,True):"ambiguous",(True,False):"initial_hole",(False,True):"initial_material",
            (False,False):"calibration_failure"}[p,m]


def distance_to_segment(obs, seg):
    start, end = seg
    v = end-start
    a = np.sum(v*v,axis=-1)
    t = np.divide(np.sum((obs-start)*v,axis=-1),a,out=np.zeros_like(a),where=a>1e-20)
    d = start+np.clip(t,0,1)[...,None]*v-obs
    return np.sqrt(np.mean(d*d,axis=-1))


def segment_distance(plus, minus):
    # Edges of the unit square and its unconstrained interior minimizer.
    p,p1 = plus
    q,q1 = minus
    u,v,w = p1-p,q1-q,p-q
    dot = lambda a,b: np.sum(a*b,axis=-1)
    a,b,c,d,e = dot(u,u),dot(u,v),dot(v,v),dot(u,w),dot(v,w)
    den = a*c-b*b
    regular = den > np.maximum(1e-30,1e-14*a*c)
    s = np.divide(b*e-c*d,den,out=np.zeros_like(a),where=regular)
    t = np.divide(a*e-b*d,den,out=np.zeros_like(a),where=regular)
    interior = regular & (s>=0)&(s<=1)&(t>=0)&(t<=1)
    trial = np.sqrt(np.mean((w+s[:,None]*u-t[:,None]*v)**2,axis=-1))
    return np.minimum.reduce([distance_to_segment(p,minus),distance_to_segment(p1,minus),
                              distance_to_segment(q,plus),distance_to_segment(q1,plus),
                              np.where(interior,trial,np.inf)])


def extra_predictions(entries, base, resp, old_count):
    base = base[old_count:]
    resp = resp[:,:,old_count:]
    segments, reps = {}, {}
    for k,entry in enumerate(entries):
        for h,fit_h in enumerate(entry["fit"]):
            if fit_h["bounds"] is None:
                continue
            core = base+resp[k,h]
            vec = resp[k,2]
            segments[k,h] = np.stack([core+b*vec for b in fit_h["bounds"]])
            reps[k,h] = core+fit_h["t"]*vec
    return segments,reps
