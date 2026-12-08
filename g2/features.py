"""Initial reconstruction, rankable connected features and fixed reference cores."""
import numpy as np
from scipy import ndimage as ndi
from scipy.optimize import least_squares
from scipy.sparse import coo_matrix, vstack

from .common import CFG


def matrix(op, angle):
    rows, cols, data = [], [], []
    for det, ids, w in op._stencils(angle):
        nonzero = w != 0
        rows.append(np.broadcast_to(det[:, None], ids.shape)[nonzero])
        cols.append(ids[nonzero])
        data.append(w[nonzero])
    return coo_matrix((np.concatenate(data), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(op.geometry.detectors, op.n**2)).tocsr()


def support_fit(op, angles, measured):
    g = op.geometry
    profiles = ndi.gaussian_filter1d(measured, 1., axis=1)
    air = np.median(np.c_[profiles[:, :8], profiles[:, -8:]], axis=1)
    threshold = air + .10 * (np.percentile(profiles, 95, axis=1) - air)
    measured_edges = []
    for profile, limit in zip(profiles, threshold):
        left, right = np.flatnonzero(profile > limit)[[0, -1]]
        if left == 0 or right == len(profile)-1:
            raise ValueError("teaching edge clipped")
        edges = []
        for i, j in [(left-1, left), (right, right+1)]:
            edges.append(g.detector_mm[i] + g.pitch*(limit-profile[i])/(profile[j]-profile[i]))
        measured_edges.append(edges)
    a = np.deg2rad(angles)
    def residual(p):
        x, y, r = p
        lateral = x*np.cos(a) + y*np.sin(a)
        depth = g.source_origin - x*np.sin(a) + y*np.cos(a)
        spread = r*np.sqrt(depth**2 + lateral**2 - r*r)
        mid = lateral*depth
        predicted = g.source_detector*np.column_stack((mid-spread, mid+spread))/(depth**2-r*r)[:,None]
        return (predicted-measured_edges).ravel()
    fit = least_squares(residual, [0,0,35], bounds=([-5,-5,32],[5,5,37]))
    if not fit.success:
        raise ValueError("support fit did not converge")
    return fit.x, float(np.sqrt(np.mean(fit.fun**2))/g.pitch)


def reconstruct(op, angles, measured, support):
    stride = CFG["sirt_rows_stride"]
    mat = vstack([matrix(op, a) for a in angles[::stride]], format="csr")
    mask = support.ravel().astype(float)
    rows = np.asarray(mat @ mask)
    row_inv = np.divide(1., rows, out=np.zeros_like(rows), where=rows > op.dx)
    col = np.asarray(mat.T @ (row_inv > 0).astype(float))
    col_inv = np.divide(mask, col, out=np.zeros_like(col), where=col > 0)
    mu = CFG["mu"]
    x = mask*mu
    y = measured[::stride].ravel()
    residuals = []
    for _ in range(CFG["sirt_steps"]):
        err = y-mat@x
        residuals.append(np.sqrt(np.mean(err**2)))
        x = np.clip(x + CFG["sirt_relaxation"]*col_inv*(mat.T @ (row_inv*err)),
                    0, CFG["mu_cap_ratio"]*mu)
    return x.reshape(support.shape), residuals


def candidates(op, image, center, radius):
    xx, yy = np.meshgrid(op.x, op.y)
    r = np.hypot(xx-center[0], yy-center[1])
    blurred = ndi.gaussian_filter(image, CFG["feature_smoothing_mm"]/op.dx)
    inside = r <= radius-CFG["interior_margin_mm"]
    dark = inside & (blurred < CFG["feature_threshold_mu"]*CFG["mu"])
    # Closing merges adjacent fragments on this fixed one-pixel neighbourhood.
    cross = ndi.generate_binary_structure(2,1)
    dark = ndi.binary_opening(ndi.binary_closing(dark, cross), cross) & inside
    labels, count = ndi.label(dark, structure=np.ones((3,3)))
    regions, rejected = [], []
    for lab, box in enumerate(ndi.find_objects(labels), 1):
        if box is None:
            continue
        rr, cc = np.where(labels[box] == lab)
        rr, cc = rr+box[0].start, cc+box[1].start
        area = len(rr)*op.dx**2
        if not CFG["min_area_mm2"] <= area <= CFG["max_area_mm2"]:
            rejected.append(dict(component=lab, area_mm2=area, reason="area"))
            continue
        # Maximum-inscribed core, tie nearest to component centroid, then raster order.
        local = np.pad(labels[box] == lab, 1)
        dist = ndi.distance_transform_edt(local)[1:-1,1:-1]
        ir, ic = np.where(dist == dist.max())
        order = np.argmin((ir+box[0].start-rr.mean())**2+(ic+box[1].start-cc.mean())**2)
        row, col = ir[order]+box[0].start, ic[order]+box[1].start
        core_r = min(2., max(.45, (dist.max()-.5)*op.dx*.65))
        # Constrain the disk core to this component (for very thin features).
        outside_distance = dist.max()*op.dx
        core_r = min(core_r, np.nextafter(outside_distance, 0))
        coords = np.column_stack([op.x[cc], op.y[rr]])
        eig, axes = np.linalg.eigh(np.cov(coords.T))
        ratio = float(np.sqrt(eig[1]/max(eig[0],1e-12)))
        u = axes[:,-1] if ratio >= CFG["round_ratio"] else np.array([1.,0.])
        if u[0] < -1e-12 or (abs(u[0]) <= 1e-12 and u[1] < 0):
            u = -u
        conf = np.mean(1.-blurred[rr,cc]/CFG["mu"])*np.sqrt(area)
        regions.append(dict(component=lab, center=[op.x[col], op.y[row]], centroid=coords.mean(axis=0),
                            area_mm2=area, diameter=2*np.sqrt(area/np.pi), radius=core_r,
                            major=u, ratio=ratio, elongated=ratio>=CFG["round_ratio"],
                            edge=radius-r[rr,cc].max()<=CFG["edge_gap_mm"],
                            boundary_gap_mm=radius-r[rr,cc].max(), confidence=conf))
    regions.sort(key=lambda c:(-c["confidence"], c["component"]))
    masks = np.zeros_like(labels, dtype=np.int16)
    cores = []
    for rank,c in enumerate(regions,1):
        c["id"] = rank
        masks[labels==c["component"]] = rank
        core = (xx-c["center"][0])**2+(yy-c["center"][1])**2 <= c["radius"]**2 + 1e-12
        if not core.any() or np.any(core & (labels != c["component"])):
            raise ValueError("fixed core is outside originating component")
        cores.append(core)
    return regions, rejected, masks, np.asarray(cores, dtype=bool).reshape(-1,op.n,op.n)
