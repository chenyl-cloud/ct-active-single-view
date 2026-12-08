"""G1 calibration using only the measured teaching solid disc and the ta orientation control."""
import argparse
import hashlib
import json
from pathlib import Path
import resource
from time import perf_counter

import numpy as np
from scipy.io import loadmat
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import least_squares

from .fan import FanBeam, Geometry, circle_lengths, raster_circle


def teaching(data, disc):
    meta = json.loads((data / f"{disc}.json").read_text())
    path = data / f"{disc}.f64"
    if hashlib.sha256(path.read_bytes()).hexdigest() != meta["sha256_rows"]:
        raise ValueError(f"row store digest changed: {disc}")
    return (Geometry.from_mat_fields(meta), np.asarray(meta["angles"]),
            np.memmap(path, dtype="<f8", mode="r", shape=tuple(meta["shape"])))


def relative(actual, reference):
    return float(np.linalg.norm(actual - reference) / np.linalg.norm(reference))


def gain(model, data):
    return float(np.vdot(model, data) / np.vdot(model, model))


def fit_solid(geo, angles, sino, output):
    # Fit only every 10 degrees. The intermediate 5-degree views check the fit.
    fit = np.arange(0, 720, 20)
    check = fit + 10
    bins = geo.detector_mm
    measured = []
    for row in sino:
        profile = gaussian_filter1d(row, 1.)
        air = np.median(np.r_[profile[:8], profile[-8:]])
        level = air + .10 * (np.percentile(profile, 95) - air)
        inside = np.flatnonzero(profile > level)
        left, right = inside[[0, -1]]
        if left == 0 or right == len(profile) - 1:
            raise ValueError("clipped disc support")
        def cross(i, j):
            return bins[i] + (bins[j] - bins[i]) * (level - profile[i]) / (profile[j] - profile[i])
        measured.append((cross(left - 1, left), cross(right, right + 1)))
    measured = np.array(measured)
    # Tangents from the source to a circle; detector offset is identifiable separately
    # from the rotating specimen displacement when the full turn is available.
    def edges(parameters, ids):
        x, y, radius, offset = parameters
        a = np.deg2rad(angles[ids])
        lateral = x * np.cos(a) + y * np.sin(a)
        depth = geo.source_origin - x * np.sin(a) + y * np.cos(a)
        spread = radius * np.sqrt(depth**2 + lateral**2 - radius**2)
        mid = lateral * depth
        return (geo.source_detector * np.column_stack((mid - spread, mid + spread))
                / (depth**2 - radius**2)[:, None] + offset)
    def residual(parameters):
        return (edges(parameters, fit) - measured[fit]).ravel()
    free = least_squares(residual, [0, 0, 35, 0])
    fixed = least_squares(lambda p: residual([*p, 0]), free.x[:3])
    if not free.success or not fixed.success:
        raise ValueError("solid circle edge fit did not converge")
    x, y, radius = fixed.x
    chord_fit = circle_lengths(geo, angles[fit], (x, y), radius)
    mu = gain(chord_fit, sino[fit])
    chord_check = circle_lengths(geo, angles[check], (x, y), radius)
    ideal = chord_check * mu
    delta_bins = (edges([x, y, radius, 0.], check) - measured[check]) / geo.pitch
    free_delta = (edges(free.x, check) - measured[check]) / geo.pitch
    np.savez_compressed(output / "solid-control.npz", fit_indices=fit, validation_indices=check,
                        measured_edge_mm=measured, ideal_edges_mm=edges([x,y,radius,0.],np.arange(721)),
                        detector_mm=bins, measured_validation=sino[check], model_validation=ideal)
    return dict(center_mm=[x, y], nominal_radius_mm=35, radius_mm=radius, mu_per_mm=mu,
                fit_rows=fit.tolist(), validation_rows=check.tolist(),
                validation_chord_nrmse=relative(ideal, sino[check]),
                validation_edge_rmse_bins=float(np.sqrt(np.mean(delta_bins**2))),
                max_validation_edge_error_bins=float(np.max(abs(delta_bins))),
                free_center_mm=free.x[:2].tolist(), free_radius_mm=free.x[2],
                inferred_detector_offset_bins=free.x[3] / geo.pitch,
                free_offset_edge_rmse_bins=float(np.sqrt(np.mean(free_delta**2))))


def known_marker(geo, output):
    op = FanBeam(geo, 128)
    angles = np.arange(0., 360., 7.5)
    center, radius = (9., -11.), 4.
    truth = circle_lengths(geo, angles, center, radius)
    pred = op.forward(raster_circle(op, center, radius), angles)
    bp = op.adjoint(truth, angles)
    row, col = np.unravel_index(np.argmax(bp), bp.shape)
    peak = np.array([op.x[col], op.y[row]])
    card = np.array([0, 12, 24, 36])
    detector_peaks = (pred[card] @ geo.detector_mm) / pred[card].sum(axis=1)
    # Independent point-center projection signs in the 0/90/180/270 degree views.
    signed_ok = np.array_equal(np.sign(detector_peaks), [1, -1, -1, 1])
    dot_tests = []
    rng = np.random.default_rng(202212)
    angles_test = np.array([0., .5, 41., 45., 89.5, 90., 137.5, 180., 236., 270., 359.5])
    for _ in range(3):
        image = rng.standard_normal((op.n, op.n))
        dual = rng.standard_normal((len(angles_test), geo.detectors))
        ax = op.forward(image, angles_test)
        at_y = op.adjoint(dual, angles_test)
        lhs, rhs = float(np.vdot(ax, dual)), float(np.vdot(image, at_y))
        dot_tests.append(dict(lhs=lhs, rhs=rhs, absolute=abs(lhs-rhs),
                              relative=abs(lhs-rhs)/max(abs(lhs),abs(rhs),1.e-30)))
    np.savez_compressed(output / "marker-control.npz", angles_deg=angles, known_center_mm=center,
                        analytic=truth, projected=pred, backprojected=bp, peak_rc=[row,col])
    return dict(center_mm=center, peak_mm=peak.tolist(), peak_error_mm=float(np.linalg.norm(peak-center)),
                analytic_chord_nrmse=relative(pred, truth), cardinal_centroids_mm=detector_peaks.tolist(),
                cardinal_signs_match=bool(signed_ok), dot_tests=dot_tests)


def orientations(image):
    for k in range(4):
        rotated = np.rot90(image, k)
        yield ("as_stored" if k == 0 else f"rot{k * 90}"), rotated
        yield f"rot{k * 90}_mirror_columns", rotated[:, ::-1]


def orientation_control(data, output):
    geo, angles, sino = teaching(data, "ta")
    reference = loadmat("data/raw/calibration/htc2022_ta_full_recon_fbp.mat",
                        variable_names=["reconFullFbp"])["reconFullFbp"]
    if reference.shape != (512, 512):
        raise ValueError("reference frame changed")
    n = 256
    op = FanBeam(geo, n)
    ref = reference.reshape(n, 2, n, 2).mean(axis=(1, 3))
    # Reference FBP is expressed per native pixel. Our line lengths are in mm.
    ref_per_mm = ref / (geo.fov / reference.shape[0])
    ids = np.arange(0, 720, 30)
    measured = np.asarray(sino[ids])
    scores = {}
    pred_correct = None
    for name, image in orientations(ref_per_mm):
        pred = op.forward(image, angles[ids])
        scale = gain(pred, measured)
        scores[name] = dict(scale=scale, relative_l2=relative(scale * pred, measured))
        if name == "as_stored":
            pred_correct = pred
    # An independent measured -> image direction check. Ramp filtering makes the
    # asymmetric interior visible to the transpose. This is a calibration diagnostic.
    bp_ids = np.arange(0, 720, 6)
    weight = geo.source_detector / np.hypot(geo.source_detector, geo.detector_mm)
    padded = 2048
    freq = np.fft.rfftfreq(padded, d=geo.pitch)
    spectrum = np.fft.rfft(sino[bp_ids] * weight, n=padded, axis=1)
    filtered = np.fft.irfft(spectrum * freq, n=padded, axis=1)[:, :geo.detectors]
    back = op.adjoint(filtered, angles[bp_ids])
    inner = op.x**2 + op.y[:, None]**2 < 28.**2
    for name, image in orientations(ref):
        scores[name]["interior_bp_correlation"] = float(np.corrcoef(back[inner], image[inner])[0, 1])
    np.savez_compressed(output / "orientation-control.npz", forward_indices=ids, measured=measured,
                        projected=pred_correct, back_indices=bp_ids, filtered_backprojection=back,
                        binned_calibration_reference=ref, fov_mm=geo.fov)
    return dict(reference="ta / reconFullFbp", n=n, scores=scores,
                zero_vs_180_reversed_relative_l2=relative(sino[360, ::-1], sino[0]),
                zero_vs_360_relative_l2=relative(sino[720], sino[0]))


def calibrate(output, data):
    geo, angles, sino = teaching(data, "solid_disc")
    solid = fit_solid(geo, angles, sino, output)
    marker = known_marker(geo, output)
    orient = orientation_control(data, output)
    scores = orient["scores"]
    checks = dict(radius_within_1mm=bool(abs(solid["radius_mm"] - 35) < 1),
                  edge_rmse_within_2_bins=solid["validation_edge_rmse_bins"] < 2,
                  marker_signs=marker["cardinal_signs_match"],
                  marker_peak_within_2_pixels=marker["peak_error_mm"] < 2 * geo.fov / 128,
                  dot_relative_below_1e_10=max(v["relative"] for v in marker["dot_tests"]) < 1.e-10,
                  orientation_forward=min(scores,key=lambda k:scores[k]["relative_l2"]) == "as_stored",
                  orientation_adjoint=max(scores,key=lambda k:scores[k]["interior_bp_correlation"]) == "as_stored")
    result = dict(geometry=vars(geo), solid=solid, marker=marker, orientation=orient, checks=checks)
    (output / "geometry.json").write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(checks), flush=True)
    if not all(checks.values()):
        raise ValueError("geometry control failed; inspect geometry.json")


def benchmark(n, output, data):
    geo, angles, sino = teaching(data, "solid_disc")
    solid = json.loads((output / "geometry.json").read_text())["solid"]
    op = FanBeam(geo, n)
    image = raster_circle(op, solid["center_mm"], solid["radius_mm"])
    # One complete initial observation. Timings exclude loading, fitting and file I/O.
    ids = np.arange(121)
    truth = circle_lengths(geo, angles[ids], solid["center_mm"], solid["radius_mm"])
    start = perf_counter()
    projected = op.forward(image, angles[ids])
    forward_s = perf_counter() - start
    start = perf_counter()
    back = op.adjoint(sino[ids], angles[ids])
    adjoint_s = perf_counter() - start
    print(json.dumps(dict(n=n, pixel_mm=op.dx, fov_mm=geo.fov, measured_rows=len(ids),
                          detectors=geo.detectors, analytic_chord_nrmse=relative(projected, truth),
                          measured_nrmse=relative(solid["mu_per_mm"] * projected, sino[ids]),
                          forward_s=forward_s, adjoint_s=adjoint_s, back_norm=float(np.linalg.norm(back)),
                          peak_process_rss_mib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024)))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("output", type=Path)
    p.add_argument("--data", type=Path, default=Path("data/processed/teaching"))
    p.add_argument("--benchmark", type=int, choices=[128, 256, 512])
    args = p.parse_args()
    if args.benchmark:
        benchmark(args.benchmark, args.output, args.data)
    else:
        calibrate(args.output, args.data)
