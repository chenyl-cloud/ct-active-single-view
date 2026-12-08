"""Matrix-free 2-D fan-flat line integrals in mm, with an exactly paired transpose."""
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Geometry:
    source_origin: float
    source_detector: float
    pitch: float
    detectors: int
    fov: float

    @classmethod
    def from_mat_fields(cls, fields, reference_size=512):
        # HelTomo uses an effectivePixelSizePost square pixel for its reference FBP.
        return cls(fields["distanceSourceOrigin"], fields["distanceSourceDetector"],
                   fields["pixelSizePost"], fields["numDetectorsPost"],
                   fields["effectivePixelSizePost"] * reference_size)

    @property
    def detector_mm(self):
        return (np.arange(self.detectors) - (self.detectors - 1) / 2) * self.pitch


def directions(angle_deg):
    a = np.deg2rad(angle_deg)
    detector_axis = np.array([np.cos(a), np.sin(a)])
    central_ray = np.array([-np.sin(a), np.cos(a)])
    return detector_axis, central_ray


class FanBeam:
    """Joseph interpolation over the dominant axis of each individual ray.

    Pixel [0,0] is upper left. Detector 0 is at negative detector-axis coordinate.
    A view holds only its current interpolation stencil, independent of view count.
    """
    def __init__(self, geometry, n):
        self.geometry = geometry
        self.n = n
        self.dx = geometry.fov / n
        self.x = (np.arange(n) - (n - 1) / 2) * self.dx
        self.y = -self.x

    def _stencils(self, angle):
        geo = self.geometry
        axis, central = directions(angle)
        source = -geo.source_origin * central
        rays = geo.source_detector * central + geo.detector_mm[:, None] * axis
        rays /= np.linalg.norm(rays, axis=1)[:, None]
        major_y = np.abs(rays[:, 1]) >= np.abs(rays[:, 0])
        positions = np.arange(self.n)
        for along_y in (True, False):
            detectors = np.flatnonzero(major_y == along_y)
            if not len(detectors):
                continue
            major, minor = (1, 0) if along_y else (0, 1)
            centers = self.y if along_y else self.x
            slopes = rays[detectors, minor] / rays[detectors, major]
            cross = source[minor] + slopes[:, None] * (centers - source[major])
            signed = cross if along_y else -cross
            pixel = signed / self.dx + (self.n - 1) / 2
            lower = np.floor(pixel).astype(np.int32)
            frac = pixel - lower
            length = self.dx / np.abs(rays[detectors, major, None])
            for index, interpolation in ((lower, 1 - frac), (lower + 1, frac)):
                weights = length * interpolation * ((index >= 0) & (index < self.n))
                safe = np.clip(index, 0, self.n - 1)
                ids = positions * self.n + safe if along_y else safe * self.n + positions
                yield detectors, ids, weights

    def forward(self, image, angles):
        image = np.asarray(image, dtype=float)
        if image.shape != (self.n, self.n):
            raise ValueError("input image shape")
        result = np.zeros((len(angles), self.geometry.detectors))
        flat = image.ravel()
        for i, angle in enumerate(angles):
            for det, vox, weights in self._stencils(angle):
                result[i, det] += np.sum(flat[vox] * weights, axis=1)
        return result

    def adjoint(self, projections, angles):
        projections = np.asarray(projections, dtype=float)
        if projections.shape != (len(angles), self.geometry.detectors):
            raise ValueError("input sinogram must have angle rows and detector columns")
        result = np.zeros(self.n * self.n)
        for row, angle in zip(projections, angles):
            for det, vox, weights in self._stencils(angle):
                result += np.bincount(vox.ravel(), (row[det, None] * weights).ravel(),
                                      minlength=result.size)
        return result.reshape(self.n, self.n)


def circle_lengths(geometry, angles, center, radius):
    """Continuous chord lengths. Evaluated independently of the interpolation stencil."""
    a = np.deg2rad(np.asarray(angles))[:, None]
    x, y = center
    lateral = x * np.cos(a) + y * np.sin(a)
    depth = geometry.source_origin - x * np.sin(a) + y * np.cos(a)
    slope = geometry.detector_mm / geometry.source_detector
    distance = (lateral - depth * slope) / np.sqrt(1 + slope**2)
    return 2 * np.sqrt(np.maximum(0, radius**2 - distance**2))


def raster_circle(operator, center, radius, subsamples=4):
    """Subpixel area averaging, used to separate pixelization from geometry errors."""
    offsets = ((np.arange(subsamples) + .5) / subsamples - .5) * operator.dx
    x, y = center
    image = np.zeros((operator.n, operator.n))
    for ox in offsets:
        for oy in offsets:
            image += ((operator.x + ox - x)**2 + (operator.y[:, None] + oy - y)**2 <= radius**2)
    return image / subsamples**2
