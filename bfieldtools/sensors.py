# -*- coding: utf-8 -*-
"""Magnetic sensors and sensor arrays.

Loop sensors are constructed eagerly: geometry + transform + quadrature
settings are passed through SensorLoopBuilder, which returns a complete
SensorLoop. There is no finalize() lifecycle.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional, Tuple, Union

import numpy as np
import pyvista as pv

from .line_conductor import LineConductor
from .quadratures import get_line_rule, get_triangle_rule
from bfieldtools import resources


# ---------------------------------------------------------------------------
# Geometry
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class MagnetometerGeometry:
    """Local geometry: one or more closed polygonal wire loops."""

    loops: Tuple[np.ndarray, ...]
    dimensions: Optional[Tuple[float, float]] = None
    loop_signs: Optional[Tuple[float, ...]] = None
    loop_centers: Optional[Tuple[np.ndarray, ...]] = None
    normal: np.ndarray = field(default_factory=lambda: np.array([0., 0., 1.]))
    baseline: Optional[float] = None

    def __post_init__(self):
        loops = tuple(np.asarray(p, dtype=float).copy() for p in self.loops)
        if not loops:
            raise ValueError("At least one loop is required")
        for loop in loops:
            if loop.ndim != 2 or loop.shape[1] != 3 or len(loop) < 3:
                raise ValueError("Each loop must have shape (N, 3), N >= 3")
        object.__setattr__(self, "loops", loops)

        signs = (1.,) * len(loops) if self.loop_signs is None else tuple(
            float(s) for s in self.loop_signs
        )
        if len(signs) != len(loops):
            raise ValueError("loop_signs must have one value per loop")
        object.__setattr__(self, "loop_signs", signs)

        normal = np.asarray(self.normal, dtype=float)
        if normal.shape != (3,) or not np.all(np.isfinite(normal)):
            raise ValueError("normal must be a finite vector of shape (3,)")
        norm = np.linalg.norm(normal)
        if norm == 0:
            raise ValueError("normal cannot be zero")
        object.__setattr__(self, "normal", normal / norm)

        centers = (
            tuple(np.mean(loop, axis=0) for loop in loops)
            if self.loop_centers is None
            else tuple(np.asarray(c, dtype=float).copy() for c in self.loop_centers)
        )
        if len(centers) != len(loops) or any(c.shape != (3,) for c in centers):
            raise ValueError("loop_centers must contain one (3,) vector per loop")
        object.__setattr__(self, "loop_centers", centers)

        if self.dimensions is not None:
            dims = tuple(float(d) for d in self.dimensions)
            if len(dims) != 2 or any(not np.isfinite(d) or d <= 0 for d in dims):
                raise ValueError("dimensions must contain two positive finite values")
            object.__setattr__(self, "dimensions", dims)

        if self.baseline is not None and self.baseline <= 0:
            raise ValueError("baseline must be positive")

    @property
    def points(self):
        return np.vstack(self.loops)

    @property
    def n_loops(self):
        return len(self.loops)


def rectangular_loop(dimensions):
    dimensions = np.asarray(dimensions, dtype=float)
    if dimensions.shape != (2,) or not np.all(np.isfinite(dimensions)):
        raise ValueError("dimensions must be two finite values")
    if np.any(dimensions <= 0):
        raise ValueError("dimensions must be positive")
    a, b = dimensions / 2
    return np.array([[-a, -b, 0.], [a, -b, 0.],
                     [a, b, 0.], [-a, b, 0.]])


def magnetometer_geometry(dimensions=(0.021, 0.021), normal=(0., 0., 1.)):
    loop = rectangular_loop(dimensions)
    return MagnetometerGeometry(
        loops=(loop,), dimensions=tuple(dimensions), loop_signs=(1.,),
        loop_centers=(np.zeros(3),), normal=np.asarray(normal, dtype=float)
    )


def gradiometer_geometry(
    dimensions=(0.007, 0.021), baseline=0.014, normal=(0., 0., 1.)
):
    dimensions = tuple(float(x) for x in dimensions)
    baseline = float(baseline)
    if not np.isfinite(baseline) or baseline <= 0:
        raise ValueError("baseline must be positive and finite")
    loop = rectangular_loop(dimensions)
    c1 = np.array([baseline / 2, 0., 0.])
    c2 = -c1
    return MagnetometerGeometry(
        loops=(loop + c1, loop[::-1] + c2),
        dimensions=dimensions, loop_signs=(1., -1.),
        loop_centers=(c1, c2), normal=np.asarray(normal, dtype=float),
        baseline=baseline,
    )


# ---------------------------------------------------------------------------
# Transform utilities
# ---------------------------------------------------------------------------

def _validate_transform(transform):
    transform = np.asarray(transform, dtype=float)
    if transform.shape != (4, 4):
        raise ValueError("transform must have shape (4, 4)")
    if not np.all(np.isfinite(transform)):
        raise ValueError("transform must contain only finite values")
    if not np.allclose(transform[3], [0., 0., 0., 1.]):
        raise ValueError("transform must be an affine homogeneous transform")
    if abs(np.linalg.det(transform[:3, :3])) < 1e-14:
        raise ValueError("transform linear component must be invertible")
    return transform


def apply_transform(transform, points):
    transform = _validate_transform(transform)
    points = np.asarray(points, dtype=float)
    if points.ndim != 2 or points.shape[1] != 3:
        raise ValueError("points must have shape (N, 3)")
    return (transform[:3, :3] @ points.T + transform[:3, 3:4]).T


def apply_normal_transform(transform, normal):
    transform = _validate_transform(transform)
    normal = np.asarray(normal, dtype=float)
    if normal.shape != (3,):
        raise ValueError("normal must have shape (3,)")
    transformed = np.linalg.inv(transform[:3, :3]).T @ normal
    norm = np.linalg.norm(transformed)
    if norm == 0:
        raise ValueError("Transformed normal is zero")
    return transformed / norm


# ---------------------------------------------------------------------------
# Built loop and builder
# ---------------------------------------------------------------------------

@dataclass(frozen=True)
class SensorLoop:
    """Fully built loop sensor data, in world coordinates."""

    geometry: MagnetometerGeometry
    transform: np.ndarray
    dimensions: Optional[Tuple[float, float]]
    quad_scheme: object
    line_conductor: LineConductor
    loop_points: Tuple[np.ndarray, ...]
    normal: np.ndarray
    bfield_points: np.ndarray
    quad_weights: np.ndarray
    area: float

    @property
    def integration_points(self):
        return self.bfield_points

    @property
    def scheme(self):
        return self.quad_scheme

    @property
    def points(self):
        return np.vstack(self.loop_points)


@dataclass
class SensorLoopBuilder:
    geometry: MagnetometerGeometry
    transform: np.ndarray = field(default_factory=lambda: np.eye(4))
    quad_scheme: Union[Tuple, object] = ("dunavant", 1)
    normal: Optional[np.ndarray] = None

    def __post_init__(self):
        self.transform = _validate_transform(self.transform).copy()
        n = self.geometry.normal if self.normal is None else np.asarray(self.normal, float)
        if n.shape != (3,) or not np.all(np.isfinite(n)) or np.linalg.norm(n) == 0:
            raise ValueError("normal must be a nonzero vector of shape (3,)")
        self.normal = n / np.linalg.norm(n)
        if isinstance(self.quad_scheme, tuple):
            self.quad_scheme = get_triangle_rule(self.quad_scheme)

    def build(self):
        geom = self.geometry
        loops = tuple(apply_transform(self.transform, p) for p in geom.loops)
        conductor = LineConductor(list(loops))
        normal = apply_normal_transform(self.transform, self.normal)
        points, weights = self._build_surface_quadrature()

        # Surface-area scale under the affine map, based on the local xy plane.
        linear = self.transform[:3, :3]
        area_scale = np.linalg.norm(np.cross(linear[:, 0], linear[:, 1]))
        area = float(np.prod(geom.dimensions) * area_scale) if geom.dimensions else 0.
        return SensorLoop(
            geometry=geom, transform=self.transform.copy(),
            dimensions=geom.dimensions, quad_scheme=self.quad_scheme,
            line_conductor=conductor, loop_points=loops, normal=normal,
            bfield_points=points, quad_weights=weights, area=area,
        )

    def _build_surface_quadrature(self):
        geom = self.geometry
        if geom.dimensions is None:
            raise ValueError("dimensions are required for surface quadrature")
        a, b = np.asarray(geom.dimensions, dtype=float) / 2
        vertices = np.array([[-a, -b, 0.], [a, -b, 0.],
                             [a, b, 0.], [-a, b, 0.]])
        tri1, tri2 = vertices[[0, 1, 2]], vertices[[0, 2, 3]]
        rule = self.quad_scheme
        # Triangle quadrature points are barycentric coordinates (N, 3).
        local_points = np.vstack((rule.points @ tri1, rule.points @ tri2))
        local_weights = np.concatenate((rule.weights, rule.weights)) / 2
        all_points, all_weights = [], []
        for center, sign in zip(geom.loop_centers, geom.loop_signs):
            all_points.append(apply_transform(
                self.transform, local_points + center
            ))
            all_weights.append(local_weights * sign)
        return np.vstack(all_points), np.concatenate(all_weights)


# ---------------------------------------------------------------------------
# Loop sensor behavior
# ---------------------------------------------------------------------------

class BaseSensor:
    """Base class for eagerly constructed loop sensors."""

    def __init__(self, geometry, quad_scheme=("dunavant", 1), transform=None):
        self.geometry = geometry
        self.quad_scheme = quad_scheme
        self.transform = np.eye(4) if transform is None else _validate_transform(transform).copy()
        self.sensor_loop = SensorLoopBuilder(
            geometry, self.transform, quad_scheme
        ).build()

    def _new(self, transform):
        return self.__class__(
            dimensions=self.geometry.dimensions,
            quad_scheme=self.quad_scheme,
            transform=transform,
            **({"baseline": self.geometry.baseline}
               if self.geometry.baseline is not None else {}),
            **({"geometry": self.geometry}
               if self.geometry.dimensions is None else {}),
        )

    def new_from_transform(self, transform):
        return self._new(transform)

    def update_position(self, transform):
        """Return a newly constructed sensor at transform (does not mutate)."""
        return self._new(transform)

    @property
    def dimensions(self):
        return self.geometry.dimensions

    @property
    def baseline(self):
        return self.geometry.baseline

    @property
    def area(self):
        return self.sensor_loop.area

    @property
    def normal(self):
        return self.sensor_loop.normal

    @property
    def line_conductor(self):
        return self.sensor_loop.line_conductor

    @property
    def loop_points(self):
        return self.sensor_loop.loop_points

    @property
    def points(self):
        return self.sensor_loop.points

    @property
    def integration_points(self):
        return self.sensor_loop.integration_points

    @property
    def bfield_points(self):
        return self.sensor_loop.bfield_points

    @property
    def quad_weights(self):
        return self.sensor_loop.quad_weights

    @property
    def scheme(self):
        return self.sensor_loop.quad_scheme

    def measure_bfield(self, bfield_func):
        bfield = np.asarray(bfield_func(self.bfield_points), dtype=float)
        if bfield.shape != self.bfield_points.shape:
            raise ValueError("bfield_func must return an array of shape (N, 3)")
        return float(np.einsum(
            "ij,i,j->", bfield, self.quad_weights, self.normal
        ) * self.area)

    def measure_afield(self, afield_func, method=("gauss_legendre", 1)):
        rule = get_line_rule(method)
        all_segments, all_points = [], []
        coeffs = np.asarray(rule.points)
        for loop in self.loop_points:
            p0, p1 = loop, np.roll(loop, -1, axis=0)
            segments = p1 - p0
            qpoints = (coeffs[None, :, 0, None] * p0[:, None, :]
                       + coeffs[None, :, 1, None] * p1[:, None, :])
            all_segments.append(segments)
            all_points.append(qpoints)
        segments = np.concatenate(all_segments, axis=0)
        qpoints = np.concatenate(all_points, axis=0)
        shape = qpoints.shape
        afield = np.asarray(afield_func(qpoints.reshape(-1, 3)), dtype=float)
        if afield.size != np.prod(shape):
            raise ValueError("afield_func must return an (N, 3) array")
        afield = afield.reshape(shape)
        return float(np.einsum("ijk,ik,j->", afield, segments, np.asarray(rule.weights)))

    def bfield_self(self, points):
        return self.line_conductor.magnetic_field(points)

    def afield_self(self, points):
        return self.line_conductor.vector_potential(points)

    def plot_loop(self, figure=None, color="red"):
        if figure is None:
            figure = pv.Plotter()
        self.line_conductor.plot_loops(figure=figure, colors=color)
        return figure

    def plot(self, figure=None):
        return self.plot_loop(figure=figure)

    def plot_quad_points(self, figure=None):
        if figure is None:
            figure = pv.Plotter()
        figure.add_points(self.bfield_points, color="black")
        return figure


class MagnetometerLoop(BaseSensor):
    def __init__(self, dimensions=(0.021, 0.021),
                 quad_scheme=("dunavant", 1), geometry=None, transform=None):
        geometry = magnetometer_geometry(dimensions) if geometry is None else geometry
        super().__init__(geometry, quad_scheme, transform)


class GradiometerLoop(BaseSensor):
    def __init__(self, dimensions=(0.007, 0.021), baseline=0.014,
                 quad_scheme=("dunavant", 1), geometry=None, transform=None):
        geometry = (gradiometer_geometry(dimensions, baseline)
                    if geometry is None else geometry)
        super().__init__(geometry, quad_scheme, transform)


# ---------------------------------------------------------------------------
# Point sensors (also eagerly transformed; no finalize lifecycle)
# ---------------------------------------------------------------------------

class MagnetometerOPM:
    def __init__(self, axes=(0,), transform=None):
        self.axes = tuple(axes)
        if any(a not in (0, 1, 2) for a in self.axes):
            raise ValueError("axes must contain indices 0, 1, or 2")
        self.transform = _validate_transform(
            np.eye(4) if transform is None else transform
        ).copy()
        self.position = self.transform[:3, 3].copy()
        dirs = (self.transform[:3, :3] @ np.eye(3)[list(self.axes)].T).T
        norms = np.linalg.norm(dirs, axis=1)
        if np.any(norms == 0):
            raise ValueError("transformed sensor axes cannot be zero")
        self.directions = dirs / norms[:, None]

    def new_from_transform(self, transform):
        return self.__class__(axes=self.axes, transform=transform)

    def update_position(self, transform):
        return self.new_from_transform(transform)

    @property
    def integration_points(self):
        return self.position[None, :]

    def measure_bfield(self, bfield_func):
        b = np.asarray(bfield_func(self.integration_points), dtype=float)
        if b.shape != (1, 3):
            raise ValueError("bfield_func must return shape (1, 3)")
        return b[0] @ self.directions.T

    def measure_afield(self, afield_func):
        raise NotImplementedError("Point OPM sensors do not integrate vector potential")

    def bfield_self(self, points):
        raise NotImplementedError("Reciprocal OPM fields are not implemented")

    def afield_self(self, points):
        raise NotImplementedError("Reciprocal OPM vector potential is not implemented")

    def plot(self, figure=None):
        if figure is None:
            figure = pv.Plotter()
        figure.add_points(self.integration_points, color="red")
        return figure


class ThreeAxis:
    def __init__(self, mag_points, mag_dirs=np.eye(3), transform=None):
        self._local_points = np.asarray(mag_points, dtype=float).copy()
        self._local_dirs = np.asarray(mag_dirs, dtype=float).copy()
        if self._local_points.ndim != 2 or self._local_points.shape[1] != 3:
            raise ValueError("mag_points must have shape (N, 3)")
        if self._local_dirs.ndim != 2 or self._local_dirs.shape[1] != 3:
            raise ValueError("mag_dirs must have shape (M, 3)")
        if not np.all(np.isfinite(self._local_points)) or not np.all(np.isfinite(self._local_dirs)):
            raise ValueError("points and directions must be finite")
        self.transform = _validate_transform(
            np.eye(4) if transform is None else transform
        ).copy()
        self.points = apply_transform(self.transform, self._local_points)
        dirs = (self.transform[:3, :3] @ self._local_dirs.T).T
        norms = np.linalg.norm(dirs, axis=1)
        if np.any(norms == 0):
            raise ValueError("mag_dirs must be nonzero")
        self.dirs = dirs / norms[:, None]

    def new_from_transform(self, transform):
        return self.__class__(self._local_points, self._local_dirs, transform)

    def update_position(self, transform):
        return self.new_from_transform(transform)

    @property
    def integration_points(self):
        return self.points

    def measure_bfield(self, bfield_func):
        b = np.asarray(bfield_func(self.points), dtype=float)
        if b.shape != self.points.shape:
            raise ValueError("bfield_func must return shape (N, 3)")
        return np.einsum("ij,ij->i", b, self.dirs)

    def measure_afield(self, afield_func):
        raise NotImplementedError("ThreeAxis does not integrate vector potential")

    def bfield_self(self, points):
        raise NotImplementedError("ThreeAxis reciprocal fields are not implemented")

    def afield_self(self, points):
        raise NotImplementedError("ThreeAxis reciprocal vector potential is not implemented")

    def plot(self, figure=None):
        if figure is None:
            figure = pv.Plotter()
        figure.add_points(self.points, color="red")
        return figure


# ---------------------------------------------------------------------------
# Arrays
# ---------------------------------------------------------------------------

class SensorArray:
    """Collection of sensors instantiated from a sensor template and transforms."""

    def __init__(self, base_sensor, transforms, names):
        self.transforms = [np.asarray(t, dtype=float) for t in transforms]
        self.names = list(names)
        if len(self.transforms) != len(self.names):
            raise ValueError("transforms and names must have equal length")
        self.sensors = {
            name: base_sensor.new_from_transform(transform)
            for name, transform in zip(self.names, self.transforms)
        }

    def __len__(self):
        return len(self.sensors)

    def __iter__(self):
        return iter(self.sensors.values())

    def __getitem__(self, name):
        return self.sensors[name]

    def __repr__(self):
        if not self.sensors:
            return "SensorArray: 0 sensors"
        kind = next(iter(self.sensors.values())).__class__.__name__
        return f"SensorArray: {len(self.sensors)} sensors of type {kind}"

    @property
    def integration_points(self):
        if not self.sensors:
            return np.empty((0, 3))
        arrays = [s.integration_points for s in self.sensors.values()]
        try:
            return np.stack(arrays, axis=0)
        except ValueError:
            return arrays

    @property
    def points(self):
        return self.integration_points

    def fluxes(self, field_func, field_type="B"):
        kind = field_type.upper()
        if kind == "A":
            return np.asarray([s.measure_afield(field_func) for s in self])
        if kind == "B":
            return np.asarray([s.measure_bfield(field_func) for s in self])
        raise ValueError("field_type must be either 'A' or 'B'")

    def bfields_self(self, points):
        return np.asarray([s.bfield_self(points) for s in self])

    def afields_self(self, points):
        return np.asarray([s.afield_self(points) for s in self])

    def plot(self, figure=None):
        if figure is None:
            figure = pv.Plotter()
        for sensor in self:
            sensor.plot(figure=figure)
        return figure


class MixedArray:
    """A collection of SensorArray instances with delegated operations."""

    def __init__(self, arrays, concatenate=True):
        self.arrays = tuple(arrays)
        self.concatenate = bool(concatenate)

    def __len__(self):
        return sum(len(a) for a in self.arrays)

    @property
    def integration_points(self):
        outputs = [a.integration_points for a in self.arrays]
        if not outputs:
            return np.empty((0, 3))
        if self.concatenate and all(isinstance(x, np.ndarray) for x in outputs):
            try:
                # Flatten sensor and quadrature dimensions when each subarray
                # has a regular (n_sensors, n_points, 3) array.
                return np.concatenate([x.reshape(-1, 3) if x.ndim == 3 else x
                                       for x in outputs], axis=0)
            except ValueError:
                pass
        return outputs

    @property
    def points(self):
        return self.integration_points

    def _delegate(self, name, *args, **kwargs):
        outputs = [getattr(a, name)(*args, **kwargs) for a in self.arrays]
        if self.concatenate and outputs and all(isinstance(x, np.ndarray) for x in outputs):
            try:
                return np.concatenate(outputs, axis=0)
            except ValueError:
                pass
        return outputs

    def fluxes(self, field_func, field_type="B"):
        return self._delegate("fluxes", field_func, field_type=field_type)

    def bfields_self(self, points):
        return self._delegate("bfields_self", points)

    def afields_self(self, points):
        return self._delegate("afields_self", points)

    def plot(self, figure=None):
        if figure is None:
            figure = pv.Plotter()
        for array in self.arrays:
            array.plot(figure=figure)
        return figure


# ---------------------------------------------------------------------------
# Existing array factories
# ---------------------------------------------------------------------------

def _load_sensor_array(filename, base_sensor):
    fname = resources.files("bfieldtools", f"sensor_data/{filename}")
    with np.load(fname) as info:
        names = list(info.keys())
        transforms = [info[k] for k in names]
    return SensorArray(base_sensor, transforms, names)


def create_mag102():
    return _load_sensor_array(
        "mag102_trans.npz", MagnetometerLoop(dimensions=(0.021, 0.021))
    )


def create_grad204():
    return _load_sensor_array(
        "grad204_trans.npz",
        GradiometerLoop(dimensions=(0.007, 0.021), baseline=0.014),
    )


def create_arr306():
    return MixedArray((create_mag102(), create_grad204()))
