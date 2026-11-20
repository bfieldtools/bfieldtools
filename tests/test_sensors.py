import numpy as np
import pytest

from bfieldtools.sensors import (
    MagnetometerGeometry, MagnetometerLoop, GradiometerLoop,
    MagnetometerOPM, ThreeAxis, SensorLoopBuilder, SensorArray, MixedArray,
    rectangular_loop, magnetometer_geometry, gradiometer_geometry,
)


def translation(x=0., y=0., z=0.):
    t = np.eye(4)
    t[:3, 3] = [x, y, z]
    return t


def test_rectangular_loop_vertices():
    p = rectangular_loop((2., 4.))
    np.testing.assert_allclose(p, [[-1, -2, 0], [1, -2, 0],
                                   [1, 2, 0], [-1, 2, 0]])


def test_geometry_validation():
    with pytest.raises(ValueError):
        MagnetometerGeometry(loops=())
    with pytest.raises(ValueError):
        rectangular_loop((1., -1.))
    with pytest.raises(ValueError):
        magnetometer_geometry((1.,))


def test_magnetometer_geometry():
    g = magnetometer_geometry((.01, .02))
    assert g.n_loops == 1
    assert g.loop_signs == (1.,)
    assert g.dimensions == (.01, .02)


def test_gradiometer_geometry():
    g = gradiometer_geometry((.007, .021), .014)
    assert g.n_loops == 2
    assert g.loop_signs == (1., -1.)
    np.testing.assert_allclose(g.loop_centers[0], [.007, 0, 0])
    np.testing.assert_allclose(g.loop_centers[1], [-.007, 0, 0])


def test_builder_builds_complete_loop():
    loop = SensorLoopBuilder(magnetometer_geometry((.01, .02))).build()
    assert loop.line_conductor is not None
    assert loop.bfield_points.ndim == 2
    assert loop.bfield_points.shape[1] == 3
    assert loop.quad_weights.shape == (len(loop.bfield_points),)
    assert loop.area == pytest.approx(2e-4)


def test_sensor_constructed_eagerly():
    s = MagnetometerLoop()
    assert s.sensor_loop is not None
    assert s.integration_points is not None


def test_gradiometer_constructed_eagerly():
    s = GradiometerLoop()
    assert len(s.loop_points) == 2
    assert len(s.integration_points) == len(s.quad_weights)


def test_transform_translation():
    s = MagnetometerLoop(dimensions=(.01, .02), transform=translation(.1, -.2, .3))
    np.testing.assert_allclose(s.integration_points.mean(axis=0), [.1, -.2, .3])


def test_transform_rotation_of_normal():
    t = np.eye(4)
    theta = np.pi / 2
    t[:3, :3] = [[np.cos(theta), 0, np.sin(theta)],
                  [0, 1, 0],
                  [-np.sin(theta), 0, np.cos(theta)]]
    s = MagnetometerLoop(transform=t)
    np.testing.assert_allclose(s.normal, [1, 0, 0], atol=1e-12)


@pytest.mark.parametrize("t", [np.zeros((3, 3)), np.zeros((4, 4))])
def test_invalid_transform(t):
    with pytest.raises(ValueError):
        MagnetometerLoop(transform=t)


def test_new_from_transform_returns_new_sensor_without_mutation():
    s = MagnetometerLoop()
    moved = s.new_from_transform(translation(.2, 0, 0))
    np.testing.assert_allclose(s.integration_points.mean(axis=0), [0, 0, 0], atol=1e-12)
    np.testing.assert_allclose(moved.integration_points.mean(axis=0), [.2, 0, 0], atol=1e-12)


def test_update_position_is_functional_not_mutating():
    s = MagnetometerLoop()
    moved = s.update_position(translation(.1, 0, 0))
    assert moved is not s
    np.testing.assert_allclose(moved.integration_points.mean(axis=0), [.1, 0, 0], atol=1e-12)


def test_uniform_bfield_magnetometer_flux():
    s = MagnetometerLoop(dimensions=(.01, .02), quad_scheme=("dunavant", 3))
    b = np.tile([0., 0., 1.], (len(s.integration_points), 1))
    assert s.measure_bfield(lambda p: np.tile([0., 0., 1.], (len(p), 1))) == pytest.approx(2e-4)


def test_uniform_bfield_gradiometer_cancels():
    s = GradiometerLoop(dimensions=(.01, .02), baseline=.014)
    flux = s.measure_bfield(lambda p: np.tile([0., 0., 1.], (len(p), 1)))
    assert flux == pytest.approx(0., abs=1e-14)


def test_in_plane_bfield_has_zero_flux():
    s = MagnetometerLoop(dimensions=(.01, .02))
    flux = s.measure_bfield(lambda p: np.tile([1., 0., 0.], (len(p), 1)))
    assert flux == pytest.approx(0., abs=1e-14)


def test_constant_vector_potential_closed_loop_zero():
    s = MagnetometerLoop(dimensions=(.01, .02))
    flux = s.measure_afield(lambda p: np.tile([1., 2., 3.], (len(p), 1)))
    assert flux == pytest.approx(0., abs=1e-12)


def test_stokes_theorem_rectangle():
    s = MagnetometerLoop(dimensions=(2., 3.), quad_scheme=("dunavant", 3))
    def a(p):
        return np.column_stack((-.5*p[:, 1], .5*p[:, 0], np.zeros(len(p))))
    assert s.measure_afield(a) == pytest.approx(6., rel=1e-10)
    
def test_reciprocity():
    s1 = MagnetometerLoop(dimensions=(0.01, 0.01), quad_scheme=("dunavant", 3))
    s2 = s1.new_from_transform(translation(z=0.1))
    
    y1 = s2.measure_bfield(s1.bfield_self)
    y2 = s2.measure_afield(s1.afield_self)
    
    np.testing.assert_allclose(y2, y1, rtol=1e-2)
    
    s1 = GradiometerLoop(dimensions=(0.01, 0.01), baseline=0.01, quad_scheme=("dunavant", 3))
    s2 = s1.new_from_transform(translation(z=0.1))
    
    y1 = s2.measure_bfield(s1.bfield_self)
    y2 = s2.measure_afield(s1.afield_self)
    
    np.testing.assert_allclose(y2, y1, rtol=1e-2)
    


def test_gradiometer_signed_weights_cancel():
    s = GradiometerLoop(dimensions=(.007, .021), baseline=.014)
    assert np.sum(s.quad_weights) == pytest.approx(0., abs=1e-14)


def test_gradiometer_signed_first_moment():
    baseline = .014
    s = GradiometerLoop(dimensions=(.007, .021), baseline=baseline)
    moment = np.einsum("i,ij->j", s.quad_weights, s.integration_points)
    np.testing.assert_allclose(moment, [baseline, 0., 0.], atol=1e-12)


def test_magnetometer_quadrature_centroid():
    s = MagnetometerLoop(dimensions=(.01, .02))
    centroid = np.average(s.integration_points, axis=0, weights=s.quad_weights)
    np.testing.assert_allclose(centroid, [0, 0, 0], atol=1e-12)


def test_gradiometer_absolute_weight_centroid():
    s = GradiometerLoop(dimensions=(.01, .02), baseline=.014)
    centroid = np.average(s.integration_points, axis=0, weights=np.abs(s.quad_weights))
    np.testing.assert_allclose(centroid, [0, 0, 0], atol=1e-12)


def test_opm_eager_transform_and_measurement():
    s = MagnetometerOPM(axes=(2,), transform=translation(.1, .2, .3))
    np.testing.assert_allclose(s.integration_points, [[.1, .2, .3]])
    np.testing.assert_allclose(s.measure_bfield(lambda p: np.tile([0, 0, 2.], (len(p), 1))), [2.])


def test_three_axis_eager_transform():
    s = ThreeAxis([[0, 0, 0], [1, 0, 0]], [[0, 0, 1]], translation(0, 0, 2))
    np.testing.assert_allclose(s.integration_points, [[0, 0, 2], [1, 0, 2]])
    np.testing.assert_allclose(s.measure_bfield(lambda p: np.tile([0, 0, 3.], (len(p), 1))), [3, 3])


def test_sensor_array_integration_points_and_fluxes():
    base = MagnetometerLoop(dimensions=(.01, .01))
    arr = SensorArray(base, [np.eye(4), translation(.05, 0, 0)], ["a", "b"])
    assert arr.integration_points.shape[0] == 2
    out = arr.fluxes(lambda p: np.tile([0., 0., 1.], (len(p), 1)))
    np.testing.assert_allclose(out, [1e-4, 1e-4])


def test_mixed_array_integration_points_property():
    mag = SensorArray(MagnetometerLoop(), [np.eye(4)], ["m"])
    grad = SensorArray(GradiometerLoop(), [np.eye(4)], ["g"])
    mixed = MixedArray([mag, grad])
    points = mixed.integration_points
    assert isinstance(points, np.ndarray)
    assert points.ndim == 2 and points.shape[1] == 3
    expected = np.concatenate([mag.integration_points.reshape(-1, 3),
                               grad.integration_points.reshape(-1, 3)])
    np.testing.assert_allclose(points, expected)


def test_mixed_array_delegates_flux_methods():
    mag = SensorArray(MagnetometerLoop(dimensions=(.01, .01)), [np.eye(4)], ["m"])
    grad = SensorArray(GradiometerLoop(dimensions=(.01, .01)), [np.eye(4)], ["g"])
    mixed = MixedArray([mag, grad])
    result = mixed.fluxes(lambda p: np.tile([0., 0., 1.], (len(p), 1)))
    assert len(result) == 2
    np.testing.assert_allclose(result[0], [1e-4], atol=1e-12)
    np.testing.assert_allclose(result[1], [0.], atol=1e-12)


def test_mixed_array_nonconcatenating_mode():
    mag = SensorArray(MagnetometerLoop(), [np.eye(4)], ["m"])
    mixed = MixedArray([mag], concatenate=False)
    assert isinstance(mixed.integration_points, list)
    assert len(mixed.integration_points) == 1
