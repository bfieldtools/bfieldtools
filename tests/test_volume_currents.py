"""Complete volume currents on handles, cavities, and disconnected solids."""

from dataclasses import replace
from unittest.mock import patch

import numpy as np
import pytest
from scipy.linalg import eigvalsh, null_space
from scipy.sparse import csr_matrix, diags, vstack
from scipy.sparse.linalg import ArpackNoConvergence

from bfieldtools.volume import (
    ConservedFluxBasis,
    TetraMesh,
    build_flux_basis,
    build_edge_current_basis,
    build_cell_current_basis,
    CellCurrentBasis,
    cell_face_current_operators,
    build_topology,
    inductance_matrix,
    loop_coupling,
    reconstruct_currents,
    resistance_matrix,
    tetrahedron_interaction_matrix,
    tree_cotree_gauge,
)
from .test_volume_topology import cube_mesh


def ring_mesh():
    return cube_mesh(3, omit=tuple((1, 1, z) for z in range(3)))


def double_mesh(mesh):
    return TetraMesh(
        np.concatenate((mesh.vertices, mesh.vertices + [2, 0, 0], [[9, 9, 9]])),
        np.concatenate((mesh.tetrahedra, mesh.tetrahedra + len(mesh.vertices))),
    )


def _face_basis(mesh, topology, *, flux_basis):
    """Independent RT0 reference from explicit conserved face columns."""
    return CellCurrentBasis(
        mesh, cell_face_current_operators(mesh, topology, flux_basis.fluxes)
    )


def conserved_reference(topology):
    """Independent full divergence-nullspace reference; no local curl input."""
    interior = np.flatnonzero(~topology.boundary_face_mask)
    z = null_space(topology.divergence[:, interior].toarray().astype(float))
    fluxes = np.zeros((len(topology.faces), z.shape[1]))
    fluxes[interior] = z
    return ConservedFluxBasis(csr_matrix(fluxes))


@pytest.mark.parametrize(
    "mesh, expected_global",
    [
        (cube_mesh(1), 0),
        (cube_mesh(2), 0),
        (ring_mesh(), 1),
        (cube_mesh(3, omit=((1, 1, 1),)), 0),
        (double_mesh(ring_mesh()), 2),
        (double_mesh(cube_mesh(3, omit=((1, 1, 1),))), 0),
        (cube_mesh(5, omit=tuple((x, 2, z) for x in (1, 3) for z in range(5))), 2),
        (cube_mesh(5, omit=tuple((3, 3, z) for z in range(5)) + ((1, 1, 2),)), 1),
        # Thin two-handle slab: no interior vertices, so the stack is wide.
        (
            cube_mesh(
                5,
                omit=tuple(
                    (x, y, z)
                    for x in range(5)
                    for y in range(5)
                    for z in range(5)
                    if z != 0 or (x, y) in ((1, 2), (3, 2))
                ),
            ),
            2,
        ),
        (TetraMesh(np.vstack((np.zeros(3), np.eye(3))), [[0, 1, 2, 3]]), 0),
    ],
)
def test_complete_flux_spaces(mesh, expected_global):
    topology = build_topology(mesh)
    augmented = build_flux_basis(topology)
    assert augmented.n_global == expected_global
    gauge = tree_cotree_gauge(topology)
    assert topology.n_global == expected_global
    np.testing.assert_array_equal(augmented.local_edges, gauge.retained_edges)
    np.testing.assert_array_equal(
        augmented.fluxes[:, : gauge.n_dofs].toarray(), gauge.curl.toarray()
    )
    reference = conserved_reference(topology)
    dimension = reference.n_dofs
    assert augmented.n_dofs == dimension
    fluxes = augmented.fluxes.toarray()
    if dimension:
        assert np.linalg.matrix_rank(fluxes) == dimension
    else:
        assert fluxes.shape[1] == 0
    np.testing.assert_allclose(topology.divergence @ fluxes, 0, atol=2e-13)
    np.testing.assert_array_equal(fluxes[topology.boundary_face_mask], 0)
    coefficients = np.linalg.lstsq(fluxes, reference.fluxes.toarray(), rcond=None)[0]
    np.testing.assert_allclose(
        fluxes @ coefficients, reference.fluxes.toarray(), atol=2e-13
    )
    # Independently integrate reconstructed currents through every face of
    # every cell: checks RT reconstruction, orientation, and continuity.
    basis = build_cell_current_basis(mesh, topology)
    currents = reconstruct_currents(basis, np.eye(dimension))
    triangles = mesh.vertices[topology.faces]
    area_vectors = (
        np.cross(triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0])
        / 2
    )
    measured = np.einsum("tfi,tik->tfk", area_vectors[topology.cell_faces], currents)
    np.testing.assert_allclose(measured, fluxes[topology.cell_faces], atol=3e-13)
    nlocal = len(augmented.local_edges)
    np.testing.assert_array_equal(
        fluxes[:, :nlocal], topology.curl[:, augmented.local_edges].toarray()
    )
    global_fluxes = fluxes[:, nlocal:]
    np.testing.assert_allclose(
        global_fluxes.T @ global_fluxes, np.eye(expected_global), atol=1e-13
    )
    # The stack uses ALL interior edge curls, including redundant potentials.
    np.testing.assert_allclose(
        topology.curl[:, ~topology.boundary_edge_mask].T @ global_fluxes,
        0,
        atol=1e-13,
    )


@pytest.mark.parametrize(
    "mesh", [cube_mesh(2), cube_mesh(3, omit=((1, 1, 1),)), ring_mesh()]
)
def test_cell_builder_matches_full_face_reconstruction(mesh, mocker):
    topology = build_topology(mesh)
    supplied = build_flux_basis(topology, rtol=1e-9)
    reference = _face_basis(mesh, topology, flux_basis=supplied)
    from bfieldtools.volume.currents import _global_fluxes

    construct = mocker.patch(
        "bfieldtools.volume.basis._global_fluxes", wraps=_global_fluxes
    )
    actual = build_cell_current_basis(mesh, topology, rtol=1e-9, maxiter=1000)
    construct.assert_called_once_with(topology, rtol=1e-9, maxiter=1000)
    assert actual.n_dofs == reference.n_dofs
    for a, b in zip(actual.operators, reference.operators):
        np.testing.assert_allclose(a.toarray(), b.toarray(), atol=1e-13)


def test_global_fluxes_are_independent_of_gauge(mocker):
    from bfieldtools.volume.currents import _global_fluxes

    topology = build_topology(ring_mesh())
    mocker.patch(
        "bfieldtools.volume.currents.tree_cotree_gauge",
        side_effect=AssertionError("global modes must not build a gauge"),
    )
    fluxes = _global_fluxes(topology, rtol=1e-10, maxiter=None)
    assert topology.n_global == 1
    assert fluxes.shape == (len(topology.faces), 1)
    np.testing.assert_allclose(topology.divergence @ fluxes.toarray(), 0, atol=1e-13)
    np.testing.assert_array_equal(fluxes[topology.boundary_face_mask].toarray(), 0)
    np.testing.assert_allclose(
        topology.curl[:, ~topology.boundary_edge_mask].T @ fluxes.toarray(),
        0,
        atol=1e-13,
    )
    np.testing.assert_allclose((fluxes.T @ fluxes).toarray(), np.eye(1), atol=1e-13)


@pytest.mark.parametrize(
    "mesh",
    [
        ring_mesh(),
        double_mesh(ring_mesh()),
        cube_mesh(
            5,
            omit=tuple(
                (x, y, z)
                for x in range(5)
                for y in range(5)
                for z in range(5)
                if z != 0 or (x, y) in ((1, 2), (3, 2))
            ),
        ),
    ],
)
def test_sparse_global_space_matches_dense_reference(mesh, mocker):
    from bfieldtools.volume import currents

    topology = build_topology(mesh)
    faces = ~topology.boundary_face_mask
    stacked = vstack(
        (
            topology.divergence[:, faces].astype(float),
            topology.curl[faces][:, ~topology.boundary_edge_mask].T.astype(float),
        ),
        format="csr",
    )
    expected = null_space(stacked.toarray(), rcond=1e-10)
    assert expected.shape[1] == topology.n_global
    solve = mocker.spy(currents, "svds")
    # Neither the full stacked matrix nor a sparse Gram matrix may be
    # converted to dense storage inside the construction.
    with patch.object(
        csr_matrix, "toarray", side_effect=AssertionError("dense conversion")
    ):
        fluxes = currents._global_fluxes(topology, rtol=1e-10, maxiter=1000)
    actual = fluxes[faces].toarray()
    np.testing.assert_allclose(actual, expected @ (expected.T @ actual), atol=1e-13)
    np.testing.assert_allclose(actual.T @ actual, np.eye(topology.n_global), atol=1e-13)
    assert solve.call_args.kwargs["k"] == topology.n_global + 1
    assert solve.call_args.kwargs["which"] == "SM"
    solved_matrix = solve.call_args.args[0]
    assert solved_matrix.shape[0] >= solved_matrix.shape[1]
    singular = np.sort(solve.spy_return[1])
    assert singular[-2] < 1e-12
    assert singular[-1] > 1e-3


def test_sparse_global_modes_on_refined_ring():
    from bfieldtools.volume.currents import _global_fluxes

    mesh = cube_mesh(6, omit=tuple((2, 2, z) for z in range(6)))
    topology = build_topology(mesh)
    assert np.count_nonzero(~topology.boundary_face_mask) > 2000
    with patch.object(
        csr_matrix, "toarray", side_effect=AssertionError("dense conversion")
    ):
        fluxes = _global_fluxes(topology, rtol=1e-10, maxiter=1000)
    assert fluxes.shape == (len(topology.faces), 1)
    np.testing.assert_allclose((topology.divergence @ fluxes).data, 0, atol=1e-13)
    np.testing.assert_allclose((fluxes.T @ fluxes).toarray(), [[1]], atol=1e-13)


def test_sparse_svd_sorts_singular_vectors(mocker):
    from bfieldtools.volume.currents import _nullspace_with_gap

    matrix = diags(np.arange(8, dtype=float), format="csr")
    mocker.patch(
        "bfieldtools.volume.currents.svds",
        return_value=(
            None,
            np.array([1.0, 0.0]),
            np.eye(8)[[1, 0]],
        ),
    )
    actual = _nullspace_with_gap(matrix, 1, rtol=1e-10, maxiter=None)
    np.testing.assert_array_equal(actual[:, 0], np.eye(8)[0])


@pytest.mark.parametrize("singular", [[0.01, 1.0], [0.0, 0.0], [0.0, 1e-12]])
def test_sparse_svd_rejects_unresolved_spectral_gap(singular, mocker):
    from bfieldtools.volume.currents import _nullspace_with_gap

    matrix = diags(np.arange(8, dtype=float), format="csr")
    mocker.patch(
        "bfieldtools.volume.currents.svds",
        return_value=(
            None,
            np.asarray(singular),
            np.eye(8)[:2],
        ),
    )
    with pytest.raises(RuntimeError, match="spectral gap"):
        _nullspace_with_gap(matrix, 1, rtol=1e-10, maxiter=None)


@pytest.mark.parametrize("invalid", ["residual", "orthogonality", "nonfinite"])
def test_sparse_svd_rejects_invalid_vectors(invalid, mocker):
    from bfieldtools.volume.currents import _nullspace_with_gap

    n_global = 2 if invalid == "orthogonality" else 1
    diagonal = np.r_[np.zeros(n_global), np.arange(1, 9 - n_global)]
    matrix = diags(diagonal, format="csr")
    singular = np.r_[np.zeros(n_global), 1.0]
    vh = np.eye(8)[: n_global + 1]
    if invalid == "residual":
        vh[0] = np.eye(8)[1]
    elif invalid == "orthogonality":
        vh[1] = vh[0]
    else:
        vh[0, 0] = np.nan
    mocker.patch("bfieldtools.volume.currents.svds", return_value=(None, singular, vh))
    with pytest.raises(RuntimeError, match="residual checks|nonfinite"):
        _nullspace_with_gap(matrix, n_global, rtol=1e-10, maxiter=None)


def test_sparse_svd_reports_nonconvergence(mocker):
    from bfieldtools.volume.currents import _nullspace_with_gap

    failure = ArpackNoConvergence("iteration limit", np.empty(0), np.empty((8, 0)))
    mocker.patch("bfieldtools.volume.currents.svds", side_effect=failure)
    with pytest.raises(RuntimeError, match="did not converge") as error:
        _nullspace_with_gap(csr_matrix(np.eye(8)), 1, rtol=1e-10, maxiter=1)
    assert error.value.__cause__ is failure


def test_ring_global_current_crosses_cut_local_curls_do_not():
    mesh = ring_mesh()
    topology = build_topology(mesh)
    space = build_flux_basis(topology)
    triangles = mesh.vertices[topology.faces]
    on_cut = np.all(np.isclose(triangles[:, :, 1], 1 / 3), axis=1)
    on_cut &= np.all(triangles[:, :, 0] >= 2 / 3 - 1e-14, axis=1)
    normals = np.cross(
        triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0]
    )
    cut = on_cut * np.sign(normals[:, 1])
    periods = cut @ space.fluxes
    np.testing.assert_allclose(periods[:-1], 0, atol=1e-14)
    assert abs(periods[-1]) > 0.1
    currents = reconstruct_currents(
        _face_basis(mesh, topology, flux_basis=space),
        np.r_[np.zeros(space.n_dofs - 1), 1 / periods[-1]],
    )
    assert np.linalg.norm(currents) > 0
    assert (cut @ (space.fluxes[:, -1] / periods[-1]))[0] == pytest.approx(1)


@pytest.mark.parametrize(
    "mesh", [cube_mesh(2), cube_mesh(3, omit=((1, 1, 1),)), ring_mesh()]
)
def test_face_reconstruction_matches_edge_operators(mesh):
    topology = build_topology(mesh)
    legacy = build_edge_current_basis(mesh, topology, tree_cotree_gauge(topology))
    # Use the old gauge's exact flux columns, testing the new reconstruction
    # without a numerically fitted change of basis.
    flux_basis = ConservedFluxBasis(tree_cotree_gauge(topology).curl)
    reconstructed = _face_basis(mesh, topology, flux_basis=flux_basis)
    for actual, expected in zip(reconstructed.operators, legacy.operators):
        np.testing.assert_allclose(actual.toarray(), expected.toarray(), atol=2e-14)


def test_impedance_coupling_and_modes_are_basis_invariant():
    mesh = ring_mesh()
    topology = build_topology(mesh)
    reference, augmented = conserved_reference(topology), build_flux_basis(topology)
    independent = _face_basis(mesh, topology, flux_basis=reference)
    local_global = build_cell_current_basis(mesh, topology)
    transform = np.linalg.lstsq(
        reference.fluxes.toarray(), augmented.fluxes.toarray(), rcond=None
    )[0]
    rho = np.linspace(1, 2, len(mesh.tetrahedra))
    rd = resistance_matrix(independent, rho).toarray()
    ra = resistance_matrix(local_global, rho).toarray()
    np.testing.assert_allclose(ra, transform.T @ rd @ transform, atol=3e-12)
    kernel = tetrahedron_interaction_matrix(mesh, quadrature_order=2, touching_order=4)
    md = inductance_matrix(independent, interactions=kernel)
    ma = inductance_matrix(local_global, interactions=kernel)
    np.testing.assert_allclose(ma, transform.T @ md @ transform, atol=1e-18)
    assert np.linalg.eigvalsh(ra).min() > 0
    np.testing.assert_allclose(eigvalsh(ra, ma), eigvalsh(rd, md), rtol=1e-10)
    loop = [[-1, -1, 2], [2, -1, 2], [2, 2, 2], [-1, 2, 2], [-1, -1, 2]]
    np.testing.assert_allclose(
        loop_coupling(local_global, loop),
        transform.T @ loop_coupling(independent, loop),
        atol=1e-19,
    )
    # Generic coefficients include the global mode and all local/global terms.
    x = np.random.default_rng(2).normal(size=local_global.n_dofs) * (1 + 1j)
    currents = reconstruct_currents(local_global, x)
    np.testing.assert_allclose(
        np.vdot(x, ra @ x).real,
        np.sum(rho[:, None] * mesh.volumes[:, None] * abs(currents) ** 2),
    )


def test_orientation_permutation_and_geometric_scaling():
    mesh = ring_mesh()
    topology = build_topology(mesh)
    space = build_flux_basis(topology)
    original = _face_basis(mesh, topology, flux_basis=space)
    rotation = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
    moved = TetraMesh(2 * mesh.vertices @ rotation.T + [3, 4, 5], mesh.tetrahedra)
    scaled = _face_basis(moved, topology, flux_basis=space)
    x = np.random.default_rng(3).normal(size=space.n_dofs)
    np.testing.assert_allclose(
        reconstruct_currents(scaled, x),
        reconstruct_currents(original, x) @ rotation.T / 4,
        atol=1e-13,
    )
    # Reversing cell vertex order is repaired by TetraMesh; arbitrary vertex
    # and cell permutations must preserve the physical represented space.
    rng = np.random.default_rng(9)
    order = rng.permutation(len(mesh.vertices))
    inverse = np.argsort(order)
    cell_order = rng.permutation(len(mesh.tetrahedra))
    shuffled = TetraMesh(
        mesh.vertices[order], inverse[mesh.tetrahedra[cell_order, ::-1]]
    )
    shuffled_topology = build_topology(shuffled)
    shuffled_space = build_flux_basis(shuffled_topology)
    assert shuffled_space.n_global == 1
    shuffled_basis = _face_basis(shuffled, shuffled_topology, flux_basis=shuffled_space)
    a = np.vstack([operator.toarray() for operator in original.operators])
    b = np.vstack(
        [
            operator.toarray()[np.argsort(cell_order)]
            for operator in shuffled_basis.operators
        ]
    )
    fit = np.linalg.lstsq(b, a, rcond=None)[0]
    np.testing.assert_allclose(b @ fit, a, atol=2e-12)


def test_reject_nonmanifold_boundaries():
    # Edge pinch, then a vertex-only pinch with otherwise closed edge links.
    vertices = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, -1, 0], [0, 0, -1]]
    mesh = TetraMesh(vertices, [[0, 1, 2, 3], [0, 1, 4, 5]])
    with pytest.raises(ValueError, match="manifold"):
        build_flux_basis(build_topology(mesh))
    vertices.append([-1, 0, 0])
    mesh = TetraMesh(vertices, [[0, 1, 2, 3], [0, 6, 4, 5]])
    with pytest.raises(ValueError, match="manifold"):
        build_flux_basis(build_topology(mesh))


@pytest.mark.parametrize("mesh", [cube_mesh(2), cube_mesh(3, omit=((1, 1, 1),))])
def test_no_handles_needs_no_svd_or_face_reconstruction(mesh, mocker):
    mocker.patch(
        "bfieldtools.volume.currents.svds", side_effect=AssertionError("unexpected SVD")
    )
    topology = build_topology(mesh)
    mocker.patch(
        "bfieldtools.volume.basis.cell_face_current_operators",
        side_effect=AssertionError("unexpected face reconstruction"),
    )
    basis = build_cell_current_basis(mesh, topology, maxiter=1)
    assert topology.n_global == 0
    assert basis.n_dofs > 0


def test_invalid_svd_settings():
    topology = build_topology(ring_mesh())
    for rtol in (0, -1, 1, np.nan):
        with pytest.raises(ValueError, match="rtol"):
            build_flux_basis(topology, rtol=rtol)
    for limit in (0, -1, 1.5, True):
        with pytest.raises(ValueError, match="maxiter"):
            build_flux_basis(topology, maxiter=limit)


def test_reconstruction_rejects_invalid_fluxes_and_connectivity():
    mesh = cube_mesh(1)
    topology = build_topology(mesh)
    space = build_flux_basis(topology)
    bad = space.fluxes.astype(float).tolil()
    bad[np.flatnonzero(topology.boundary_face_mask)[0], 0] = 1
    with pytest.raises(ValueError, match="boundary"):
        _face_basis(mesh, topology, flux_basis=replace(space, fluxes=bad.tocsr()))
    bad = space.fluxes.astype(float).tolil()
    bad[np.flatnonzero(~topology.boundary_face_mask)[0], 0] += 1
    with pytest.raises(ValueError, match="conserve"):
        _face_basis(mesh, topology, flux_basis=replace(space, fluxes=bad.tocsr()))
    bad = space.fluxes.astype(float)
    bad.data[0] = np.nan
    with pytest.raises(ValueError, match="finite"):
        _face_basis(mesh, topology, flux_basis=replace(space, fluxes=bad))
    with pytest.raises(ValueError, match="one row per face"):
        _face_basis(
            mesh, topology, flux_basis=replace(space, fluxes=csr_matrix((1, 1)))
        )
    shuffled = TetraMesh(mesh.vertices, mesh.tetrahedra[::-1])
    with pytest.raises(ValueError, match="connectivity"):
        _face_basis(shuffled, topology, flux_basis=space)
    # Cell reordering leaves the sorted global face ordering unchanged, so
    # the same flux columns can be reused with the new topology explicitly.
    original = _face_basis(mesh, topology, flux_basis=space)
    reordered = _face_basis(shuffled, build_topology(shuffled), flux_basis=space)
    for actual, expected in zip(reordered.operators, original.operators):
        np.testing.assert_allclose(
            actual.toarray(), expected.toarray()[::-1], atol=1e-13
        )
