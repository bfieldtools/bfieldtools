"""Cell-current representations from oriented volume edges or face fluxes."""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.sparse import coo_matrix, csr_matrix, hstack, isspmatrix_csr

from .currents import _global_fluxes
from .mesh import TETRA_EDGES, TetraMesh
from .topology import tree_cotree_gauge

if TYPE_CHECKING:
    from .topology import TetraTopology, TreeCotreeGauge


@dataclass(frozen=True, eq=False)
class CellCurrentBasis:
    """Piecewise-constant currents on an ordered tetrahedral mesh.

    Attributes
    ----------
    mesh : TetraMesh
        Geometry and cell ordering used by the current operators.
    operators : tuple of scipy.sparse.csr_matrix
        Three real, finite matrices mapping coefficients to the x, y, and z
        current-density components. Each has shape (ncells, n_dofs), with
        rows following `mesh.tetrahedra`. For coordinates in metres and
        coefficients in amperes, operator entries have units of 1/m².
    n_dofs : int
        Number of coefficient columns, derived from the operator shapes.

    See Also
    --------
    build_cell_current_basis : Build complete cell currents from mesh and topology.
    build_edge_current_basis : Construct local currents from a chosen edge gauge.

    Notes
    -----
    The container retains geometry and operators without topology or gauge
    metadata. It checks layout and real finite values; conservation, boundary
    conditions, and independence are responsibilities of the construction
    algorithm. `build_cell_current_basis` constructs the complete current
    space. Frozen fields prevent reassignment; sparse matrix
    storage remains mutable.
    """

    mesh: TetraMesh
    operators: tuple[csr_matrix, csr_matrix, csr_matrix]

    def __post_init__(self) -> None:
        if len(self.operators) != 3 or any(
            not isspmatrix_csr(operator) for operator in self.operators
        ):
            raise ValueError("operators must contain three CSR matrices")
        shape = self.operators[0].shape
        if shape[0] != len(self.mesh.tetrahedra) or any(
            operator.shape != shape for operator in self.operators
        ):
            raise ValueError("operators must share shape (ncells, n_dofs)")
        if any(
            np.iscomplexobj(operator.data) or not np.all(np.isfinite(operator.data))
            for operator in self.operators
        ):
            raise ValueError("current operators must be real and finite")

    @property
    def n_dofs(self) -> int:
        """Number of coefficient columns, independent of their construction."""
        return self.operators[0].shape[1]


def build_edge_current_basis(
    mesh: TetraMesh, topology: TetraTopology, gauge: TreeCotreeGauge
) -> CellCurrentBasis:
    """Build cell-current operators from an explicitly chosen edge gauge.

    This supplies local curls only when the topology has handles.
    Use build_cell_current_basis(mesh, topology) for the full space.
    Mesh and topology must have identical ordered connectivity. The result does
    not retain topology or gauge; keep those separately for flux interpretation.
    """
    return CellCurrentBasis(
        mesh, cell_current_operators(mesh, topology, gauge.retained_edges)
    )


def _check_connectivity(mesh: TetraMesh, topology: TetraTopology) -> None:
    if len(mesh.vertices) != topology.n_vertices or not np.array_equal(
        mesh.tetrahedra, topology.tetrahedra
    ):
        raise ValueError("mesh and topology must have identical ordered connectivity")


def build_cell_current_basis(
    mesh: TetraMesh,
    topology: TetraTopology,
    *,
    rtol: float = 1e-10,
    maxiter: int | None = None,
) -> CellCurrentBasis:
    """Build local edge-curl currents and append global harmonic currents.

    Parameters
    ----------
    mesh : TetraMesh
        Geometry used to construct constant Cartesian cell currents.
    topology : TetraTopology
        Connectivity and orientations, matching the mesh's ordered cells.
    rtol : float, default 1e-10
        Relative SVD rank tolerance for global-mode extraction.
    maxiter : int or None, optional
        Maximum ARPACK iterations for global-mode extraction. None uses
        SciPy's default.

    Returns
    -------
    CellCurrentBasis
        Independent local edge curls followed by global harmonic currents.
        Retains only the mesh and Cartesian current operators.

    Notes
    -----
    A cavity-aware cotree gauge selects the local edges. Their currents are
    constructed directly from the edge-curl formula. Only global face-flux
    modes are reconstructed with RT0 and appended. Balls and cavity-only
    solids need no face reconstruction or SVD. For handles, sparse SVD
    finds the global modes and one extra singular value to check the gap.
    Global modes use the identity face-flux metric.
    """
    _check_connectivity(mesh, topology)
    gauge = tree_cotree_gauge(topology)
    global_fluxes = _global_fluxes(topology, rtol=rtol, maxiter=maxiter)
    local = cell_current_operators(mesh, topology, gauge.retained_edges)
    if global_fluxes.shape[1] == 0:
        return CellCurrentBasis(mesh, local)
    harmonic = cell_face_current_operators(mesh, topology, global_fluxes)
    operators = tuple(hstack((a, b), format="csr") for a, b in zip(local, harmonic))
    return CellCurrentBasis(mesh, operators)


def cell_face_current_operators(
    mesh: TetraMesh, topology: TetraTopology, fluxes: csr_matrix
) -> tuple[csr_matrix, csr_matrix, csr_matrix]:
    """Reconstruct conserved face columns as Cartesian current operators.

    Parameters
    ----------
    mesh : TetraMesh
        Geometry used for RT0 reconstruction.
    topology : TetraTopology
        Connectivity and orientations matching the mesh's ordered cells.
    fluxes : scipy.sparse.csr_matrix, shape (nfaces, n_dofs)
        Real conserved flux columns, with zero boundary rows. Rows must
        follow `topology.faces` and its orientations.

    Returns
    -------
    tuple of scipy.sparse.csr_matrix
        Three component operators, each with shape (ncells, n_dofs).

    Notes
    -----
    Validates connectivity, finite values, conservation, and boundary flux.
    Independence of supplied columns is the caller's responsibility. This
    lower-level reconstruction supports global modes and custom flux spaces;
    use `build_cell_current_basis` for complete currents in all geometries.
    """
    _check_connectivity(mesh, topology)
    if not isspmatrix_csr(fluxes) or fluxes.shape[0] != len(topology.faces):
        raise ValueError("fluxes must be a CSR matrix with one row per face")
    if np.iscomplexobj(fluxes.data) or not np.all(np.isfinite(fluxes.data)):
        raise ValueError("fluxes must be real and finite")
    if fluxes[topology.boundary_face_mask].count_nonzero():
        raise ValueError("fluxes must vanish on boundary faces")
    # Dense nullspace construction has columnwise roundoff, including in cells
    # where the exact representative vanishes (e.g. another disconnected solid).
    # Use each column's scale, without an absolute floor that would hide invalid
    # fluxes when the entire column is small.
    balances = topology.divergence @ fluxes
    if fluxes.shape[1]:
        scales = abs(fluxes).max(axis=0).toarray().ravel()
        residual = balances.tocoo()
        if np.any(
            abs(residual.data) > 256 * np.finfo(float).eps * scales[residual.col]
        ):
            raise ValueError("fluxes must conserve current in every cell")
    ncells = len(mesh.tetrahedra)
    rows = np.repeat(np.arange(ncells), 4)
    columns = topology.cell_faces.ravel()
    operators = []
    # RT0: sum_i q_out,i (r-r_i)/(3V). Since sum_i q_out,i = 0,
    # evaluate at the centroid; the result is independent of r. Local face i
    # is opposite local vertex i in TETRA_FACES.
    for component in range(3):
        weights = (
            topology.cell_face_signs
            * (
                mesh.cell_centers[:, component, None]
                - mesh.vertices[mesh.tetrahedra, component]
            )
            / (3 * mesh.volumes[:, None])
        )
        reconstruction = coo_matrix(
            (weights.ravel(), (rows, columns)),
            shape=(ncells, len(topology.faces)),
        ).tocsr()
        operator = (reconstruction @ fluxes).tocsr()
        operator.eliminate_zeros()
        operators.append(operator)
    return tuple(operators)


def cell_current_operators(
    mesh: TetraMesh, topology: TetraTopology, retained_edges: ArrayLike
) -> tuple[csr_matrix, csr_matrix, csr_matrix]:
    """Build sparse coefficient-to-cell-current maps (Bx, By, Bz).

    Edge selection alone determines column order; no gauge is chosen here.
    Conservation at boundaries and independence depend on that selection.
    Gather opposing-edge endpoints only for selected local edges, then assemble
    one component at a time, avoiding full (ncells, 6, 3) arrays and leaving
    mesh.cell_edge_vectors unpopulated.
    """
    _check_connectivity(mesh, topology)
    retained_edges = np.asarray(retained_edges)
    if retained_edges.ndim != 1 or (
        retained_edges.size and not np.issubdtype(retained_edges.dtype, np.integer)
    ):
        raise ValueError("retained_edges must be a one-dimensional integer array")
    retained_edges = retained_edges.astype(np.int64, copy=False)
    if np.any(retained_edges < 0) or np.any(retained_edges >= len(topology.edges)):
        raise ValueError("retained edge index is out of range")
    if len(np.unique(retained_edges)) != len(retained_edges):
        raise ValueError("retained_edges must be unique")
    ncells = len(mesh.tetrahedra)
    ndofs = len(retained_edges)
    edge_to_dof = np.full(len(topology.edges), -1, dtype=np.int64)
    edge_to_dof[retained_edges] = np.arange(ndofs)
    columns = edge_to_dof[topology.cell_edges]
    cells, local_edges = np.nonzero(columns >= 0)
    columns = columns[cells, local_edges]
    opposing_edges = np.asarray(TETRA_EDGES)[(local_edges + 3) % 6]
    tails = mesh.tetrahedra[cells, opposing_edges[:, 0]]
    heads = mesh.tetrahedra[cells, opposing_edges[:, 1]]
    scales = topology.cell_edge_signs[cells, local_edges] / (3 * mesh.volumes[cells])
    operators = []
    for component in range(3):
        values = (
            mesh.vertices[heads, component] - mesh.vertices[tails, component]
        ) * scales
        operator = coo_matrix(
            (values, (cells, columns)),
            shape=(ncells, ndofs),
        ).tocsr()
        operator.eliminate_zeros()
        operators.append(operator)
    return operators[0], operators[1], operators[2]


def reconstruct_currents(
    basis: CellCurrentBasis, coefficients: ArrayLike
) -> NDArray[np.floating | np.complexfloating]:
    """Reconstruct constant Cartesian currents from one or several coefficient sets.

    Input shape is (n_dofs,) or (n_dofs, nfields); output shape is (ncells, 3)
    or (ncells, 3, nfields), respectively. With coefficients in A and coordinates
    in metres, the result is in A/m². Complex phasors are supported.
    """
    coefficients = np.asarray(coefficients)
    if coefficients.ndim not in (1, 2) or coefficients.shape[0] != basis.n_dofs:
        raise ValueError("coefficients must have shape (n_dofs,) or (n_dofs, nfields)")
    return np.stack([operator @ coefficients for operator in basis.operators], axis=1)
