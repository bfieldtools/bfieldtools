"""Complete conserved face-flux spaces, including handles and cavities.

Global modes are the right nullspace of the sparse stacked divergence and
transpose-curl operators. A sparse tree gauge selects local curls; only
handle modes require a size-limited dense SVD.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray
from scipy.linalg import svd
from scipy.sparse import coo_matrix, csr_matrix, hstack, vstack

from .topology import TetraTopology, tree_cotree_gauge


@dataclass(frozen=True, eq=False)
class ConservedFluxBasis:
    """Geometry-independent coefficients mapped to oriented face fluxes.

    Attributes
    ----------
    fluxes : scipy.sparse.csr_matrix, shape (nfaces, n_dofs)
        Independent conserved face-flux columns, with zero boundary rows.
        Maps current coefficients in amperes to face fluxes in amperes.
    local_edges : ndarray of int or None, shape (nlocal,)
        Global indices of the edges whose curls form the first columns.
        None when local/global metadata is not supplied.
    n_global : int or None
        Number of appended global columns. None when local/global metadata
        is not supplied.
    n_dofs : int
        Number of current coefficients, derived from the flux-matrix shape.

    See Also
    --------
    build_flux_basis : Construct independent local curls and global modes.

    Notes
    -----
    For `build_flux_basis`, the first ``len(local_edges)`` columns are the
    original edge curls. The remaining `n_global` columns are Euclidean
    orthonormal face-flux representatives orthogonal to all interior edge
    curls. They are not normalized to a particular physical cut.

    Rows follow the face ordering and orientations of the topology used
    during construction. The topology is supplied separately for Cartesian
    reconstruction; this container does not retain it.

    Keep this object separately from the Cartesian `CellCurrentBasis` used
    for assembly. Frozen fields prevent reassignment; sparse matrix storage
    remains mutable.
    """

    fluxes: csr_matrix
    local_edges: NDArray[np.int64] | None = None
    n_global: int | None = None

    @property
    def n_dofs(self) -> int:
        return self.fluxes.shape[1]


def build_flux_basis(
    topology: TetraTopology, *, rtol: float = 1e-10, max_dense_entries: int = 4_000_000
) -> ConservedFluxBasis:
    """Build the complete current space for balls, cavities, and handles.

    A sparse boundary-aware tree gauge selects independent original edge curls.
    Each boundary surface is contracted separately, removing cavity gauges as
    well as interior nodal gradients. No numerical local rank selection is used.
    If handles exist, append the right nullspace of [D_i; C_i.T], enforcing
    conservation and orthogonality to all local curls. These global modes use
    the identity face-flux metric, not geometry-weighted RT0 mass weighting.

    Balls and solids with cavities but no handles require no dense solve.
    For handles, rtol sets the SVD rank threshold relative to the largest
    singular value; max_dense_entries bounds each dense input and the square
    right-singular-vector workspace, not total memory. The stack is sparse,
    but its reference nullspace solve is dense.
    """
    gauge = tree_cotree_gauge(topology)
    global_fluxes = _global_fluxes(
        topology, rtol=rtol, max_dense_entries=max_dense_entries
    )
    fluxes = hstack((gauge.curl, global_fluxes), format="csr")
    return ConservedFluxBasis(fluxes, gauge.retained_edges, topology.n_global)


def _global_fluxes(
    topology: TetraTopology,
    *,
    rtol: float,
    max_dense_entries: int,
) -> csr_matrix:
    """Find global modes from topology alone, independently of local gauging."""
    if not np.isfinite(rtol) or not 0 < rtol < 1:
        raise ValueError("rtol must be finite and between zero and one")
    if (
        isinstance(max_dense_entries, (bool, np.bool_))
        or not isinstance(max_dense_entries, (int, np.integer))
        or max_dense_entries < 1
    ):
        raise ValueError("max_dense_entries must be a positive integer")
    n_global = topology.n_global
    if n_global == 0:
        return csr_matrix((len(topology.faces), 0), dtype=float)
    face_ids = np.flatnonzero(~topology.boundary_face_mask)
    edge_ids = np.flatnonzero(~topology.boundary_edge_mask)
    divergence = topology.divergence[:, face_ids].astype(float)
    local = topology.curl[face_ids][:, edge_ids].astype(float)
    stacked = vstack((divergence, local.T), format="csr")
    nfaces = len(face_ids)
    if max(stacked.shape[0] * nfaces, nfaces**2) > max_dense_entries:
        raise ValueError("dense reference exceeds max_dense_entries")
    # Wide stacks need full Vh to include implicit zero singular values.
    _, singular, vh = svd(stacked.toarray(), full_matrices=stacked.shape[0] < nfaces)
    rank = int(np.count_nonzero(singular > rtol * singular.max()))
    harmonic = vh[rank:].T
    if harmonic.shape[1] != n_global:
        raise ValueError("inconsistent numerical ranks; adjust rtol")
    return coo_matrix(
        (
            harmonic.ravel(),
            (
                np.repeat(face_ids, n_global),
                np.tile(np.arange(n_global), len(face_ids)),
            ),
        ),
        shape=(len(topology.faces), n_global),
    ).tocsr()
