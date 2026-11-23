"""Complete conserved face-flux spaces, including handles and cavities.

Global modes are the right nullspace of the sparse stacked divergence and
transpose-curl operators. A sparse tree gauge selects local curls; only
handle modes require a partial sparse SVD.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray
from scipy.sparse import coo_matrix, csr_matrix, hstack, vstack
from scipy.sparse.linalg import ArpackError, svds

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
    topology: TetraTopology, *, rtol: float = 1e-10, maxiter: int | None = None
) -> ConservedFluxBasis:
    """Build the complete current space for balls, cavities, and handles.

    A sparse boundary-aware tree gauge selects independent original edge curls.
    Each boundary surface is contracted separately, removing cavity gauges as
    well as interior nodal gradients. No numerical local rank selection is used.
    If handles exist, append the right nullspace of [D_i; C_i.T], enforcing
    conservation and orthogonality to all local curls. These global modes use
    the identity face-flux metric, not geometry-weighted RT0 mass weighting.

    Balls and solids with cavities but no handles skip the SVD. For handles,
    request n_global + 1 smallest singular values: the first n_global must
    be zero within rtol, and the extra value must show a clear spectral gap.
    The tolerance is scaled by a sparse matrix-norm bound. maxiter limits
    ARPACK iterations; None uses SciPy's default. No dense stack is formed.
    """
    gauge = tree_cotree_gauge(topology)
    global_fluxes = _global_fluxes(topology, rtol=rtol, maxiter=maxiter)
    fluxes = hstack((gauge.curl, global_fluxes), format="csr")
    return ConservedFluxBasis(fluxes, gauge.retained_edges, topology.n_global)


def _global_fluxes(
    topology: TetraTopology,
    *,
    rtol: float,
    maxiter: int | None,
) -> csr_matrix:
    """Find global modes from topology alone, independently of local gauging."""
    if not np.isfinite(rtol) or not 0 < rtol < 1:
        raise ValueError("rtol must be finite and between zero and one")
    if maxiter is not None and (
        isinstance(maxiter, (bool, np.bool_))
        or not isinstance(maxiter, (int, np.integer))
        or maxiter < 1
    ):
        raise ValueError("maxiter must be a positive integer or None")
    n_global = topology.n_global
    if n_global == 0:
        return csr_matrix((len(topology.faces), 0), dtype=float)
    face_ids = np.flatnonzero(~topology.boundary_face_mask)
    edge_ids = np.flatnonzero(~topology.boundary_edge_mask)
    divergence = topology.divergence[:, face_ids].astype(float)
    local = topology.curl[face_ids][:, edge_ids].astype(float)
    stacked = vstack((divergence, local.T), format="csr")
    harmonic = _nullspace_with_gap(stacked, n_global, rtol=rtol, maxiter=maxiter)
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


def _nullspace_with_gap(
    stacked: csr_matrix, n_global: int, *, rtol: float, maxiter: int | None
) -> NDArray[np.float64]:
    """Find the global modes and one nonzero singular value to check the gap.

    Zero rows make a wide stack square without changing its right nullspace.
    This keeps all zero modes visible to the partial SVD. A larger ARPACK
    search space helps resolve repeated zero values on separate conductors.
    A fixed random seed makes repeated constructions reproducible.

    Reject an unresolved gap, inaccurate vectors, or solver failure rather
    than returning an incomplete current space. Only the few requested
    vectors are dense; the stacked matrix stays sparse.
    """
    nrows, nfaces = stacked.shape
    if nrows < nfaces:
        stacked = vstack((stacked, csr_matrix((nfaces - nrows, nfaces))), format="csr")
    k = n_global + 1
    try:
        _, singular, vh = svds(
            stacked,
            k=k,
            which="SM",
            solver="arpack",
            tol=0,
            ncv=min(nfaces - 1, max(40, 8 * k)),
            maxiter=maxiter,
            return_singular_vectors="vh",
            rng=0,
        )
    except ArpackError as error:
        raise RuntimeError(
            "global-current sparse SVD did not converge; increase maxiter"
        ) from error
    order = np.argsort(singular)
    singular, vh = singular[order], vh[order]
    if not np.all(np.isfinite(singular)) or not np.all(np.isfinite(vh)):
        raise RuntimeError("global-current sparse SVD returned nonfinite values")
    # ||A||_2 <= sqrt(||A||_1 * ||A||_inf), computed without a second SVD.
    magnitude = abs(stacked)
    scale = np.sqrt(
        float(magnitude.sum(axis=0).max()) * float(magnitude.sum(axis=1).max())
    )
    threshold = rtol * scale
    if singular[n_global - 1] > threshold or singular[n_global] <= 10 * threshold:
        raise RuntimeError(
            "global-current spectral gap is unresolved: expected "
            f"{n_global} zero modes, singular values={singular}; "
            "adjust rtol or increase maxiter"
        )
    harmonic = vh[:n_global].T
    residual = np.linalg.norm(stacked @ harmonic, axis=0).max()
    orthogonality = np.linalg.norm(harmonic.T @ harmonic - np.eye(n_global))
    if residual > threshold or orthogonality > max(rtol, 256 * np.finfo(float).eps):
        raise RuntimeError("global-current sparse SVD vectors failed residual checks")
    return harmonic
