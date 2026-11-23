"""Oriented mesh connectivity and a boundary-compatible edge-potential gauge.

Geometry lives in TetraMesh. This module contains integer connectivity and
sparse incidence operators; it does not assemble material or magnetic matrices.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import cached_property

import numpy as np
from numpy.typing import NDArray
from scipy.sparse import coo_matrix, csr_matrix
from scipy.sparse.csgraph import connected_components, minimum_spanning_tree

from .mesh import TETRA_EDGES, TETRA_FACES, TetraMesh


def _readonly(*arrays: NDArray) -> None:
    for array in arrays:
        array.flags.writeable = False


@dataclass(frozen=True, eq=False)
class TetraTopology:
    """Connectivity and oriented incidence operators for a tetrahedral mesh.

    Attributes
    ----------
    tetrahedra : ndarray of int, shape (ncells, 4)
        Ordered, positively oriented cell connectivity shared with the mesh.
    n_vertices : int
        Number of mesh vertices, including unused vertices.
    edges : ndarray of int, shape (nedges, 2)
        Global edge endpoints, directed from the smaller index to the larger.
    cell_edges : ndarray of int, shape (ncells, 6)
        Global edge indices for each cell, in `TETRA_EDGES` order.
    cell_edge_signs : ndarray of int, shape (ncells, 6)
        Signs relating local edge directions to global directions.
    faces : ndarray of int, shape (nfaces, 3)
        Sorted global face vertices, oriented in their listed order.
    cell_faces : ndarray of int, shape (ncells, 4)
        Global face indices for each cell, in outward `TETRA_FACES` order.
    cell_face_signs : ndarray of int, shape (ncells, 4)
        Signs relating global face orientations to outward cell orientations.
    face_edges : ndarray of int, shape (nfaces, 3)
        Global edge indices for the vertex pairs (a, b), (b, c), and (a, c)
        of each sorted face (a, b, c).
    boundary_face_mask : ndarray of bool, shape (nfaces,)
        Faces incident to exactly one cell.
    boundary_edge_mask : ndarray of bool, shape (nedges,)
        Edges contained in boundary faces.
    boundary_vertex_mask : ndarray of bool, shape (n_vertices,)
        Vertices contained in boundary faces.
    active_vertex_mask : ndarray of bool, shape (n_vertices,)
        Vertices referenced by cells.
    vertex_components : ndarray of int, shape (n_vertices,)
        Conductor component labels; unused vertices have label -1.
    cell_components : ndarray of int, shape (ncells,)
        Conductor component labels for cells.
    n_components : int
        Number of connected conductor components.
    gradient : scipy.sparse.csr_matrix, shape (nedges, n_vertices)
        Cached incidence matrix mapping nodal values to edge differences.
    curl : scipy.sparse.csr_matrix, shape (nfaces, nedges)
        Cached incidence matrix mapping edge integrals to face fluxes.
    divergence : scipy.sparse.csr_matrix, shape (ncells, nfaces)
        Cached incidence matrix mapping face fluxes to integrated cell
        balances, without division by cell volumes.
    n_global : int
        Number of global current modes, equal to the sum of boundary surface
        genera. Access validates and caches the boundary analysis.

    See Also
    --------
    build_topology : Construct connectivity and incidence metadata from a mesh.

    Notes
    -----
    Construct with `from_mesh` or `build_topology`. Only connectivity and
    vertex count are retained, so the topology can be reused with different
    geometries having identical ordered connectivity. Incidence matrices
    contain no metric factors. For each sorted face, its edge signs are
    positive, positive, and negative in `face_edges` order.

    Boundary masks describe the boundary of the volume mesh. Frozen fields
    prevent reassignment; array storage is read-only, while sparse matrix
    storage remains mutable.
    """

    tetrahedra: NDArray[np.int64]
    n_vertices: int
    edges: NDArray[np.int64]
    cell_edges: NDArray[np.intp]
    cell_edge_signs: NDArray[np.int8]
    faces: NDArray[np.int64]
    cell_faces: NDArray[np.intp]
    cell_face_signs: NDArray[np.int8]
    face_edges: NDArray[np.int64]
    boundary_face_mask: NDArray[np.bool_]
    boundary_edge_mask: NDArray[np.bool_]
    boundary_vertex_mask: NDArray[np.bool_]
    active_vertex_mask: NDArray[np.bool_]
    vertex_components: NDArray[np.int64]
    cell_components: NDArray[np.int64]
    n_components: int

    @classmethod
    def from_mesh(cls, mesh: TetraMesh) -> TetraTopology:
        """Construct through the separate build_topology() algorithm."""
        return build_topology(mesh)

    @cached_property
    def gradient(self) -> csr_matrix:
        """Cached edge–vertex incidence; see gradient_matrix()."""
        return gradient_matrix(self)

    @cached_property
    def curl(self) -> csr_matrix:
        """Cached face–edge incidence; see curl_matrix()."""
        return curl_matrix(self)

    @cached_property
    def divergence(self) -> csr_matrix:
        """Cached cell–face incidence; see divergence_matrix()."""
        return divergence_matrix(self)

    @cached_property
    def _boundary_info(self):
        """Validated boundary labels, component count, and handle count."""
        return _boundary_components(self)

    @property
    def n_global(self) -> int:
        """Number of global current modes: sum of boundary surface genera.

        Computed from connectivity, independently of any gauge. The first
        access validates manifold boundaries and conductor face connectivity;
        the shared boundary analysis is cached for subsequent constructions.
        """
        return self._boundary_info[2]


@dataclass(frozen=True, eq=False)
class TreeCotreeGauge:
    """Independent edge potentials after boundary and tree gauging.

    Attributes
    ----------
    tree_edges : ndarray of int, shape (ntree,)
        Global indices of the spanning-forest edges whose potential
        coefficients are fixed to zero. Boundary edges are excluded.
    retained_edges : ndarray of int, shape (n_dofs,)
        Global indices of the cotree edges forming the local current basis.
    n_dofs : int
        Number of retained edges and independent local coefficients.
    prolongation : scipy.sparse.csr_matrix, shape (nedges, n_dofs)
        Map from independent coefficients to all edge coefficients, with
        zero entries on tree and boundary edges.
    curl : scipy.sparse.csr_matrix, shape (nfaces, n_dofs)
        Map from independent coefficients to all oriented face fluxes.

    See Also
    --------
    tree_cotree_gauge : Select the boundary-compatible tree and cotree.

    Notes
    -----
    Construct with `from_topology` or `tree_cotree_gauge`. The local curls
    omit handle currents when the topology has nonzero `n_global`; use
    `bfieldtools.volume.build_flux_basis` for the complete current space.
    Frozen fields prevent reassignment; sparse matrix storage remains mutable.
    """

    tree_edges: NDArray[np.int64]
    retained_edges: NDArray[np.intp]
    n_dofs: int
    prolongation: csr_matrix
    curl: csr_matrix

    @classmethod
    def from_topology(cls, topology: TetraTopology) -> TreeCotreeGauge:
        """Construct through the separate tree_cotree_gauge() algorithm."""
        return tree_cotree_gauge(topology)


def build_topology(mesh: TetraMesh) -> TetraTopology:
    """Build oriented connectivity and sparse incidence matrices once.

    This function does not choose a gauge or assume a solid-ball topology.
    """
    if not isinstance(mesh, TetraMesh):
        raise TypeError("mesh must be a TetraMesh")
    local_edges = mesh.tetrahedra[:, TETRA_EDGES]
    edges, inverse = np.unique(
        np.sort(local_edges.reshape(-1, 2), axis=1),
        axis=0,
        return_inverse=True,
    )
    cell_edges = inverse.reshape(-1, 6)
    cell_edge_signs = np.where(
        local_edges[:, :, 0] < local_edges[:, :, 1], 1, -1
    ).astype(np.int8)

    local_faces = mesh.tetrahedra[:, TETRA_FACES].reshape(-1, 3)
    faces, inverse, counts = np.unique(
        np.sort(local_faces, axis=1),
        axis=0,
        return_inverse=True,
        return_counts=True,
    )
    cell_faces = inverse.reshape(-1, 4)
    # Parity of each outward face relative to its sorted global orientation.
    inversions = (
        (local_faces[:, 0] > local_faces[:, 1]).astype(np.int8)
        + (local_faces[:, 0] > local_faces[:, 2])
        + (local_faces[:, 1] > local_faces[:, 2])
    )
    cell_face_signs = (1 - 2 * (inversions % 2)).reshape(-1, 4)
    boundary_face_mask = counts == 1

    # Each sorted face has boundary (a,b) + (b,c) - (a,c).
    face_pairs = faces[:, ((0, 1), (1, 2), (0, 2))]
    # A sparse lookup avoids packing pairs into potentially overflowing keys.
    lookup = csr_matrix(
        (np.arange(len(edges)) + 1, edges.T),
        shape=(len(mesh.vertices), len(mesh.vertices)),
    )
    face_edges = (
        np.asarray(
            lookup[face_pairs[:, :, 0].ravel(), face_pairs[:, :, 1].ravel()]
        ).reshape(-1, 3)
        - 1
    ).astype(np.int64)
    boundary_edge_mask = np.zeros(len(edges), dtype=bool)
    boundary_edge_mask[face_edges[boundary_face_mask]] = True
    boundary_vertex_mask = np.zeros(len(mesh.vertices), dtype=bool)
    boundary_vertex_mask[faces[boundary_face_mask]] = True
    active_vertex_mask = np.zeros(len(mesh.vertices), dtype=bool)
    active_vertex_mask[edges] = True

    adjacency = coo_matrix(
        (np.ones(len(edges), dtype=np.int8), edges.T),
        shape=(len(mesh.vertices), len(mesh.vertices)),
    ).tocsr()
    _, labels = connected_components(adjacency, directed=False)
    active_labels, inverse = np.unique(labels[active_vertex_mask], return_inverse=True)
    n_components = len(active_labels)
    vertex_components = np.full(len(mesh.vertices), -1, dtype=np.int64)
    vertex_components[active_vertex_mask] = inverse
    cell_components = vertex_components[mesh.tetrahedra[:, 0]]
    _readonly(
        edges,
        cell_edges,
        cell_edge_signs,
        faces,
        cell_faces,
        cell_face_signs,
        face_edges,
        boundary_face_mask,
        boundary_edge_mask,
        boundary_vertex_mask,
        active_vertex_mask,
        vertex_components,
        cell_components,
    )

    return TetraTopology(
        tetrahedra=mesh.tetrahedra,
        n_vertices=len(mesh.vertices),
        edges=edges,
        cell_edges=cell_edges,
        cell_edge_signs=cell_edge_signs,
        faces=faces,
        cell_faces=cell_faces,
        cell_face_signs=cell_face_signs,
        face_edges=face_edges,
        boundary_face_mask=boundary_face_mask,
        boundary_edge_mask=boundary_edge_mask,
        boundary_vertex_mask=boundary_vertex_mask,
        active_vertex_mask=active_vertex_mask,
        vertex_components=vertex_components,
        cell_components=cell_components,
        n_components=n_components,
    )


def gradient_matrix(topology: TetraTopology) -> csr_matrix:
    """Edge–vertex incidence G: edge differences = G @ nodal values.

    Shape (nedges, nvertices); each row is -1 at the tail, +1 at the head.
    """
    return coo_matrix(
        (
            np.tile([-1, 1], len(topology.edges)).astype(np.int8),
            (np.repeat(np.arange(len(topology.edges)), 2), topology.edges.ravel()),
        ),
        shape=(len(topology.edges), topology.n_vertices),
    ).tocsr()


def curl_matrix(topology: TetraTopology) -> csr_matrix:
    """Face–edge incidence C: oriented face fluxes = C @ edge integrals.

    Shape (nfaces, nedges); each sorted face (a,b,c) has boundary ab + bc - ac.
    """
    return coo_matrix(
        (
            np.tile([1, 1, -1], len(topology.faces)).astype(np.int8),
            (np.repeat(np.arange(len(topology.faces)), 3), topology.face_edges.ravel()),
        ),
        shape=(len(topology.faces), len(topology.edges)),
    ).tocsr()


def divergence_matrix(topology: TetraTopology) -> csr_matrix:
    """Cell–face incidence D: outward cell balances = D @ face fluxes.

    Shape (ncells, nfaces). Divide balances by cell volumes to obtain divergence
    density. The exact incidence identities are C @ G = 0 and D @ C = 0.
    """
    return coo_matrix(
        (
            topology.cell_face_signs.ravel(),
            (
                np.repeat(np.arange(len(topology.tetrahedra)), 4),
                topology.cell_faces.ravel(),
            ),
        ),
        shape=(len(topology.tetrahedra), len(topology.faces)),
    ).tocsr()


def tree_cotree_gauge(topology: TetraTopology) -> TreeCotreeGauge:
    """Select independent local edge curls for solids with cavities and handles.

    Set boundary-edge coefficients to zero, contract EACH connected boundary
    surface to its own root, and build a spanning tree per conductor joining
    these roots and the interior vertices. The remaining interior edges give
    independent cotree curls. There is one additional tree edge per cavity.

    The local curls need topology.n_global additional modes for completeness;
    use build_flux_basis() to construct the full current space in all cases.
    Conforming, orientable manifold conductor meshes are required.
    """
    if not isinstance(topology, TetraTopology):
        raise TypeError("topology must be a TetraTopology")
    boundary_labels, nboundary, _ = topology._boundary_info
    interior = topology.active_vertex_mask & ~topology.boundary_vertex_mask
    ninterior = np.count_nonzero(interior)
    quotient = np.full(topology.n_vertices, -1, dtype=np.int64)
    quotient[interior] = np.arange(ninterior)
    boundary = topology.boundary_vertex_mask
    quotient[boundary] = ninterior + boundary_labels[boundary]
    candidates = np.flatnonzero(~topology.boundary_edge_mask)
    pairs = np.sort(quotient[topology.edges[candidates]], axis=1)
    nonloops = pairs[:, 0] != pairs[:, 1]
    # Multiple edges can join one interior vertex to different vertices of
    # the contracted boundary. Choose the first global edge for that pair.
    pairs, first = np.unique(pairs[nonloops], axis=0, return_index=True)
    edge_ids = candidates[nonloops][first]
    nquotient = ninterior + nboundary
    graph = coo_matrix(
        (
            np.concatenate((edge_ids + 1, edge_ids + 1)),
            (
                np.concatenate((pairs[:, 0], pairs[:, 1])),
                np.concatenate((pairs[:, 1], pairs[:, 0])),
            ),
        ),
        shape=(nquotient, nquotient),
    ).tocsr()
    # Positive edge IDs are deterministic weights and also identify the
    # selected mesh edges. The choice of spanning tree has no physical role.
    tree_edges = np.sort(minimum_spanning_tree(graph).data.astype(np.int64) - 1)
    if len(tree_edges) != nquotient - topology.n_components:
        raise ValueError("interior vertices do not connect to the boundary roots")
    retained = ~topology.boundary_edge_mask.copy()
    retained[tree_edges] = False
    retained_edges = np.flatnonzero(retained)
    n_dofs = len(retained_edges)

    # The complete conserved space has one redundant cell balance per solid.
    # Cotree curls span its local part; boundary genera count the handle modes.
    interior_faces = ~topology.boundary_face_mask
    expected = (
        np.count_nonzero(interior_faces)
        - len(topology.tetrahedra)
        + topology.n_components
    )
    if n_dofs + topology.n_global != expected:
        raise ValueError("mesh topology is inconsistent with the cotree current space")
    _readonly(tree_edges, retained_edges)

    prolongation = coo_matrix(
        (np.ones(n_dofs, dtype=np.int8), (retained_edges, np.arange(n_dofs))),
        shape=(len(topology.edges), n_dofs),
    ).tocsr()
    return TreeCotreeGauge(
        tree_edges=tree_edges,
        retained_edges=retained_edges,
        n_dofs=n_dofs,
        prolongation=prolongation,
        curl=topology.curl[:, retained_edges].tocsr(),
    )


def _boundary_components(topology: TetraTopology):
    """Validate manifold/face connectivity; label boundaries and count handles."""
    if not isinstance(topology, TetraTopology):
        raise TypeError("topology must be a TetraTopology")
    boundary_faces = topology.faces[topology.boundary_face_mask]
    counts = np.bincount(
        topology.face_edges[topology.boundary_face_mask].ravel(),
        minlength=len(topology.edges),
    )
    if np.any(counts[topology.boundary_edge_mask] != 2):
        raise ValueError("current basis requires a closed manifold boundary")
    # Each boundary vertex must have a single circular link. Edge counts alone
    # would accept two otherwise valid solids pinched together at one vertex.
    links = {}
    for face in boundary_faces:
        for i, vertex in enumerate(face):
            links.setdefault(int(vertex), []).append(tuple(np.delete(face, i)))
    for pairs in links.values():
        pairs = np.asarray(pairs)
        _, inverse = np.unique(pairs, return_inverse=True)
        pairs = inverse.reshape(-1, 2)
        graph = coo_matrix(
            (np.ones(len(pairs)), pairs.T),
            shape=(int(pairs.max()) + 1,) * 2,
        ).tocsr()
        if connected_components(graph, directed=False)[0] != 1:
            raise ValueError("current basis requires manifold boundary vertex links")
    interior_faces = np.flatnonzero(~topology.boundary_face_mask)
    incidence = topology.divergence[:, interior_faces].tocsc()
    if np.any(np.diff(incidence.indptr) != 2):
        raise ValueError("each interior face must join two cells")
    cells = incidence.indices.reshape(-1, 2)
    signs = incidence.data.reshape(-1, 2)
    if np.any(signs.sum(axis=1) != 0):
        raise ValueError("interior faces must have opposite cell orientations")
    graph = coo_matrix(
        (np.ones(len(cells)), cells.T),
        shape=(len(topology.tetrahedra),) * 2,
    ).tocsr()
    if connected_components(graph, directed=False)[0] != topology.n_components:
        raise ValueError("conductor components must be connected through faces")
    boundary_vertices = np.flatnonzero(topology.boundary_vertex_mask)
    boundary_edges = topology.edges[topology.boundary_edge_mask]
    adjacency = coo_matrix(
        (np.ones(len(boundary_edges)), boundary_edges.T),
        shape=(topology.n_vertices, topology.n_vertices),
    ).tocsr()[boundary_vertices][:, boundary_vertices]
    nboundary, components = connected_components(adjacency, directed=False)
    labels = np.full(topology.n_vertices, -1, dtype=np.int64)
    labels[boundary_vertices] = components
    chi = (
        np.bincount(components, minlength=nboundary)
        - np.bincount(labels[boundary_edges[:, 0]], minlength=nboundary)
        + np.bincount(labels[boundary_faces[:, 0]], minlength=nboundary)
    )
    if np.any(chi > 2) or np.any(chi % 2):
        raise ValueError("current basis requires orientable closed boundaries")
    _readonly(labels)
    return labels, nboundary, int(np.sum((2 - chi) // 2))
