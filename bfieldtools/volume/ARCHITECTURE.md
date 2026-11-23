# Geometry, topology, and matrix assembly

See [PLAN.md](PLAN.md) for status and remaining work,
[THEORY.md](THEORY.md) for the equivalent-magnetization interpretation and
formulation, and [VALIDATION.md](VALIDATION.md) for tests and example workflows.

The volume implementation uses composition, with separate data containers.
Algorithms live in functions; constructor helpers and cached incidence properties
delegate to those functions.

| Container | Stores | Responsibility |
| --- | --- | --- |
| `TetraMesh` | Coordinates, oriented cells, volumes, boundary triangles, cached geometry | Geometry and cell ordering |
| `TetraTopology` | Ordered cell indices, vertex count, edge/face connectivity, signs, boundary masks, cached incidence matrices and boundary analysis | Geometry-independent discrete topology |
| `TreeCotreeGauge` | Tree and retained edges, coefficient prolongation, reduced face-flux map | A particular independent coefficient selection |
| `CellCurrentBasis` | Mesh and three real CSR component operators | Piecewise-constant Cartesian current representation for numerical assembly |
| `ConservedFluxBasis` | Oriented face-flux columns, optional local/global metadata | Geometry-independent complete current construction |

`TetraTopology` retains no vertex coordinates or mesh reference. Its cell-index
array shares the mesh's read-only connectivity. It can be reused for a translated,
rotated, or scaled geometry with identical ordered connectivity. Gauge selection
likewise depends only on topology.

`CellCurrentBasis` retains no topology or gauge. Its mesh reference establishes
the exact geometry and cell ordering of its operators, without copying mesh data.
Its coefficient count is derived from operator shape. Matrix assembly and
reconstruction never traverse a topology/gauge object chain.

## Construction

```python
topology = TetraTopology.from_mesh(mesh)
basis = build_cell_current_basis(mesh, topology)

R = resistance_matrix(basis, resistivity)
J = reconstruct_currents(basis, coefficients)
```

`build_cell_current_basis(mesh, topology)` is the single entry point for balls,
cavities, handles, and disconnected combinations. It builds local Cartesian
currents directly from cotree edge curls, reconstructs only the global
face-flux modes with RT0, and appends their component operators. The options
`rtol` and `maxiter` control global-mode extraction. No complete face-flux
basis is constructed along this path.

For diagnostics or a custom conserved flux space, the lower-level
`cell_face_current_operators` reconstructs arbitrary supplied face columns:

```python
flux_basis = build_flux_basis(topology)
basis = CellCurrentBasis(
    mesh, cell_face_current_operators(mesh, topology, flux_basis.fluxes)
)
```

The flux container retains no topology. Its rows must follow the separately
supplied topology's face ordering and orientations, and that topology must
match the mesh's ordered connectivity. `build_flux_basis` supplies a complete
face-flux reference with the same coefficient ordering as the main builder.

The lower-level `tree_cotree_gauge` and `build_edge_current_basis` remain available
for explicit local-edge construction and diagnostics. The gauge supports all
these topologies, but its local curls alone omit `topology.n_global` handle modes.
`cell_current_operators(mesh, topology, retained_edges)` accepts an ordered edge
selection without knowing how it was chosen. Callers keep construction metadata
separately; the resulting `CellCurrentBasis` retains only geometry and operators.

Alternative constructors can provide operators directly:

```python
basis = CellCurrentBasis(mesh, (Bx, By, Bz))
```

This supports changes of basis, global current patterns, and alternative
conserved-current constructions without changing matrix assembly. The container
checks that the three matrices are real, finite CSR matrices with the same shape
and one row per mesh cell. Independence, conservation, and boundary conditions
must be established by the construction algorithm, not inferred from matrix shape.

## Handles and cavities

```python
from bfieldtools.volume import (
    build_cell_current_basis,
)

# Independent local edge curls followed by explicit global modes:
basis = build_cell_current_basis(mesh, topology)
```

Internally, the builder composes three steps:

1. `tree_cotree_gauge` gives each interior vertex its own graph label. All
   vertices on the same boundary surface share one label; each cavity wall
   gets a separate label from the outer surface. It then builds **one tree
   per connected conductor**, joining its interior vertices and boundary
   surfaces. There is no separate tree for each boundary surface. Setting
   tree-edge potentials to zero fixes the potential gauge, including the
   constant differences between boundary surfaces. Each cavity adds one tree
   constraint. The remaining nonboundary edges form the independent local
   current basis, without QR or numerical rank selection.
2. `cell_current_operators` evaluates those local edge curls directly in each
   cell, using opposing edge vectors and cell volumes.
3. `_global_fluxes` depends only on topology and extracts the right nullspace
   of the sparse stack `[D_i; C_i.T]`. Only these global columns pass through
   `cell_face_current_operators` for RT0 reconstruction before appending.
   It runs only if the sum of boundary genera is nonzero. The global count is
   checked against `topology.n_global`, independently of the gauge. The identity
   face-flux metric keeps these representatives geometry-independent; they are
   not RT0 mass-weighted.

Balls and cavity-only solids use sparse edge construction and skip SVD and
face reconstruction. For handles, `scipy.sparse.linalg.svds` requests the
`n_global + 1` smallest singular values with ARPACK. The values are sorted:
the first `n_global` must be below `rtol` times a sparse matrix-norm bound,
and the extra value must be more than ten times that threshold. Direct
residual and orthogonality checks validate the returned vectors.

If the stack has more columns than rows, zero rows make it square without
changing its right nullspace. The full stack stays sparse. `maxiter` limits
ARPACK iterations; None uses SciPy's default. An unresolved gap or convergence
failure raises an error, with no dense fallback. No meshing backend is required.

`flux_basis.fluxes` maps coefficients to all globally oriented face fluxes.
The reference flux builder exposes `local_edges` and `n_global`: local curl columns
come first, followed by Euclidean orthonormal global face-flux columns. A global
coefficient is not automatically the net current through a user-chosen cut.
The example `examples/volume/global_currents.py` demonstrates cut normalization.

The lower-level face reconstruction checks ordered connectivity, finite real fluxes,
conservation, and zero boundary leakage, then uses RT0 reconstruction at cell
centroids. The result retains only mesh and Cartesian operators, like the edge
builder. Existing resistance, inductance, loop coupling, and modal evolution
work with the complete basis and include all local/global cross terms.
The TetGen adapter accepts one connected boundary, including handles, so a torus
surface can be passed directly to `tetrahedralize`. Cavity meshing and surface
current extensions remain separate work. The complete meshing-to-transient
workflow is demonstrated in `examples/volume/torus_eddy_currents.py`.

## Resistance and inductance

For component operators $B_k$ with shape $(N_T,N_b)$,

$$
J_k=B_kx,\qquad
R=\sum_{k=x,y,z}B_k^{\mathsf T}\operatorname{diag}(\rho_TV_T)B_k.
$$

Resistance depends on geometry through cell volumes and on the supplied current
operators. It does not need the origin of the coefficient space.

The same representation supports the implemented inductance factorization

$$
M=\frac{\mu_0}{4\pi}\sum_{k=x,y,z}B_k^{\mathsf T}KB_k,
\qquad
K_{TU}=\int_T\int_U\frac{dV_{\mathbf y}\,dV_{\mathbf x}}
{|\mathbf x-\mathbf y|}.
$$

The scalar interaction kernel depends on geometry alone. Its evaluator accepts
mesh geometry and cell-pair indices, without knowing edge ordering,
topology, gauge, resistivity, or basis normalization. A computed interaction can
then be reused for different current bases on the same geometry.

Analytic triangle integration uses `integrals_cached.TriangleIntegrals` to share
intermediate arrays within each evaluation chunk. Surface callers retain the
functional interface. Consolidating these interfaces is deferred; see the
[triangle integration API checkpoint](../TRIANGLE_INTEGRATION_API.md).

`inductance_matrix(basis)` processes cell blocks without storing a full dense
cell-pair matrix. Within each block, dense contraction is restricted to active
basis coefficients. The final inductance matrix is dense. Alternatively,
`inductance_matrix(basis, interactions=K)` reuses a precomputed geometric matrix.
`tetrahedron_interaction_matrix(mesh)` constructs $K$; the lower-level block
iterator supports streaming. Matrix-free evaluation is a later extension.

The volume factors belong inside $K$. Since $B_k$ already contains current
density, the inductance contraction must not multiply by cell volumes again.
The kernel derivations and quadrature limitations are documented in
[INDUCTANCE_INTEGRALS.md](INDUCTANCE_INTEGRALS.md).

## Excitation and evolution

`loop_coupling(basis, loop_vertices)` returns the coupling vector in the basis
coefficient space. It needs only current operators and geometry. No topology or
gauge reference is retained by the coupling or time-integration code.

For M-orthonormal generalized eigenvectors V and positive rates λ, use
`modal_response(rates, V.T @ coupling, current_derivative, times)`. This solves
`da/dt + λ*a = -(V.T @ coupling)*dI/dt`, returning amplitudes at the requested
times. Reconstruct coefficients with `x = V @ a` and cell currents using
`reconstruct_currents(basis, x)`. Optional initial amplitudes specify a nonzero
starting state; time evolution otherwise starts from an unexcited conductor.
