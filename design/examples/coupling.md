# Facets and coupled meshes

These examples use the core names from [language.md](../language.md) without
imports. Shared helper definitions are in the
[reference library](library.md).

## An interior facet integral

The interior-facet terms of the symmetric interior penalty method combine
traces from two cells on their shared facet. Here the cells are two triangles
forming a unit square, and the facet is their diagonal. Gradients are taken
on the cells before restriction to the facet.

### Mesh and fields

Use the library classes [ReferenceSimplex](library.md#the-unit-simplex-as-a-reference-cell)
and [StaticTopology](library.md#a-static-topology):

```python
K, I = ReferenceSimplex(2), ReferenceSimplex(1)
square = StaticTopology((K, K), ((0, 1, 2), (1, 3, 2)))
diagonal = StaticTopology((I,), ((1, 2),))
```

The library supplies `X_space`, a vector Lagrange space of degree 1 and value
shape `(2,)`, and `V`, a real scalar discontinuous Lagrange space, both on `square`.
The solver gives the coordinate function `x` the vertex values
`((0, 0), (1, 0), (0, 1), (1, 1))`, in vertex-number order.
`runtime_array` supplies an array of solver data with no domain (see
[kernel inputs](integration.md#integrating-over-a-cut-cell)). Its `dtype` uses NumPy scalar types.

```python
x = function(X_space, "x")
D = create_mesh(x, euclidean_space((2,)))
plus_inclusion = subentity_inclusion(K, dimension=1, local_entity=0)
facet_on_plus = (D[0], plus_inclusion)
minus_inclusion = subentity_inclusion(K, dimension=1, local_entity=1)
facet_on_minus = (D[1], minus_inclusion)
E = side_domain(diagonal, facet_on_plus)

V_D = function_space(D, V.element)
u, v = function(V_D, "u"), function(V_D, "v")
grad_u, grad_v = gradient(u, D), gradient(v, D)
```

### Traces and the facet form

The plus and minus cell handles select triangles `(0, 1, 2)` and `(1, 3, 2)`.
Pulling back from either side gives an expression on `E`, so the traces can
be subtracted at the same physical point:

```python
plus = side_map(E, facet_on_plus)
minus = side_map(E, facet_on_minus)
u_p, u_m = pull_back(u, plus), pull_back(u, minus)
v_p, v_m = pull_back(v, plus), pull_back(v, minus)
du_p, du_m = pull_back(grad_u, plus), pull_back(grad_u, minus)
dv_p, dv_m = pull_back(grad_v, plus), pull_back(grad_v, minus)
```

Use each cell’s outward normal for the vector jumps and take the arithmetic mean of the two gradients.
`alpha` is the supplied scalar penalty for this local facet, including the
usual cell-size factor $1/h$.

```python
import numpy as np

n_p = conormal(plus, reference_facet_normal(K, 0))
n_m = conormal(minus, reference_facet_normal(K, 1))
jump_u = u_p * n_p + u_m * n_m
jump_v = v_p * n_p + v_m * n_m
avg_grad_u = (du_p + du_m) / Integer(2)
avg_grad_v = (dv_p + dv_m) / Integer(2)
alpha = runtime_array("alpha", (), dtype=np.float64)

f = -(avg_grad_u @ jump_v) - (avg_grad_v @ jump_u) + alpha * (jump_u @ jump_v)
a_facet = form(integral(f, E), (v, u))
```

`a_facet` binds the functions `v` and `u` on `D`. Its integrand has
domain `E` and no free indices. The package supplies the two cells' local
inputs and the facet penalty for each kernel call. Swapping the two cells exchanges the summands in each vector jump and gradient average.

For this square, the reference-facet inclusions are
$A_+(t) = (1-t, t)$ and $A_-(t) = (0, t)$. Both select the physical point
$(1-t, t)$. The cell Jacobians are $J_+ = I_2$ and
$J_- = \begin{pmatrix}0 & -1 \\ 1 & 1\end{pmatrix}$, so the outward normals are
$n_+=(1,1)/\sqrt{2}$ and $n_-=-n_+$. The facet density is $\sqrt{2}$.

### Evaluating a trace

Use the topology `square`, diagonal and reference coordinate `X = coordinate(K)`
above. Write `u_ref = ReferenceValue(u, V_D)` for its scalar reference field on `square` and select the same edges on the topology.

```python
plus_T = side_map(diagonal, (square[0], plus_inclusion))
minus_T = side_map(diagonal, (square[1], minus_inclusion))
```

The traces are
`pull_back(u_ref, plus_T)` and `pull_back(u_ref, minus_T)`.

From `"+"`, the parent is slot 0 and the inclusion is
$A_+(t) = (1 - t, t)$, through the local vertices 1 and 2 of `K`. From
`"-"`, the parent is slot 1 and the inclusion is
$A_-(t) = (0, t)$, through the local vertices 0 and 2. The coordinates of
`E` are $(1 - t, t)$.

Suppose the local fields on the two slots have affine reference values:

```python
u0 = a0[0] + a0[1] * X[0] + a0[2] * X[1]
u1 = a1[0] + a1[1] * X[0] + a1[2] * X[1]
```

Here `a0` and `a1` are separate local coefficient arrays and
`X = coordinate(K)`. Composing with the two inclusions gives:

$$
\begin{aligned}
u_+(t) &= a_{0,0} + a_{0,1}(1 - t) + a_{0,2}t, \\
u_-(t) &= a_{1,0} + a_{1,2}t.
\end{aligned}
$$

The two are mathematically equal for all $t$ if `u` is continuous at vertices 1 and 2.

Listing the diagonal as `(2, 1)` and supplying `permutation=1` on both sides changes the inclusion from `"+"` to
$A_+(t) = (t, 1 - t)$. Both restrictions then run the other way along the
diagonal, leaving the jump at each point unchanged.

### From the facet integral to a kernel

`expand_integrals` expresses this single-facet contribution on the reference
interval, without a cell-index sum:

```python
facet_cell = E[0]
form(integral(pull_back(f, facet_cell) * density(facet_cell), I), (v, u))
```

The relation entries identify the local parents and supply their inclusions. For example, the `"+"` trace lowers through:

```python
((C_p, A_p),) = plus_T.entries
pull_back(pull_back(u_ref, C_p), A_p)
```

The coordinate trace is `pull_back(pull_back(x, C_p), A_p)`; its Jacobian
gives the facet density. At a reference-facet point $t$, let $J_+$ be the
parent Jacobian evaluated at $A_+(t)$ and $\hat m_+$ the reference normal.

| Expression on `E` | Value at the facet point |
| ----------------- | ------------------------ |
| `u_p` | $\hat u_+(A_+(t))$ |
| `du_p` | $J_+^{-T}\widehat\nabla\hat u_+(A_+(t))$ |
| `n_p` | $J_+^{-T}\hat m_+ / \lvert J_+^{-T}\hat m_+\rvert$ |
| `alpha` | Supplied scalar local penalty |

The minus trace uses slot 1 and its own inclusion. The resulting form is
`form(integral(g, I), (v, u))`. The package selects a concrete interface,
packs both parents' local geometry and coefficient data, and calls this
kernel. Neighbour lookup and mesh iteration are outside the expression.

### Variations

- A computed cell size can use `B_p = D[0]` and
  `integral(density(B_p), K)`. Alternatively supply the parent's size as
  a scalar local input.
- Restricting values alone needs no physical mesh:
  `pull_back(u_ref, plus_T)` is a trace on the topology.
- A triangle–quadrilateral interface uses parent types `(Kt, Kq)` and an
  interval integration cell. The same facet formula applies with the
  library's corresponding local bases and reference inclusions.

```{dropdown} Legacy UFL
This is the `dS` form
`(-dot(avg(grad(u)), jump(v, n)) - dot(avg(grad(v)), jump(u, n)) + alpha * dot(jump(u, n), jump(v, n))) * dS`, with the same scaled penalty `alpha` as above.
Here the side maps make restriction explicit; jumps and averages are ordinary
arithmetic on the traces.
```

## A triangle–quadrilateral interface

Let `K` be the unit reference triangle, `I` the unit interval, and `Q` a
library reference quadrilateral with vertices `(0,0)`, `(1,0)`, `(1,1)`,
`(0,1)` in that order. In this example its left edge has local number 3 and
canonical vertex order (3, 0). The package supplies the local data for one parent
of each type. Their local configuration and common integration facet are:

```python
mixed = StaticTopology((K, Q), ((0, 1, 2), (1, 3, 4, 2)))
edge = StaticTopology((I,), ((1, 2),))
facet_on_plus = subentity(mixed[0], dimension=1, local_entity=0)
facet_on_minus = subentity(mixed[1], dimension=1, local_entity=3, permutation=1)
plus = side_map(edge, facet_on_plus)
minus = side_map(edge, facet_on_minus)
```

The inclusions are $A_+(t)=(1-t,t)$ into `K` and $A_-(t)=(0,t)$ into `Q`.
For a library field `u` on `mixed`, its two traces are:

```python
u_plus = pull_back(u, plus)
u_minus = pull_back(u, minus)
jump = u_plus - u_minus
```

Both traces live on the one-slot topology `edge`, whose reference cell is `I`.
The parent bases and local coefficient counts can differ. For instance, parent coordinate maps $x_+(r,s)=(r,s)$
and $x_-(r,s)=(1+r-s,r+s)$ pair both sides at $(1-t,t)$.
The SIPG construction above uses the corresponding physical local mesh and
side domain unchanged. A library constructs the required configurations from
one form recipe; the package dispatches concrete interfaces to their kernels.

## A fluid and a solid

Couple Stokes flow to linear elasticity through a shared interface. The
fluid velocity and solid displacement live on separate meshes; a multiplier
enforces equality of their velocities over a time step.

### Domains

Take one fluid triangle `(0,1,2)` and one solid triangle `(1,3,2)` as local
input slots. One physical realisation is a unit square, with degree-1 coordinate
values `((0,0), (1,0), (0,1), (1,1))`:

```python
K, I = ReferenceSimplex(2), ReferenceSimplex(1)
square = StaticTopology((K, K), ((0, 1, 2), (1, 3, 2)))
D = create_mesh(x, euclidean_space((2,)))
```

Each local material cell has a side into its parent slot. Its side domain
uses the parent coordinate map:

```python
fluid_cells = StaticTopology((K,), ((0, 1, 2),))
solid_cells = StaticTopology((K,), ((1, 3, 2),))
identity = domain_map(K, coordinate(K), K)
F = side_domain(fluid_cells, (D[0], identity))
S = side_domain(solid_cells, (D[1], identity))

interface = StaticTopology((I,), ((1, 2),))
facet_on_fluid = subentity(F[0], dimension=1, local_entity=0)
facet_on_solid = subentity(S[0], dimension=1, local_entity=1)
G = side_domain(interface, facet_on_fluid)

inlet = StaticTopology((I,), ((2, 0),))
inlet_facet = subentity(F[0], dimension=1, local_entity=1, permutation=1)
G_in = side_domain(inlet, inlet_facet)
```

The two interface selections refer to the fluid and solid cells. To read a field
on `D` from the fluid side, select the same edge with `subentity(D[0], dimension=1, local_entity=0)`. The package uses markers and entity maps to select the concrete cells,
then supplies their data to this local configuration.

### Fields and bulk terms

The library supplies these real Lagrange spaces and the
[runtime-array inputs](integration.md#integrating-over-a-cut-cell):

| Space | Topology | Value shape |
| ----- | -------- | ----------- |
| `V`, `Q` | `fluid_cells` | `(2,)`, `()` |
| `W` | `solid_cells` | `(2,)` |
| `L` | `interface` | `(2,)` |

```python
V_F = function_space(F, V.element)
u, v = function(V_F, "u"), function(V_F, "v")
Q_F = function_space(F, Q.element)
p, q = function(Q_F, "p"), function(Q_F, "q")
W_S = function_space(S, W.element)
d, w, d_old = function(W_S, "d"), function(W_S, "w"), function(W_S, "d_old")
L_G = function_space(G, L.element)
lam, mu = function(L_G, "lam"), function(L_G, "mu")

nu = runtime_array("nu", (), dtype=np.float64)
mu_s = runtime_array("mu_s", (), dtype=np.float64)
lam_s = runtime_array("lam_s", (), dtype=np.float64)
dt = runtime_array("dt", (), dtype=np.float64)
g = runtime_array("g", (2,), dtype=np.float64)
i, j = index("i"), index("j")
half, two = Integer(1) / Integer(2), Integer(2)
```

The bulk terms are the usual Stokes and linear-elasticity integrals:

```python
grad_u = gradient(u, F)
grad_v = gradient(v, F)
div_u, div_v = divergence(u, F), divergence(v, F)
fluid = integral(nu * index_sum(grad_u[i, j] * grad_v[i, j], (i, j)) - p * div_v - q * div_u, F)

grad_d = gradient(d, S)
grad_w = gradient(w, S)
eps_d, eps_w = half * (grad_d[i, j] + grad_d[j, i]), half * (grad_w[i, j] + grad_w[j, i])
div_d, div_w = divergence(d, S), divergence(w, S)
solid = integral(two * mu_s * index_sum(eps_d * eps_w, (i, j)) + lam_s * div_d * div_w, S)
```

### Interface coupling

Restrict both fields to `G` before combining them. `lam` supplies the
traction, and `mu` tests the constraint $u=(d-d_{old})/dt$:

```python
from_fluid = side_map(G, facet_on_fluid)
from_solid = side_map(G, facet_on_solid)
u_G, v_G = pull_back(u, from_fluid), pull_back(v, from_fluid)
d_G, w_G = pull_back(d, from_solid), pull_back(w, from_solid)
d_old_G = pull_back(d_old, from_solid)

coupling = integral(
    index_sum(lam[i] * (w_G[i] / dt - v_G[i]) + mu[i] * (d_G[i] / dt - u_G[i]), (i,)), G
)
a = form(fluid + solid + coupling, ((v, q, w, mu), (u, p, d, lam)))
```

The load contains the inlet traction and old displacement:

```python
from_inlet = side_map(G_in, inlet_facet)
traction = integral(index_sum(g[i] * pull_back(v, from_inlet)[i], (i,)), G_in)
l = form(traction + integral(index_sum(mu[i] * d_old_G[i], (i,)) / dt, G), ((v, q, w, mu),))
```

The fields on `F` and `S` cannot combine directly: their domains differ.
Their traces share domain `G`. The integrals have no domain and can be
added; tuple arguments bind functions on all three topologies. No field is
extended by zero onto the parent mesh.

The interface is the image of the coordinate trace from `F`.
The outward normals on this conforming interface point in opposite directions.

```python
n_fluid = conormal(from_fluid, reference_facet_normal(K, 0))
n_solid = conormal(from_solid, reference_facet_normal(K, 1))
```

Lowering follows the [facet example](#from-the-facet-integral-to-a-kernel):
the coupling kernel reads the fluid and solid reference bases on their
respective cells and the multiplier basis on the facet. The package chooses the cells to pack; the side-map entries distinguish
their local roles.

### Variations

- Two marker values with the same cell type and sides use separate topologies;
  legacy `ds((3, 4))` is a sum of two integrals. Their kernels agree after
  renaming the topology placeholders. Different cell types use separate
  local configurations.
- A material coefficient varying by cell is supplied as local field data;
  a single-cell kernel can receive a scalar `nu` directly.
- For a moving fluid mesh, use `create_mesh(F.coordinate_function + m, euclidean_space((2,)))`,
  where the mesh displacement `m` on `fluid_cells` extends the solid motion.
  Functions on that topology push forward to the moved mesh unchanged.

```{dropdown} Legacy UFL
`dx(1)` and `ds(3)` become integrals over side domains of marked topologies.
The package uses entity maps to supply local data; side inclusions express
the reference-coordinate relation.
```

## A 1D network in a 3D mesh

Couple pressure in a vessel network to pressure in the surrounding tissue.
Each field lives on its own topology; an exchange term compares them on the
network.

### A conforming network

The library supplies a tetrahedral topology `T3`, its coordinate function
`x3` of value shape `(3,)`, and a topology `T1` of `ReferenceSimplex(1)`
segments. In segment-slot order, `segment_incidences` gives the parent slot,
local edge number and permutation for each segment.
`V3` and `V1` are real scalar continuous Lagrange spaces on `T3` and `T1`.
The library supplies `runtime_array` for solver data with no domain and
`runtime_extent` for sizes known at run time.

```python
D3 = create_mesh(x3, euclidean_space((3,)))
edges_on_tissue = tuple(
    subentity(D3[parent], dimension=1, local_entity=edge, permutation=permutation)
    for parent, edge, permutation in segment_incidences
)
D1 = side_domain(T1, *edges_on_tissue)
V3_D = function_space(D3, V3.element)
V1_D = function_space(D1, V1.element)

p3, q3 = function(V3_D, "p3"), function(V3_D, "q3")
p1, q1 = function(V1_D, "p1"), function(V1_D, "q1")
beta = runtime_array("beta", (), dtype=np.float64)
m = index("m")

grad_p3 = gradient(p3, D3)
grad_q3 = gradient(q3, D3)
grad_p1 = gradient(p1, D1)
grad_q1 = gradient(q1, D1)
tissue = integral(index_sum(grad_p3[m] * grad_q3[m], (m,)), D3)
vessel = integral(index_sum(grad_p1[m] * grad_q1[m], (m,)), D1)

from_tissue = side_map(D1, *edges_on_tissue)
p3_1, q3_1 = pull_back(p3, from_tissue), pull_back(q3, from_tissue)
exchange = beta * (p1 - p3_1) * (q1 - q3_1)
coupling = integral(exchange, D1)
a = form(tissue + vessel + coupling, ((q3, q1), (p3, p1)))
```

The gradient on `D1` is tangential, of value shape `(3,)`, so the vessel
term uses the same construction as the tissue term. `p3` and `p1` cannot
combine on their different domains. The physical side map restricts the tissue pressure to `D1`, where it can be paired with the vessel pressure.
The three integrals have no domain and add into one form.

For one segment kernel, the package supplies a containing tetrahedron and
its local data. The relation entries select the parent slots and
reference-edge inclusions. Library-enforced continuity of `p3` makes the trace
independent of which containing tetrahedron the package chooses.

Lowering follows the [facet walkthrough](#from-the-facet-integral-to-a-kernel).
The coupling kernel reads one segment and one tetrahedron, and its local
matrix couples their degrees of freedom. The assembler scatters through both
spaces' maps. The reference-edge positions have only twelve possibilities
(six edges, two directions), so a compiler can tabulate the tissue basis once
and select it with a runtime index.

For a nonconforming network, subdivide the segments into parts lying in
individual tetrahedra. Construct relations from the topology of these parts into both meshes;
use its side domain for integration and restrict both fields. The inclusion
points can lie anywhere in the reference tetrahedron, so basis evaluation is
at run time, as for a cut cell.

### Averaging around the network

A general $H^1(\Omega)$ field has no trace on a curve. A model may instead
average tissue pressure over a ring around each network point. The package
constructs the ring quadrature, locates its points in concrete tissue cells,
and supplies their reference positions. A local sampling kernel evaluates:

```python
R = domain_map(euclidean_space((0,)), positions[l], K3)
p_samples = pull_back(pull_back(p3, D3[0]), R)
weighted_samples = weights[l] * p_samples
```

Here `T3` has one tetrahedron slot with reference cell `K3`; `positions` and
`weights` are local arrays for points assigned to that cell. The package
combines the sampled contributions into the network average. If an entire
fixed neighbourhood is represented in one local configuration, its separate
parent slots can be read explicitly instead. A physical point alone does
not select a cell, and core lowering performs no point-location search.

## Side topology examples

Use reference cells `K = ReferenceSimplex(2)`, `I = ReferenceSimplex(1)`
and `P = ReferenceSimplex(0)`. Each example describes a local configuration.

- For one boundary edge, select `facet = subentity(T[0], dimension=1, local_entity=2)`.
  With an interval source `E`, its trace uses `side_map(E, facet)`.
- For an interior edge of two triangles, `side_map(E, facet_on_plus)` and
  `side_map(E, facet_on_minus)` use the selections from the [diagonal example](#mesh-and-fields).
- For a corner shared by two interval cells in `B`, use a point source.
  If cell 0 ends there and cell 1 starts there, the two selections are
  `subentity(B[0], dimension=0, local_entity=1)` and `subentity(B[1], dimension=0, local_entity=0)`.
- To read from both a parent mesh and its boundary submesh, use the parent facet
  selection for the first side map. For a whole interval cell of the submesh
  `M`, use the entry `(M[0], domain_map(I, coordinate(I), I))`.
- For a periodic interface, select a facet in each parent. The two inclusions
  can have physical images separated by a period.
- A triangle–quadrilateral interface has
  the same one-interval source and one selection per parent. Each parent supplies
  its own facet numbering and orientation.
- For a prism `U3[0]` in Basix numbering, `subentity(U3[0], dimension=2, local_entity=0)`
  selects `triangle_face` and `subentity(U3[0], dimension=2, local_entity=1)`
  selects `quad_face`. Given a source `S` with these two slot types in
  that order, `side_map(S, triangle_face, quad_face)` takes both entries.
  Integration over the two-slot domain adds the two face contributions.

See [Local fields and library bindings](local_bindings.md) for reusing fields
across separate volume and interface calculations.
