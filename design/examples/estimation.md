# Error estimation

These examples use the core names from [language.md](../language.md) without
imports. Shared helper definitions are in the
[reference library](library.md).

## A Bank-Weiser error estimator

The Bank–Weiser estimator solves an independent residual problem on each
cell. The following fixed two-cell configuration shows the local cell and
facet contributions; the package repeats them on the concrete mesh.

For the Poisson problem, seek a quadratic correction `e` with zero vertex
values on each cell:

$$
\begin{aligned}
\int_K \nabla e \cdot \nabla v ={} & \int_K (f + \Delta u_h) \, v \\
& - \frac{1}{2} \int_{\partial K \cap \Omega} n_K \cdot (\nabla u_h|_K - \nabla u_h|_{K'}) \, v \\
& + \int_{\partial K \cap \Gamma_N} (g - \partial_n u_h) \, v,
\end{aligned}
$$

Here `u_h` is the Galerkin solution and the estimator is the energy norm of
`e`, as in Bulle et al.

### Setup

Use a two-triangle square, with its diagonal as the interior facet:

```python
K, I = ReferenceSimplex(2), ReferenceSimplex(1)
square = StaticTopology((K, K), ((0, 1, 2), (1, 3, 2)))
diagonal = StaticTopology((I,), ((1, 2),))
D = create_mesh(x, euclidean_space((2,)))
facet_on_plus = subentity(D[0], dimension=1, local_entity=0)
facet_on_minus = subentity(D[1], dimension=1, local_entity=1)
E = side_domain(diagonal, facet_on_plus)
neumann_entries = tuple(
    subentity(D[parent], dimension=1, local_entity=edge, permutation=permutation)
    for parent, edge, permutation in neumann_incidences
)
neumann_normals = tuple(reference_facet_normal(K, edge) for _, edge, _ in neumann_incidences)
B = side_domain(neumann_facets, *neumann_entries)
```

The library supplies `x`, a degree-1 coordinate function on `square` with
vertex values `((0,0), (1,0), (0,1), (1,1))`, and `neumann_facets`, a topology
of Neumann edges. In its slot order, `neumann_incidences` supplies the parent
slot, local edge number and permutation. Only Neumann facets belong to it;
Dirichlet facets contribute nothing. All spaces below are real and scalar,
on `square`:

| Space | Functions |
| ----- | --------- |
| `V` | Continuous piecewise linears for the Galerkin solution. |
| `F` | Data fields. |
| `W` | Discontinuous quadratics with zero vertex values on each cell. |

### Local forms

```python
V_D = function_space(D, V.element)
F_D = function_space(D, F.element)
u_h, f, g = function(V_D, "u_h"), function(F_D, "f"), function(F_D, "g")
W_D = function_space(D, W.element)
e, v = function(W_D, "e"), function(W_D, "v")
i = index("i")
half = Integer(1) / Integer(2)

# Local bilinear form.
grad_e = gradient(e, D)
grad_v = gradient(v, D)
a = form(integral(index_sum(grad_e[i] * grad_v[i], (i,)), D), (v, e))
```

The right-hand side combines the cell residual with facet contributions:

```python
# Cell residual; lap_u vanishes for degree 1.
grad_u = gradient(u_h, D)
lap_u = divergence(grad_u, D)
r_cell = integral((f + lap_u) * v, D)

# Interior-facet residual, shared by both cells.
plus = side_map(E, facet_on_plus)
minus = side_map(E, facet_on_minus)
n_p = conormal(plus, reference_facet_normal(K, 0))
n_m = conormal(minus, reference_facet_normal(K, 1))
jump_n = (pull_back(grad_u, plus) @ n_p) + (pull_back(grad_u, minus) @ n_m)
r_facets = integral(-half * jump_n * (pull_back(v, plus) + pull_back(v, minus)), E)

# The Neumann residual on the boundary.
inside = side_map(B, *neumann_entries)
n_B = conormal(inside, *neumann_normals)
dn_u = pull_back(grad_u, inside) @ n_B
r_boundary = integral((pull_back(g, inside) - dn_u) * pull_back(v, inside), B)

r = form(r_cell + r_facets + r_boundary, (v,))
```

`W` makes the matrix of `a` block diagonal. The vector of `r` holds each
cell's residual, half of each interior jump and its Neumann contribution.
The basis of `W` stays in the library; it may use a quadratic Lagrange basis
and a change of basis, as in Bulle et al.

The two outward derivatives enter `jump_n` symmetrically, so exchanging the cells preserves its sign. Restricting `v` from both sides assigns half the
jump to each cell.

### Assembly and the estimator

The [interior-facet walkthrough](coupling.md#from-the-facet-integral-to-a-kernel) explains
the lowering. This example produces four kernels:

| Term | Kernel output |
| ---- | ------------- |
| `a` | Local cell matrix. |
| `r_cell` | Cell residual. |
| `r_facets` | Contributions to both neighbouring cells, evaluating the jump once. |
| `r_boundary` | Contribution to the single boundary cell. |

A global assembler scatters these into a block-diagonal system. A local
assembler instead calls the cell and facet kernels for each cell, keeps its
rows, solves and computes the estimator, with no global array.

After solving for `e`, the cell-wise squared estimator is:

```python
cell = D[0]
energy_density = index_sum(grad_e[i] * grad_e[i], (i,))
eta_squared = integral(pull_back(energy_density, cell) * density(cell), K)
```

This gives the squared estimator for slot 0. The package obtains other
cells' values by supplying their local data. A two-parent facet configuration
can return just the plus parent’s rows by using `pull_back(v, plus)` as the
test trace in the interior-facet term.

## Dual-weighted residual error estimation

Weighting a residual by an adjoint solution estimates the error in a goal
functional. For a linear problem and the exact adjoint $z$,
$J(u)-J(u_h)=R(z)=R(z-z_h)$ for any $z_h$ in the Galerkin space.

Here the library supplies a triangle topology `T`, a coordinate function `x`
of value shape `(2,)`, and these real spaces on `T`:

| Space | Purpose |
| ----- | ------- |
| `V` | Scalar Lagrange degree 1 for the primal solution. |
| `W` | Scalar Lagrange degree 2 for an enriched adjoint approximation. |
| `F` | Scalar source and goal data. |
| `B` | Advection fields of value shape `(2,)`. |

For advection–diffusion, build the primal form, goal and adjoint:

```python
D = create_mesh(x, euclidean_space((2,)))
V_D = function_space(D, V.element)
u, v, u_h, z_h = function(V_D, "u"), function(V_D, "v"), function(V_D, "u_h"), function(V_D, "z_h")
W_D = function_space(D, W.element)
z = function(W_D, "z")
F_D = function_space(D, F.element)
f, psi = function(F_D, "f"), function(F_D, "psi")
B_D = function_space(D, B.element)
b = function(B_D, "b")
i = index("i")


def a_expr(w, y):
    grad_w, grad_y = gradient(w, D), gradient(y, D)
    return index_sum(grad_w[i] * grad_y[i], (i,)) + index_sum(b[i] * grad_w[i], (i,)) * y


a = form(integral(a_expr(u, v), D), (v, u))
L = form(integral(f * v, D), (v,))
goal = form(integral(psi * v, D), (v,))
a_adjoint = form(integral(a_expr(u, v), D), (u, v))
```

The adjoint swaps the arguments of the real bilinear form. With `u_h` the
computed primal solution, `z` the enriched adjoint solution and `z_h` its
interpolant into `V_D`, the estimator is:

```python
R = L - partial(a, {u: u_h})
eta = apply(R, (z - z_h,))
```

`R` has one argument in `V_D`. An application accepts any expression with the static
type of a function in `V_D`, so `z-z_h` from the richer space is allowed.
Galerkin orthogonality makes the application to `z_h` zero in value; `eta` is a
local functional contribution, summed by the package after evaluation.

A local load can also be represented in the dual space:

```python
l = function(dual_space(V_D), "l")
R_h = l - partial(a, {u: u_h})
```

The library evaluates applications of `l` as pairings with the supplied local load data.
For complex forms, constructing the adjoint also conjugates the expression.
To obtain cell-wise indicators, integrate `R` by parts into the cell residual
and facet jumps of the [Bank–Weiser example](#a-bank-weiser-error-estimator),
using `z-z_h` as the weight.
