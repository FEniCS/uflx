# Functions and forms

## `AbstractFunctionSpace`

`AbstractFunctionSpace` describes a space of functions.
It supplies the expression type of its members. Different spaces may supply
the same type, such as scalar finite-element spaces of different degrees.

| `AbstractFunctionSpace` |                                                                                                                                                       |
| ----------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------- |
| Extends                 | `Base` |
| Provides                | `domain`, `codomain` and `argument_spaces`, described below |
| Defined by              | Library subclasses and the core space constructions below |

| Property | Meaning |
| -------- | ------- |
| `domain` | Where the space's fields are defined: a topology, a spatial domain, an ordered tuple of such factors, or `None` for values with no spatial argument. |
| `codomain` | The numerical [codomain](expressions.md#codomain) of a member of the space. |
| `argument_spaces` | `()` for fields and constants, which take no function inputs. Spaces of maps specify input spaces; see [`DualSpace`](#dualspace). |

As for expressions, `V.value_shape` is `V.codomain.value_shape`.
The field over which `V` is linear is `V.codomain.scalar_space`.
For `u = function(V, "u")`, `u.space == V` and `u.codomain == V.codomain`.
For example, if `V = symmetric(M)`, then `u.codomain == M`. The space `V`
records the symmetry constraint and the independent coefficients.

The surrounding package defines continuity and how local representations
refer to the same field; these associations are external to the core.

### Functions in a space

For fields on core domains and topologies, the concrete subclass supplies
evaluation as follows:

- Geometry-independent reference values: the space is on a topology $T$
  and defines `pull_back(u, cell_map(T, j))` for each local cell slot $j$.
  A [`MappedSpace`](#mappedspace) gives the corresponding space on a physical mesh.
- Geometry-dependent reference values, as for Hermite, Argyris or Morley
  elements: the space is on a mesh $D$ and defines
  `pull_back(u, cell_map(D, j))` using the cell map's coordinates.
- A coordinate domain, such as a reference cell: the subclass evaluates
  the function directly.

Extension-defined domains use their own evaluation rules; reference-cell
reads are not required. Geometry dependencies must still be exposed.

The concrete subclass owns the polynomials, degrees of freedom and basis of
the space, and stores the arguments identifying the space, such as the finite
element. Space identity is structural.

### `TensorProductSpace`

For field spaces `V` on `A` and `W` on `B`, `tensor_product(V, W)` spans products
of a field from each factor. Its domain is the tuple `(A, B)`. At a point
`(x, y)`, a product basis function has value $\phi_i(x)\otimes\psi_j(y)$.
Each spatial factor has an independent coordinate, even when a space is repeated.
For example, three interval P1 factors give eight scalar basis functions on
the cube. A call with three factors has domain `(A, B, C)`. Explicitly nesting
the first two factors gives the grouped domain `((A, B), C)`.

| `TensorProductSpace(factors)` | |
| ------------------------------- | - |
| Extends | `AbstractFunctionSpace` |
| Takes | An ordered tuple of at least two function spaces |
| Properties | Concatenate the factors' value shapes and argument slots in order. The scalar space is complex if any factor is complex. |
| Domain | Collect the spatial factor domains in order. With two or more, return their tuple. With one, return that domain. With zero, return `None`. |

| Free function | Overload | Takes | Returns |
| ------------- | -------- | ----- | ------- |
| `tensor_product(left, right, *others)` | | Two or more function spaces | Their tensor product, with a library representation where available |

The product's codomain depends only on the concatenated shape and the
common field. Use the complex field if any factor is complex, extending
real values to complex values, and the real field otherwise. A flat product
of `VectorSpace` factors over one field is its own codomain. Its `scalar_space`
is that field. Its `value_shape` retains each factor's dimension, including
symbolic extents. If all extents are integers, `dimension` is their product.
Otherwise `dimension` is `None` because the core has no arithmetic on
[symbolic extents](expressions.md#extents).

For other products the codomain is
[`tensor_space`](expressions.md#vector-and-tensor-spaces) applied to the
common field and concatenated shape. This rule preserves grouping in the
function space while giving each output shape a unique representation.

```python
R = real_space()
V = vector_space(R, 2)
M = tensor_product(V, V)
T = tensor_product(M, V)

M.codomain == M
T.codomain == tensor_product(V, V, V)
tensor_product(R, V).codomain == V
tensor_product(V, complex_space()).codomain == vector_space(complex_space(), 2)
```

For example, given a real scalar finite element space `P` on a mesh,
`U = tensor_product(P, V)` has `U.domain == P.domain` and `U.codomain == V`.
For `u = function(U, "u")`, each component `u[i]` takes values in `R`.

For a binary product, the left space can supply a representation through
`tensor_product_with(right)`. The default returns `None`, which selects
`TensorProductSpace`. A mapped space delegates to its reference space and
applies its mesh and transformation law to a specialised result. Products of
three or more factors retain their declared grouping. A specialised
representation must preserve the domain, codomain and argument spaces.
`VectorSpace` uses the default representation.

Two scalar P1 spaces on intervals give four scalar basis functions on the
square. A coefficient in this space has one coefficient per pair of basis
indices. By comparison, the mixed slot `(V, W)` takes a pair of fields
`(u, p)`, each evaluated on its own domain. A domain-independent factor,
such as a vector space of constants, adds value components without adding a
spatial coordinate.

### Spaces of constants

The [scalar, vector and tensor spaces](expressions.md#codomain) provide constants.
For example, `function(real_space(), "k")` declares a real scalar parameter
and `function(vector_space(complex_space(), 2), "v")` a complex vector.

A constant space has `domain is None` and `argument_spaces == ()`.
For numerical scalar and vector spaces and flat tensor products of vector spaces
over one field, the coefficient shape equals the value shape, including
any symbolic extents. With integer extents the basis consists of the
unit tensors in row-major order. The method
`component_index(component)` gives the row-major position of an entry, zero for a scalar. The method
`independent_components()` enumerates the entries in that order.
Both methods require integer extents and raise `ValueError` if any extent
is symbolic. Evaluation uses the supplied extents for the same ordering.

A constant unknown, such as a Lagrange multiplier, needs a space because form
arguments come from spaces. Constant data needs none: a literal or kernel-input
array with no domain is already a constant.

### `SymmetricSpace`

For `M = tensor_space(F, (n, n))` with integer `n` over either field, `symmetric(M)`
declares the subspace of matrices equal to their transpose. Over the
complex field this means $A^T = A$, with no conjugation.
Its members have value shape
`(n, n)` and the space has dimension `n * (n + 1) // 2`.
Its independent coefficients have shape `(dimension,)` and follow the lower
triangle row by row. The method `independent_components()` enumerates those
entries in coefficient order. For example, `component_index((0, 1))` and
`component_index((1, 0))` both give 1 in a symmetric two-by-two matrix.

| `SymmetricSpace(space)` | |
| ----------------------- | - |
| Extends | `AbstractFunctionSpace` |
| Takes | `space: TensorProductSpace` with two identical `VectorSpace` factors of integer dimension |
| Properties | `codomain` is `space`. The domain and argument spaces agree with those of `space`. |
| Raises | `TypeError` for another kind of space or non-vector factors. `ValueError` for a symbolic dimension or a product other than two equal factors. |

| Free function | Overload | Takes | Returns |
| ------------- | -------- | ----- | ------- |
| `symmetric(space)` | | `space: TensorProductSpace \| SymmetricSpace` | `space` for a `SymmetricSpace`, otherwise `SymmetricSpace(space)` |

For example, the following expression differentiates the determinant with
respect to a symmetric matrix parameter in a symmetric direction.

```python
V = vector_space(real_space(), 2)
M = symmetric(tensor_product(V, V))
S = function(M, "S")
H = function(M, "H")
d = directional_derivative(determinant(S), S, H)
```

As with other function spaces, the caller supplies values in the declared
space. A domain-independent matrix expression such as
`(G + transpose(G)) / num(2)` can supply a symmetric direction. The usual
derivative rules apply. A library may store symmetric fields using only their
independent components.

### Mixed problems

A mixed problem needs no mixed space: a [form](#form) argument may be a
`tuple` of functions from several spaces.

### Examples

The examples use a topology `T` of `ReferenceSimplex(2)` cells and the mesh
`D = create_mesh(x, euclidean_space(2))`, so $k = n = 2$.

- The Lagrange space of polynomial degree 1 on `T` has the value shape `()`.
- The Nédélec and the Raviart–Thomas spaces on `T` both have the value shape
  `(2,)`, and differ in the transformation law.
- The Hermite space is on `D`.

```{dropdown} Legacy UFL
The legacy UFL `Real` space is a space of constants, and the legacy UFL `Constant` is constant data.

In legacy UFL, a `FunctionSpace` holds a mesh and an element, and the element states the value shape, the map to the reference cell and the Sobolev space. In UFLx, a space may be defined on a topology, with an explicit law for its push-forward to a mesh, or on the mesh itself.
```

## `MappedSpace`

For a reference space $U$ on the topology of $D$, the fields in its mapped
space on $D$ have cell values $u(\psi(X))=m_\psi(\hat u(X))$. The reference
space supplies the basis and coefficient layout. The surrounding package
identifies shared DOFs and supplies orientation transformations.

| `MappedSpace(reference_space, mesh, law)` | |
| --- | --- |
| Extends | `AbstractFunctionSpace` |
| Takes | `reference_space: AbstractFunctionSpace`, `mesh: Mesh`, `law: TransformationLaw` |
| Requires | The reference space is on `mesh.topology`, takes no function inputs, and each mapped trailing axis has extent `mesh.dimension` |
| Properties | `reference_space`, `mesh`, `law` |
| Static type | Domain `mesh`, the reference scalar space and empty argument spaces. Each mapped value axis has ambient extent. |

Library-defined function spaces may implement the `MappedFunctionSpace` protocol.
For a space `V`, its `domain` is the physical mesh $D$, its `reference_space`
is a function space on `D.topology`, and its `law` transforms reference values
to physical values. The physical shape, scalar space and argument spaces obey
the same rules as for `MappedSpace`. Kernels read coefficients in the reference
space’s layout. Two physical spaces may share that reference space and still
identify distinct form arguments.

A library constructor such as `function_space(D, element)` can return
`MappedSpace(U, D, m)` for an element with reference space `U` and value law
`m`. An element with geometry-dependent nodal reconstruction can supply its
own physical space through the same interface. Declare, bind, substitute and
differentiate the physical function `u = function(V, "u")` directly.
A coefficient input for `u` supplies a single set of DOFs in the layout of
`U`. Varying the mesh coordinates holds these DOFs fixed while the value
transformation, spatial derivatives and integration measure vary.

## `Function`

`Function(space, label)` is a symbolic name for a member of `space`.
A form may bind it as an argument or leave it as a free parameter.

| `Function(space, label)` |                                                                                                                              |
| -------------------- | ---------------------------------------------------------------------------------------------------------------------------- |
| Extends              | `AbstractExpression` |
| Takes                | `space: AbstractFunctionSpace`, `label: str \| tuple` |
| Properties | `space`, the function space supplying its type and evaluation rules, and `label`, the identifier distinguishing functions in that space; labels follow the rules of an [`Index`](expressions.md#index) |
| Static type          | The codomain, argument spaces and domain of `space`, and no free indices |

| Free function | Overload | Takes | Returns |
| ------------- | -------- | ----- | ------- |
| `function(space, label)` | | `space: Argument[AbstractFunctionSpace]`, `label: str \| tuple` | `Argument[Function]` with the grouping of `space` |

For a single space, `function(space, label)` returns `Function(space, label)`.
For a [product of spaces](#argument-spaces), it returns a tuple of functions
with the same nesting. Each tuple must have at least two members and all
leaves must share one scalar space. Otherwise `function` raises `ValueError`.

Each leaf at path `p`, a tuple of zero-based positions from the root, has
label `("uflx.function", label, p)`. For example, in
`((u, v), q) = function(((V, V), Q), "x")`, the labels of `u` and `v`
have paths `(0, 0)` and `(0, 1)`, so the two functions are distinct.

Two functions are equal exactly when their spaces and labels are equal.
Evaluation follows [Functions in a space](#functions-in-a-space).

For a scalar space `V` on a topology `T`, `u = function(V, "u")` has domain
`T` and value shape `()`.

There are no separate test or trial function classes. A form assigns these
roles through its bindings. For a real scalar space `V` on `D`:

```python
u = function(V, "u")
v = function(V, "v")
a = form(integral(u * v, D), (v, u))
```

Here `v` serves as the test function and `u` as the trial function. In
`form(integral(u * v, D), (v,))`, only `v` is bound; `u` is a free parameter.
Argument order is significant. The usual matrix assembly convention assigns
rows to the first argument (`v`) and columns to the second (`u`); this is
an assembly convention, not a core language requirement.

```{dropdown} Legacy UFL
The legacy UFL `Coefficient`, `TestFunction` and `TrialFunction` are all functions. A test function and a trial function are the functions that a form states as the arguments at the positions 0 and 1.
```

## Variational forms

A variational form binds functions in an expression to define a multilinear
map.

### Argument spaces

Every expression has an ordered `argument_spaces` tuple describing its
function inputs.

Each slot describes one argument. Write `Argument[T]` for either a leaf of type
`T` or an ordered tuple of at least two such arguments, recursively. An argument
space is an `Argument[AbstractFunctionSpace]`. All leaf spaces of a product
share one scalar space. Separate slots may have different scalar spaces.

For example, a velocity–pressure state and a control can vary together in the
single slot `((v, q), h)`. Its space is `((V, Q), M)`. Applying the form supplies
the same grouping. The outer tuple in `form(e, (((v, q), h),))` lists the slots.

A `Function` takes its signature from its space; a `Form` derives it from
its body and bindings. A signature describes accepted inputs and output
type, not membership in a particular space.

Nodes propagate argument spaces through linear or antilinear operands.
Other operands must have `argument_spaces == ()` unless the node's contract
accepts a specified functional signature; violations raise `ValueError`.
Terminal contracts and the [static type table](reference.md#appendix-static-type-table)
specify each node's rule.

#### Bindable functions

Any `Function` may be bound by `Form` or `DirectionalDerivative`, including
a function that names a multilinear map. Binding it in a `Form` adds one
slot for its space, not separate slots for its inputs. A tuple of binders
adds one product-space slot, requiring joint linearity in its members.

### `Form`

`Form(expression, arguments)` binds selected functions in `expression` as
ordered inputs of a multilinear map. For real scalar functions, `form(u * v, (v,))`
represents the map $w \mapsto u w$ with `u` held fixed.

Each binding declares a mathematical guarantee about how this form depends
on the bound function. It does not change the function or make the body
linear. The same function may be bound linearly in one form, antilinearly
in another, or occur nonlinearly as a free parameter.

| `Form(expression, arguments)` |                                                                                                                                                                                                    |
| ----------------------------- | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Extends                       | `AbstractExpression` |
| Free function                 | `form(expression, arguments)`                                                                                                                                                                      |
| Takes                         | `expression: AbstractExpression`, `arguments: tuple[Argument[Function \| Conjugate], ...]` |
| Properties | `expression`, the body of the form, and `arguments`, the ordered binding declarations described below |
| Requires                      | Every function in `arguments` distinct; each tuple entry has one scalar space; no bound function occurs free in the output domain or in any resulting argument space, including inherited slots |
| Static type                   | That of the expression, with the argument spaces of the expression followed by the space `V` of each entry `v`, `conjugate_space(V)` of each entry `conjugate(v)`, or the `tuple` of the spaces of the members of a `tuple` entry, in order |
| Raises                        | `ValueError` for a conjugated expression that is not a function, a repeated function, a tuple with fewer than two members or mixed scalar spaces, or a bound function occurring free in the output domain or an argument space |

Each entry of `arguments` declares one new argument slot:

| Entry | Meaning |
| ----- | ------- |
| A `Function` | The form is linear over the real or complex scalars specified by this function's space. |
| `conjugate(function)` for a `Function` | The form is antilinear in this function. |
| A tuple of at least two binding entries | One product-space argument; the form is jointly linear in the declared values. |

An entry's binder index is its index in `arguments`; its argument position
is the arity of `expression` plus that index. An entry `v` declares
linearity in `v`; `conjugate(v)` declares linearity in $\bar v$, hence
antilinearity in `v`. They give the same argument space only when the space
has trivial conjugation.
A `tuple` entry declares joint linearity over its members' common scalar
type, so a term may depend on only one member. A real argument may have a
complex-valued output; linearity is over the field of the argument space.
The user guarantees the declared linearity. Construction checks structural
requirements; an optional [linearity check](#checking-linearity) may help
diagnose mistakes.

Binding is lexical: an occurrence refers to the innermost enclosing `Form`
that binds the function, and is fixed otherwise. Thus a function may be an
argument in one form and fixed in another. Substitution renames bound functions
to avoid capture (see [Substitution and binding](substitution.md#substitution-and-binding)).

The expression may itself be a form, as in a [derivative form](#derivative-forms).
No core pass flattens `Form(Form(e, a), b)` into `Form(e, a + b)`, because
products of forms would require argument reordering. Assembly reads argument
order from the static type.

A form may depend nonlinearly on free parameters while remaining multilinear
in its declared arguments: mathematically, $a(x;v,u)$. Geometry $x$ can be such
a parameter without occupying an argument slot. The independence check walks
the construction dependencies of the output domain and of each argument space,
including inherited slots. Labels are opaque. A form may bind a field on a
fixed mesh. Binding the coordinate field that defines the form's output mesh
raises `ValueError`.
Spaces may depend on free geometry parameters, but differentiation in such a
parameter requires the fixed-space representation described under
[geometry dependence](differentiation.md#geometry-preparation).

A map-valued argument accepts a function or symbolic form with an admissible
signature. Substituting a symbolic form into an application places that form
in the application (see [Expanding applications](lowering.md#expanding-applications)).

Tuple arguments express mixed problems without mixed spaces. Their members may
have different value shapes and domains, such as a Raviart–Thomas field and a
discontinuous field, or a boundary Lagrange multiplier. A library may assemble
one system or separate blocks. A block retains one member of each argument
and replaces the other members by `Zero`.

The expression may have any value shape and domain. A field-valued form
with one linear argument is a linear operator; a form of integrals has no
domain, even if its arguments do.

Let `u` and `v` be scalar functions in a space `V` on `D`:

```python
a = integral(u * v, D)
L = form(a, (v,))
B = form(a, (v, u))
```

`L` binds `v` and keeps `u` fixed. `B` binds both, giving argument spaces
`(V, V)`. The sum `B + L` raises `ValueError` because their arities differ.

For conjugated arguments and assembled loads, see [DualSpace](#dualspace).

For a mixed problem, let `u`, `v` belong to a velocity space `V`, and `p`, `q`
to a pressure space `Q`. Let `e` be the Stokes expression with terms
$\nabla u : \nabla v$, $-p \, \mathrm{div}\, v$ and $-q \, \mathrm{div}\, u$:

```python
stokes = form(e, ((v, q), (u, p)))
wrong_arity = form(e, (v, q, u, p))
```

`stokes` has argument spaces `((V, Q), (V, Q))`. The declaration in
`wrong_arity` is invalid: no term is linear in all four functions. An optional
linearity check may diagnose this mistake.

#### Checking linearity

Construction need not prove the declared linearity. Zero satisfies both
linear and antilinear declarations; tuple entries require joint linearity
in the declared values.

A library may provide a structural check of these declarations (see [New
questions](extensions.md#new-questions)). The core does not require a checking pass or a
classification API. An inconclusive check does not establish that a declaration
is invalid. Checks may assume the stated contracts of opaque operations;
libraries need not expose their implementations to prove linearity.

An implementation may also recognise linearity to simplify an expression. For
example, a complex-linear differential has a zero antilinear part. If the
analysis is inconclusive, evaluation uses the general rules. This changes
performance, not the meaning or admissibility of the expression. Users may
construct known derivative forms directly with `Form`.

```{dropdown} Legacy UFL
In legacy UFL, the arguments of a form are the test functions and the trial functions in the integrand, with the argument numbers of the functions, and a form is not an expression. In UFLx, a function has no argument number, the form states the arguments, and a functional is any expression with the argument spaces `()`. The legacy UFL `MixedElement` and `split` are an argument that is a `tuple` of functions.
```

### `ConjugateSpace`

`ConjugateSpace(V)` is the space of complex conjugates of functions in `V`.
A map linear over complex scalars (*complex-linear*) satisfies

$$
L(\alpha v + \beta w) = \alpha L(v) + \beta L(w),
\qquad \alpha,\beta\in\mathbb C.
$$

Conjugation instead satisfies $\overline{\alpha v}=\bar\alpha\,\bar v$.
An additive map with this scaling rule is *antilinear*: multiplying its input by $i$
multiplies its output by $-i$. For example, the usual complex mass form

$$
a(v,u)=\int \bar v\,u\,dx
$$

is antilinear in $v$ and linear in $u$. Write $\bar V$ for the conjugate
space. Regarding $\bar v$ as the first input makes the map linear in both
inputs, with input spaces $(\bar V,V)$:

```python
u, v = function(V, "u"), function(V, "v")
a = form(integral(conjugate(v) * u, D), (conjugate(v), u))
```

Here `V` is a complex scalar field space on `D`. The first slot accepts
`conjugate(v_value)`. The space wrapper records the input type;
`conjugate` constructs the corresponding value.

The spaces remain distinct even if they contain the same values:
$v\mapsto\bar v$ is antilinear over complex scalars. Over real scalars
it is linear, but can still change values and input signatures.

Conjugation is *trivial* for a space when `space.codomain.scalar_space == real_space()`
and conjugation is trivial for every space in its `argument_spaces`,
recursively through tuples. Ordinary real-valued field and constant spaces
satisfy this condition.

| `ConjugateSpace(space)` |                                                                                                   |
| ------------------- | ------------------------------------------------------------------------------------------------- |
| Extends             | `AbstractFunctionSpace` |
| Free function       | `conjugate_space(space)` |
| Takes               | `space: AbstractFunctionSpace` |
| Returns             | `space.space` for a `ConjugateSpace`, `space` when conjugation is trivial as defined above, and `ConjugateSpace(space)` otherwise |
| Properties | `space`, the original function space; it must not itself be a `ConjugateSpace` or have trivial conjugation |
| Derived             | `domain` and `codomain`, those of `space`; `argument_spaces`, those of `space` with each space conjugated, member by member for a `tuple` |
| Raises | The node constructor raises `ValueError` for a space with trivial conjugation or a `ConjugateSpace`; the factory handles these cases as stated above |

Conjugating twice returns the original space (see
[`Conjugate`](expressions.md#conjugate)).

Space substitution rebuilds conjugate spaces through `conjugate_space`,
preserving these canonical forms.

### `DualSpace`

`DualSpace(space)` describes bounded antilinear functionals: maps that take a
member of `space` and return a scalar in the same field. Over real scalars,
these are real-valued linear functionals. `space` may also be a tuple of spaces,
representing one product-space argument.

Unlike a field or constant, a member of a dual space takes a function as
input, so its `argument_spaces` is nonempty. For example,
`function(dual_space(V), "l")` names an antilinear form on a complex space
`V`, with argument spaces `(conjugate_space(V),)`. A `Function` can name a map that a `Form`
defines symbolically; both use the same application rules.

Every space $V$ is assumed reflexive. The core identifies $V$ with its
double dual by the canonical map defined
[below](#the-double-dual).

| `DualSpace(space)` | |
| -------------- | - |
| Extends | `AbstractFunctionSpace` |
| Takes | `space: Argument[AbstractFunctionSpace]` |
| Properties | `space`, the space on whose members the functionals act, or a product of spaces with the same scalar space; a single space must not be a `DualSpace` |
| Derived | `domain`, `codomain` and `argument_spaces`, below |
| Raises | `ValueError` for a `DualSpace` or an invalid tuple |

| Free function | Overload | Takes | Returns |
| ------------- | -------- | ----- | ------- |
| `dual_space(space)` | | `space: Argument[AbstractFunctionSpace]` | `space.space` for a `DualSpace`, otherwise `DualSpace(space)` |

The derived properties describe a function in the dual space:

| Property | Meaning |
| -------- | ------- |
| `domain` | `None`; a functional has no spatial argument. |
| `codomain` | The scalar space of `space`, shared by all members of a tuple. |
| `argument_spaces` | One slot: `space` over real scalars; its conjugate over complex scalars, member by member for a tuple. |

The descriptions below write `S` for `space`.

Space substitution rebuilds a dual through `dual_space`, preserving its
canonical form. For a `tuple` $S$, taking the dual twice returns that tuple;
product values remain tuples of members, not a single `Function`.

#### Antilinear forms

A function whose space is `DualSpace(S)`, with $S$ over complex scalars,
is antilinear on $S$ and linear on its conjugate space.
A residual bound as `(conjugate(v),)` and an assembled
load therefore have the same argument spaces and can be subtracted.

A linear form on a complex $S$ has argument spaces `(S,)` and represents an
element of `dual_space(conjugate_space(S))`. The core therefore fixes no
convention on the argument in which a form is antilinear.

For `l` in `dual_space(S)`, `conjugate(l)` has argument spaces `(S,)`.
`conjugate_space(dual_space(S))` and `dual_space(conjugate_space(S))`
are not identified structurally.

For `l` with space `DualSpace(S)` and `w` in $S$, the pairing is
`apply(l, (conjugate(w),))`: the argument space of `l` is conjugated, and
[applications](#apply) are linear in their arguments.
When $S$ is real, use `apply(l, (w,))` instead.
The library supplying `l` evaluates the pairing.

#### The double dual

`dual_space(dual_space(V))` returns `V`. The canonical identification is

$$
\iota_V(u)(\ell) = \overline{\ell(u)},
$$

with the conjugation absent over real scalars. Thus
`form(conjugate(apply(l, (conjugate(u),))), (conjugate(l),))`
represents $u$ in the double dual.
Over real scalars this is `form(apply(l, (u,)), (l,))`.

Space membership and expression representation are separate. A
`Function` in the double dual is a `Function` in `V`. A scalar form with
one argument in `conjugate_space(dual_space(V))` over complex scalars, or
`dual_space(V)` over real scalars, represents an element of `V` but retains
that argument and its scalar output. Assembly may produce
the corresponding field; space normalisation does not change a form's
argument spaces or make it a pointwise field expression.

#### Examples

Let `v` and `q` be fields in ordinary real or complex spaces `V` and `Q`
with the same scalar space.
A function in a dual space pairs with a conjugated argument:

```python
l = function(dual_space(V), "l")
pairing = apply(l, (conjugate(v),))
```

`l` has argument spaces `(conjugate_space(V),)`, and `pairing` is
$\langle l, v \rangle$.

For scalar fields `f` and `v` on `D`, with `v` in `V`, a residual form
and an assembled load have compatible argument spaces:

```python
R = form(integral(f * conjugate(v), D), (conjugate(v),))
residual = R - l
```

Both have argument spaces `(conjugate_space(V),)`. For complex `V`, the
linearly bound form `form(integral(f * v, D), (v,))` has `(V,)`; subtracting
`l` from it raises `ValueError`.

For a product of spaces, the argument is a tuple:

```python
m = function(dual_space((V, Q)), "m")
pairing_mixed = apply(m, ((conjugate(v), conjugate(q)),))
```

`m` has argument spaces `((conjugate_space(V), conjugate_space(Q)),)`.
A form may bind both participants of the pairing:

```python
P = form(pairing, (l, conjugate(v)))
```

`P` has argument spaces `(dual_space(V), conjugate_space(V))`: the pairing
is linear in `l` and antilinear in `v`.

More generally, a library may provide `matrix_space(V, U)` with argument
spaces `(conjugate_space(V), U)`, no domain, scalar value shape, and the
common scalar space of `V` and `U`. For fields `u` in `U` and `v` in `V`:

```python
A = function(matrix_space(V, U), "A")
load = form(apply(A, (conjugate(v), u)), (conjugate(v),))
value = apply(load, (conjugate(v),))
```

`load` has argument spaces `(conjugate_space(V),)`; `value` has none and
represents $v^H A u$ in coefficient notation. No matrix entries are stored
in the expression.

The matrix itself may also be bound:

```python
B = form(apply(A, (conjugate(v), u)), (A, conjugate(v), u))
```

`B` has argument spaces `(A.space, conjugate_space(V), U)`. Its first slot
accepts a matrix-valued function or a symbolic form with `A`'s signature.

```{dropdown} Legacy UFL
The legacy UFL `Cofunction` and `Coargument` are a fixed and a bound function in `dual_space(V)`. Both languages identify the double dual with the primal space.
```

### `Apply`

`Apply(form, arguments)` supplies a value for every slot of a multilinear
expression, in `form.argument_spaces` order. `form` may be a `Form`, a
compatible sum or product, or an externally supplied multilinear function.

The name `arguments` has different roles in `Form` and `Apply`: `Form.arguments`
declares bound functions; `Apply.arguments` stores the values supplied to them.

| `Apply(form, arguments)` | |
| -------------------- | - |
| Extends | `AbstractExpression` |
| Free function | `apply(form, arguments)` |
| Takes | `form: AbstractExpression`, `arguments: tuple[Argument[AbstractExpression], ...]` |
| Properties | `form`, the multilinear expression to evaluate, and `arguments`, the ordered tuple of supplied values |
| Requires | `len(arguments) == len(form.argument_spaces) > 0`; each supplied value admissible for the corresponding space below |
| Returns | `form` for `apply(form, ())` when `form.argument_spaces == ()`, otherwise `Apply(form, arguments)` |
| Static type | The codomain and domain of `form`; no argument spaces; the free indices of `form` followed by those of all supplied values, each `Index` taken once |
| Raises | `ValueError` for an incorrect argument count, inadmissible value or conflicting free-index extents |

#### Admissible argument values

| Argument space | Admissible value |
| -------------- | ------------------- |
| A space `space` | Same value shape and argument spaces as a function in `space`; entries in `space.codomain.scalar_space` or `real_space()`; domain `space.domain` or no domain |
| `ConjugateSpace(space)` | The conjugate type of an admissible value for `space`, including argument spaces; supplies the conjugated function value |
| Product of spaces | A tuple with the same grouping at every level and an admissible value for each leaf space |

A product-space argument occupies one slot. Free indices give families of
applications. Construction checks static signatures without requiring
discrete-space membership. Real values enter complex arguments by complex
embedding before substitution, member by member.

On an embedded mesh `M`, a [mapped space](#mappedspace) also requires
tangency in the last `len(V.law.variances)` axes of each supplied value.
Covariant and contravariant axes both map into the tangent space. The
density weight imposes no constraint. This applies to `apply`, `partial`
and the point and direction of a `DirectionalDerivative`. Full-dimensional
meshes and spaces with no transformed axes have no such restriction.

Construction raises `ValueError` if it cannot establish tangency. A mapped
function or push-forward guarantees tangency in its transformed axes.
A typed zero is tangential in every axis. A gradient guarantees tangency in
its derivative axis. The [coordinate gradient](geometry.md#the-frame) is
an orthogonal projector, so both axes are tangential.

For example, to supply an ambient vector `z` to a surface Raviart–Thomas
slot or an ambient matrix `A` to a doubly mapped slot, project the required
axes explicitly.

```python
P = gradient(coordinate(M), M)
apply(vector_form, (P @ z,))
apply(matrix_form, (P @ A @ P,))
```

Indexing and tensor construction carry tangency between a value axis and
its corresponding free index. Sums preserve it when both terms have it.
A contraction preserves it in a remaining index when the other factor
is independent of that index. In particular, `u[i] * v[i]` need not be
tangential in `i` even if both vectors are tangential.

Mesh coordinates must remain free of unbound indices after slot substitution.
If supplying an argument would introduce a free index into the coordinates of
a mesh, `apply` and `partial` raise `ValueError` when the argument is supplied.
For example, a form integrating over a mesh with coordinate field `x` accepts
a single coordinate field for `x`. An indexed family of fields from the same
space is admissible in an ordinary field slot.

For `Form(e, entries)`, the first `len(e.argument_spaces)` values supply
inherited slots. Substitute the remaining values simultaneously for `entries`,
then apply the resulting body to the inherited values. For a conjugated entry,
substitute the conjugate value for its function. Internal binders freshen to
avoid capture; supplied values are never substituted into one another.

Applications distribute over compatible sums and split across products by
operand arity. Libraries evaluate terminal applications. To leave slots open
on a two-argument map `B`, bind fresh functions around its full application:

```python
load = form(apply(B, (conjugate(v), u)), (conjugate(v),))
```

Spatial differentiation and pull-back transform the output, preserving the
supplied arguments:

| Expression | Value |
| ---------- | ----- |
| `gradient(apply(A, G), P)` | `apply(gradient(A, P), G)` |
| `pull_back(apply(A, G), psi)` | `apply(pull_back(A, psi), G)` |

Here `G` is the complete argument tuple. For $A(g)=a g$,
$(\nabla A)(g)=\nabla(a g)$, including the spatial derivative of $g$.

```{dropdown} Open: operators returning functionals
The current `Apply` rule returns a value with no function inputs. Representing
an operator $A: U \to V^\star$ directly, so that applying it to $u$ returns a
functional that can then be paired with $v$, requires a result-space design.
This remains open; the current language represents the full pairing as a
multilinear map or obtains the functional by partial application.
```

### Partial application

`partial(form, mapping)` simultaneously supplies values for selected arguments
of an explicit outer `Form`, leaving the others open. `mapping` maps binding
declarations to values. This is a transformation pass, not a lazy node.

```python
F = form(integral(u * v, D), (v, u))
partial(F, {u: w})  # form(integral(w * v, D), (v,))
partial(F, {u: v})  # ValueError: retained-argument capture
partial(rebind(F, {v: p}), {u: v})  # form(integral(v * p, D), (p,))
apply(F, (w, p))  # integral(p * w, D)
```

| Free function | Overload | Takes | Returns |
| ------------- | -------- | ----- | ------- |
| `partial(form, mapping)` | | `form: Form`, `mapping: dict` | The form with selected outer entries supplied, or its body when none remain |

Keys must be complete entries of `form.arguments`, including conjugation and
tuple grouping; values satisfy [argument admissibility](#admissible-argument-values).
Inherited slots and inner binders are not selectors. Other expression types,
including sums, are rejected; use `apply` instead.

Retained entries keep their order and identities. If a retained function
occurs free in any supplied value under the construction walk, raise
`ValueError`; explicitly `rebind` it first. Internal binders may freshen.
As in full application (SB16), slot substitution preserves declared identity labels, including those of functions and library inputs. Derived index labels follow the same rules as in full application.
For example, with `w = function(V, ("coefficient", u))`, supplying `a` for `u`
in `form(u * w, (u,))` gives `a * w` with the original coefficient `w`.
Conjugation and promotion follow `Apply`. An empty mapping returns `form`;
supplying every outer entry returns the body, including any inherited slots.

The result keeps `form`'s codomain and domain. Its slots are the
inherited slots followed by retained entries. Combine the free indices of `form`
and all supplied values, requiring matching extents. Complete the body's type
before rebuilding the binder, retaining indices even from unused values.

For `stokes = form(e, ((v, q), (u, p)))`,
`partial(stokes, {(u, p): (w, r)})` supplies one complete product-space entry.

### Rebinding

`rebind(binder, mapping)` simultaneously renames selected declarations and
their bound occurrences in a form or index-binding node. `mapping` maps
existing declarations to replacements. This transformation pass preserves
the meaning of the bound map. For fresh `p` in the same space as `v`,
`rebind(form(u * v, (v,)), {v: p})` gives `form(u * p, (p,))`.

| Free function | Overload | Takes | Returns |
| ------------- | -------- | ----- | ------- |
| `rebind(binder, mapping)` | | `binder: Form \| ComponentTensor \| IndexSum`, `mapping: dict` | The binder with selected declarations renamed |

For `Form`, keys and values are complete argument entries; preserve order,
grouping, member spaces and conjugation. For index binders, keys are declared
indices and values are indices; preserve extents. Renaming respects lexical
scope. Swaps are allowed; internal binders may freshen to prevent capture.

Raise `ValueError` for unknown declarations, changed signatures, duplicate
resulting names, or targets free in the original binder under the construction
walk. Unsupported binders are Python type errors. An empty mapping returns `binder`.

Rebinding preserves alpha-equivalence: corresponding bound occurrences refer
to the same lexical declarations, with free names and parameter signatures
unchanged. In the coefficient example above, rebinding `u` to `v` gives
`form(v * w, (v,))` with the same `w`.
Rebinding does not change structural equality, interning or structural keys:
differently named binders need not compare equal. Dependent parameter types
are not identified by alpha-renaming.

`replace` substitutes free data; `rebind` renames declarations; `partial`
supplies declared arguments. None overloads Python `()`.

```{dropdown} Legacy UFL
The action on the trial argument of an explicit bilinear form becomes
`partial(F, {u: w})`. Full evaluation uses `apply(F, (v_value, u_value))`.
The adjoint of `form(e, (conjugate(v), u))` is
`form(conjugate(e), (conjugate(u), v))`. Derivative forms bind direction
arguments, as described below.
```

### Derivative forms

`directional_derivative` gives the derivative in a supplied direction. When
the differential is linear in that direction, binding a fresh direction
function in a space over real scalars constructs the corresponding derivative form:

```python
J = form(directional_derivative(F, x, a, w), (w,))
```

The form maps `w` to the derivative of `F` with respect to `x` at `a` in
direction `w`. This declaration assumes linearity in `w`; existence of
directional derivatives alone does not establish it.

The new slot follows `F`'s existing slots. The direction must be admissible
for `x` and fresh in `F` and `a` under the construction walk. A complex-valued
direction requires the projections below unless the differential already has
the declared complex linearity. The full differential can also be represented
using real and imaginary direction blocks.

#### Complex and Wirtinger derivatives

For a complex variable, write $D[h]$ for its real differential at $a$. Its
complex-linear and antilinear contributions are

$$
D_+[h]=\tfrac12(D[h]-iD[ih]),\qquad
D_-[h]=\tfrac12(D[h]+iD[ih]).
$$

They sum to $D[h]$. For $F:\mathbb C\to\mathbb C$, $D_+[h]=F_z h$ and
$D_-[h]=F_{\bar z}\bar h$; setting $h=1$ gives the Wirtinger derivatives.
For fields, the parts are operators. For holomorphic $F$, $D_-=0$ and
$D_+[h]=F'(z)h$; construction does not check holomorphicity.

Bind a fresh complex direction `h`:

```python
i = Complex(Integer(0), Integer(1))
d = directional_derivative(F, z, a, h)
di = directional_derivative(F, z, a, i * h)
J_plus = form((d - i * di) / Integer(2), (h,))
J_minus = form((d + i * di) / Integer(2), (conjugate(h),))
```

Recover the full differential by supplying `k` to the new `J_plus` slot and
`conjugate(k)` to `J_minus`. Add their applications; the forms have different
argument spaces. Each contribution may be complex even when their sum is real.
For complex tuples, rotate every direction member by $i$. Library helpers may
provide these compositions.

#### Mixed real and complex variables

Derivative variables may mix real and complex spaces; each point and direction
member must be admissible for its variable. To form real direction blocks,
split each complex direction into real and imaginary parts.
For complex `z`, choose a fresh real-valued direction `q` in a compatible
library space, with `i` as above:

```python
J_real = form(directional_derivative(F, z, a, q), (q,))
J_imag = form(directional_derivative(F, z, a, i * q), (q,))
```

The slots are real; outputs may be complex. Real-variable derivatives add
further blocks. For real matrices, apply `real_part` or `imaginary_part` to
derivative bodies before binding real test and direction functions.

See [Complex residuals and Hessians](../examples/forms.md#complex-residuals-and-hessians).
