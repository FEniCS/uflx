# Topological meshes

## Domains

Reference coordinates describe points within a reference cell. A physical
coordinate field maps those points into physical space. The following classes
describe the domains used for both kinds of geometry.

### `AbstractDomain`

`AbstractDomain` supplies the ambient-coordinate contract used by coordinates,
differentiation and integration. The core provides coordinate domains and `Mesh`.
Extensions may subclass `AbstractDomain`, supplying their own geometric semantics
and rewrite rules.

| `AbstractDomain` |                                                                             |
| ---------------- | --------------------------------------------------------------------------- |
| Extends          | `Base` |
| Provides         | `dimension`, the nonnegative topological dimension as an `int`, and `ambient_domain`, the `AbstractDomain` supplying coordinates for its points |
| Defined by       | `AbstractCoordinateDomain`, `Mesh`, and extension subclasses |

For an `AbstractDomain` instance `domain`, `domain.ambient_domain` supplies the coordinates
naming its points. The first coordinate domain reached by following
`ambient_domain` repeatedly is the *ambient coordinate domain*. Its dimension
is at least `domain.dimension`. A coordinate domain
is its own ambient domain.

### `AbstractCoordinateDomain`

A coordinate domain is a subset of $R^n$ with non-empty interior in $R^n$,
defined by a library. Its [`Coordinate`](geometry.md#coordinate) is the identity,
and its [`Integral`](geometry.md#integral) is the Lebesgue integral in those
coordinates. On a `Mesh`, coordinates and integration are instead defined
through cell parameterisations.

| `AbstractCoordinateDomain` |                                              |
| -------------------------- | -------------------------------------------- |
| Extends                    | `AbstractDomain` |
| Provides                   | `dimension`, the nonnegative number of coordinate axes as an `int`              |
| Derived                    | `ambient_domain`, the coordinate domain itself |
| Defined by                 | A subclass, such as `EuclideanSpace` or a reference cell |

Examples:

- The unit simplex in $R^n$ is a coordinate domain. A codimension-1 face is
  not: it has empty interior in $R^n$ and is instead the image of a domain map
  from the unit simplex in $R^{n-1}$.
- A mesh of triangles is *not* a coordinate domain, because the core builds the
  mesh from a topology and a coordinate expression; its cells are parameterised
  by reference triangles.

### `EuclideanSpace`

A Euclidean space describes real or complex values of a fixed shape.
A real Euclidean space also supplies a coordinate domain with one axis per
scalar component. For `V = euclidean_space((2, 2))`, `function(V, "F")`
is a domain-independent matrix with shape `(2, 2)`, and `coordinate(V)`
is a vector of length four.
The coefficient shape equals the value shape. The method `component_index(component)`
gives the row-major position of an entry, with index zero for a scalar.
The method `independent_components()` enumerates the entries in that order.

The factory defaults to shape `()` and scalar type `"real"`. Its keyword-only
argument `scalar_type` selects the scalar type. For example,
`euclidean_space((2,), scalar_type="complex")` is the space of two-component
complex vectors. The real point domain has shape `(0,)`, with no coordinate axes.

| `EuclideanSpace(value_shape, scalar_type)` | |
| ----------------------------------------- | - |
| Extends | `AbstractCoordinateDomain` and `AbstractFunctionSpace` |
| Free function | `euclidean_space(shape, scalar_type)` |
| Takes | A tuple of nonnegative integer extents, stored as `value_shape`, and a `scalar_type` of `"real"` or `"complex"` |
| Properties | `dimension` is the product of the extents, `ambient_domain` is the space itself, `domain` is `None`, and `argument_spaces` is `()` |
| Raises | `TypeError` for a non-tuple shape or a non-integer extent, including a Boolean. `ValueError` for a negative extent or an unsupported scalar type. |

Worked examples for this chapter: [the unit simplex](../examples/library.md#the-unit-simplex).

## Reference cells

### `AbstractCellType`

`AbstractCellType` is a protocol for cell descriptors. A descriptor supplies
two integer properties: `dimension`, its nonnegative topological dimension,
and `num_vertices`, its positive number of numbered vertices.

A topology can derive its descriptors from its construction arguments. When
a library stores a descriptor itself as a symbolic construction argument,
it defines the descriptor as a `Base` node, as in the
[simplex example](../examples/library.md#the-simplex-as-a-cell-type).

The library defines facets and other sub-entities and supplies their reference
maps. General inclusions, such as cuts, need not follow sub-entities.

### `AbstractReferenceCell`

`AbstractReferenceCell` is a cell type that is also a coordinate domain.
A Cartesian reference cell exposes a tuple `factors` in reference-coordinate
order. A quadrilateral has two interval factors, a hexahedron has three, and
a prism has a triangle followed by an interval. Their coordinates concatenate
to give the native cell coordinates. The default `factors` is `()`.
Labels can distinguish interval axes for integrations over a single factor.
Libraries may supply vertex coordinates for constructing inclusions; these
are not required by the core.

| `AbstractReferenceCell` |                                                                                                                                                            |
| ----------------------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Extends                 | `AbstractCoordinateDomain` |
| Implements              | `AbstractCellType` |
| Defined by              | A subclass outside the core, such as [`ReferenceSimplex`](../examples/library.md#the-unit-simplex-as-a-reference-cell)                                                   |

## Topology

### `AbstractTopology`

`AbstractTopology` describes a finite local cell configuration without specifying
its physical geometry. Each position in `cell_types` is a distinct local cell,
called a *cell slot*.
For reference cells, the topology is a labelled disjoint union: each slot has
reference geometry and retains its identity even when reference cells or
physical coordinates coincide.

| `AbstractTopology` | |
| ------------------ | - |
| Extends | `Base` |
| Provides | `cell_types` |
| Derived | `dimension`, the dimension of the cell types, and `topology`, the topology itself |
| Defined by | A subclass outside the core |

- `cell_types` is a nonempty `tuple` of `AbstractCellType`s of the same
  dimension. Repeated types are allowed: `(K, K)` describes two distinct
  local cells of type `K`.
- For a topology `topology`, a `cell_slot` is an `int` satisfying
  `0 <= cell_slot < len(topology.cell_types)`.
  Negative numbers do not select slots from the end.

For example, `(K,)` describes one cell, `(K, K)` the two parents of an
interior facet, and `(Kt, Kq)` a triangle–quadrilateral pair.
The number of slots is fixed when the expression is constructed.

A topology of reference cells may be the domain of an expression or space.
Its points are cell-labelled reference points. The library supplies field
continuity through its [spaces and bindings](forms.md#abstractfunctionspace).
For an `AbstractTopology`, the language exposes coordinates, gradients and
integrals through its reference cells or through a mesh carrying physical geometry.

“Local” describes the cell configuration's scope. Its reference geometry and
its physical geometry, supplied by a [mesh](geometry.md#mesh), can both be local.

Identity is structural, determined by the concrete topology's construction
arguments, such as a label and its cell configuration. A one-slot topology is
distinct from its reference cell. The library may evaluate the same
configuration repeatedly with data from different concrete cells.

## Maps between domains

A map sends points from a starting domain to a target domain. A pull-back
reads a field on the target at those mapped points, producing a field on
the starting domain.

### `DomainMap`

`DomainMap(source, parameterisation, target)` describes a
geometric map by giving the target coordinates at each parameter point.
`source` is where the map starts; `parameterisation` computes the
coordinates; `target` is the coordinate domain containing its image.

Writing $P$, $\psi$ and $Q$ for these arguments, the map is $\psi: P \to Q$
and its geometric image is $\psi(P)$. We write $D$ for the map; its image is
always named separately. A `DomainMap` is not an
`AbstractDomain` and is not the domain of an expression.

| `DomainMap(source, parameterisation, target)` |                                                                                                                                                                                                             |
| -------------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Extends                          | `Base` |
| Free function                    | `domain_map(source, parameterisation, target)`                                                                                                                                                                           |
| Takes                            | `source: AbstractCoordinateDomain \| AbstractTopology \| tuple[SpatialDomain, ...]`, `parameterisation: AbstractExpression`, `target: Argument[AbstractCoordinateDomain]` |
| Properties | `source`, the domain of the map inputs; `parameterisation`, the coordinate expression; and `target`, the coordinate domain of the outputs |
| Requires | `parameterisation` has domain `source` or no domain; it is real, has value shape `(n,)` with `n` the total coordinate dimension of the target, and has argument spaces `()` |
| Derived                          | `free_indices`, the free indices of `parameterisation` |
| Raises                           | `ValueError` if another requirement fails                                                                                                                                   |

A domain map may project onto fewer coordinates. For example,
$(x,y) \mapsto x$ can take either a two-dimensional Euclidean space or a
product of two lines as its parameter domain. The target can also be an
ordered product of real coordinate domains. Its parameterisation supplies
one coordinate vector with successive entries for each factor. For example,
`domain_map(K, coordinate(K), K.factors)` reads a factorised field on the
reference cell `K`.
Coordinates alone do not select a cell or reference preimage in a mesh;
mesh-field evaluation uses [cell](#cellmap) or [side maps](#sidemap).

### `PullBack`

`PullBack(expression, map)` reads `expression` through `map`. The expression
can live on the target, on a product containing the target, or have no domain. Pull-back changes where a field is
read, without transforming its value axes.

In the formulas below, $f$ denotes the expression, $D$ the map and $\psi$
its coordinate parameterisation when it is a `DomainMap`.

For all three map types, $P$ is `map.source` and $Q$ is `map.target`.

| `PullBack(expression, map)` |                                                                                                            |
| ---------------- | ---------------------------------------------------------------------------------------------------------- |
| Extends          | `AbstractExpression` |
| Free function    | `pull_back(expression, map)`                                                                                          |
| Takes            | `expression: AbstractExpression`, `map: DomainMap \| SideMap \| CellMap` |
| Properties | `expression`, the field to read, and `map`, the coordinate, cell or side map through which it is read |
| Requires | `expression` has domain `map.target` or no domain, or a map between individual coordinate domains targets a unique factor of its product domain; any `Index` free in both `expression` and `map` has equal extent in both |
| Static type      | The value shape of `expression`, and the free indices of `expression` followed by those of `map`, with each `Index` taken once |
| Raises           | `ValueError` if another requirement fails                                         |

For a `DomainMap`, the pull-back is the composition $f \circ \psi$, the
expression on $P$ with the value $f(\psi(p))$ at each point $p$ of $P$.
For a `CellMap` or `SideMap`, the map selects cells and reference positions;
its physical coordinates alone do not define the evaluation. The axes of the
value shape are not transformed. An axis of an expression on $Q$ is an array in the
coordinate frame of $Q$, so the pull-back keeps the frame of $Q$.

For a map $m:P\to A$ between coordinate domains and a field $f$ on
$A\times B$, `pull_back(f, m)` lives on $P\times B$ and takes the value
$f(m(p),b)$ at $(p,b)$. Replace the unique occurrence of $A$ in its
original position, including inside nested products. The other factors keep
their coordinates and local cells. A map targeting the whole product reads every factor together. A repeated target is ambiguous, as for
integration over one factor.

For example, a quadrature point in $A$ with free row index `q` gives a
field on $B$ by integration over the point domain. That integral requires
the point domain to occur just once in the product.

```python
P = euclidean_space((0,))
m = domain_map(P, points[q], A)
samples = integral(pull_back(f, m), P)
```

Pull-backs of terminals remain for their supplying libraries to evaluate
(see [Functions in a space](forms.md#functions-in-a-space)).

## Cell selection

### `CellMap`

`CellMap(target, cell_slot)` selects one local cell of `target`, which is a
topology or a mesh carrying physical geometry. The map goes from that cell's reference
cell into the labelled local cell of `target`. Pulling a field back through
it gives the field's reference-cell representation on the selected slot.
For example, `pull_back(u, D[1])` reads `u` on the second cell slot of `D`,
even if its reference-cell type is the same as that of the first slot.

| `CellMap(target, cell_slot)` | |
| --------------------------- | - |
| Extends | `Base` |
| Takes | `target: AbstractTopology \| Mesh`, `cell_slot: int` |
| Properties | `target`, the topology or mesh carrying the field, and `cell_slot`, the local cell to read |
| Requires | `cell_slot` is a valid slot of `target.topology`, and `target.topology.cell_types[cell_slot]` is a reference cell |
| Derived | `source`, `free_indices`, and, for a mesh, `parameterisation`, as described below |
| Raises | `ValueError` if a requirement fails |

| Derived property | Meaning |
| ---------------- | ------- |
| `source` | `target.topology.cell_types[cell_slot]`, the domain of the field after pull-back. |
| `free_indices` | Always `()`; selecting a cell introduces no array index. |
| `parameterisation` | For a mesh, its coordinate expression pulled back to the selected reference cell. |

For a physical mesh, see [Mesh cell maps](geometry.md#mesh-cell-maps) for the
parameterisation and reconstruction rules.

| Free function | Overload | Takes | Returns |
| ------------- | -------- | ----- | ------- |
| `cell_map(target, cell_slot)` | | `target: AbstractTopology \| Mesh`, `cell_slot: int` | `CellMap(target, cell_slot)` |

Indexing a topology or mesh is shorthand for cell selection:
`target[i]` constructs exactly `cell_map(target, i)`. It retains the target
and slot identity; `T.cell_types[i]` returns only the cell type. Indexing
accepts the same nonnegative integer slots as `cell_map`, without slicing.

Topologies and meshes define `__iter__` to yield `cell_map(target, i)` for
`i` from zero to the number of cell slots minus one, in order. Each yielded
map is constructed with the same validation as explicit cell selection;
a slot without a reference cell raises `ValueError`. Iteration ends after the
last slot. Thus `for cell in target` visits the cell maps, and
`enumerate(target)` pairs each map with its Python integer slot number.
These slot numbers are not symbolic `Index` objects.

The examples below build one configuration step by step. They use the library's
[`ReferenceSimplex`](../examples/library.md#the-unit-simplex-as-a-reference-cell),
[`StaticTopology`](../examples/library.md#a-static-topology), and scalar
`Lagrange(topology, degree, shape)` space. All maps and pull-backs use the core
language directly.

First declare two triangle slots and a scalar field on them. Here we also
name the cell handles A and B; a library can supply these handles directly.
`function(V, "u")` declares a symbolic field in the space `V`; the library
supplies its values.

```python
K = ReferenceSimplex(2)     # Unit reference triangle.
T = StaticTopology((K, K), ((0, 1, 2), (1, 3, 2)))
V = Lagrange(T, 1, ())      # Scalar, degree-one local representation.
u = function(V, "u")        # Field on the two-slot topology T.

cell_a = T[0]               # K -> slot 0 of T.
cell_b = T[1]               # K -> slot 1 of T.
u_a = pull_back(u, cell_a)  # Cell A's field, expressed on K.
u_b = pull_back(u, cell_b)  # Cell B's field, expressed on K.
```

Both `u_a` and `u_b` have domain `K`; their cell maps select different local
field data. The vertex labels describe the correspondence along edge `(1, 2)`
in the two reference cells. The library supplies the reference inclusions for
this correspondence; physical geometry has not yet been specified.

## Restriction

A side map is a relation from a source configuration to a parent configuration.
Each source slot selects a parent slot and a reference inclusion.

### Selecting a subentity

The cell library supplies `subentity_inclusion(K, *, dimension, local_entity, permutation=0)`.
It returns a `DomainMap` into the parent reference cell `K`.

`dimension` is an integer with `0 <= dimension < K.dimension`.
`local_entity` selects an entity among those of that dimension in the library's
reference-cell numbering. For example, on a tetrahedron, dimension 0 selects a
vertex, 1 an edge and 2 a face. Each can be selected directly.

For the selected entity's reference cell $F$, the inclusion maps
$F$ into $K$. Its parameterisation sends the vertices of $F$
to the selected entity's vertices in the order specified by `permutation`.
Code 0 uses the library's canonical order. The library defines the admissible
local entity numbers and permutation codes for each cell and entity type.
It can accept scalar integer selectors supplied at evaluation, provided the
reference cell $F$ is determined when the subentity is selected. For example,
a runtime edge number on a triangle always selects a reference interval.

Given a topology or mesh cell handle, the cell library also supplies
`subentity(cell, *, dimension, local_entity, permutation=0)`. It returns
the pair `(cell, A)`, where `A` is the inclusion for `cell.source`
with the same dimension, local entity number and permutation. Pass this
pair directly to [`side_map`](#sidemap) or, for a physical parent,
[`side_domain`](geometry.md#side-domains).

For a whole cell with reference cell $K$, use the identity inclusion,
`(cell, domain_map(K, coordinate(K), K))`. The source slot must also have
reference cell $K$. For an interior point or a cut with source reference
cell $F$, use `(cell, domain_map(F, xi, K))`. A point can use a
domain-independent position. A cut can use a parameterisation varying
over $F$. In both cases `xi` gives the parent reference coordinates as a
real vector of shape `(K.dimension,)`, with domain $F$ or `None`, no
argument spaces and no free indices.

### `SideMap`

On an interior facet, two side maps can share a source facet mesh
and select different parent cells. Pulling a discontinuous field back by
those maps gives its two traces.

| `SideMap(source, entries)` | |
| -------------------------------- | - |
| Extends | `Base` |
| Takes | `source: AbstractTopology \| Mesh`, `entries: tuple[tuple[CellMap, DomainMap], ...]` |
| Properties | `source`, `entries` |
| Derived | `target`, the common target of the cell maps, and `free_indices`, always `()` |
| Requires | One entry per source slot, in slot order. All cell maps have the same parent. Each inclusion has no free indices and has the endpoints given below. |
| Raises | `TypeError` for a selector other than a `CellMap`. `ValueError` for an invalid entry count, parent, or inclusion. |

For source reference cell $F_i$, entry `(cell, A)` requires
`A.source == F_i` and `A.target == cell.source`.
The same parent cell may occur in multiple entries.
Each endpoint may independently be a topology or a mesh; for a mesh, its
topology determines its reference cells.

| Free function | Overload | Takes | Returns |
| ------------- | -------- | ----- | ------- |
| `side_map(source, *entries)` | | `source: AbstractTopology \| Mesh`, one `(CellMap, DomainMap)` pair per source slot | A `SideMap` on `source` |

The factory constructs `SideMap(source, entries)` with the pairs in source-slot order.
The first cell determines `target`.

Continue with one interval slot for the edge, ordered from vertex label 1
to vertex label 2. In the example library, triangle edges 0 and 1 have local
vertex orders (1, 2) and (0, 2). With the labels of `cell_a` and `cell_b`
above, both selected edges already run from label 1 to label 2.

```python
I = ReferenceSimplex(1)              # Unit reference interval.
S = StaticTopology((I,), ((1, 2),))  # One edge slot.

inclusion_a = subentity_inclusion(K, dimension=1, local_entity=0)
inclusion_b = subentity_inclusion(K, dimension=1, local_entity=1)
```

```{figure} ../figures/reference-slots.*
:label: reference-cell-slots
:alt: Two copies of the unit reference triangle. Cell A has vertex labels 0, 1, 2 and its diagonal edge highlighted in blue. Cell B has labels 1, 3, 2 and its left edge highlighted in amber. Both selected edges run from label 1 to label 2.
:width: 700px

These are reference triangles, not placements of cells in physical space.
Each slot has its own copy. Bold numbers are library vertex labels. The
highlighted edges show the inclusions in `(cell_a, inclusion_a)` and `(cell_b, inclusion_b)`. The arrows
follow the source ordering from label 1 to label 2.
```

```{mermaid}
flowchart LR
    accTitle: Two inclusions of the source interval
    accDescr: inclusion_a maps the source interval to the diagonal of the reference triangle for cell A. inclusion_b maps it to the left edge of the reference triangle for cell B.
    I["Source interval I<br/>Vertex order 1 → 2"]
    KA["K for cell A<br/>Diagonal edge"]
    KB["K for cell B<br/>Left edge"]
    I -->|inclusion_a| KA
    I -->|inclusion_b| KB
    classDef source fill:#f1f5f9,stroke:#64748b,color:#1e293b
    classDef first fill:#eff6ff,stroke:#2563a6,color:#1e293b
    classDef second fill:#fffbeb,stroke:#b45309,color:#1e293b
    class I source
    class KA first
    class KB second
    linkStyle 0 stroke:#2563a6,stroke-width:2px
    linkStyle 1 stroke:#b45309,stroke-width:2px
```

Each side map selects a parent slot and its inclusion:

```python
side_a = side_map(S, (cell_a, inclusion_a))
side_b = side_map(S, (cell_b, inclusion_b))
u_a_on_side = pull_back(u, side_a)
u_b_on_side = pull_back(u, side_b)
jump = u_a_on_side - u_b_on_side
```

The [library example](../examples/library.md#worked-edge-inclusions) gives
the formulas for the two edge inclusions.

There is one entry in each side map because `S` has one slot. In
`(cell_b, inclusion_b)`, the cell handle selects the parent cell and the inclusion specifies
the reference points at which its field is read. Both inclusions respect the source vertex order,
so the two traces read corresponding points along the edge.

`side_a` and `side_b` are names for these maps. Neither chooses a normal;
normal fields and their orientation are supplied separately (see
[`Conormal`](geometry.md#conormal)).
The same construction accepts meshes carrying physical geometry as endpoints.
A source mesh then has its own physical geometry and measure, independently
of either parent trace. See [Traces on a mesh](geometry.md#traces-on-a-mesh)
for the physical-interface matching condition.

### Expressing edge values on the reference interval

To express both edge fields on the reference interval, select the sole
cell of `S`:

```python
edge = S[0]                              # I -> the edge slot of S.
u_a_on_I = pull_back(u_a_on_side, edge)  # Cell A's edge values, on I.
u_b_on_I = pull_back(u_b_on_side, edge)  # Cell B's edge values, on I.
jump_on_I = pull_back(jump, edge)        # Their difference, on I.
```

Equivalently, select the parent cell first and apply its reference inclusion:

```python
u_a_on_I = pull_back(u_a, inclusion_a)
u_b_on_I = pull_back(u_b, inclusion_b)
```

In general, for `sm.entries[i] = (cell, A)`, restriction satisfies

```python
pull_back(pull_back(f, sm), sm.source[i])
# becomes
pull_back(pull_back(f, cell), A)
```

The result has domain `A.source` and the free indices of `f`.

## Domains in the example

The domains of the resulting expressions are:

| Expression | Domain | Meaning |
| ---------- | ------ | ------- |
| `u` | `T` | Field on two labelled triangle slots |
| `u_a`, `u_b` | `K` | One selected triangle's reference representation |
| `u_a_on_side`, `u_b_on_side`, `jump` | `S` | Traces and their difference on one labelled edge slot |
| `u_a_on_I`, `u_b_on_I`, `jump_on_I` | `I` | Edge fields expressed in the interval coordinate |

Reference derivatives such as `gradient(u_a, K)` are defined on `K`.
Selecting a cell is what exposes those coordinates; `gradient(u, T)` is
not defined. A coordinate field `x` on `T` supplies physical geometry through
`D = create_mesh(x, Q)`, where `Q` is the physical coordinate space.
See [Geometry](geometry.md) for this construction.
