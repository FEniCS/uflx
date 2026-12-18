# Reference

## Appendix: Node-class rationale

This table explains why each concrete expression node is needed. The rules
are in the class sections.

| Node class                                       | Why a node class                                                                                              |
| ------------------------------------------------ | ------------------------------------------------------------------------------------------------------------- |
| `Boolean` | An explicit Boolean literal is a terminal |
| `LessThan` | Connects real scalar values to Boolean expressions |
| `Conditional` | Primitive selection of Boolean or numerical values; composes the other logical operations |
| `Integer`, `Float`                                | A number written down is a terminal |
| `Complex`                                        | A scalar complex constant retains its two real literals without arithmetic construction |
| `Zero`                                           | A zero carries its codomain, free indices and argument spaces without expression operands |
| `Sum`, `Product` | Retain addition and scalar multiplication at their original value shape |
| `Power`, `Absolute` | Primitive scalar operations |
| `Conjugate`                                      | An operation of the scalar field, and `Form` meets `conjugate(v)` of a function of any value shape as written |
| `RealPart`                                       | `(f + conjugate(f)) / Integer(2)` has the value of the real part but is complex, and the real part is real    |
| `ImaginaryPart`                                  | `real_part(Complex(Integer(0), Integer(1)) * conjugate(f))` multiplies the real part by zero, which is NaN for an infinite real part |
| `Division`                                       | Preserves the written quotient rather than replacing it with multiplication by a reciprocal |
| `SquareRoot`                                     | IEEE 754 rounds the square root correctly and the power not, so `power(f, Integer(1) / Integer(2))` differs   |
| `Logarithm`                                      | An elementary function, which nothing else composes                                                           |
| `Inverse`, `Determinant`                         | The compiler chooses the numerical algorithm; construction retains the operation |
| `BroadcastTo` | Repeats values over explicit axes, including symbolic and empty shapes, without artificial arithmetic |
| `Tensor`, `Indexed`, `ComponentTensor`, `IndexSum` | The primitives of index notation                                                                            |
| `Coordinate`, `Function`, `Conormal`               | Terminals: the coordinate function of a domain, a member of a space, the unit side conormal |
| `Gradient`                                       | Nothing composes to differentiate                                                                             |
| `Divergence`, `Curl` | Retain the operators so lowering can apply Piola identities before expanding them into gradients |
| `DirectionalDerivative`                          | Nothing composes to differentiate with respect to an expression                                               |
| `Integral`                                       | Nothing composes to integrate over a coordinate domain, and over a mesh a pass must meet the integral as written |
| `PullBack`                                       | Nothing composes to move an expression between domains                                                        |
| `PushForward` | Represents a topology field on a mesh and retains its transformation law for cellwise lowering and Piola identities |
| `Form`, `Apply`                                 | Binding arguments and fully applying a map are not compositions                                |

## Appendix: Class hierarchy

Every object extends `Base`. The diagram shows the abstract bases; the lists
below give concrete classes and their parents. Arrows point to parents.

<!-- generated: class-hierarchy, run design/appendices.py to update -->
```mermaid
---
config:
  theme: neutral
  look: classic
  class:
    hideEmptyMembersBox: true
---
classDiagram
    direction LR
    accTitle: Abstract class hierarchy
    Base <|-- AbstractExpression
    Base <|-- AbstractExtent
    Base <|-- AbstractDomain
    AbstractDomain <|-- AbstractCoordinateDomain
    AbstractCoordinateDomain <|-- AbstractReferenceCell
    Base <|-- AbstractTopology
    Base <|-- AbstractFunctionSpace
```

### Expressions and static type

Extend `AbstractFunctionSpace`:

[`RealSpace`](expressions.md#codomain), [`ComplexSpace`](expressions.md#codomain), [`VectorSpace`](expressions.md#vector-and-tensor-spaces).

Extend `Base`:

[`BooleanSpace`](expressions.md#codomain), [`Index`](expressions.md#index).

### Boolean values and selection

Extend `AbstractExpression`:

[`Boolean`](expressions.md#boolean), [`LessThan`](expressions.md#lessthan), [`Conditional`](expressions.md#conditional).

### Numbers and scalar operations

Extend `AbstractExpression`:

[`Integer`](expressions.md#literals), [`Float`](expressions.md#literals), [`Complex`](expressions.md#complex), [`Zero`](expressions.md#zero), [`Sum`](expressions.md#sum), [`Product`](expressions.md#product), [`Power`](expressions.md#power), [`Division`](expressions.md#division), [`Absolute`](expressions.md#absolute), [`Conjugate`](expressions.md#conjugate), [`RealPart`](expressions.md#realpart-and-imaginarypart), [`ImaginaryPart`](expressions.md#realpart-and-imaginarypart), [`SquareRoot`](expressions.md#elementary-functions), [`Logarithm`](expressions.md#elementary-functions).

### Tensors and indexing

Extend `AbstractExpression`:

[`Tensor`](expressions.md#tensor), [`BroadcastTo`](expressions.md#broadcastto), [`Indexed`](expressions.md#indexed), [`ComponentTensor`](expressions.md#componenttensor-and-indexsum), [`IndexSum`](expressions.md#componenttensor-and-indexsum).

### Tensor operations

Extend `AbstractExpression`:

[`Inverse`](expressions.md#inverse), [`Determinant`](expressions.md#determinant).

### Domains

Extend `AbstractCoordinateDomain`:

[`EuclideanSpace`](topology.md#euclideanspace).

### Maps between domains

Extend `Base`:

[`DomainMap`](topology.md#domainmap).

Extend `AbstractExpression`:

[`PullBack`](topology.md#pullback).

### Cell selection

Extend `Base`:

[`CellMap`](topology.md#cellmap).

### Restriction

Extend `Base`:

[`SideMap`](topology.md#sidemap).

### Meshes

Extend `AbstractDomain`:

[`Mesh`](geometry.md#mesh).

### Calculus on a domain

Extend `AbstractExpression`:

[`Coordinate`](geometry.md#coordinate), [`Gradient`](geometry.md#gradient), [`Divergence`](geometry.md#divergence-and-curl), [`Curl`](geometry.md#divergence-and-curl), [`Integral`](geometry.md#integral).

### Fields on a mesh

Extend `Base`:

[`TransformationLaw`](geometry.md#transformationlaw).

Extend `AbstractExpression`:

[`ReferenceValue`](geometry.md#referencevalue), [`PushForward`](geometry.md#pushforward), [`Conormal`](geometry.md#conormal).

### Differentiation with respect to functions

Extend `AbstractExpression`:

[`DirectionalDerivative`](geometry.md#directionalderivative).

### `AbstractFunctionSpace`

Extend `AbstractFunctionSpace`:

[`TensorProductSpace`](forms.md#tensorproductspace), [`SymmetricSpace`](forms.md#symmetricspace).

### `MappedSpace`

Extend `AbstractFunctionSpace`:

[`MappedSpace`](forms.md#mappedspace).

### `Function`

Extend `AbstractExpression`:

[`Function`](forms.md#function).

### Variational forms

Extend `AbstractExpression`:

[`Form`](forms.md#form), [`Apply`](forms.md#apply).

Extend `AbstractFunctionSpace`:

[`ConjugateSpace`](forms.md#conjugatespace), [`DualSpace`](forms.md#dualspace).
<!-- end generated: class-hierarchy -->

## Appendix: Free functions

<!-- generated: free-functions, run design/appendices.py to update -->
### Expressions and static type

| Function                                                                           | Overload | Takes                                                                                      | Returns                                                                                                                        |
| ---------------------------------------------------------------------------------- | -------- | ------------------------------------------------------------------------------------------ | ------------------------------------------------------------------------------------------------------------------------------ |
| [`real_space()`](expressions.md#codomain)                                          |          | No arguments                                                                               | `RealSpace`                                                                                                                    |
| [`complex_space()`](expressions.md#codomain)                                       |          | No arguments                                                                               | `ComplexSpace`                                                                                                                 |
| [`boolean_space(shape)`](expressions.md#codomain)                                  |          | `shape: tuple[int \| AbstractExtent, ...]`, default `()` in the free function              | `BooleanSpace`                                                                                                                 |
| [`vector_space(scalar_space, dimension)`](expressions.md#vector-and-tensor-spaces) |          | `scalar_space: RealSpace \| ComplexSpace`, `dimension: int \| AbstractExtent`              | `VectorSpace`                                                                                                                  |
| [`tensor_space(S, shape)`](expressions.md#vector-and-tensor-spaces)                |          | `S: RealSpace \| ComplexSpace \| BooleanSpace`, `shape: tuple[int \| AbstractExtent, ...]` | For numerical `S`, the scalar, vector or tensor product given by the rank. For `S == boolean_space()`, `boolean_space(shape)`. |
| [`index(label)`](expressions.md#index)                                             |          | `label: str \| tuple`                                                                      | `Index`                                                                                                                        |

### Boolean values and selection

| Function                                                                        | Overload | Takes                                                    | Returns       |
| ------------------------------------------------------------------------------- | -------- | -------------------------------------------------------- | ------------- |
| [`less_than(first, second)`](expressions.md#lessthan)                           |          | `first, second: AbstractExpression`                      | `LessThan`    |
| [`conditional(predicate, true_value, false_value)`](expressions.md#conditional) |          | `predicate, true_value, false_value: AbstractExpression` | `Conditional` |

### Numbers and scalar operations

| Function                                                             | Overload         | Takes                                | Returns                          |
| -------------------------------------------------------------------- | ---------------- | ------------------------------------ | -------------------------------- |
| [`power(base, exponent)`](expressions.md#power)                      | `**`             | `base, exponent: AbstractExpression` | `Power`                          |
| [`negate(operand)`](expressions.md#negation-and-subtraction)         | `-operand`       | `operand: AbstractExpression`        | `multiply(Integer(-1), operand)` |
| [`subtract(first, second)`](expressions.md#negation-and-subtraction) | `first - second` | `first, second: AbstractExpression`  | `add(first, negate(second))`     |
| [`absolute(operand)`](expressions.md#absolute)                       | `abs(operand)`   | `operand: AbstractExpression`        | `Absolute`                       |
| [`conjugate(operand)`](expressions.md#conjugate)                     |                  | `operand: AbstractExpression`        | `Conjugate`                      |
| [`square_root(operand)`](expressions.md#elementary-functions)        |                  | `operand: AbstractExpression`        | `SquareRoot`                     |
| [`logarithm(operand)`](expressions.md#elementary-functions)          |                  | `operand: AbstractExpression`        | `Logarithm`                      |

### Tensors and indexing

| Function                                                                               | Overload | Takes                                                                         | Returns                                                                                                                                                                                             |
| -------------------------------------------------------------------------------------- | -------- | ----------------------------------------------------------------------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| [`tensor(entries)`](expressions.md#tensor)                                             |          | `entries: tuple[AbstractExpression, ...]`                                     | `Tensor`                                                                                                                                                                                            |
| [`broadcast_to(value, value_shape)`](expressions.md#broadcastto)                       |          | `value: AbstractExpression`, `value_shape: tuple[int \| AbstractExtent, ...]` | `BroadcastTo`                                                                                                                                                                                       |
| [`indexed(expression, indices)`](expressions.md#indexed)                               |          | `expression: AbstractExpression`, `indices: tuple`                            | `expression` for a scalar with empty indices, otherwise `Indexed(expression, indices)` for valid full indices                                                                                       |
| [`component(expression, entries)`](expressions.md#partial-indexing)                    | `[]`     | `expression: AbstractExpression`, `entries: tuple`                            | `expression` if `entries == ()`; otherwise `component_tensor(indexed(expression, entries + K), K)` if the entries are fewer than the rank of `expression`, otherwise `indexed(expression, entries)` |
| [`component_tensor(expression, indices)`](expressions.md#componenttensor-and-indexsum) |          | `expression: AbstractExpression`, `indices: tuple[Index, ...]`                | `ComponentTensor`                                                                                                                                                                                   |
| [`index_sum(expression, indices)`](expressions.md#componenttensor-and-indexsum)        |          | `expression: AbstractExpression`, `indices: tuple[Index, ...]`                | `IndexSum`                                                                                                                                                                                          |

### Tensor operations

| Function                                                             | Overload | Takes                                        | Returns                                                                               |
| -------------------------------------------------------------------- | -------- | -------------------------------------------- | ------------------------------------------------------------------------------------- |
| [`add(first, second)`](expressions.md#tensor-arithmetic)             | `+`      | `first, second: AbstractExpression`          | `Sum(first, second)`                                                                  |
| [`multiply(first, second)`](expressions.md#tensor-arithmetic)        | `*`      | `first, second: AbstractExpression`          | `Product(first, second)`                                                              |
| [`divide(numerator, denominator)`](expressions.md#tensor-arithmetic) | `/`      | `numerator, denominator: AbstractExpression` | `Division(numerator, denominator)`                                                    |
| [`real_part(operand)`](expressions.md#tensor-arithmetic)             |          | `operand: AbstractExpression`                | `component_tensor(RealPart(operand[K]), K)`                                           |
| [`imaginary_part(operand)`](expressions.md#tensor-arithmetic)        |          | `operand: AbstractExpression`                | `component_tensor(ImaginaryPart(operand[K]), K)`                                      |
| [`matrix_product(first, second)`](expressions.md#tensor-arithmetic)  | `@`      | `first, second: AbstractExpression`          | The contraction of the last axis of `first` with the first axis of `second`, below    |
| [`transpose(matrix)`](expressions.md#tensor-arithmetic)              |          | `matrix: AbstractExpression`                 | `component_tensor(matrix[k, l], (l, k))`, with `(k, l)` = `K`, for `matrix` of rank 2 |
| [`inverse(matrix)`](expressions.md#inverse)                          |          | `matrix: AbstractExpression`                 | `Inverse`                                                                             |
| [`determinant(matrix)`](expressions.md#determinant)                  |          | `matrix: AbstractExpression`                 | `Determinant`                                                                         |

### Domains

| Function                                                   | Overload | Takes                                           | Returns          |
| ---------------------------------------------------------- | -------- | ----------------------------------------------- | ---------------- |
| [`euclidean_space(dimension)`](topology.md#euclideanspace) |          | `dimension: int`, the number of coordinate axes | `EuclideanSpace` |

### Maps between domains

| Function                                                                | Overload | Takes                                                                                                                                                                     | Returns     |
| ----------------------------------------------------------------------- | -------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ----------- |
| [`domain_map(source, parameterisation, target)`](topology.md#domainmap) |          | `source: AbstractCoordinateDomain \| AbstractTopology \| tuple[SpatialDomain, ...]`, `parameterisation: AbstractExpression`, `target: Argument[AbstractCoordinateDomain]` | `DomainMap` |
| [`pull_back(expression, map)`](topology.md#pullback)                    |          | `expression: AbstractExpression`, `map: DomainMap \| SideMap \| CellMap`                                                                                                  | `PullBack`  |

### Cell selection

| Function                                             | Overload | Takes                                                | Returns                      |
| ---------------------------------------------------- | -------- | ---------------------------------------------------- | ---------------------------- |
| [`cell_map(target, cell_slot)`](topology.md#cellmap) |          | `target: AbstractTopology \| Mesh`, `cell_slot: int` | `CellMap(target, cell_slot)` |

### Restriction

| Function                                            | Overload | Takes                                                                               | Returns                 |
| --------------------------------------------------- | -------- | ----------------------------------------------------------------------------------- | ----------------------- |
| [`side_map(source, *entries)`](topology.md#sidemap) |          | `source: AbstractTopology \| Mesh`, one `(CellMap, DomainMap)` pair per source slot | A `SideMap` on `source` |

### Meshes

| Function                                                               | Overload | Takes                                                                                 | Returns |
| ---------------------------------------------------------------------- | -------- | ------------------------------------------------------------------------------------- | ------- |
| [`create_mesh(coordinate_function, ambient_domain)`](geometry.md#mesh) |          | `coordinate_function: AbstractExpression`, `ambient_domain: AbstractCoordinateDomain` | `Mesh`  |

### Calculus on a domain

| Function                                                            | Overload | Takes                                                                 | Returns                                                                |
| ------------------------------------------------------------------- | -------- | --------------------------------------------------------------------- | ---------------------------------------------------------------------- |
| [`coordinate(domain)`](geometry.md#coordinate)                      |          | `domain: SpatialDomain`                                               | `Coordinate`                                                           |
| [`gradient(expression, domain)`](geometry.md#gradient)              |          | `expression: AbstractExpression`, `domain: SpatialDomain`             | `Gradient`                                                             |
| [`divergence(expression, domain)`](geometry.md#divergence-and-curl) |          | `expression: AbstractExpression`, `domain: SpatialDomain`             | `Divergence`                                                           |
| [`curl(expression, domain)`](geometry.md#divergence-and-curl)       |          | `expression: AbstractExpression`, `domain: SpatialDomain`             | `Curl`                                                                 |
| [`jacobian(map)`](geometry.md#jacobian-and-density)                 |          | `map: DomainMap \| CellMap`                                           | `gradient(map.parameterisation, map.source)`                           |
| [`density(map)`](geometry.md#jacobian-and-density)                  |          | `map: DomainMap \| CellMap`                                           | `square_root(determinant(transpose(J) @ J))`, with `J = jacobian(map)` |
| [`integral(expression, integration_domain)`](geometry.md#integral)  |          | `expression: AbstractExpression`, `integration_domain: SpatialDomain` | `Integral`                                                             |

### Fields on a mesh

| Function                                                                 | Overload | Takes                                                                         | Returns                                                                             |
| ------------------------------------------------------------------------ | -------- | ----------------------------------------------------------------------------- | ----------------------------------------------------------------------------------- |
| [`transformation_law(variances, weight)`](geometry.md#transformationlaw) |          | `variances: tuple[Literal["covariant", "contravariant"], ...]`, `weight: int` | `TransformationLaw`                                                                 |
| [`push_forward(expression, mesh, law)`](geometry.md#pushforward)         |          | `expression: AbstractExpression`, `mesh: Mesh`, `law: TransformationLaw`      | `PushForward(expression, mesh, law)`                                                |
| [`side_domain(source, *entries)`](geometry.md#side-domains)              |          | `source: AbstractTopology`, one `(CellMap, DomainMap)` pair per source slot   | A mesh on `source` with coordinates pulled back from the selected cells of `parent` |
| [`conormal(side_map, *reference_conormals)`](geometry.md#conormal)       |          | `side_map: SideMap`, `reference_conormals: tuple[AbstractExpression, ...]`    | `Conormal`                                                                          |

### Differentiation with respect to functions

| Function                                                                                              | Overload | Takes                                                                                                              | Returns                                                            |
| ----------------------------------------------------------------------------------------------------- | -------- | ------------------------------------------------------------------------------------------------------------------ | ------------------------------------------------------------------ |
| [`directional_derivative(expression, variable, direction)`](geometry.md#directionalderivative)        |          | `expression: AbstractExpression`, `variable: Argument[Function]`, `direction: Argument[AbstractExpression]`        | `DirectionalDerivative(expression, variable, variable, direction)` |
| [`directional_derivative(expression, variable, point, direction)`](geometry.md#directionalderivative) |          | `expression: AbstractExpression`, `variable: Argument[Function]`, `point, direction: Argument[AbstractExpression]` | `DirectionalDerivative(expression, variable, point, direction)`    |

### `AbstractFunctionSpace`

| Function                                                              | Overload | Takes                                         | Returns                                                             |
| --------------------------------------------------------------------- | -------- | --------------------------------------------- | ------------------------------------------------------------------- |
| [`tensor_product(left, right, *others)`](forms.md#tensorproductspace) |          | Two or more function spaces                   | Their tensor product, with a library representation where available |
| [`symmetric(space)`](forms.md#symmetricspace)                         |          | `space: TensorProductSpace \| SymmetricSpace` | `space` for a `SymmetricSpace`, otherwise `SymmetricSpace(space)`   |

### `Function`

| Function                                      | Overload | Takes                                                           | Returns                                           |
| --------------------------------------------- | -------- | --------------------------------------------------------------- | ------------------------------------------------- |
| [`function(space, label)`](forms.md#function) |          | `space: Argument[AbstractFunctionSpace]`, `label: str \| tuple` | `Argument[Function]` with the grouping of `space` |

### Variational forms

| Function                                                 | Overload | Takes                                                                                      | Returns                                                                                                                           |
| -------------------------------------------------------- | -------- | ------------------------------------------------------------------------------------------ | --------------------------------------------------------------------------------------------------------------------------------- |
| [`form(expression, arguments)`](forms.md#form)           |          | `expression: AbstractExpression`, `arguments: tuple[Argument[Function \| Conjugate], ...]` | `Form`                                                                                                                            |
| [`conjugate_space(space)`](forms.md#conjugatespace)      |          | `space: AbstractFunctionSpace`                                                             | `space.space` for a `ConjugateSpace`, `space` when conjugation is trivial as defined above, and `ConjugateSpace(space)` otherwise |
| [`dual_space(space)`](forms.md#dualspace)                |          | `space: Argument[AbstractFunctionSpace]`                                                   | `space.space` for a `DualSpace`, otherwise `DualSpace(space)`                                                                     |
| [`apply(form, arguments)`](forms.md#apply)               |          | `form: AbstractExpression`, `arguments: tuple[Argument[AbstractExpression], ...]`          | `form` for `apply(form, ())` when `form.argument_spaces == ()`, otherwise `Apply(form, arguments)`                                |
| [`partial(form, mapping)`](forms.md#partial-application) |          | `form: Form`, `mapping: dict`                                                              | The form with selected outer entries supplied, or its body when none remain                                                       |
| [`rebind(binder, mapping)`](forms.md#rebinding)          |          | `binder: Form \| ComponentTensor \| IndexSum`, `mapping: dict`                             | The binder with selected declarations renamed                                                                                     |

### Standard lowering recipe

| Function                                             | Overload | Takes                   | Returns                                      |
| ---------------------------------------------------- | -------- | ----------------------- | -------------------------------------------- |
| [`lower(f)`](evaluation.md#standard-lowering-recipe) |          | `f: AbstractExpression` | An equivalent expression in core normal form |

### Expanding tensor arithmetic

| Function                                                          | Overload | Takes                   | Returns                                                  |
| ----------------------------------------------------------------- | -------- | ----------------------- | -------------------------------------------------------- |
| [`expand_arithmetic(f)`](lowering.md#expanding-tensor-arithmetic) |          | `f: AbstractExpression` | An equivalent expression with tensor arithmetic expanded |
<!-- end generated: free-functions -->

## Appendix: Static type table

This normative table gives the argument spaces of each node class. An operand
not named in the argument spaces column must have the argument spaces `()`,
except binders and functional values accepted by `Form`, `Apply` and the
derivatives. Their signatures are checked by the respective class contracts
and are not added to the enclosing expression's argument spaces.

| Class                                    | Argument spaces of the node                                    |
| ---------------------------------------- | -------------------------------------------------------------- |
| `Boolean`, `LessThan` | `()` |
| `Conditional` | Those of the branches, which must be equal; the predicate has none |
| `Integer`, `Float`                        | `()` |
| `Complex`                                | Those of the parts, which must be equal |
| `Zero`                                   | The stored argument spaces                                     |
| `Sum`                                    | Those of the operands, which must be equal                     |
| `Product`                                | Those of the operands, concatenated                            |
| `Power`, `Absolute`                      | `()`                                                           |
| `RealPart`, `ImaginaryPart`              | `()`                                                           |
| `Division`                               | Those of the first operand                                     |
| `Conjugate`                              | Those of the operand, each conjugated                          |
| `SquareRoot`, `Logarithm`, `Inverse`, `Determinant` | `()`                                                           |
| `Tensor`                                 | Those of the entries, which must be equal                      |
| `BroadcastTo` | Those of the value |
| `Indexed`, `ComponentTensor`, `IndexSum` | Those of the expression                                        |
| `Coordinate`                             | `()`                                                           |
| `Conormal`                                 | `()`                                                           |
| `Function`                               | Those of the space                                             |
| `Form`                                   | Those of the expression, followed by the space of each entry, conjugated for a `conjugate(v)` entry |
| `Apply`                                 | `()`              |
| `Gradient`, `Divergence`, `Curl`         | Those of the operand                                           |
| `PushForward`, `ReferenceValue`          | Those of the expression                                        |
| `DirectionalDerivative`                  | Those of the expression                                        |
| `Integral`                               | Those of the integrand                                         |
| `PullBack`                               | Those of the expression                                        |

The value shape and scalar space together determine the [codomain](expressions.md#codomain).
The value shape and the free indices of each node class are in the section
of the class. The domain and the scalar space of the node classes that differ
from the default rules of [Domain](expressions.md#domain) and [Scalar space](expressions.md#scalar-space):

| Class                    | Domain of the node                | Scalar space of the node           |
| ------------------------ | ---------------------------------- | --------------------------------- |
| `Boolean` | None | `boolean_space()` |
| `Integer`, `Float` | None | `real_space()` |
| `LessThan` | Default operand-domain rule | Boolean |
| `Conditional` | Default operand-domain rule, including the predicate | Boolean for Boolean branches; otherwise numerical promotion of the branches |
| `Complex`          | None                               | `complex_space()`                 |
| `Zero`                   | None                               | That of the stored codomain            |
| `Absolute`               | The domain of the operand         | Real                              |
| `RealPart`, `ImaginaryPart` | The domain of the operand      | Real                              |
| `Coordinate`             | The domain $P$                     | Real                              |
| `Gradient`, `Divergence`, `Curl` | The domain $P$               | The scalar space of the expression |
| `DirectionalDerivative`  | The domain of $f$                 | The scalar space of $f$            |
| `Integral`               | Complementary domain for partial integration, otherwise none | The scalar space of the integrand  |
| `PullBack`               | `map.source`, replacing `map.target` in the product domain for a factorwise pull-back | The scalar space of the expression |
| `Conormal`                 | $E$                                | Real                              |
| `Function`               | The domain of the space, or none   | `space.codomain.scalar_space`      |
| `ReferenceValue` | The mesh topology | The scalar space of the expression |
| `PushForward`            | The mesh $D$                       | The scalar space of the expression |
| `Form`                   | The domain of the expression      | The scalar space of the expression |
| `Apply`                 | The domain of the form            | The scalar space of the form       |

## Appendix: Summary

Counts of the core, from the sections.

<!-- generated: summary, run design/appendices.py to update -->
| Quantity                        | Count |
| ------------------------------- | ----- |
| Classes                         | 61    |
| Abstract classes                | 8     |
| Concrete classes                | 53    |
| Expression node classes         | 37    |
| Free functions                  | 59    |
| Free functions with an overload | 9     |
<!-- end generated: summary -->
