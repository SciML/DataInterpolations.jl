# Using DataInterpolations.jl with Symbolics.jl and ModelingToolkit.jl

All interpolation methods can be integrated with [Symbolics.jl](https://symbolics.juliasymbolics.org/stable/) and [ModelingToolkit.jl](https://docs.sciml.ai/ModelingToolkit/stable/) seamlessly.

## Using with Symbolics.jl

### Expressions

```@example symbolics
using DataInterpolations, Symbolics
using Test

u = [0.0, 1.5, 0.0]
t = [0.0, 0.5, 1.0]
A = LinearInterpolation(u, t)

@variables τ

# Simple Expression
ex = cos(τ) * A(τ)

# Build a function from the symbolic expression and evaluate it
f_ex = build_function(ex, τ, expression = Val{false})
@test f_ex(0.5) ≈ cos(0.5) * A(0.5) # true
```

Array-valued interpolations with a fixed, nonempty one-based sample shape and
real-valued samples return a symbolic array whose entries can be indexed. For example,
`A(τ)[i]` is the `i`-th output component of a vector-valued interpolation.
Interpolations whose output shape can vary with time (ragged samples), have empty
outputs, use offset sample axes, or have complex-valued samples are evaluated as one
whole value in symbolic expressions. Their generated functions preserve the runtime
shape and errors, but their symbolic calls are scalars and cannot be indexed
symbolically. Shape-preserving symbolic indexing applies to positive-rank outputs;
zero-dimensional array outputs use a scalar-shaped symbolic term and retain their
zero-dimensional array value at runtime.

For a whole-value array interpolation, `build_function` returns one callable for the
complete output array by default. For example, with matrix samples:

```@example symbolics
u_matrix = [0.0 1.0; 0.5 1.5]
A_matrix = LinearInterpolation(u_matrix, [0.0, 2.0])
f = build_function(A_matrix(τ), τ, expression = Val{false})
@test f(1.0) ≈ A_matrix(1.0) # true
@test f(1.0)[2] ≈ A_matrix(1.0)[2] # true
```

For the fixed-shape symbolic arrays described above, pass
`iip_config = (false, true)` to generate only the in-place variant; the
generated function then writes into a caller-supplied output buffer.

```@example symbolics
out = similar(A_matrix(1.0))
f_iip = build_function(
    A_matrix(τ), τ, expression = Val(false), iip_config = (false, true)
)
f_iip(out, 1.0)
@test out ≈ A_matrix(1.0) # true
```

### Symbolic Derivatives

```@example symbolics
D = Differential(τ)

ex1 = A(τ)

# Derivative of interpolation
ex2 = expand_derivatives(D(ex1))

# Build a function from the derivative expression and evaluate it
f_deriv = build_function(ex2, τ, expression = Val{false})
@test f_deriv(0.5) ≈ DataInterpolations.derivative(A, 0.5) # true

# Higher Order Derivatives
ex3 = expand_derivatives(D(D(A(τ))))

f_deriv2 = build_function(ex3, τ, expression = Val{false})
@test f_deriv2(0.5) ≈ DataInterpolations.derivative(A, 0.5, 2) # true
```

The same derivative workflow applies to the fixed-shape array-valued interpolations
described above: differentiating the whole array or one of its components preserves the
symbolic output shape.

### Symbolic construction

The examples above evaluate a concretely-built interpolation at a symbolic *time* argument. `u` itself can also be symbolic, e.g. from `@variables u[1:n]`:

```@example symbolics
@variables u[1:5]
t2 = 0.0:1.0:4.0
B = LinearInterpolation(u, t2)
B(2.5) # a Num expression in u[1], ..., u[5]
```

Every interpolation method supports this except `SmoothArcLengthInterpolation`, whose constructor does computational geometry (circle/line segment fitting, intersection detection) that depends on the concrete shape of the data and can't be resolved symbolically.

## Using with ModelingToolkit.jl

We recommend using the
[ModelingToolkitStandardLibrary Interpolation Blocks](https://docs.sciml.ai/ModelingToolkitStandardLibrary/stable/tutorials/input_component/)
in order to use DataInterpolations.jl in MTK models.
