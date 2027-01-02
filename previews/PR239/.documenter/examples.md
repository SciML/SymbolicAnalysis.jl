---
---

# Examples {#Examples}

Here are some examples demonstrating the use of the `analyze` function from the `SymbolicAnalysis` package.

## Basic Expression Analysis {#Basic-Expression-Analysis}

```julia
using SymbolicAnalysis, Symbolics, Symbolics.DomainSets

@variables x
ex1 = exp(x) - log(x)
result = analyze(ex1)
@show result.curvature
```


```ansi
Convex::Curvature = 0
```


This example analyzes a simple expression `exp(x) - log(x)`, determining that it's convex and can have any sign.

## Analysis on Manifolds {#Analysis-on-Manifolds}

We can perform DGCP analysis on the Symmetric Positive Definite (SPD) manifold by passing a manifold from [Manifolds.jl](https://juliamanifolds.github.io/Manifolds.jl/stable/) to the `analyze` function. We consider the Karcher mean problem which involves finding the geometric mean of SPD matrices:

```julia
using SymbolicAnalysis, Symbolics, Manifolds, LinearAlgebra

@variables X[1:5, 1:5]

M = SymmetricPositiveDefinite(5)

As = [rand(5, 5) for i in 1:5]
As = [As[i] * As[i]' for i in 1:5]  # Make them SPD

ex2 = sum(Manifolds.distance(M, As[i], X)^2 for i in 1:5)
result = analyze(ex2, M)
@show result.curvature
@show result.gcurvature
```


```ansi
GConvex::GCurvature = 0
```


This analysis shows that the Karcher mean objective function is geodesically convex on the SPD manifold.

### Domain aware analysis {#Domain-aware-analysis}

We can also assert the domain of the variable by assigning `VarDomain` metadata that takes a `Domain` from the [DomainSets.jl](https://juliaapproximation.github.io/DomainSets.jl/dev/) package.

```julia
@variables x y

x = setmetadata(
    x,
    SymbolicAnalysis.VarDomain,
    OpenInterval(0, 1)
)

y = setmetadata(
    y,
    SymbolicAnalysis.VarDomain,
    OpenInterval(0, 1)
)

ex = SymbolicAnalysis.quad_over_lin(x - y, 1 - max(x, y))
result = analyze(ex)
@show result.curvature
```


```ansi
Convex::Curvature = 0
```


This example analyzes a quadratic expression over a linear expression, showing that it's convex.

## Analysis on the Lorentz Manifold {#Analysis-on-the-Lorentz-Manifold}

We can also perform DGCP analysis on the Lorentz manifold, which is a model of hyperbolic space:

```julia
using SymbolicAnalysis, Symbolics, Manifolds, LinearAlgebra

# Create a Lorentz manifold of dimension 2 (3D ambient space)
M = Lorentz(2)

# Define symbolic variables and fixed points
@variables p[1:3]
q = [0.0, 0.0, 1.0]  # A point on the Lorentz model

# Create a composite function from Lorentz atoms
r = [1.0, 0.0, sqrt(2.0)]  # Another point on the Lorentz model
ex = 2.0 * Manifolds.distance(M, q, p) + Manifolds.distance(M, r, p)

# Analyze the expression
result = analyze(ex, M)
@show result.gcurvature
```


```ansi
GConvex::GCurvature = 0
```


This example shows that a nonnegative combination of Lorentz distance functions is geodesically convex on the Lorentz manifold.

The [Lorentz quadratic conditions](/atoms#DGCP-Atoms-(Lorentz-Model)) depend on the coefficients. A zero cross block admits the exact boundary `σ = -λ_min(Ā)`. Free symbolic coefficients and constant coefficients that violate the condition both give `GUnknownCurvature`.

```julia
@variables A[1:3, 1:3]
boundary = lorentz_homogeneous_quadratic([1 0 0; 0 1 0; 0 0 -1], p)
symbolic = lorentz_homogeneous_quadratic(A, p)
invalid = lorentz_homogeneous_diagonal([1, 1, -3], p)
curvatures = map(ex -> analyze(ex, M).gcurvature, (boundary, symbolic, invalid))
@assert curvatures == (
    SymbolicAnalysis.GConvex,
    SymbolicAnalysis.GUnknownCurvature,
    SymbolicAnalysis.GUnknownCurvature,
)
curvatures
```


```ansi
(SymbolicAnalysis.GConvex, SymbolicAnalysis.GUnknownCurvature, SymbolicAnalysis.GUnknownCurvature)
```

