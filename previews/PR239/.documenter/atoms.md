---
---

# Atoms for DCP and DGCP {#Atoms-for-DCP-and-DGCP}

This page is intended to be a reference for the atoms that are currently implemented in this package with their respective properties. As much as possible atoms are created with functions from base, standard libraries and popular packages, but we also inherit a few functions from the CVX family of packages such as `quad_form`, `quad_over_lin` etc. and also introduce some new functions in this package. Description of all such special functions implemented in this package is available in the [Special functions](/functions#Special-functions) section of the documentation.

## DCP Atoms {#DCP-Atoms}

| Atom                      | Domain                                                                             | Sign      | Curvature | Monotonicity                         |
|:------------------------- |:---------------------------------------------------------------------------------- |:--------- |:--------- |:------------------------------------ |
| dot                       | (array_domain(ℝ), array_domain(ℝ))                                                 | AnySign   | See below | See below                            |
| dotsort                   | (array_domain(ℝ, 1), array_domain(ℝ, 1))                                           | AnySign   | See below | See below                            |
| StatsBase.geomean         | array_domain(HalfLine{Real,:open}(), 1)                                            | Positive  | Concave   | Increasing                           |
| StatsBase.harmmean        | array_domain(HalfLine{Real,:open}(), 1)                                            | Positive  | Concave   | Increasing                           |
| invprod                   | See below                                                                          | See below | See below | See below                            |
| eigmax                    | See below                                                                          | AnySign   | Convex    | AnyMono                              |
| eigmin                    | See below                                                                          | AnySign   | Concave   | AnyMono                              |
| LinearAlgebra.opnorm      | array_domain(ℝ, 2)                                                                 | Positive  | Convex    | AnyMono                              |
| eigsummax                 | (array_domain(ℝ, 2), ℝ)                                                            | AnySign   | Convex    | AnyMono                              |
| eigsummin                 | (array_domain(ℝ, 2), ℝ)                                                            | AnySign   | Concave   | AnyMono                              |
| logdet                    | See below                                                                          | See below | See below | See below                            |
| LogExpFunctions.logsumexp | array_domain(ℝ)                                                                    | AnySign   | Convex    | Increasing                           |
| matrix_frac               | See below                                                                          | See below | See below | See below                            |
| maximum                   | array_domain(ℝ)                                                                    | AnySign   | Convex    | Increasing                           |
| minimum                   | array_domain(ℝ)                                                                    | AnySign   | Concave   | Increasing                           |
| norm                      | (array_domain(ℝ), Interval{:closed, :open}(1, Inf))                                | Positive  | Convex    | increasing_if_positive               |
| norm                      | (array_domain(HalfLine()), Interval{:open, :open}(0, 1))                           | Positive  | See below | See below                            |
| perspective(f, x, s)      | See below                                                                          | See below | See below | See below                            |
| quad_form                 | (array_domain(ℝ, 1), semidefinite_domain())                                        | See below | See below | See below                            |
| quad_over_lin             | (array_domain(ℝ), HalfLine{Real,:open}())                                          | Positive  | Convex    | (increasing_if_positive, Decreasing) |
| quad_over_lin             | (ℝ, HalfLine{Real,:open}())                                                        | Positive  | Convex    | (increasing_if_positive, Decreasing) |
| sum                       | array_domain(ℝ, 2)                                                                 | AnySign   | Affine    | Increasing                           |
| sum_largest               | (array_domain(ℝ, 2), ℤ)                                                            | AnySign   | Convex    | Increasing                           |
| sum_smallest              | (array_domain(ℝ, 2), ℤ)                                                            | AnySign   | Concave   | Increasing                           |
| tr                        | array_domain(ℝ, 2)                                                                 | AnySign   | Affine    | Increasing                           |
| trinv                     | See below                                                                          | See below | See below | See below                            |
| tv                        | array_domain(ℝ, 1)                                                                 | Positive  | Convex    | AnyMono                              |
| tv                        | array_domain(array_domain(ℝ, 2), 1)                                                | Positive  | Convex    | AnyMono                              |
| abs                       | ℂ                                                                                  | Positive  | Convex    | increasing_if_positive               |
| abs2                      | ℂ                                                                                  | Positive  | Convex    | increasing_if_positive               |
| conj                      | ℂ                                                                                  | AnySign   | Affine    | AnyMono                              |
| exp                       | ℝ                                                                                  | Positive  | Convex    | Increasing                           |
| exp2                      | ℝ                                                                                  | Positive  | Convex    | Increasing                           |
| exp10                     | ℝ                                                                                  | Positive  | Convex    | Increasing                           |
| expm1                     | ℝ                                                                                  | AnySign   | Convex    | Increasing                           |
| cosh                      | ℝ                                                                                  | Positive  | Convex    | increasing_if_positive               |
| hypot                     | (ℝ, ℝ)                                                                             | Positive  | Convex    | increasing_if_positive               |
| xlogx                     | ℝ                                                                                  | AnySign   | Convex    | AnyMono                              |
| huber                     | (ℝ, HalfLine())                                                                    | See below | See below | See below                            |
| imag                      | ℂ                                                                                  | AnySign   | Affine    | AnyMono                              |
| inv                       | See below                                                                          | See below | See below | See below                            |
| log                       | HalfLine{Real,:open}()                                                             | AnySign   | Concave   | Increasing                           |
| log2                      | HalfLine{Real,:open}()                                                             | AnySign   | Concave   | Increasing                           |
| log10                     | HalfLine{Real,:open}()                                                             | AnySign   | Concave   | Increasing                           |
| log (matrix)              | See below                                                                          | See below | See below | See below                            |
| inv (matrix)              | See below                                                                          | See below | See below | See below                            |
| sqrt (matrix)             | See below                                                                          | See below | See below | See below                            |
| kldivergence              | (array_domain(HalfLine{Real,:open}(), 1), array_domain(HalfLine{Real,:open}(), 1)) | Positive  | Convex    | AnyMono                              |
| lognormcdf                | ℝ                                                                                  | Negative  | Concave   | Increasing                           |
| log1p                     | Interval{:open,:open}(-1, Inf)                                                     | AnySign   | Concave   | Increasing                           |
| LogExpFunctions.log1pexp  | ℝ                                                                                  | Positive  | Convex    | Increasing                           |
| LogExpFunctions.logaddexp | (ℝ, ℝ)                                                                             | AnySign   | Convex    | Increasing                           |
| LogExpFunctions.logexpm1  | HalfLine{Real,:open}()                                                             | AnySign   | Concave   | Increasing                           |
| max                       | (ℝ, ℝ)                                                                             | AnySign   | Convex    | Increasing                           |
| min                       | (ℝ, ℝ)                                                                             | AnySign   | Concave   | Increasing                           |
| ^(x, i)                   | See below                                                                          | See below | See below | See below                            |
| real                      | ℂ                                                                                  | AnySign   | Affine    | Increasing                           |
| rel_entr                  | (HalfLine{Real,:open}(), HalfLine{Real,:open}())                                   | AnySign   | Convex    | (AnyMono, Decreasing)                |
| sqrt                      | HalfLine()                                                                         | Positive  | Concave   | Increasing                           |
| xexpx                     | HalfLine()                                                                         | Positive  | Convex    | Increasing                           |
| conv                      | (array_domain(ℝ, 1), array_domain(ℝ, 1))                                           | AnySign   | See below | See below                            |
| cumsum                    | array_domain(ℝ)                                                                    | AnySign   | Affine    | Increasing                           |
| diagm                     | array_domain(ℝ, 1)                                                                 | AnySign   | Affine    | Increasing                           |
| diag                      | array_domain(ℝ, 2)                                                                 | AnySign   | Affine    | Increasing                           |
| diff                      | array_domain(ℝ)                                                                    | AnySign   | Affine    | Increasing                           |
| kron                      | (array_domain(ℝ, 2), array_domain(ℝ, 2))                                           | AnySign   | See below | See below                            |
| tril                      | array_domain(ℝ, 2)                                                                 | AnySign   | Affine    | Increasing                           |
| triu                      | array_domain(ℝ, 2)                                                                 | AnySign   | Affine    | Increasing                           |
| vec                       | array_domain(ℝ, 2)                                                                 | AnySign   | Affine    | Increasing                           |
| reshape                   | array_domain(ℝ, 2)                                                                 | AnySign   | Affine    | Increasing                           |
| hcat                      | array_domain(array_domain(ℝ, 1), 1)                                                | AnySign   | Affine    | Increasing                           |
| vcat                      | array_domain(array_domain(ℝ, 1), 1)                                                | AnySign   | Affine    | Increasing                           |
| transpose                 | array_domain(ℝ, 1)                                                                 | AnySign   | Affine    | Increasing                           |
| adjoint                   | array_domain(ℝ, 1)                                                                 | AnySign   | Affine    | Increasing                           |
| getindex                  | array_domain(ℝ, 1)                                                                 | AnySign   | Affine    | AnyMono                              |


### Norm {#Norm}

`norm(x, p)` is a norm, hence convex, only for `p ≥ 1`. For `0 < p < 1`, `(Σ|xᵢ|ᵖ)^(1/p)` is concave on the nonnegative orthant and indefinite elsewhere, so the concave certificate requires an argument whose propagated sign is `Positive` (e.g. `norm(sqrt.(u), 0.5)`). A symbolic `p` or `p ≤ 0` gets no curvature.

| Atom       | Condition                                 | Sign     | Curvature        | Monotonicity           |
|:---------- |:----------------------------------------- |:-------- |:---------------- |:---------------------- |
| norm(x)    | (`p = 2`)                                 | Positive | Convex           | increasing_if_positive |
| norm(x, p) | constant `p ≥ 1`                          | Positive | Convex           | increasing_if_positive |
| norm(x, p) | constant `0 < p < 1`, `x` sign `Positive` | Positive | Concave          | Increasing             |
| norm(x, p) | constant `0 < p < 1`, other sign of `x`   | Positive | UnknownCurvature | Increasing             |
| norm(x, p) | symbolic `p`, or constant `p ≤ 0`         | Positive | UnknownCurvature | AnyMono                |


### Perspective {#Perspective}

`perspective(f, x, s) = s*f(x/s)` for `s > 0` inherits the sign and curvature of `f` when that positivity is established (a positive constant, or a variable with a positive `VarDomain` / propagated sign) and `f` has a DCP rule. Monotonicity in `x` matches `f`'s; the `s` slot is `AnyMono` and accepts only affine `s` for a joint certificate. If `f` has no rule or `s > 0` cannot be proved, the certificate is `UnknownCurvature` / `AnySign`.

| Atom                 | Condition                                   | Sign      | Curvature        | Monotonicity                 |
|:-------------------- |:------------------------------------------- |:--------- |:---------------- |:---------------------------- |
| perspective(f, x, s) | `s` known positive and affine, `f` has rule | Same as f | Same as f        | (AnyMono, f's mono, AnyMono) |
| perspective(f, x, s) | otherwise                                   | AnySign   | UnknownCurvature | AnyMono                      |


### Inverse {#Inverse}

`inv(x) = 1/x` is convex-decreasing and positive only on `(0, ∞)`. The atom exists for every nonzero `x` and is concave on the negative reals, so the certificate requires a known-positive argument (same house rule as `/` and `xexpx`). Matrix `inv` is covered under [Matrix atoms](/atoms#matrix-atoms-pd).

| Atom   | Condition          | Sign     | Curvature        | Monotonicity |
|:------ |:------------------ |:-------- |:---------------- |:------------ |
| inv(x) | `x` known positive | Positive | Convex           | Decreasing   |
| inv(x) | otherwise (scalar) | AnySign  | UnknownCurvature | AnyMono      |


`invprod(x) = 1/∏xᵢ` is convex-decreasing on the positive orthant only; a mixed-sign product lands in the concave branch of `1/t`, so the argument must be known positive.

| Atom       | Condition          | Sign     | Curvature        | Monotonicity |
|:---------- |:------------------ |:-------- |:---------------- |:------------ |
| invprod(x) | `x` known positive | Positive | Convex           | Decreasing   |
| invprod(x) | otherwise          | AnySign  | UnknownCurvature | AnyMono      |


### Matrix atoms {#matrix-atoms-pd}

`logdet`, `trinv`, `matrix_frac` and the matrix `inv`, `log` and `sqrt` are convex or concave on the positive definite cone only, but each also exists off it: `logdet` wherever `det(X) > 0`, `inv` for every nonsingular matrix, and `log` and `sqrt` for any real matrix without eigenvalues on `(-∞, 0]`. Along `[s 1-s; s-1 s]`, whose determinant stays positive, `logdet` and `tr(log(X))` are `0` at `s = 0` and `s = 1` but `log(1/2)` at the midpoint, and `tr(inv(-t*I))` is concave in `t > 0`. So each certifies only an argument proven positive definite:
- a constant symmetric matrix that passes `isposdef`;
    
- a symbolic matrix with `VarDomain` metadata `semidefinite_domain()` or `definite_domain()` (both are the `isposdef` test);
    
- a positive constant multiple, a sum, or a transpose of proven ones.
    

```julia
@variables X[1:3, 1:3]
X = setmetadata(X, SymbolicAnalysis.VarDomain, SymbolicAnalysis.definite_domain())
analyze(logdet(X) - tr(X)).curvature  # Concave
```


These domain constructors, along with `symmetric_domain()` (used by the `eigmax`/`eigmin` rules below), are the supported way to declare a symbolic matrix's domain:
<details class='jldocstring custom-block' open>
<summary><a id='SymbolicAnalysis.definite_domain' href='#SymbolicAnalysis.definite_domain'><span class="jlbinding">SymbolicAnalysis.definite_domain</span></a> <Badge type="info" class="jlObjectType jlFunction" text="Function" /></summary>



```julia
definite_domain()
```


`VarDomain` value for a symbolic matrix declared positive definite (`isposdef`); the same test as [`semidefinite_domain`](/atoms#SymbolicAnalysis.semidefinite_domain). Attach it with `SymbolicUtils.setmetadata(X, SymbolicAnalysis.VarDomain, definite_domain())` to unlock the matrix atoms restricted to the positive definite cone (`logdet`, `trinv`, `matrix_frac`, the matrix `inv`/`log`/`sqrt`); see [`known_posdef`](/functions#SymbolicAnalysis.known_posdef-Tuple{Any}).

**Examples**

```julia
julia> using SymbolicAnalysis, Symbolics, SymbolicUtils, LinearAlgebra

julia> @variables X[1:3, 1:3];

julia> Xd = setmetadata(X, SymbolicAnalysis.VarDomain, SymbolicAnalysis.definite_domain());

julia> analyze(logdet(Xd) - tr(Xd)).curvature
Concave::Curvature = 1
```



<Badge type="info" class="source-link" text="source"><a href="https://github.com/SciML/SymbolicAnalysis.jl" target="_blank" rel="noreferrer">source</a></Badge>

</details>

<details class='jldocstring custom-block' open>
<summary><a id='SymbolicAnalysis.semidefinite_domain' href='#SymbolicAnalysis.semidefinite_domain'><span class="jlbinding">SymbolicAnalysis.semidefinite_domain</span></a> <Badge type="info" class="jlObjectType jlFunction" text="Function" /></summary>



```julia
semidefinite_domain()
```


`VarDomain` value for a symbolic matrix declared positive definite (`isposdef`); the same test as [`definite_domain`](/atoms#SymbolicAnalysis.definite_domain). Attach it with `SymbolicUtils.setmetadata(X, SymbolicAnalysis.VarDomain, semidefinite_domain())` to unlock the matrix atoms restricted to the positive definite cone (`logdet`, `trinv`, `matrix_frac`, the matrix `inv`/`log`/`sqrt`); see [`known_posdef`](/functions#SymbolicAnalysis.known_posdef-Tuple{Any}).

**Examples**

```julia
julia> using SymbolicAnalysis, Symbolics, SymbolicUtils, LinearAlgebra

julia> @variables X[1:3, 1:3];

julia> Xd = setmetadata(X, SymbolicAnalysis.VarDomain, SymbolicAnalysis.semidefinite_domain());

julia> analyze(logdet(Xd) - tr(Xd)).curvature
Concave::Curvature = 1
```



<Badge type="info" class="source-link" text="source"><a href="https://github.com/SciML/SymbolicAnalysis.jl" target="_blank" rel="noreferrer">source</a></Badge>

</details>

<details class='jldocstring custom-block' open>
<summary><a id='SymbolicAnalysis.symmetric_domain' href='#SymbolicAnalysis.symmetric_domain'><span class="jlbinding">SymbolicAnalysis.symmetric_domain</span></a> <Badge type="info" class="jlObjectType jlFunction" text="Function" /></summary>



```julia
symmetric_domain()
```


`VarDomain` value for a symbolic matrix declared symmetric (`issymmetric`). Attach it with `SymbolicUtils.setmetadata(X, SymbolicAnalysis.VarDomain, symmetric_domain())` to unlock the `eigmax`/`eigmin` rules, which otherwise need a provably symmetric argument; see [`known_symmetric`](/functions#SymbolicAnalysis.known_symmetric-Tuple{Any}).

**Examples**

```julia
julia> using SymbolicAnalysis, Symbolics, SymbolicUtils, LinearAlgebra

julia> @variables X[1:3, 1:3];

julia> Xs = setmetadata(X, SymbolicAnalysis.VarDomain, SymbolicAnalysis.symmetric_domain());

julia> analyze(eigmax(Xs)).curvature
Convex::Curvature = 0
```



<Badge type="info" class="source-link" text="source"><a href="https://github.com/SciML/SymbolicAnalysis.jl" target="_blank" rel="noreferrer">source</a></Badge>

</details>


| Atom              | Condition                    | Sign     | Curvature        | Monotonicity |
|:----------------- |:---------------------------- |:-------- |:---------------- |:------------ |
| logdet(X)         | `X` proven positive definite | AnySign  | Concave          | AnyMono      |
| trinv(X)          | `X` proven positive definite | Positive | Convex           | AnyMono      |
| matrix_frac(x, P) | `P` proven positive definite | AnySign  | Convex           | AnyMono      |
| inv(X)            | `X` proven positive definite | AnySign  | Convex           | Decreasing   |
| log(X)            | `X` proven positive definite | AnySign  | Concave          | Increasing   |
| sqrt(X)           | `X` proven positive definite | AnySign  | Concave          | Increasing   |
| any of the above  | otherwise                    | AnySign  | UnknownCurvature | AnyMono      |


Constant matrices are checked exactly, by an LDLᵀ elimination in `Rational{BigInt}`: `[5.0 11; 11 24.2]` passes a floating-point `isposdef` but has determinant `-2⁻⁴⁸`, so it is not proven.

The curvature and monotonicity of `inv`, `log` and `sqrt` are in the Loewner order, which is not entrywise: `minimum(2sqrt(P))` and `maximum(-log(P))` are not concave/convex. Loewner curvature passes through sums, transposes and scalar multiples, and is read only by `tr` and a full `sum`, plus `maximum` of a bare `inv(X)` (the largest entry of a positive definite matrix is on its diagonal). Every other consumer of it is `UnknownCurvature`. `sqrt(X)` is positive semidefinite but can have negative entries, so it carries no sign. Broadcast forms (`log.(X)`, `sqrt.(X)`, `inv.(X)`) take the scalar rules.

`eigmax` (`Convex`) and `eigmin` (`Concave`) need a provably symmetric argument: an exactly symmetric constant, a proven positive definite matrix, a leaf declared `symmetric_domain()`, an assembled matrix with mirrored entries, `A + A'`, `A'A`, `A*A'`, or a scalar multiple, sum or transpose of those. Between `[0 4; 1 0]` and its transpose `eigmax` is `2` at both ends and `2.5` at the midpoint.

### Bilinear atoms {#Bilinear-atoms}

`dot`, `conv`, `kron`, `dotsort`, `quad_form` and `huber`'s threshold slot are bilinear: each is a convex (or affine) atom only when the argument it is linear in is a constant. With every argument symbolic the expression is indefinite, so the curvature depends on the arguments and there is no single table entry.

| Atom            | Condition                                        | Sign     | Curvature        | Monotonicity                                |
|:--------------- |:------------------------------------------------ |:-------- |:---------------- |:------------------------------------------- |
| dot(x, y)       | `x` or `y` constant                              | AnySign  | Affine           | AnyMono                                     |
| dot(x, y)       | otherwise                                        | AnySign  | UnknownCurvature | AnyMono                                     |
| conv(x, y)      | `x` or `y` constant                              | AnySign  | Affine           | AnyMono                                     |
| conv(x, y)      | otherwise                                        | AnySign  | UnknownCurvature | AnyMono                                     |
| kron(X, Y)      | `X` or `Y` constant                              | AnySign  | Affine           | AnyMono                                     |
| kron(X, Y)      | otherwise                                        | AnySign  | UnknownCurvature | AnyMono                                     |
| dotsort(x, y)   | `x` or `y` constant                              | AnySign  | Convex           | (AnyMono, increasing_if_positive ∘ minimum) |
| dotsort(x, y)   | otherwise                                        | AnySign  | UnknownCurvature | AnyMono                                     |
| quad_form(x, P) | `P` an exactly PD constant, entrywise ≥ 0        | Positive | Convex           | (increasing_if_positive, Increasing)        |
| quad_form(x, P) | `P` an exactly PD constant with a negative entry | Positive | Convex           | (AnyMono, Increasing)                       |
| quad_form(x, P) | otherwise                                        | AnySign  | UnknownCurvature | AnyMono                                     |
| huber(x, M)     | `M` constant                                     | Positive | Convex           | increasing_if_positive                      |
| huber(x, M)     | otherwise                                        | AnySign  | UnknownCurvature | AnyMono                                     |


`quad_form` is _linear_ in `P`, so a non-constant `P` makes `x'Px` indefinite; a constant but indefinite `P` does too (`quad_form(x, [1 0; 0 -1])` is `x[1]^2 - x[2]^2`). `P` must be exactly positive definite (see [Matrix atoms](/atoms#matrix-atoms-pd)), so a singular positive semidefinite `P` gets no certificate. The `x` slot is `increasing_if_positive` only for an entrywise nonnegative `P`: with `P = [1 -0.9; -0.9 1]`, `x'Px` decreases in `x[1]` near `x = [0.5, 1]`.

The constant side of `dot`, `conv` and `kron` holds the coefficients of the linear map, which may have either sign, so the affine case is `AnyMono`.

### Special Cases for ^(x, i) {#Special-Cases-for-x,-i}

| Condition on i    | Domain                      | Sign     | Curvature | Monotonicity           |
|:----------------- |:--------------------------- |:-------- |:--------- |:---------------------- |
| i = 1             | ℝ                           | AnySign  | Affine    | Increasing             |
| i is even integer | ℝ                           | Positive | Convex    | increasing_if_positive |
| i is odd integer  | HalfLine()                  | Positive | Convex    | Increasing             |
| i ≥ 1             | HalfLine()                  | Positive | Convex    | Increasing             |
| 0 &lt; i &lt; 1   | HalfLine()                  | Positive | Concave   | Increasing             |
| i &lt; 0          | HalfLine{Float64,:closed}() | Positive | Convex    | Increasing             |


## DGCP Atoms (Symmetric Positive Definite) {#DGCP-Atoms-Symmetric-Positive-Definite}

| Atom                          | Sign     | Geodesic Curvature | Monotonicity |
|:----------------------------- |:-------- |:------------------ |:------------ |
| LinearAlgebra.logdet          | AnySign  | GLinear            | GIncreasing  |
| conjugation                   | Positive | GConvex            | GIncreasing  |
| LinearAlgebra.tr              | Positive | GConvex            | GIncreasing  |
| sum                           | Positive | GConvex            | GIncreasing  |
| adjoint                       | Positive | GLinear            | GIncreasing  |
| scalar_mat                    | Positive | GConvex            | GIncreasing  |
| LinearAlgebra.diag            | Positive | GConvex            | GIncreasing  |
| sdivergence                   | Positive | GConvex            | GIncreasing  |
| Manifolds.distance            | Positive | GConvex            | GAnyMono     |
| SymbolicAnalysis.quad_form    | Positive | GConvex            | GIncreasing  |
| LinearAlgebra.eigmax          | Positive | GConvex            | GIncreasing  |
| log_quad_form                 | AnySign  | GConvex            | GIncreasing  |
| inv                           | Positive | GConvex            | GDecreasing  |
| eigsummax                     | Positive | GConvex            | GIncreasing  |
| schatten_norm (integer p ≥ 0) | Positive | GConvex            | GIncreasing  |
| sum_log_eigmax                | AnySign  | GConvex            | GIncreasing  |
| affine_map                    | Positive | GConvex            | GIncreasing  |
| hadamard_product              | Positive | GConvex            | GIncreasing  |


`schatten_norm(X, 0)` counts nonzero eigenvalues and is the constant `n` on `SPD(n)`. The default order is `2`. For `schatten_norm(log(X), p)`, the geodesic convexity certificate requires a literal integer `p ≥ 1` because eigenvalues of `log(X)` can vanish.

For `sum_log_eigmax(f, X, k)`, the geodesic convexity certificate requires `identity` or a callback with a registered convex, nondecreasing rule on the real line.

These signs and curvatures hold at a point of the manifold, so they apply only when the atom's matrix argument provably is one: the variable `X` itself, or `X` passed through `inv`, `adjoint`, `transpose`, a positive scalar multiple, or `conjugation` by a constant nonsingular matrix. The sign rule also accepts sums of such points and constant positive semidefinite matrices (`X + γI`). Any other argument, such as `X .- 5`, `-X` or `X - 5I`, falls back to the Euclidean rule, so `tr(X .- 5)` has no sign. For `tr`, `sum` and `diag`, geodesic convexity also survives adding any constant to the point. For `eigmax` and `eigsummax` the constant must be symmetric (a symmetric matrix, or a scalar via `.-` / `.+`), so `eigmax(X .- 5)` is `GConvex` but `eigmax(X + [0 3; 0 0])` is not. These mathematical preservation properties are subject to the analyzer's recognition of the symbolic operation. In particular, `sum(X)` and `sum(X .- 5)` can return `AnySign` and `GUnknownCurvature` rather than receiving the certificates in the table.

## DGCP Atoms (Lorentz Model) {#DGCP-Atoms-Lorentz-Model}

| Atom                          | Condition                               | Sign     | Geodesic Curvature | Monotonicity |
|:----------------------------- |:--------------------------------------- |:-------- |:------------------ |:------------ |
| lorentz_distance              |                                         | Positive | GConvex            | GAnyMono     |
| lorentz_log_barrier           |                                         | AnySign  | GUnknownCurvature  | GAnyMono     |
| lorentz_homogeneous_quadratic | `A` constant, quadratic condition below | AnySign  | GConvex            | GAnyMono     |
| lorentz_homogeneous_quadratic | otherwise                               | AnySign  | GUnknownCurvature  | GAnyMono     |
| lorentz_homogeneous_diagonal  | `a` constant, diagonal condition below  | AnySign  | GConvex            | GAnyMono     |
| lorentz_homogeneous_diagonal  | otherwise                               | AnySign  | GUnknownCurvature  | GAnyMono     |
| lorentz_least_squares         | `X`, `y` constant, conditions below     | Positive | GConvex            | AnyMono      |
| lorentz_least_squares         | otherwise                               | Positive | GUnknownCurvature  | AnyMono      |
| lorentz_transform             | -                                       | -        | -                  | -            |


Note: `lorentz_transform` does not have specific geodesic curvature properties by itself, but it preserves geodesic convexity when applied to geodesically convex functions.

The three quadratic atoms above — and the internal `SymbolicAnalysis.lorentz_nonhomogeneous_quadratic(A, b, c, p)` — certify `GConvex` only when their constant data satisfy the atom's conditions. The coefficient arrays must contain integers, rationals, or finite floats, which are checked in exact arithmetic. The additive offset `c` may be any finite real constant. A free symbolic data argument, or constant data whose condition fails or cannot be established, gives `GUnknownCurvature`. Writing `S = (A + Aᵀ)/2` with `d + 1` rows, `Ā = S[1:d, 1:d]`, `a = S[1:d, d + 1]` and `σ = S[d + 1, d + 1]`, the conditions are:
- `lorentz_homogeneous_quadratic(A, p)`: `A` is a square matrix of size at least 2 and either `a = 0` with `Ā + σI ⪰ 0`, or `Ā + (σ - 2‖a‖)I ≻ 0` (the check uses rigorous lower bounds and falls back to exact elimination, with an exact rational upper bound on `‖a‖`).
    
- `lorentz_homogeneous_diagonal(a, p)`: `a` has length at least 2 and `min(a[1:end-1]) + a[end] ≥ 0`.
    
- `lorentz_nonhomogeneous_quadratic(A, b, c, p)`: `A` meets the quadratic condition, `c` is a finite real constant, and `b` lies in the Lorentz cone: `b[end] ≥ 0` and `‖b[1:end-1]‖² ≤ b[end]²`.
    
- `lorentz_least_squares(X, y, p)`: `size(X, 1) == length(y)`, `A = XᵀX` meets the quadratic condition, and `b = -2Xᵀy` lies in the Lorentz cone.
    

`lorentz_least_squares` is a sum of squares, so its `Positive` sign does not depend on the curvature certificate: it stays `Positive` even when the data check fails and the curvature is `GUnknownCurvature`.

## Manifold variable and fixed parameters {#Manifold-variable-and-fixed-parameters}

Geodesic curvature is reported with respect to the manifold variable: the symbolic arguments that are points of `M`, an `n×n` matrix on `SymmetricPositiveDefinite(n)` or a vector on `Lorentz`. Every other free symbol is a parameter held fixed. For example, with `@variables y[1:2] X[1:2, 1:2]`, `log_quad_form(y, X)` is `GConvex` on `SymmetricPositiveDefinite(2)` because $X \mapsto \log(y^\top X y)$ is geodesically convex for each fixed `y`. A parameter's known size must match its role (`y` needs length 2 here). Known argument ranks and dimensions are checked for `quad_form`, `log_quad_form`, `lorentz_homogeneous_quadratic`, `lorentz_homogeneous_diagonal`, `lorentz_nonhomogeneous_quadratic`, and `lorentz_least_squares`. For other atoms, including `sdivergence` and `conjugation`, callers must ensure compatible argument sizes; a certificate does not establish that the expression can be evaluated. An argument built from the point, such as `[sin(X[1, 1]), 0]`, is not a parameter.

Being held fixed is not always enough: the Lorentz quadratic atoms above certify `GConvex` only for constant data meeting their conditions, so `lorentz_homogeneous_quadratic(A, p)` with a symbolic `A` is `GUnknownCurvature` even though `A` is a valid fixed parameter.

This is not joint convexity in the point and the parameters. A certificate also does not transfer to the expression obtained by substituting something for a parameter; analyze that expression again.
