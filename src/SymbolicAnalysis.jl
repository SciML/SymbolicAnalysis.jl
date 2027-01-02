module SymbolicAnalysis

using DSP: conv
using Distributions: Normal, logcdf
import DomainSets
using DomainSets: HalfLine, RealLine, ℂ, ℤ
using IntervalSets: Domain, Interval
import LinearAlgebra
using LinearAlgebra: Diagonal, I, Symmetric, diag, diagm, dot, eigmax, eigmin, eigvals,
    ishermitian, isposdef, issymmetric, logdet, norm, opnorm, tr, tril, triu
import LogExpFunctions
using LogExpFunctions: xexpx, xlogx
import Manifolds
using Manifolds: Lorentz, SymmetricPositiveDefinite
using ManifoldsBase: AbstractManifold
using PrecompileTools: @compile_workload, @setup_workload
using SciMLPublic: @public
import StatsBase
using StatsBase: kldivergence
import Symbolics
using Symbolics: @variables, Num
import SymbolicUtils
using SymbolicUtils: @rule, BasicSymbolic, getmetadata, hasmetadata, iscall, issym,
    setmetadata, unwrap
using SymbolicUtils.Rewriters: Postwalk
using TermInterface: arguments, maketerm, metadata, operation

# Symbolics v7 / SymbolicUtils v4 removed the `Symbolic` abstract type: every
# symbolic — scalar or array — is now a `BasicSymbolic{SymReal}`.
const Symbolic = BasicSymbolic

# The scalar-symbolic type Symbolics uses when dispatching `in(::symbolic, ::Domain)`.
# Matching it exactly lets the `in(::_, ::CustomDomain)` disambiguators below stay
# strictly more specific than Symbolics' `IntervalSets.Domain` method (which is
# keyed on `BasicSymbolic{SymReal}`).
const InDomainSymbolic = BasicSymbolic{SymbolicUtils.SymReal}

"""
    VarDomain

Metadata key used to attach a `DomainSets.Domain`
to a symbolic variable. DCP rule selection uses this metadata when a rule has
domain restrictions.

# Fields

`VarDomain` is a marker type and has no fields. Use the type itself as the
metadata key with `SymbolicUtils.setmetadata`.

# Examples

```jldoctest
julia> using SymbolicAnalysis, Symbolics, SymbolicUtils, DomainSets

julia> @variables x;

julia> x = setmetadata(x, SymbolicAnalysis.VarDomain, HalfLine{Number, :open}());

julia> hasmetadata(x, SymbolicAnalysis.VarDomain)
true
```
"""
struct VarDomain end

include("rules.jl")
include("atoms.jl")
include("gdcp/gdcp_rules.jl")
include("gdcp/spd.jl")
include("gdcp/lorentz.jl")
include("canon.jl")
include("fold.jl")

"""
    AnalysisResult

Result returned by [`analyze`](@ref). It contains the Euclidean sign and
curvature inferred from a symbolic expression and, when a supported manifold
is supplied, its geodesic curvature.

# Fields

- `curvature::Curvature`: Euclidean curvature of the expression.
- `sign::Sign`: inferred sign of the expression.
- `gcurvature::Union{GCurvature, Nothing}`: geodesic curvature when manifold
  analysis was requested, otherwise `nothing`.

The result is immutable. Read its fields directly rather than relying on the
internal metadata propagation functions.

# Examples

```jldoctest
julia> using SymbolicAnalysis, Symbolics

julia> @variables x;

julia> result = analyze(exp(x));

julia> (result.curvature, result.sign, result.gcurvature)
(SymbolicAnalysis.Convex, SymbolicAnalysis.Positive, nothing)
```
"""
struct AnalysisResult
    curvature::SymbolicAnalysis.Curvature
    sign::SymbolicAnalysis.Sign
    gcurvature::Union{SymbolicAnalysis.GCurvature, Nothing}
end

@public VarDomain, AnalysisResult
@public Sign, Curvature, Monotonicity, GCurvature, GMonotonicity
@public add_dcprule, add_gdcprule
@public definite_domain, semidefinite_domain, symmetric_domain

"""
    analyze(ex, M = nothing) -> AnalysisResult

Analyze the symbolic expression `ex` and return its Euclidean curvature and sign.
When `M` is supplied, also determine the geodesic curvature on that manifold.

# Arguments

- `ex`: Symbolics expression to analyze.
- `M::Union{AbstractManifold, Nothing} = nothing`: optional manifold for geodesic
  curvature analysis. `SymmetricPositiveDefinite` and `Lorentz` manifolds are
  supported.

# Returns

An `AnalysisResult` with the fields:

- `curvature::SymbolicAnalysis.Curvature`: Euclidean curvature of `ex`.
- `sign::SymbolicAnalysis.Sign`: inferred sign of `ex`.
- `gcurvature::Union{SymbolicAnalysis.GCurvature, Nothing}`: geodesic curvature
  when `M` is supplied, or `nothing` otherwise.

# Geodesic curvature and free parameters

`gcurvature` is the curvature along geodesics of `M` in the manifold variable: a
symbolic argument that is a point of `M` (an `n×n` matrix for
`SymmetricPositiveDefinite(n)`, a vector for `Lorentz`). Any other free symbol,
such as the vector `y` in `log_quad_form(y, X)`, is a parameter held fixed, and it
must have a size compatible with its role. Known argument ranks and dimensions
are checked for `quad_form`, `log_quad_form`, `lorentz_homogeneous_quadratic`,
`lorentz_homogeneous_diagonal`, `lorentz_nonhomogeneous_quadratic`, and
`lorentz_least_squares`. For other atoms, callers must ensure compatible argument
sizes; a certificate does not establish that the expression can be evaluated.
The result is not a statement of joint convexity in the point and the parameters,
and it does not carry over when an expression is substituted for a parameter:
analyze the substituted expression again.

The Lorentz quadratic atoms (`lorentz_homogeneous_quadratic`,
`lorentz_homogeneous_diagonal`, `lorentz_nonhomogeneous_quadratic` and
`lorentz_least_squares`) require constant data satisfying their
geodesic-convexity conditions (see the Lorentz section of the atom
documentation). The coefficient arrays must contain integers, rationals,
or finite floats. The additive offset of `lorentz_nonhomogeneous_quadratic`
may be any finite real constant. Symbolic or unproved data gives
`GUnknownCurvature`.

# Throws

- `AssertionError`: if `M` is not a supported manifold.

# Examples

```jldoctest
julia> using SymbolicAnalysis, Symbolics

julia> @variables x;

julia> result = analyze(exp(x));

julia> result.curvature == SymbolicAnalysis.Convex
true

julia> result.gcurvature === nothing
true
```
"""
function analyze(ex, M::Union{AbstractManifold, Nothing} = nothing)
    ex = unwrap(ex)
    ex = canonize(ex)
    if !isnothing(M)
        @assert M isa SymmetricPositiveDefinite || M isa Lorentz "Only SymmetricPositiveDefinite and Lorentz manifolds are currently supported"
    end
    # One read-only memoized fold replaces the Postwalk rebuild passes. The
    # public `propagate_*` functions still annotate trees for callers that
    # read metadata; `analyze` only needs the root properties.
    props = analyze_fold(ex, M)
    # `props.sign` is ordinarily a `Sign`. Atoms that store callable
    # placeholders in the rule table (e.g. `perspective`) leave a `Function`
    # here; the `::Sign` assertion then fails exactly as `getsign` did on the
    # metadata-annotated tree under typed-rule-tables.
    return AnalysisResult(props.curvature, props.sign::Sign, props.gcurvature)
end

export analyze

@setup_workload begin
    @compile_workload begin
        @variables y
        y_with_domain = setmetadata(y, VarDomain, HalfLine{Number, :open}())
        analyze(exp(y_with_domain) - log(y_with_domain))

        @variables z[1:3]
        analyze(exp.(z))

        @variables X[1:5, 1:5]
        spd = SymmetricPositiveDefinite(5)
        A = Matrix{Float64}(I, 5, 5)
        spd_objective = Manifolds.distance(spd, A, X)^2 +
            Manifolds.distance(spd, 2A, X)^2
        analyze(spd_objective, spd)
        lorentz = Lorentz(2)
        analyze(Manifolds.distance(lorentz, [0.0, 0.0, 1.0], z), lorentz)
    end
end

end
