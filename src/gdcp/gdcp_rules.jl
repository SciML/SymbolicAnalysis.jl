using Manifolds
using Symbolics: @register_symbolic
using LinearAlgebra

# @enum GSign GPositive GNegative GAnySign
"""
    GCurvature

Geodesic-curvature classification propagated by the gDCP analyzer.

# Values

- `GConvex`: geodesically convex.
- `GConcave`: geodesically concave.
- `GLinear`: geodesically affine.
- `GUnknownCurvature`: no supported geodesic-curvature rule applies.

These values are accepted by [`add_gdcprule`](@ref) and are returned in
`AnalysisResult.gcurvature` when manifold analysis is requested.
"""
@enum GCurvature GConvex GConcave GLinear GUnknownCurvature

"""
    GMonotonicity

Monotonicity classification for an argument of a geodesic DCP atom.

# Values

- `GIncreasing`: the atom is nondecreasing along the manifold argument.
- `GDecreasing`: the atom is nonincreasing along the manifold argument.
- `GAnyMono`: the atom's monotonicity is unrestricted for the rule.

These values are accepted by [`add_gdcprule`](@ref).
"""
@enum GMonotonicity GIncreasing GDecreasing GAnyMono

"""
    GDCPRule

Immutable descriptor for a registered geodesic DCP atom rule. Fields are
concretely typed so geodesic rule-table lookups do not box through `Any`.
"""
struct GDCPRule
    manifold::Any
    sign::Sign
    gcurvature::GCurvature
    gmonotonicity::Any
end

const gdcprules_dict = IdDict{Any, GDCPRule}()

"""
    add_gdcprule(f, manifold, sign, curvature, monotonicity)

Register a geodesic disciplined-convex-programming (gDCP) rule for the
symbolic atom `f` on a manifold type. This is the extension point for packages
that add atoms with known geodesic curvature.

Register the symbolic operation with `Symbolics.@register_symbolic` before
registering its rule. The function object passed here must be the operation
stored in the symbolic term.

# Arguments

- `f`: function used as the operation of the symbolic atom.
- `manifold`: manifold type on which the rule applies, such as
  `Manifolds.SymmetricPositiveDefinite` or `Manifolds.Lorentz`.
- `sign::Sign`: sign guaranteed by the atom.
- `curvature::GCurvature`: geodesic curvature of the atom.
- `monotonicity::GMonotonicity`: geodesic monotonicity of the atom. A tuple may
  be supplied for a multi-argument atom.

# Returns

The registered geodesic-rule descriptor.

# Examples

```jldoctest
julia> using SymbolicAnalysis, Symbolics, Manifolds

julia> test_gdcp_atom(p) = p[1];

julia> @register_symbolic test_gdcp_atom(p::Vector{Num})

julia> SymbolicAnalysis.add_gdcprule(
           test_gdcp_atom, Manifolds.Lorentz, SymbolicAnalysis.Positive,
           SymbolicAnalysis.GConvex, SymbolicAnalysis.GIncreasing
       );

julia> @variables p[1:3];

julia> result = analyze(test_gdcp_atom(p), Manifolds.Lorentz(2));

julia> result.gcurvature == SymbolicAnalysis.GConvex
true
```

This registration hook is public for packages extending SymbolicAnalysis. The
rule dictionary and `gdcprule` lookup function are implementation details and
should not be accessed directly.
"""
function add_gdcprule(f, manifold, sign, curvature, monotonicity)
    if !(monotonicity isa Tuple)
        monotonicity = (monotonicity,)
    end
    return gdcprules_dict[f] = makegrule(manifold, sign, curvature, monotonicity)
end
function makegrule(manifold, sign, curvature, monotonicity)
    return GDCPRule(manifold, sign, curvature, monotonicity)
end

"""
    constant_factors_ok(f, args)

Whether the constant factors of the gDCP atom call `f(args...)` meet the
preconditions under which the atom's registered rule holds. Atoms without such
preconditions accept any arguments; `hadamard_product`, `affine_map` and
`sdivergence` add methods.
"""
constant_factors_ok(f, args) = true

# Per-analysis memo of constant-factor checks. `valid` maps a call node to its
# `valid_constant_factors` result; `semidefinite` maps `(matrix, strict)` to the
# exact (semi)definiteness proof, keyed on the constant matrix's identity so
# trees rebuilt by the `propagate_*` walks still share it.
struct FactorCache
    valid::IdDict{Any, Bool}
    semidefinite::IdDict{Any, Bool}
end
FactorCache() = FactorCache(IdDict{Any, Bool}(), IdDict{Any, Bool}())

const FACTOR_CACHE_KEY = :SymbolicAnalysis_factor_cache

current_factor_cache() = get(task_local_storage(), FACTOR_CACHE_KEY, nothing)

function with_factor_cache(f)
    current_factor_cache() === nothing || return f()
    tls = task_local_storage()
    tls[FACTOR_CACHE_KEY] = FactorCache()
    try
        return f()
    finally
        delete!(tls, FACTOR_CACHE_KEY)
    end
end

"""
    valid_constant_factors(ex)

`false` when some call in `ex` (including `ex` itself) fails
`constant_factors_ok`. Such a node may not be a point of the manifold,
so its gDCP sign rule is unavailable and expressions containing it get
`GUnknownCurvature`. Outer operations can still establish a sign through their
Euclidean rules, such as `Positive` for `abs`.
Within an analysis each node's result is computed once and reused by its
ancestors.
"""
function valid_constant_factors(ex, cache = current_factor_cache())
    iscall(ex) || return true
    if cache !== nothing
        hit = get(cache.valid, ex, nothing)
        hit === nothing || return hit
    end
    args = arguments(ex)
    ok = constant_factors_ok(operation(ex), args) &&
        all(a -> valid_constant_factors(a, cache), args)
    cache === nothing || (cache.valid[ex] = ok)
    return ok
end

hasgdcprule(f::Function) = haskey(gdcprules_dict, f)
hasgdcprule(f) = false
gdcprule(f, args...) = gdcprules_dict[f], args

# A rule applies only on the manifold type it was registered for. `distance` is
# registered for both SPD and Lorentz with the same Positive/GConvex/GAnyMono
# descriptor; Lorentz's `add_gdcprule` overwrites the SPD dict entry, so accept
# either supported type for that atom.
function gdcp_rule_applies(f, M)
    M === nothing && return false
    hasgdcprule(f) || return false
    rule = gdcprules_dict[f]
    M isa rule.manifold && return true
    return f === Manifolds.distance &&
        (M isa SymmetricPositiveDefinite || M isa Lorentz)
end

# A geodesic rule describes its atom at a point of the manifold, so it applies
# only to an argument that provably is one. `isometric_point` follows the
# variable through maps that send SPD geodesics to geodesics; `manifold_point`
# also admits PSD shifts and sums, which stay on the cone but bend geodesics,
# so they carry the rule's sign but not its geodesic curvature.
function fits_manifold(ex, M)
    M === nothing && return true
    T = SymbolicUtils.symtype(ex)
    if M isa SymmetricPositiveDefinite
        T <: AbstractMatrix || return false
    elseif M isa Lorentz
        T <: AbstractVector || return false
    else
        return false
    end
    sh = SymbolicUtils.shape(ex)
    sh isa AbstractVector || return true
    got = Tuple(map(length, sh))
    want = Manifolds.representation_size(M)
    got == want && return true
    return M isa Lorentz && got == (want[1] + 1,)
end

positive_const(x) = (v = constval(x); v isa Real && v > 0)

function symmetric_const(x)
    isconstarg(x) || return false
    v = constval(x)
    v isa Real && return true
    v = map(constval, v)
    return v isa AbstractMatrix && ishermitian(v)
end

function full_column_rank(x)
    isconstarg(x) || return false
    v = map(constval, constval(x))
    v isa AbstractMatrix && size(v, 1) >= size(v, 2) || return false
    A = float.(v)
    if eltype(A) <: Union{Float32, Float64, ComplexF32, ComplexF64}
        return LinearAlgebra.rank(A) == size(A, 2)
    end
    # Pivoted QR supports generic precision and a scale-relative rank threshold.
    R = LinearAlgebra.qr(A, LinearAlgebra.ColumnNorm()).R
    d = abs.(LinearAlgebra.diag(R))
    isempty(d) && return true
    return minimum(d) > size(A, 1) * eps(real(float(one(eltype(A))))) * maximum(d)
end

function nonsingular_const(x)
    isconstarg(x) || return false
    v = constval(x)
    return v isa AbstractMatrix && size(v, 1) == size(v, 2) && full_column_rank(x)
end

positive_diagonal(B) = all(x -> constval(x) > 0, diag(map(constval, constval(B))))

function manifold_point(ex, M = nothing; shifts::Bool = true)
    issym(ex) && return fits_manifold(ex, M)
    iscall(ex) || return false
    M === nothing || M isa SymmetricPositiveDefinite || return false
    f, args = operation(ex), arguments(ex)
    if f === inv || f === adjoint || f === transpose
        return manifold_point(args[1], M; shifts)
    elseif f === conjugation
        return manifold_point(args[1], M; shifts) && nonsingular_const(args[2])
    elseif f === (*)
        return count(!isconstarg, args) == 1 &&
            all(a -> isconstarg(a) ? positive_const(a) : manifold_point(a, M; shifts), args)
    elseif f === (+) && shifts
        return any(!isconstarg, args) &&
            all(a -> isconstarg(a) ? psd_constant(a) : manifold_point(a, M; shifts), args)
    elseif f === hadamard_product && shifts
        # B ∘ X ⪰ λₘᵢₙ(X) Diagonal(diag(B)) ≻ 0 for PSD B with a positive diagonal.
        return manifold_point(args[1], M; shifts) && psd_constant(args[2]) &&
            positive_diagonal(args[2])
    elseif f === affine_map && shifts
        g = constval(args[1])
        return (g === conjugation || g === hadamard_product) && length(args) == 4 &&
            valid_constant_factors(ex) && pd_constant(args[3]) &&
            manifold_point(args[2], M; shifts)
    end
    return false
end

isometric_point(ex, M = nothing) = manifold_point(ex, M; shifts = false)

spd_point(ex, M) = (M === nothing || M isa SymmetricPositiveDefinite) && isometric_point(ex, M)

# The SPD special cases treat every argument but the manifold point as a fixed
# parameter; one that depends on the point (`quad_form([sin(X[1,1]), 0], X)`)
# voids the rule.
consts_from(args, i) = all(isconstarg, args[i:end])

# Fixed data beside the point: a constant, or a free symbol of another kind than
# the points of `M` (the vector `y` of `log_quad_form(y, X)`). A symbol of the
# point's kind but the wrong shape (3×3 `Y` on SPD(2)) is neither.
function fixed_param(a, M)
    isconstarg(a) && return true
    issym(a) || return false
    T = SymbolicUtils.symtype(a)
    M isa SymmetricPositiveDefinite && return !(T <: AbstractMatrix)
    M isa Lorentz && return !(T <: AbstractVector)
    return M === nothing
end

bare_arg_ok(a, M) = !issym(a) || fits_manifold(a, M) || fixed_param(a, M)

# Size of an argument when it is known, else `nothing`.
function known_size(a)
    if isconstarg(a)
        v = constval(a)
        return v isa AbstractArray ? size(v) : ()
    end
    issym(a) || iscall(a) || return nothing
    sh = SymbolicUtils.shape(a)
    sh isa AbstractVector || return nothing
    return Tuple(map(length, sh))
end

# Whether `a` has shape `want`, where a `nothing` entry is any length. The rank
# must match whenever the shape is known; an unknown shape is admitted.
function shape_fits(a, want)
    s = known_size(a)
    s === nothing && return true
    return length(s) == length(want) && all(((x, w),) -> w === nothing || x == w, zip(s, want))
end

# A constant vector of numeric vectors, each of length `n` (any length if `nothing`).
function vector_collection_fits(a, n)
    (issym(a) || iscall(a) || isconstarg(a)) && return false
    v = constval(a)
    v isa AbstractVector && !isempty(v) || return false
    return all(v) do y
        y isa AbstractVector && all(e -> constval(e) isa Number, y) &&
            (n === nothing || length(y) == n)
    end
end

# Whether each argument's known rank and dimensions fit its role in the atom,
# relative to the point argument.
function atom_dims_ok(f, args)
    lead(a) = (s = known_size(a); s === nothing || isempty(s) ? nothing : s[1])
    if f === quad_form || f === log_quad_form
        length(args) == 2 || return true
        y, X = args
        n = lead(X)
        shape_fits(X, (n, n)) || return false
        (issym(y) || iscall(y) || isconstarg(y)) && return shape_fits(y, (n,))
        return f === log_quad_form && vector_collection_fits(y, n)
    elseif f === lorentz_homogeneous_quadratic || f === lorentz_homogeneous_diagonal ||
            f === lorentz_nonhomogeneous_quadratic || f === lorentz_least_squares
        p = args[end]
        d = lead(p)
        shape_fits(p, (d,)) || return false
        if f === lorentz_homogeneous_quadratic
            return length(args) == 2 && shape_fits(args[1], (d, d))
        elseif f === lorentz_homogeneous_diagonal
            return length(args) == 2 && shape_fits(args[1], (d,))
        elseif f === lorentz_nonhomogeneous_quadratic
            return length(args) == 4 && shape_fits(args[1], (d, d)) &&
                shape_fits(args[2], (d,)) && shape_fits(args[3], ())
        else
            length(args) == 3 || return false
            m = lead(args[1])
            return shape_fits(args[1], (m, d)) && shape_fits(args[2], (m,))
        end
    end
    return true
end

gdcp_args_on_manifold(args, M) =
    all(a -> !(issym(a) || iscall(a)) || manifold_point(a, M), args)

setgcurvature(ex::Union{Symbolic, Num}, curv) = setmetadata(ex, GCurvature, curv)
setgcurvature(ex, curv) = ex
function getgcurvature(ex::Union{Symbolic, Num})
    v = unwrap(ex)
    hit = fold_lookup(v)
    if hit !== nothing
        g = hit.gcurvature
        return g === nothing ? GUnknownCurvature : g
    end
    if hasmetadata(ex, GCurvature)
        return getmetadata(ex, GCurvature)
    end
    return GUnknownCurvature
end
getgcurvature(ex) = GLinear
function hasgcurvature(ex::Union{Symbolic, Num})
    v = unwrap(ex)
    hit = fold_lookup(v)
    if hit !== nothing
        return hit.gcurvature !== nothing
    end
    return hasmetadata(ex, GCurvature)
end
hasgcurvature(ex) = ex isa Real

function mul_gcurvature(args, M = nothing)
    # Avoid allocations by not using findall
    non_constant_expr = nothing
    non_constant_count = 0
    constant_prod = one(Float64)
    for arg in args
        if issym(arg) || iscall(arg)
            non_constant_count += 1
            non_constant_expr = arg
            if non_constant_count > 1
                @warn "DGCP does not support multiple non-constant arguments in multiplication"
                return GUnknownCurvature
            end
        else
            constant_prod *= constval(arg)
        end
    end
    if non_constant_expr !== nothing
        curv = find_gcurvature(non_constant_expr, M)
        return if constant_prod < 0
            # flip
            curv == GConvex ? GConcave : curv == GConcave ? GConvex : curv
        else
            curv
        end
    end
    return GLinear
end

function add_gcurvature(args, M = nothing)
    # Avoid allocating intermediate arrays - check curvatures in one pass
    has_gconvex = false
    has_gconcave = false
    for arg in args
        curv = find_gcurvature(arg, M)
        if curv == GLinear
            continue
        elseif curv == GConvex
            has_gconvex = true
            if has_gconcave
                return GUnknownCurvature
            end
        elseif curv == GConcave
            has_gconcave = true
            if has_gconvex
                return GUnknownCurvature
            end
        else
            return GUnknownCurvature
        end
    end
    if has_gconvex
        return GConvex
    elseif has_gconcave
        return GConcave
    else
        return GLinear
    end
end

# A matrix argument's geodesic curvature on the SPD cone is in the Loewner order, so a Euclidean rule over a matrix argument keeps its
# monotonicity only when the atom is monotone in that order. `tr`, a full `sum`,
# the main `diag` and `quad_form`'s matrix slot are PSD-weighted linear functionals.
# On the PSD cone `|A[i,j]| ≤ √(A[i,i]·A[j,j])`, so `maximum` and `norm(A, Inf)`
# read only the diagonal; for an even integer `p` the gradient of `Σ A[i,j]^p` is
# a Hadamard power of `A`, PSD by the Schur product theorem. The entrywise 1-norm,
# `minimum`, `sum_largest`, column sums and nonlinear broadcasts are not monotone
# there (see test/dgp.jl).
const LOEWNER_LINEAR_READERS = (
    LinearAlgebra.tr, sum, adjoint, transpose, +, -, quad_form,
)

# `diag(A, k)` for `k ≠ 0` reads off-diagonal entries, which are neither signed
# nor geodesically convex on the SPD cone.
function main_diagonal(args)
    length(args) == 1 && return true
    k = constval(args[2])
    return k isa Integer && iszero(k)
end

function gdcprule(f::typeof(LinearAlgebra.diag), args...)
    main_diagonal(args) && return gdcprules_dict[f], args
    return makegrule(SymmetricPositiveDefinite, AnySign, GUnknownCurvature, (GAnyMono,)), args
end

# `(c, g)` when `a` is `c .* g` for a real scalar `c`, else `nothing`.
function scalar_broadcast(a)
    iscall(a) && operation(a) === broadcast || return nothing
    args = arguments(a)
    length(args) == 3 && constval(args[1]) === (*) || return nothing
    for (c, g) in ((args[2], args[3]), (args[3], args[2]))
        v = constval(c)
        v isa Real && (issym(g) || iscall(g)) && return v, g
    end
    return nothing
end

# Proven definiteness: `Positive` for a positive definite matrix, `Negative` for a
# negative multiple of one. `getsign` can also hold an entrywise sign.
function loewner_sign(a, M)
    manifold_point(a, M) && return Positive
    m = scalar_broadcast(a)
    (m === nothing || iszero(m[1])) && return AnySign
    s = loewner_sign(m[2], M)
    s == AnySign && return AnySign
    return (m[1] > 0) == (s == Positive) ? Positive : Negative
end

# `norm(c .* A) = |c| * norm(A)`, so a nonzero scalar does not affect the curvature.
function norm_operands(args)
    m = scalar_broadcast(args[1])
    (m === nothing || iszero(m[1])) && return args
    return [m[2]; args[2:end]]
end

function loewner_monotonicity(f, args, monotonicity, M)
    mats = filter(a -> SymbolicUtils.symtype(a) <: AbstractMatrix, collect(args))
    isempty(mats) && return monotonicity
    signs_are(s) = all(a -> loewner_sign(a, M) == s, mats)
    f in LOEWNER_LINEAR_READERS && return monotonicity
    f === LinearAlgebra.diag && return main_diagonal(args) ? monotonicity : AnyMono
    if f isa SymbolicUtils.Mapreducer{typeof(identity)}
        f.dims isa Colon || return AnyMono
        f.reduce === Base.add_sum && return monotonicity
        f.reduce === max && return signs_are(Positive) ? monotonicity : AnyMono
        f.reduce === min && return signs_are(Negative) ? monotonicity : AnyMono
        return AnyMono
    end
    f === maximum && return signs_are(Positive) ? monotonicity : AnyMono
    f === minimum && return signs_are(Negative) ? monotonicity : AnyMono
    if f === LinearAlgebra.norm
        p = length(args) == 1 ? 2 : constval(args[2])
        p isa Number && (p == Inf || (isinteger(p) && iseven(p) && p > 0)) || return AnyMono
        return signs_are(Positive) ? Increasing : AnyMono
    end
    if f === broadcast
        g, xs = constval(args[1]), args[2:end]
        g in (+, -) && return monotonicity
        g === (*) && count(a -> !(constval(a) isa Number), xs) == 1 && return monotonicity
    end
    return AnyMono
end

# Atoms that are a supremum of positive linear functionals of `X` (plus a
# constant), so `f(C + X)` and `f(B + Φ(X))` stay geodesically convex for any
# constant `C`, PSD `B` and positive linear `Φ`. `inv` and `logdet` are not:
# `tr(inv(X + I))` is `1/(1 + eᵗ)` along a scalar geodesic, which is not convex.
const SHIFT_INVARIANT_GATOMS = (LinearAlgebra.tr, sum, LinearAlgebra.diag, eigmax, eigsummax)

function positive_image(ex, M = nothing)
    spd_point(ex, M) && return true
    iscall(ex) || return false
    g, gargs = operation(ex), arguments(ex)
    if g === conjugation || g === LinearAlgebra.diag || g === hadamard_product
        return spd_point(gargs[1], M) && consts_from(gargs, 2)
    elseif g === affine_map
        return spd_point(gargs[2], M) && consts_from(gargs, 3)
    end
    return false
end

# Whether a `positive_image` is positive definite, not merely semidefinite, at
# every SPD point, given that its constant factors are valid.
function definite_image(a, M)
    spd_point(a, M) && return true
    g, args = operation(a), arguments(a)
    if g === conjugation
        return full_column_rank(args[2])
    elseif g === hadamard_product
        return positive_diagonal(args[2])
    elseif g === affine_map
        h = constval(args[1])
        h === conjugation && return full_column_rank(args[4]) || pd_constant(args[3])
        h === hadamard_product && return positive_diagonal(args[3]) || pd_constant(args[4])
        return pd_constant(args[3])
    end
    return g === LinearAlgebra.diag
end

# `logdet(B + Φ(X))` is geodesically convex for PSD `B` and positive linear `Φ`
# when `B + Φ(X)` is positive definite; a singular image makes `logdet` `-Inf`.
# Only these positive images qualify; isometric constructors (`inv`, `adjoint`,
# `transpose`, `*`) are absent so bare `logdet(X)` stays `GLinear` via its table rule.
function logdet_gconvex_arg(a, M = nothing)
    iscall(a) || return false
    g, args = operation(a), arguments(a)
    if g === (+)
        return count(!isconstarg, args) == 1 &&
            all(x -> isconstarg(x) ? psd_constant(x) : positive_image(x, M), args) &&
            (
            any(x -> !isconstarg(x) && definite_image(x, M), args) ||
                any(x -> isconstarg(x) && pd_constant(x), args)
        )
    end
    return (
        g === conjugation || g === LinearAlgebra.diag || g === affine_map ||
            g === hadamard_product
    ) && positive_image(a, M) && definite_image(a, M)
end

function geodesic_rule_arg(f, a, M = nothing)
    isometric_point(a, M) && return true
    g = operation(a)
    any(h -> h === f, SHIFT_INVARIANT_GATOMS) || return false
    eig_shift = f === eigmax || f === eigsummax
    if g === affine_map
        return isometric_point(arguments(a)[2], M) && consts_from(arguments(a), 3)
    elseif g === (+)
        args = arguments(a)
        nonconst = filter(!isconstarg, args)
        return length(nonconst) == 1 && isometric_point(only(nonconst), M) &&
            (!eig_shift || all(x -> !isconstarg(x) || symmetric_const(x), args))
    elseif g === broadcast
        bargs = arguments(a)
        op = constval(bargs[1])
        return length(bargs) == 3 && (op === (+) || op === (-)) &&
            isometric_point(bargs[2], M) && isconstarg(bargs[3]) &&
            (!eig_shift || symmetric_const(bargs[3]))
    end
    return false
end

# `c .* g` with `c > 0` keeps the curvature of a geodesically curved `g`. Negative
# `c` is excluded: `X` is labelled `GLinear` but is only Loewner-convex, so adding a
# `GConcave` matrix to it would certify a false concavity.
function positive_multiple_gcurvature(ex, M)
    m = scalar_broadcast(ex)
    (m === nothing || m[1] <= 0) && return GUnknownCurvature
    return find_gcurvature(m[2], M)
end

function find_gcurvature(ex, M = nothing)
    # Checked before any stored curvature: a constant factor is a mutable matrix,
    # so metadata from an earlier analysis can certify a factor that is now invalid.
    iscall(ex) && !valid_constant_factors(ex) && return GUnknownCurvature
    if hasgcurvature(ex)
        return getgcurvature(ex)
    end
    if iscall(ex)
        f, args = operation(ex), arguments(ex)
        atom_dims_ok(f, args) || return GUnknownCurvature
        multiple = positive_multiple_gcurvature(ex, M)
        multiple in (GConvex, GConcave) && return multiple
        knowngcurv = false
        f_curvature = GUnknownCurvature
        f_monotonicity = (GAnyMono,)

        if gdcp_rule_applies(f, M) && !any(iscall, args) && all(a -> bare_arg_ok(a, M), args)
            rule, args = gdcprule(f, args...)
            f_curvature = rule.gcurvature
            f_monotonicity = rule.gmonotonicity
            knowngcurv = true
        elseif f == LinearAlgebra.logdet
            if logdet_gconvex_arg(args[1], M)
                return GConvex
            end
        elseif f == log &&
                iscall(args[1]) &&
                (
                (operation(args[1]) == LinearAlgebra.tr && positive_image(arguments(args[1])[1], M)) ||
                    (
                    operation(args[1]) == quad_form && fixed_param(arguments(args[1])[1], M) &&
                        atom_dims_ok(quad_form, arguments(args[1])) &&
                        positive_image(arguments(args[1])[2], M)
                )
            )
            return GConvex
        elseif (f == schatten_norm || f == eigsummax) && iscall(args[1]) &&
                operation(args[1]) == log && spd_point(arguments(args[1])[1], M) &&
                consts_from(args, 2)
            if f == schatten_norm
                pv = length(args) == 1 ? 2 : constval(args[2])
                (pv isa Integer && pv >= 1) || return GUnknownCurvature
            end
            return GConvex
        elseif f == sum_log_eigmax && hasdcprule(args[1])
            if dcprule(operation(args[1])) == Convex && spd_point(args[2], M) && consts_from(args, 3)
                return GConvex
            else
                return GUnknownCurvature
            end
        elseif f == affine_map
            if (args[1] == tr || args[1] == conjugation || args[1] == diag) &&
                    spd_point(args[2], M) && consts_from(args, 3)
                return GConvex
            else
                return GUnknownCurvature
            end
        elseif gdcp_rule_applies(f, M) && any(iscall, args) &&
                all(a -> iscall(a) ? geodesic_rule_arg(f, a, M) : bare_arg_ok(a, M), args)
            rule, args = gdcprule(f, args...)
            f_curvature = rule.gcurvature
            f_monotonicity = rule.gmonotonicity
            knowngcurv = true
        elseif f === (*)
            a1 = constval(args[1])
            if a1 isa Number && a1 > 0
                return find_gcurvature(args[2], M)
            elseif a1 isa Number && a1 < 0
                argscurv = find_gcurvature(args[2], M)
                if argscurv == GConvex
                    return GConcave
                elseif argscurv == GConcave
                    return GConvex
                else
                    return argscurv
                end
            else
                @warn "Disciplined Programming does not support multiple non-constant arguments in multiplication"
                return GUnknownCurvature
            end
        end

        # A Euclidean rule may supply the *composition* over an argument that already
        # carries a geodesic curvature — `distance(M, A, X)^2` gets its shape from
        # `^`'s Euclidean convex-increasing rule over a GConvex inner, soundly. It may
        # NOT classify an atom on the manifold: where every argument is GLinear the
        # Euclidean curvature is the only input and it implies nothing geodesically.
        # That path certified `eigmin(X)` as GConcave on the SPD cone from its
        # Euclidean `Concave`, but between A = [7.7517 1.132; 1.132 8.8903] and
        # B = [2.8936 0.3831; 0.3831 0.7551] the geodesic midpoint gives 2.3890
        # against a chord of 3.8712 — below it, so concavity is refuted.
        if !knowngcurv
            f === LinearAlgebra.norm && (args = norm_operands(args))
            (hasdcprule(f) && any(a -> find_gcurvature(a, M) in (GConvex, GConcave), args)) ||
                return GUnknownCurvature
            # `dcprule(broadcast, g, xs...)` drops `g`, which the Loewner check needs.
            call_args = args
            rule, args = dcprule(f, args...)
            f_curvature = rule.curvature
            f_monotonicity = loewner_monotonicity(f, call_args, rule.monotonicity, M)
        end

        if f_curvature == Convex || f_curvature == Affine
            if all(enumerate(args)) do (i, arg)
                    arg_curv = find_gcurvature(arg, M)
                    m = get_arg_property(f_monotonicity, i, args)
                    # @show arg
                    if arg_curv == GConvex
                        m == Increasing
                    elseif arg_curv == GConcave
                        m == Decreasing
                    else
                        arg_curv == GLinear
                    end
                end
                return GConvex
            else
                return GUnknownCurvature
            end
        elseif f_curvature == Concave
            if all(enumerate(args)) do (i, arg)
                    arg_curv = find_gcurvature(arg, M)
                    m = get_arg_property(f_monotonicity, i, args)
                    if arg_curv == GConcave
                        m == Increasing
                    elseif arg_curv == GConvex
                        m == Decreasing
                    else
                        arg_curv == GLinear
                    end
                end
                return GConcave
            else
                return GUnknownCurvature
            end
        elseif f_curvature isa GCurvature
            return f_curvature
        else
            return GUnknownCurvature
        end
    elseif hasfield(typeof(ex), :val) && haskey(gdcprules_dict, operation(ex.val))
        f, args = operation(ex.val), arguments(ex.val)
        gdcp_rule_applies(f, M) || return GLinear
        rule, args = gdcprule(f, args...)
        return rule.gcurvature
    else
        return GLinear
    end
    return GUnknownCurvature
end

# See `node_curvature`: geodesic curvature of a single node whose children the
# bottom-up walk has already annotated.
function node_gcurvature(ex, M = nothing)
    if iscall(ex)
        f = operation(ex)
        if f === (*)
            return mul_gcurvature(arguments(ex), M)
        elseif f === (+)
            return add_gcurvature(arguments(ex), M)
        end
    end
    return find_gcurvature(ex, M)
end

function propagate_gcurvature(ex, M::AbstractManifold)
    # Operate on the raw symbolic: on Symbolics v7 walking a `Num`/`Arr` wrapper
    # round-trips through wrap/unwrap and loses the gcurvature metadata that the
    # final `getgcurvature` reads. `analyze` already unwraps; do the same here so
    # the function is correct when called directly on a wrapped expression.
    ex = SymbolicUtils.unwrap(ex)
    # A geodesic rule's sign holds for a point on `M`, so the geodesic pass
    # re-derives signs under `M` rather than inheriting the Euclidean ones a bare
    # `propagate_sign` leaves behind. `find_gcurvature` falls back to the Euclidean
    # rule table for atoms with no geodesic rule and picks up `increasing_if_positive`
    # with it, so `distance(M, A, X)^2` needs `distance`'s manifold sign to compose.
    return with_factor_cache() do
        ex = propagate_sign(ex, M)
        Postwalk(x -> issym(x) || iscall(x) ? setgcurvature(x, node_gcurvature(x, M)) : x)(ex)
    end
end
