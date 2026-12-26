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

@inline function _rational_bits_ok(q::Rational{BigInt}, max_bits::Int)::Bool
    return ndigits(numerator(q); base = 2) <= max_bits &&
        ndigits(denominator(q); base = 2) <= max_bits
end

# Exact pivoted LDLᵀ PSD test for a symmetric `Rational{BigInt}` matrix stored
# in the upper triangle of `A` (mutated in place). When `max_bits` is finite,
# returns `false` if intermediate rational entries exceed the bit budget.
function _is_psd_rational!(A::Matrix{Rational{BigInt}}; max_bits::Int = typemax(Int))::Bool
    n = size(A, 1)
    check_bits = max_bits != typemax(Int)
    for k in 1:n
        max_diag = A[k, k]
        max_diag < 0 && return false
        piv = k
        for i in (k + 1):n
            d = A[i, i]
            d < 0 && return false
            if d > max_diag
                max_diag = d
                piv = i
            end
        end
        # A PSD matrix with a zero diagonal entry has a zero row/column there.
        if iszero(max_diag)
            for i in k:n, j in i:n
                iszero(A[i, j]) || return false
            end
            return true
        end
        if piv != k
            # Swap active rows/cols k and piv in the upper triangle of k:n.
            A[k, k], A[piv, piv] = A[piv, piv], A[k, k]
            for i in (k + 1):(piv - 1)
                A[k, i], A[i, piv] = A[i, piv], A[k, i]
            end
            for j in (piv + 1):n
                A[k, j], A[piv, j] = A[piv, j], A[k, j]
            end
        end
        p = A[k, k]
        for i in (k + 1):n
            aki = A[k, i]
            iszero(aki) && continue
            factor = aki / p
            check_bits && !_rational_bits_ok(factor, max_bits) && return false
            for j in i:n
                akj = A[k, j]
                iszero(akj) && continue
                val = A[i, j] - factor * akj
                check_bits && !_rational_bits_ok(val, max_bits) && return false
                A[i, j] = val
            end
        end
    end
    return true
end

# Exact test: every finite float is a rational, so converting to
# `Rational{BigInt}` and running a pivoted LDLᵀ decides PSD without rounding.
function psd_const(x)
    isconstarg(x) || return false
    v = map(constval, constval(x))
    v isa AbstractMatrix && size(v, 1) == size(v, 2) || return false
    all(y -> y isa Union{Integer, Rational, AbstractFloat} && isfinite(y), v) || return false
    A = Matrix{Rational{BigInt}}(v)
    A == transpose(A) || return false
    return _is_psd_rational!(A)
end

function nonsingular_const(x)
    isconstarg(x) || return false
    v = map(constval, constval(x))
    v isa AbstractMatrix && size(v, 1) == size(v, 2) || return false
    A = float.(v)
    if eltype(A) <: Union{Float32, Float64, ComplexF32, ComplexF64}
        return LinearAlgebra.rank(A) == size(A, 1)
    end
    # Pivoted QR supports generic precision and a scale-relative rank threshold.
    R = LinearAlgebra.qr(A, LinearAlgebra.ColumnNorm()).R
    d = abs.(LinearAlgebra.diag(R))
    isempty(d) && return true
    return minimum(d) > size(A, 1) * eps(real(float(one(eltype(A))))) * maximum(d)
end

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
            all(a -> isconstarg(a) ? psd_const(a) : manifold_point(a, M; shifts), args)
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

# SPD geodesics lie below their chords in the Loewner order.
loewner_gcurvature(ex, M, curv = find_gcurvature(ex, M)) =
    curv == GLinear && M isa SymmetricPositiveDefinite && !isconstarg(ex) && isometric_point(ex, M) ? GConvex : curv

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
            c = constval(arg)
            c isa Number || return GUnknownCurvature
            constant_prod *= c
        end
    end
    if non_constant_expr !== nothing
        curv = find_gcurvature(non_constant_expr, M)
        return if constant_prod < 0
            # flip
            curv = loewner_gcurvature(non_constant_expr, M, curv)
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
        curv = loewner_gcurvature(arg, M)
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

# `logdet(B + Φ(X))` is geodesically convex for PSD `B` and positive linear `Φ`.
# Only these positive images qualify; isometric constructors (`inv`, `adjoint`,
# `transpose`, `*`) are absent so bare `logdet(X)` stays `GLinear` via its table rule.
function logdet_gconvex_arg(a, M = nothing)
    iscall(a) || return false
    g = operation(a)
    if g === (+)
        return count(!isconstarg, arguments(a)) == 1 &&
            all(x -> isconstarg(x) ? psd_const(x) : positive_image(x, M), arguments(a))
    end
    return (
        g === conjugation || g === LinearAlgebra.diag || g === affine_map ||
            g === hadamard_product
    ) && positive_image(a, M)
end

convex_nondecreasing(f) = f === identity || any(get(dcprules_dict, f, ())) do rule
    rule.domain isa RealLine && rule.curvature in (Convex, Affine) && rule.monotonicity == (Increasing,)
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

function find_gcurvature(ex, M = nothing)
    if hasgcurvature(ex)
        return getgcurvature(ex)
    end
    if iscall(ex)
        f, args = operation(ex), arguments(ex)
        atom_dims_ok(f, args) || return GUnknownCurvature
        knowngcurv = false
        f_curvature = GUnknownCurvature
        f_monotonicity = (GAnyMono,)

        spectral_outer = f === sum_log_eigmax && length(args) == 3
        if !spectral_outer && gdcp_rule_applies(f, M) && !any(iscall, args) && all(a -> bare_arg_ok(a, M), args)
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
        elseif spectral_outer
            if convex_nondecreasing(constval(args[1])) && spd_point(args[2], M) && consts_from(args, 3)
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
            return mul_gcurvature(args, M)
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
            (hasdcprule(f) && any(a -> find_gcurvature(a, M) in (GConvex, GConcave), args)) ||
                return GUnknownCurvature
            rule, args = dcprule(f, args...)
            f_curvature = rule.curvature
            f_monotonicity = rule.monotonicity
        end

        if f_curvature == Convex || f_curvature == Affine
            if all(enumerate(args)) do (i, arg)
                    arg_curv = loewner_gcurvature(arg, M)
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
                    arg_curv = loewner_gcurvature(arg, M)
                    m = f_monotonicity[i]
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
    ex = propagate_sign(ex, M)
    return Postwalk(x -> issym(x) || iscall(x) ? setgcurvature(x, node_gcurvature(x, M)) : x)(ex)
end
