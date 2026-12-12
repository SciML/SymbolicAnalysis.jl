### DCP atom rules

function dcprule(::typeof(+), args...)
    return makerule(RealLine(), add_sign(args), Affine, Increasing), args
end
hasdcprule(::typeof(+)) = true

"""
    dcprule(::typeof(-), x[, y])

Unary `-x` is decreasing, but binary `x - y` is *increasing* in `x` and
decreasing only in `y`. A single declared monotonicity is broadcast to every
argument by `get_arg_property`, so registering `Decreasing` flipped the first
slot too: `exp.(v) .- w`, whose Hessian is `diag(exp(vᵢ)) ⪰ 0`, certified as
`Concave`. Scalar `a - b` never reaches here — Symbolics rewrites it to
`a + (-1)*b` — but the broadcast form does.
"""
dcprule(::typeof(-), x) = makerule(RealLine(), AnySign, Affine, Decreasing), (x,)
function dcprule(::typeof(-), x, y)
    return makerule(RealLine(), AnySign, Affine, (Increasing, Decreasing)), (x, y)
end
hasdcprule(::typeof(-)) = true

add_dcprule(Base.Ref, RealLine(), AnySign, Affine, AnyMono)

"""
    dcprule(::typeof(dot), x, y)

`dot` is bilinear, so it is affine only when one side is constant: `dot(c, x)` is
affine in `x`, but `dot(x, x)` is the quadratic `‖x‖²`. Registering it as
unconditionally affine certified `dot(x, x)` as `Affine`, which is not a valid
certificate, so the curvature depends on the arguments like `^` and `norm`.
"""
function dcprule(::typeof(dot), x, y)
    return multilinear_rule(array_domain(RealLine()), (x, y))
end
hasdcprule(::typeof(dot)) = true

"""
    multilinear_rule(domain, args)

Shared by `dot`, `conv` and `kron`: each is linear in every argument separately
but not jointly, so each is affine only when all but one argument is constant.
`conv(x, x)` and `kron(X, X)` are quadratic in the same way `dot(x, x)` is.

The affine case declares `AnyMono` rather than `Increasing` because the constant
side holds the coefficients of the linear map and they may have either sign.
That only refuses a *curved* argument such as `kron(C, exp.(X))`; an affine one
composes without consulting monotonicity at all.
"""
function multilinear_rule(domain, args)
    domains = ntuple(_ -> domain, length(args))
    count(!isconstarg, args) > 1 &&
        return makerule(domains, AnySign, UnknownCurvature, AnyMono), args
    return makerule(domains, AnySign, Affine, AnyMono), args
end

"""
    dotsort(x, y)

Sorts `x` and `y` and returns the dot product of the sorted vectors.

# Arguments

    - `x::AbstractVector`: A vector.
    - `y::AbstractVector`: A vector.
"""
function dotsort(x::AbstractVector, y::AbstractVector)
    if length(x) != length(y)
        throw(DimensionMismatch("AbstractVectors must have same length"))
    end
    return dot(sort(x), sort(y))
end
Symbolics.@register_symbolic dotsort(x::AbstractVector, y::AbstractVector)

"""
    dcprule(::typeof(dotsort), x, y)

`dotsort` is a pointwise maximum of bilinear forms, so — like `dot` — it is a
convex atom only when one side is constant. With both sides symbolic it is
indefinite: for length-1 vectors it is literally `x[1]*y[1]`.
"""
function dcprule(::typeof(dotsort), x, y)
    args = (x, y)
    vec = array_domain(RealLine(), 1)
    isconstarg(x) || isconstarg(y) ||
        return makerule((vec, vec), AnySign, UnknownCurvature, AnyMono), args
    return makerule((vec, vec), AnySign, Convex, (AnyMono, increasing_if_positive ∘ minimum)),
        args
end
hasdcprule(::typeof(dotsort)) = true

add_dcprule(
    StatsBase.geomean,
    array_domain(HalfLine{Real, :open}(), 1),
    Positive,
    Concave,
    Increasing
)
add_dcprule(
    StatsBase.harmmean,
    array_domain(HalfLine{Real, :open}(), 1),
    Positive,
    Concave,
    Increasing
)

"""
    invprod(x::AbstractVector)

Returns the inverse of the product of the elements of `x`.

# Arguments

    - `x::AbstractVector`: A vector.
"""
function invprod(x::AbstractVector)
    if any(iszero(x))
        throw(DivideError())
    end
    return inv(prod(x))
end
Symbolics.@register_symbolic invprod(x::AbstractVector)

"""
    dcprule(::typeof(invprod), x)

`inv(prod(x))` is convex-decreasing on the positive orthant, but the product of
a mixed-sign vector can be negative, and `1/t` is concave there — e.g.
`g(-1,2) = -1/2`, `g(-3,4) = -1/12`, midpoint `g(-2,3) = -1/6` above the chord
`-7/24`. Require a strictly known-positive argument (open `VarDomain` on the
array or a structural proof — not a memoized `Sign.Positive`).
"""
function dcprule(::typeof(invprod), x)
    args = (x,)
    unknown = makerule(array_domain(RealLine()), AnySign, UnknownCurvature, AnyMono)
    known_positive(x) || return unknown, args
    return makerule(array_domain(HalfLine{Real, :open}()), Positive, Convex, Decreasing),
        args
end
hasdcprule(::typeof(invprod)) = true

# `eigmax`/`eigmin` build symbolic terms via Symbolics' own registration (a Base
# LinearAlgebra function belongs to Symbolics, not pirated here); we only attach
# the DCP curvature rule, which needs a symmetric argument (`[0 4; 1 0]`).
function symmetric_rule(X, curvature)
    dom = symmetric_domain()
    known_symmetric(X) || return makerule(dom, AnySign, UnknownCurvature, AnyMono), (X,)
    return makerule(dom, AnySign, curvature, AnyMono), (X,)
end
dcprule(::typeof(eigmax), X) = symmetric_rule(X, Convex)
dcprule(::typeof(eigmin), X) = symmetric_rule(X, Concave)
hasdcprule(::typeof(eigmax)) = true
hasdcprule(::typeof(eigmin)) = true

# The spectral norm is convex on every real matrix but not monotone in the
# Loewner order, so it composes only over affine arguments.
add_dcprule(opnorm, array_domain(RealLine(), 2), Positive, Convex, AnyMono)

"""
    eigsummax(m::Symmetric, k)

Returns the sum of the `k` largest eigenvalues of `m`.

# Arguments

    - `m::Symmetric`: A symmetric matrix.
    - `k::Int`: The number of largest eigenvalues to sum.
"""
function eigsummax(m::Symmetric, k::Int)
    if k < 1 || k > size(m, 1)
        throw(DomainError(k, "k must be between 1 and size(m, 1)"))
    end
    nrows = size(m, 1)
    return sum(eigvals(m, (nrows - k + 1):nrows))
end
Symbolics.@register_symbolic eigsummax(m::Matrix, k::Int)
add_dcprule(eigsummax, (array_domain(RealLine(), 2), RealLine()), AnySign, Convex, AnyMono)

"""
    eigsummin(m::Symmetric, k)

Returns the sum of the `k` smallest eigenvalues of `m`.

# Arguments

    - `m::Symmetric`: A symmetric matrix.
    - `k::Int`: The number of smallest eigenvalues to sum.
"""
function eigsummin(m::Symmetric, k::Int)
    if k < 1 || k > size(m, 1)
        throw(DomainError(k, "k must be between 1 and size(m, 1)"))
    end
    return sum(eigvals(m, 1:k))
end
Symbolics.@register_symbolic eigsummin(m::Matrix, k::Int)
add_dcprule(eigsummin, (array_domain(RealLine(), 2), RealLine()), AnySign, Concave, AnyMono)

"""
    dcprule(::typeof(logdet), X)

`logdet` is concave on the positive definite cone, but it exists wherever
`det(X) > 0`. Off the cone it is not concave: along `[s 1-s; s-1 s]` it is `0` at
`s = 0` and `s = 1` and `log(1/2)` at the midpoint. So the certificate needs `X`
proven positive definite (see `known_posdef`).
"""
dcprule(::typeof(logdet), X) = posdef_rule(X, AnySign, Concave, AnyMono)
hasdcprule(::typeof(logdet)) = true

# `LogExpFunctions.logsumexp` on a symbolic vector must stay an unevaluated
# `logsumexp` term so the curvature pass can dispatch on it; Symbolics' own
# vector method expands it to `log(sum(exp, x))`, which erases the atom and
# leaves the expression UnknownCurvature. Each half of its
# `Union{AbstractVector{<:Num}, Arr}` signature is strictly more specific, so these
# extend rather than overwrite, and — unlike a `@register_symbolic ::Vector{Num}`
# form — emit no scalar `BasicSymbolic{SymReal}` method that could clobber the
# scalar `logsumexp`.
function LogExpFunctions.logsumexp(x::Symbolics.Arr)
    return Symbolics.wrap(
        SymbolicUtils.term(LogExpFunctions.logsumexp, SymbolicUtils.unwrap(x); type = Real)
    )
end
function LogExpFunctions.logsumexp(x::AbstractVector{<:Num})
    return Symbolics.wrap(
        SymbolicUtils.term(
            LogExpFunctions.logsumexp, map(SymbolicUtils.unwrap, x); type = Real
        )
    )
end

# `array_domain(RealLine())` (dimension-agnostic) not `..., 2)`: logsumexp is a
# vector reduction, so requiring `ndims == 2` never matched a 1-D vector.
add_dcprule(
    LogExpFunctions.logsumexp,
    array_domain(RealLine()),
    AnySign,
    Convex,
    Increasing
)

"""
    matrix_frac(x::AbstractVector, P::AbstractMatrix)

Returns the quadratic form `x' * P^{-1} * x`.

# Arguments

    - `x::AbstractVector`: A vector.
    - `P::AbstractMatrix`: A matrix.
"""
function matrix_frac(x::AbstractVector, P::AbstractMatrix)
    if length(x) != size(P, 1)
        throw(DimensionMismatch("x and P must have same length"))
    end
    return x' * inv(P) * x
end
Symbolics.@register_symbolic matrix_frac(x::AbstractVector, P::AbstractMatrix)
function dcprule(::typeof(matrix_frac), x, P)
    dom = (array_domain(RealLine(), 1), definite_domain())
    known_posdef(P) ||
        return makerule(dom, AnySign, UnknownCurvature, AnyMono), (x, P)
    return makerule(dom, AnySign, Convex, AnyMono), (x, P)
end
hasdcprule(::typeof(matrix_frac)) = true

add_dcprule(maximum, array_domain(RealLine()), AnySign, Convex, Increasing)

add_dcprule(minimum, array_domain(RealLine()), AnySign, Concave, Increasing)

# The matrix rules for `sqrt`, `log` and `inv` are stated in the Loewner order.
# Operator concavity licenses PSD-weighted functionals — `tr(f(X))`, or
# `sum(f(X)) = e'f(X)e` — but says nothing about a single entry `eᵢ'f(X)eⱼ`.
const LOEWNER_MATRIX_ATOMS = (sqrt, log, inv)

# Tests the *argument's* symtype, not the term's: `Postwalk` rebuilds each node
# through `maketerm`, which re-infers the symtype from the operation, so an
# annotated `sqrt(X)` reports `Real` rather than `Matrix{Real}` by the time the
# curvature pass reaches it. A leaf argument keeps its own symtype.
function is_loewner_matrix_term(x)
    iscall(x) || return false
    operation(x) in LOEWNER_MATRIX_ATOMS || return false
    args = arguments(x)
    return length(args) == 1 && SymbolicUtils.symtype(args[1]) <: AbstractArray{<:Any, 2}
end

# Loewner curvature is not entrywise: only `tr`, a full `sum` and `maximum` of a
# bare PD `inv` (largest entry on the diagonal) may read it.
function loewner_curved(x)
    is_loewner_matrix_term(x) && return true
    iscall(x) || return false
    f, args = operation(x), arguments(x)
    f === broadcast && (f = constval(args[1]))
    return f in (+, -, *, adjoint, transpose) && any(loewner_curved, args)
end

function loewner_reader(f, args)
    f in (+, -, *, tr, sum, adjoint, transpose) && return true
    if f === broadcast
        g, xs = constval(args[1]), args[2:end]
        g in (+, -) && return true
        return g === (*) && count(a -> !(constval(a) isa Number), xs) == 1
    end
    f isa SymbolicUtils.Mapreducer{typeof(identity), typeof(Base.add_sum)} &&
        return f.dims isa Colon
    full_max = f === maximum ||
        f isa SymbolicUtils.Mapreducer{typeof(identity), typeof(max), Colon}
    return full_max && all(a -> is_loewner_matrix_term(a) && operation(a) === inv, args)
end

"""
    dcprule(::typeof(minimum), x)

An entrywise `minimum` must not consume a Loewner-order matrix rule. The
smallest entry of a positive definite matrix can be an off-diagonal one, so
`minimum(sqrt(X))` and `minimum(log(X))` are indefinite over the SPD cone
(second differences of −0.274 and −0.753 at one base point, +0.462 and +1.305
at another) while both certified as `Concave`.

`maximum` needs no such guard: for a positive definite `M`,
`M[i,j] ≤ √(M[i,i]·M[j,j]) ≤ max(M[i,i], M[j,j])`, so the largest entry is
always on the diagonal and `maximum(inv(X))` is a max of convex functions.
"""
function dcprule(::typeof(minimum), x)
    dom = array_domain(RealLine())
    is_loewner_matrix_term(x) &&
        return makerule(dom, AnySign, UnknownCurvature, AnyMono), (x,)
    return makerule(dom, AnySign, Concave, Increasing), (x,)
end

# `norm(x, p)` is only a norm (hence convex) for p >= 1. For 0 < p < 1 the
# generalized "norm" (sum |x_i|^p)^(1/p) is concave on the nonnegative orthant
# and has no DCP curvature for sign-unknown or PSD (Loewner-signed) arguments;
# for p <= 0 it is not DCP-representable. The rule depends on the value of `p`,
# so it is a specialized `dcprule` method like `^` rather than a static table entry.
function dcprule(::typeof(norm), x, p)
    pv = constval(p)
    args = (x, p)
    if !(pv isa Number)
        return makerule(array_domain(RealLine()), Positive, UnknownCurvature, AnyMono), args
    elseif pv >= 1
        return makerule(array_domain(RealLine()), Positive, Convex, increasing_if_positive), args
    elseif pv > 0
        curv = entrywise_sign(x) == Positive ? Concave : UnknownCurvature
        return makerule(array_domain(HalfLine()), Positive, curv, Increasing), args
    else
        return makerule(array_domain(RealLine()), Positive, UnknownCurvature, AnyMono), args
    end
end
function dcprule(::typeof(norm), x)
    return makerule(array_domain(RealLine()), Positive, Convex, increasing_if_positive), (x,)
end
hasdcprule(::typeof(norm)) = true


"""
    perspective(f::Function, x, s::Real)

Returns the perspective function `s * f(x / s)`.

# Arguments

    - `f::Function`: A function.
    - `x`: A Real.
    - `s::Real`: A positive Real.
"""
function perspective(f::Function, x, s::Real)
    if s < 0
        throw(DomainError(s, "s must be positive"))
    end
    if s == 0
        return zero(typeof(f(x)))
    end
    return s * f(x / s)
end
Symbolics.@register_symbolic perspective(f::Function, x, s::Real)

"""
    dcprule(::typeof(perspective), f, x, s)

The perspective `s·f(x/s)` (for `s > 0`) inherits the sign and curvature of `f`
when that positivity is established — a positive constant, or a variable whose
`VarDomain` / propagated sign proves it — and `f` itself has a DCP rule.

Monotonicity in `x` matches `f`'s (scaling by positive `s` preserves direction);
the `s` slot stays `AnyMono`. Certifying joint convexity also requires `s` to be
affine; a non-affine positive `s` is not certified. Without a rule for `f`, or
without a proof that `s > 0`, the result is `UnknownCurvature` / `AnySign`.
"""
function dcprule(::typeof(perspective), f, x, s)
    args = (f, x, s)
    dom = (function_domain(), RealLine(), HalfLine{Real, :open}())
    unknown = makerule(dom, AnySign, UnknownCurvature, AnyMono)
    g = constval(f)
    g isa Function && hasdcprule(g) || return unknown, args
    sv = constval(s)
    if sv isa Number
        sv > 0 || return unknown, args
    else
        known_positive(s) || return unknown, args
    end
    local frule
    try
        frule, _ = dcprule(g, x)
    catch e
        (e isa MethodError || e isa KeyError) || rethrow()
        return unknown, args
    end
    (frule.sign isa Sign && frule.curvature isa Curvature) || return unknown, args
    frule.curvature == UnknownCurvature && return unknown, args
    mono_x = get_arg_property(frule.monotonicity, 1, (x,))
    return makerule(dom, frule.sign, frule.curvature, (AnyMono, mono_x, AnyMono)), args
end
hasdcprule(::typeof(perspective)) = true

"""
    quad_form(x::AbstractVector, P::AbstractMatrix)

Returns the quadratic form `x' * P * x`.

# Arguments

    - `x::AbstractVector`: A vector.
    - `P::AbstractMatrix`: A matrix.
"""
function quad_form(x::AbstractVector, P::AbstractMatrix)
    if length(x) != size(P, 1)
        throw(DimensionMismatch("x and P must have same length"))
    end
    return x' * P * x
end
Symbolics.@register_symbolic quad_form(x::AbstractVector, P::AbstractMatrix)

"""
    dcprule(::typeof(quad_form), x, P)

`x'Px` is quadratic in `x` but **linear** in `P`, so it is convex only for a
constant positive definite `P`. Registering it as unconditionally `Convex`
certified both the both-symbolic form (indefinite: `quad_form([a], [b;;])` is
`a^2*b`, whose second difference along `(1, -1)` is `-2`) and a constant
indefinite `P` (`quad_form(x, [1 0; 0 -1])` is `x[1]^2 - x[2]^2`).

`P` is checked with the exact `pd_constant`; a singular positive semidefinite `P`
therefore gets no certificate.

Slot 1 is only `increasing_if_positive` when `P` is **entrywise** nonnegative.
`x'Px = Σ P[i,j]·x[i]·x[j]` is nondecreasing in each `x[i]` over the nonnegative
orthant only then; positive definiteness alone does not give it. With
`P = [1 -0.9; -0.9 1]` (which is positive definite) the composition certified
`quad_form(exp.(v), P)` as `Convex` while it is not — the midpoint exceeds the
chord by 1.92 between `v = [0.64, 2.0]` and `[1.64, 2.3]`.
"""
function dcprule(::typeof(quad_form), x, P)
    args = (x, P)
    dom = (array_domain(RealLine(), 1), semidefinite_domain())
    if pd_constant(P)
        Pv = map(constval, constval(P))
        mono1 = all(>=(0), Pv) ? increasing_if_positive : AnyMono
        return makerule(dom, Positive, Convex, (mono1, Increasing)), args
    end
    return makerule(dom, AnySign, UnknownCurvature, AnyMono), args
end
hasdcprule(::typeof(quad_form)) = true

function quad_over_lin(x::AbstractVector{<:Real}, y::Real)
    if getsign(y) == Negative
        throw(DomainError(y, "y must be positive"))
    end
    return sum(x .^ 2) / y
end

# On Symbolics v7 both scalar- and array-valued registered symbolics share the
# concrete type `BasicSymbolic{SymReal}`, so registering the vector form would
# generate the same `quad_over_lin(::BasicSymbolic{SymReal}, ::Real)` method as
# the scalar one below and collide. The scalar registration alone covers both.

"""
    quad_over_lin(x::Real, y::Real)

Returns the quadratic over linear form `x^2 / y`.

# Arguments

    - `x`: A Real or a vector.
    - `y::Real`: A positive Real.
"""
function quad_over_lin(x::Real, y::Real)
    if getsign(y) == Negative
        throw(DomainError(y, "y must be positive"))
    end
    return x^2 / y
end

Symbolics.@register_symbolic quad_over_lin(x::Real, y::Real)

add_dcprule(
    quad_over_lin,
    (array_domain(RealLine()), HalfLine{Real, :open}()),
    Positive,
    Convex,
    (increasing_if_positive, Decreasing)
)

add_dcprule(
    quad_over_lin,
    (RealLine(), HalfLine{Real, :open}()),
    Positive,
    Convex,
    (increasing_if_positive, Decreasing)
)

add_dcprule(sum, array_domain(RealLine(), 2), AnySign, Affine, Increasing)

"""
    sum_largest(x::AbstractMatrix, k)

Returns the sum of the `k` largest elements of `x`.

# Arguments

    - `x::AbstractMatrix`: A matrix.
    - `k::Int`: The number of largest elements to sum.
"""
function sum_largest(x::AbstractMatrix, k::Integer)
    return sum(sort(vec(x))[(end - k):end])
end
Symbolics.@register_symbolic sum_largest(x::AbstractMatrix, k::Integer)
add_dcprule(sum_largest, (array_domain(RealLine(), 2), ℤ), AnySign, Convex, Increasing)

"""
    sum_smallest(x::AbstractMatrix, k)

Returns the sum of the `k` smallest elements of `x`.

# Arguments

    - `x::AbstractMatrix`: A matrix.
    - `k::Int`: The number of smallest elements to sum.
"""
function sum_smallest(x::AbstractMatrix, k::Integer)
    return sum(sort(vec(x))[1:k])
end

Symbolics.@register_symbolic sum_smallest(x::AbstractArray, k::Integer)
add_dcprule(sum_smallest, (array_domain(RealLine(), 2), ℤ), AnySign, Concave, Increasing)

add_dcprule(tr, array_domain(RealLine(), 2), AnySign, Affine, Increasing)

"""
    trinv(x::AbstractMatrix)

Returns the trace of the inverse of `x`.

# Arguments

    - `x::AbstractMatrix`: A matrix.
"""
function trinv(x::AbstractMatrix)
    return tr(inv(x))
end
Symbolics.@register_symbolic trinv(x::AbstractMatrix)
dcprule(::typeof(trinv), X) = posdef_rule(X, Positive, Convex, AnyMono)
hasdcprule(::typeof(trinv)) = true

"""
    tv(x::AbstractVector{<:Real})

Returns the total variation of `x`, defined as `sum_i |x_{i+1} - x_i|`.

# Arguments

    - `x::AbstractVector`: A vector.
"""
function tv(x::AbstractVector{<:Real})
    return sum(abs.(x[2:end] - x[1:(end - 1)]))
end
Symbolics.@register_symbolic tv(x::AbstractVector) false
add_dcprule(tv, array_domain(RealLine(), 1), Positive, Convex, AnyMono)

"""
    tv(x::AbstractVector{<:AbstractMatrix})

Returns the total variation of `x`, defined as `sum_{i,j} |x_{k+1}[i,j] - x_k[i,j]|`.

# Arguments

    - `x::AbstractVector`: A vector of matrices.
"""
function tv(x::AbstractVector{<:AbstractMatrix})
    return sum(
        map(1:(size(x, 1) - 1)) do i
            map(1:(size(x, 2) - 1)) do j
                norm([x[k][i + 1, j] - x[k][i, j] for k in eachindex(x)])
            end
        end
    )
end
add_dcprule(tv, array_domain(array_domain(RealLine(), 2), 1), Positive, Convex, AnyMono)

add_dcprule(abs, ℂ, Positive, Convex, increasing_if_positive)

# `abs2(x) = |x|²` is a squared norm, so it shares `abs`'s shape: convex,
# nonnegative, and increasing only where its argument is.
add_dcprule(abs2, ℂ, Positive, Convex, increasing_if_positive)

add_dcprule(conj, ℂ, AnySign, Affine, AnyMono)

add_dcprule(exp, RealLine(), Positive, Convex, Increasing)
add_dcprule(exp2, RealLine(), Positive, Convex, Increasing)
add_dcprule(exp10, RealLine(), Positive, Convex, Increasing)
# `expm1` shares `exp`'s curvature but is negative below zero.
add_dcprule(expm1, RealLine(), AnySign, Convex, Increasing)
# `cosh` is even, so it increases only on the nonnegative half line.
add_dcprule(cosh, RealLine(), Positive, Convex, increasing_if_positive)
# `hypot(x, y)` is the Euclidean norm of `(x, y)`: convex and nonnegative, and
# increasing in each argument only where that argument is nonnegative.
add_dcprule(hypot, (RealLine(), RealLine()), Positive, Convex, increasing_if_positive)

"""
    dcprule(::typeof(exp), x)

`exp(X)` on a matrix is the matrix exponential, not the scalar law applied
pointwise: `expm` is neither operator convex nor operator monotone, so
`sum(exp(X))` and `tr(exp(X))` are indefinite even on the SPD cone. The
elementwise `exp.(X)` arrives through `broadcast` and keeps the scalar law via
`elementwise_dcprule`.
"""
function dcprule(::typeof(exp), x)
    SymbolicUtils.symtype(x) <: AbstractArray &&
        return makerule(array_domain(RealLine()), AnySign, UnknownCurvature, AnyMono), (x,)
    return @invoke dcprule(exp::Any, x)
end

Symbolics.@register_symbolic LogExpFunctions.xlogx(x::Real)
add_dcprule(xlogx, RealLine(), AnySign, Convex, AnyMono)

"""
    huber(x, M=1)

Returns the Huber loss function of `x` with threshold `M`.

# Arguments

    - `x::Real`: A Real.
    - `M::Real`: The threshold.
"""
function huber(x::Real, M::Real = 1)
    if M < 0
        throw(DomainError(M, "M must be positive"))
    end

    if abs(x) <= M
        return x^2
    else
        return 2 * M * abs(x) - M^2
    end
end
Symbolics.@register_symbolic huber(x::Real, M::Real)

"""
    dcprule(::typeof(huber), x, M)

Huber is convex in `x`, but for `abs(x) > M` it equals `2M*abs(x) - M^2`, which
is **concave** in `M` (`d²/dM² = -2`). The threshold must therefore be a
constant for the `Convex` certificate to hold.
"""
function dcprule(::typeof(huber), x, M)
    args = (x, M)
    dom = (RealLine(), HalfLine())
    isconstarg(M) ||
        return makerule(dom, AnySign, UnknownCurvature, AnyMono), args
    return makerule(dom, Positive, Convex, increasing_if_positive), args
end
hasdcprule(::typeof(huber)) = true

add_dcprule(imag, ℂ, AnySign, Affine, AnyMono)

"""
    dcprule(::typeof(inv), x)

`1/x` is convex-decreasing and positive on `(0, ∞)`, but it **exists** for every
nonzero `x` and is concave (and negative) on `(-∞, 0)` — e.g. `f(-1) = -1`,
`f(-3) = -1/3`, and the midpoint `f(-2) = -1/2` lies above the chord `-2/3`.
The rule therefore needs `x` proved nonnegative (a scalar `Positive` sign or a
domain inside `[0, ∞)`). Where `x` can reach `0`, `1/x` is `+∞` there, which is
the extended-value convex-decreasing function cvxpy's `inv_pos` uses, so
`inv(sqrt(t))` is convex for `t ≥ 0`. Without that proof the result is
`UnknownCurvature`/`AnySign`. `log` and `sqrt` need no such proof because they
are undefined outside their declared domains.

Symbolics rewrites ordinary `inv(x)` to `/(1, x)`, so the `/` rule usually
covers rewritten forms; this method covers the bare `inv` term (as built by
`perspective` and `Symbolics.term`). Matrix `inv` is convex-decreasing in the
Loewner order on the positive definite cone only, and exists for every
nonsingular matrix (`tr(inv(-t*I))` is concave in `t > 0`), so it is certified
only for an argument proven positive definite.
"""
function dcprule(::typeof(inv), x)
    args = (x,)
    if SymbolicUtils.symtype(x) <: AbstractArray
        return posdef_rule(x, AnySign, Convex, Decreasing)
    end
    rule = _reciprocal_rule(1, x)
    isnothing(rule) && return makerule(RealLine(), AnySign, UnknownCurvature, AnyMono), args
    return makerule(rule...), args
end

# The law of `c/x` (`c ≠ 0`) in `x`. On `x ≥ 0` it is the extended-value
# `c/x` (`+∞`·sign(c) at 0), still convex-decreasing (`c > 0`) or
# concave-increasing (`c < 0`), as cvxpy's `inv_pos`.
function _reciprocal_rule(c, x; elementwise = false)
    elementwise || _is_real_scalar(x) || return nothing
    domain = if known_positive(x)
        HalfLine{Real, :open}()
    elseif (known_nonnegative(x) || elementwise && entrywise_sign(x) == Positive) &&
            !_const_satisfies(x, iszero)
        HalfLine()
    else
        return nothing
    end
    return c > 0 ? (domain, Positive, Convex, Decreasing) :
        (domain, Negative, Concave, Increasing)
end
hasdcprule(::typeof(inv)) = true
add_dcprule(log, HalfLine{Real, :open}(), AnySign, Concave, Increasing)
# `log2`/`log10` are `log` rescaled by a positive constant.
add_dcprule(log2, HalfLine{Real, :open}(), AnySign, Concave, Increasing)
add_dcprule(log10, HalfLine{Real, :open}(), AnySign, Concave, Increasing)

# Matrix-valued atoms (`log`, `inv`, `sqrt` of a symbolic matrix). On Symbolics
# v7 / SymbolicUtils v4 a symbolic matrix unwraps to `BasicSymbolic{SymReal}` —
# the same concrete type as a symbolic scalar — so a `@register_symbolic` macro
# would emit a `f(::BasicSymbolic{SymReal})` method that overwrites SymbolicUtils'
# own scalar `f` and aborts precompilation. Build the matrix term directly off the
# `Arr` wrapper instead via `SymbolicUtils.term`, which leaves the scalar methods
# untouched. Some scalar atoms (e.g. `sqrt`) register a `promote_shape` that
# rejects matrix shapes, which `term` would invoke unless the shape is supplied up
# front, so pass `shape` explicitly.
function matrix_atom(f, A::Symbolics.Arr)
    a = SymbolicUtils.unwrap(A)
    return Symbolics.wrap(
        SymbolicUtils.term(
            f, a; type = SymbolicUtils.symtype(a), shape = SymbolicUtils.shape(a)
        )
    )
end
function matrix_atom(f, A::AbstractMatrix{<:Num})
    a = SymbolicUtils.unwrap.(A)
    return Symbolics.wrap(
        SymbolicUtils.term(f, a; type = Matrix{Real}, shape = map(Base.OneTo, size(A)))
    )
end

# A symbolic matrix–matrix product returns a bare `BasicSymbolic`; re-wrap the
# 2-argument `Arr` product so it reaches the matrix-atom methods below (which
# dispatch on `Arr`), restoring the array shape. This 2-arg method is more
# specific than Symbolics' variadic `*`, so it does not overwrite it.
function Base.:*(x::Symbolics.Arr{<:Any, 2}, y::Symbolics.Arr{<:Any, 2})
    return Symbolics.wrap(SymbolicUtils.unwrap(x) * SymbolicUtils.unwrap(y))
end

# SymbolicUtils v4 gives `log` a matrix-permissive `promote_shape` but leaves
# `sqrt` scalar-only, so rewriting a matrix `sqrt` term (e.g. during the
# analysis walk's `maketerm`) throws "Invalid shapes for sqrt". Add a matrix
# rule for `sqrt`; dispatching on the concrete `ShapeVecT` (rather than the
# `ShapeT` union SymbolicUtils uses) makes this strictly more specific, so it
# extends rather than overwrites the existing method.
function SymbolicUtils.promote_shape(::typeof(sqrt), sh::SymbolicUtils.ShapeVecT)
    (length(sh) == 0 || length(sh) == 2) && return sh
    throw(ArgumentError("Invalid shapes for sqrt: $(sh)."))
end

Base.log(A::Symbolics.Arr) = matrix_atom(log, A)
Base.log(A::Matrix{Num}) = matrix_atom(log, A)
Base.sqrt(A::Symbolics.Arr) = matrix_atom(sqrt, A)

# Operator concave on the PD cone only, though real-valued off it (`tr(log(X))`
# along `[s 1-s; s-1 s]`). No sign: `log(0.01I) ≺ 0`, `sqrt([2 -1; -1 2])[1, 2] < 0`.
function dcprule(::typeof(log), x)
    SymbolicUtils.symtype(x) <: AbstractArray{<:Any, 2} ||
        return @invoke dcprule(log::Any, x)
    return posdef_rule(x, AnySign, Concave, Increasing)
end
function dcprule(::typeof(sqrt), x)
    SymbolicUtils.symtype(x) <: AbstractArray{<:Any, 2} ||
        return @invoke dcprule(sqrt::Any, x)
    return posdef_rule(x, AnySign, Concave, Increasing)
end

add_dcprule(
    kldivergence,
    (array_domain(HalfLine{Real, :open}(), 1), array_domain(HalfLine{Real, :open}(), 1)),
    Positive,
    Convex,
    AnyMono
)

"""
    lognormcdf(x::Real)

Returns the log of the normal cumulative distribution function of `x`.

# Arguments

    - `x::Real`: A Real.
"""
function lognormcdf(x::Real)
    return logcdf(Normal(), x)
end
Symbolics.@register_symbolic lognormcdf(x::Real)
add_dcprule(lognormcdf, RealLine(), Negative, Concave, Increasing)

# `log1p` is negative only on `(-1, 0)`; it is positive on all of `(0, Inf)`, which
# is inside its own declared domain. A `Negative` sign here made
# `increasing_if_positive` hand `abs` a `Decreasing` slot, certifying the strictly
# concave `abs(log1p(a))` (for `a > 0`) as `Convex`.
add_dcprule(log1p, Interval{:open, :open}(-1, Inf), AnySign, Concave, Increasing)

# Symbolics rewrites these three into `log(1 + exp(x))`, `log(exp(x) + exp(y))` and
# `log(exp(x) - 1)`, each `concave of convex` and so uncertifiable as written.
Symbolics.@register_symbolic LogExpFunctions.log1pexp(x::Real)
add_dcprule(LogExpFunctions.log1pexp, RealLine(), Positive, Convex, Increasing)

Symbolics.@register_symbolic LogExpFunctions.logaddexp(x::Real, y::Real)
add_dcprule(
    LogExpFunctions.logaddexp, (RealLine(), RealLine()), AnySign, Convex, Increasing
)

# `logexpm1` inverts `log1pexp`, so it is real only for `x > 0`.
Symbolics.@register_symbolic LogExpFunctions.logexpm1(x::Real)
add_dcprule(LogExpFunctions.logexpm1, HalfLine{Real, :open}(), AnySign, Concave, Increasing)

add_dcprule(max, (RealLine(), RealLine()), AnySign, Convex, Increasing)
add_dcprule(min, (RealLine(), RealLine()), AnySign, Concave, Increasing)

# special cases which depend on arguments:

# The scalar power laws, applied to a scalar base or elementwise to an array one.
# Julia's `^(::Float64, ::Integer)` clamps the exponent to `Int64`, so an even
# `BigInt`/`UInt64` exponent outside that range can evaluate as an odd power.
_integer_power_runtime_exact(i) = typemin(Int64) <= i <= typemax(Int64)
_positive_even_integer_power(i) =
    i isa Real && isinteger(i) && _integer_power_runtime_exact(i) && iseven(i) && i > 0

function power_rule(x, i)
    args = (x, i)
    unknown = makerule(RealLine(), AnySign, UnknownCurvature, AnyMono)
    if !(i isa Real)
        # The power laws below all need a numeric exponent. The remaining case
        # with a DCP curvature is a constant base: `c^g == exp(g*log(c))` is
        # convex for `c > 0`, monotone in the direction of `log(c)`.
        base = constval(x)
        if base isa Real && base > 0
            mono = base > 1 ? Increasing : base < 1 ? Decreasing : AnyMono
            return makerule(RealLine(), Positive, Convex, (AnyMono, mono)), args
        end
        return unknown, args
    end
    if isone(i)
        return makerule(RealLine(), AnySign, Affine, Increasing), args
    elseif iszero(i)
        # `x^0 == 1` for every real `x` in Julia, including `0^0`.
        return makerule(RealLine(), Positive, Affine, AnyMono), args
    elseif _positive_even_integer_power(i)
        # Even positive powers are convex on all of R.
        return makerule(RealLine(), Positive, Convex, increasing_if_positive), args
    elseif isinteger(i) && !_integer_power_runtime_exact(i)
        return unknown, args
    elseif isinteger(i) && isodd(i) && i > 0
        # Odd powers are convex only on `[0, ∞)` but also exist for x < 0, so
        # the domain cannot be assumed; require an established-nonnegative base.
        known_nonnegative(x) || return unknown, args
        return makerule(HalfLine(), Positive, Convex, Increasing), args
    elseif i >= 1
        # Non-integer `i ≥ 1` throws `DomainError` for x < 0, so the domain is
        # where the real function exists (log / sqrt convention).
        return makerule(HalfLine(), Positive, Convex, Increasing), args
    elseif i > 0 && i < 1
        return makerule(HalfLine(), Positive, Concave, Increasing), args
    elseif i < 0
        # Convex-decreasing on `(0, ∞)`. Integer exponents also exist for x < 0,
        # where `x^-1` is concave and `x^-2` is not convex across 0, so they need
        # an established-positive base; non-integer ones throw `DomainError` there.
        if isinteger(i)
            known_positive(x) || return unknown, args
            return makerule(HalfLine{Real, :open}(), Positive, Convex, Decreasing), args
        else
            return makerule(HalfLine{Float64, :closed}(), Positive, Convex, Decreasing), args
        end
    end
    return unknown, args
end

function dcprule(::typeof(^), x::Symbolic, i)
    # A literal exponent is wrapped as a constant `BasicSymbolic`, so
    # `isinteger`/`isone`/comparisons in `power_rule` would operate on a symbolic
    # and error; `constval` unwraps it to the underlying number (identity for an
    # already-numeric exponent).
    i = constval(i)
    # A matrix power is a different function from the scalar power laws:
    # `tr(X^2)` for an unconstrained `X` is indefinite (it contains cross terms
    # `X[i,j]*X[j,i]`), so "even integer power is convex" would certify a
    # non-convex expression. An elementwise power is not this case; it reaches
    # `power_rule` through the `broadcast` rule instead.
    if SymbolicUtils.symtype(x) <: AbstractArray
        return makerule(array_domain(RealLine()), AnySign, UnknownCurvature, AnyMono), (x, i)
    end
    return power_rule(x, i)
end
dcprule(::typeof(Base.literal_pow), f, x...) = dcprule(^, x...)

"""
    dcprule(::typeof(/), num, den)

`/` is bilinear in the same sense as `*`, so it is DCP only when one side is
constant. A nonzero constant denominator is an affine rescaling, flipping
curvature and sign when it is negative.

A constant numerator is the `inv` atom: `c/x` is convex-decreasing for `c > 0`
and concave-increasing for `c < 0` on `x ≥ 0` (see the `inv` rule), so the
scalar denominator must be proved nonnegative. `1/x` exists for every nonzero
`x` and is concave below zero: `f(-1) = -1`, `f(2) = 0.5`, and the midpoint
`f(0.5) = 2` lies above the chord `-0.25`.

Symbolics rewrites `inv(x)` to `/(1, x)` and `x^-n` to `/(1, x)^n`, so this rule
is also what gives those their curvature.
"""
function dcprule(::typeof(/), num, den)
    args = (num, den)
    nv = constval(num)
    dv = constval(den)
    unknown = makerule((RealLine(), RealLine()), AnySign, UnknownCurvature, AnyMono)
    if dv isa Number
        iszero(dv) && return unknown, args
        mono = dv > 0 ? Increasing : Decreasing
        return makerule(
                (RealLine(), RealLine()), entrywise_mul_sign(args), Affine, (mono, AnyMono)
            ),
            args
    end
    nv isa Real && !iszero(nv) || return unknown, args
    rule = _reciprocal_rule(nv, den)
    isnothing(rule) && return unknown, args
    domain, sign, curv, mono = rule
    return makerule((RealLine(), domain), sign, curv, (AnyMono, mono)), args
end
hasdcprule(::typeof(/)) = true

function domain_inside(d, halfline)
    ed = element_domain(d)
    ed === nothing && return false
    return try
        issubset(ed, halfline)
    catch e
        e isa MethodError ? false : rethrow()
    end
end

is_positive_domain(d) = domain_inside(d, HalfLine{Real, :open}())

_vardomain_inside(x, halfline) =
    _has_vardomain(x) && domain_inside(getmetadata(x, VarDomain), halfline)

function is_array_expr(x)
    x isa AbstractArray && return true
    u = unwrap(x)
    constval(u) isa AbstractArray && return true
    SymbolicUtils.symtype(u) <: AbstractArray && return true
    is_loewner_matrix_term(u) && return true
    return iscall(u) && operation(u) in (
        +, -, *, broadcast, conjugation, adjoint, transpose,
        scalar_mat, inv, affine_map, hadamard_product,
    ) && any(is_array_expr, arguments(u))
end

# Geodesic matrix atoms (`adjoint`, `inv`, `conjugation`, ...) record PSD cone
# signs in `Sign`, so array rules must derive entrywise signs without trusting a
# matrix call's `getsign`.
function entrywise_sign(x)::Sign
    if x isa AbstractArray
        isempty(x) && return AnySign
        all(y -> entrywise_sign(y) == Negative, x) && return Negative
        all(y -> entrywise_sign(y) == Positive, x) && return Positive
        return AnySign
    end
    x = unwrap(x)
    v = constval(x)
    v isa Real && return getsign(v)
    if v isa AbstractArray
        isconstarg(x) && !isempty(v) || return AnySign
        return getsign(map(constval, v))
    end
    (_vardomain_inside(x, HalfLine{Real, :open}()) || _vardomain_inside(x, HalfLine())) &&
        return Positive
    is_array_expr(x) || return getsign(x)
    issym(x) && return getsign(x)
    iscall(x) || return AnySign
    f, args = operation(x), arguments(x)
    if f === SymbolicUtils.array_literal
        els = @view args[2:end]
        isempty(els) && return AnySign
        all(y -> entrywise_sign(y) == Negative, els) && return Negative
        all(y -> entrywise_sign(y) == Positive, els) && return Positive
        return AnySign
    end
    if f === broadcast
        g, xs = constval(args[1]), @view args[2:end]
        g === (+) && return entrywise_add_sign(xs)
        if g === (-)
            length(xs) == 1 || return AnySign
            s = entrywise_sign(xs[1])
            return s == Positive ? Negative : s == Negative ? Positive : AnySign
        end
        Symbol(g) == :* && return entrywise_mul_sign(xs)
        hasdcprule(g) || return AnySign
        s = elementwise_dcprule(g, xs...)[1].sign
        return s isa Sign ? s : AnySign
    end
    if f isa SymbolicUtils.Mapper
        hasdcprule(f.f) || return AnySign
        s = elementwise_dcprule(f.f, args...)[1].sign
        return s isa Sign ? s : AnySign
    end
    f === (+) && return entrywise_add_sign(args)
    f === getindex && return entrywise_sign(args[1])
    f in (adjoint, transpose, vec, cumsum, diag, reshape) && return entrywise_sign(args[1])
    f in (hcat, vcat) && return entrywise_add_sign(args)
    f === (*) && return entrywise_mul_sign(args)
    return AnySign
end

function entrywise_add_sign(args)
    isempty(args) && return AnySign
    all_neg = true
    all_pos = true
    for a in args
        s = entrywise_sign(a)
        s == AnySign && return AnySign
        s == Negative ? (all_pos = false) : (all_neg = false)
    end
    return all_neg ? Negative : all_pos ? Positive : AnySign
end

function entrywise_mul_sign(args)
    neg_count = 0
    for a in args
        s = entrywise_sign(a)
        s == AnySign && return AnySign
        s == Negative && (neg_count += 1)
    end
    return isodd(neg_count) ? Negative : Positive
end

_is_real_scalar(x::Real) = true
function _is_real_scalar(x)
    return try
        SymbolicUtils.symtype(x isa Num ? unwrap(x) : x) <: Real
    catch e
        e isa MethodError ? false : rethrow()
    end
end

function _const_satisfies(x, pred)
    v = constval(x)
    return v isa Real && pred(v)
end

# Elementwise `x ≥ 0`. A `Positive` sign proves this only for scalars: on a
# matrix it can mean Loewner PSD (`inv(X)`/`X'` under
# `SymmetricPositiveDefinite`), whose off-diagonal entries may be negative.
function known_nonnegative(x; strict_proof::Union{Nothing, Bool} = nothing)
    ctx = current_fold_ctx()
    ctx === nothing && return _known_nonnegative(x, strict_proof)
    return get!(() -> _known_nonnegative(x, strict_proof), ctx.nonnegative, x)
end

function _known_nonnegative(x, strict_proof)
    _const_satisfies(x, >=(0)) && return true
    _is_real_scalar(x) && getsign(x) == Positive && return true
    (strict_proof === nothing ? known_positive(x) : strict_proof) && return true
    _vardomain_inside(x, HalfLine()) && return true
    iscall(x) && SymbolicUtils.symtype(x) <: AbstractArray{<:Real} || return false
    f, args = operation(x), arguments(x)
    if f === broadcast && length(args) == 3 && constval(args[1]) === (^)
        return SymbolicUtils.symtype(args[2]) <: Union{Real, AbstractArray{<:Real}} &&
            _positive_even_integer_power(constval(args[3]))
    end
    g = if f === broadcast && length(args) == 2
        constval(first(args))
    elseif f isa SymbolicUtils.Mapper && length(args) == 1
        f.f
    else
        return false
    end
    return g === abs || g === abs2 || g === sqrt || g === norm
end

# `Positive` means nonnegative, so strict positivity (needed by `invprod`,
# `perspective`, …) is derived only from constants, open-half-line domains and
# operations that preserve it. This is elementwise for arrays.
function known_positive(x)
    ctx = current_fold_ctx()
    ctx === nothing && return _known_positive(x)
    return get!(() -> _known_positive(x), ctx.positive, x)
end

function _known_positive(x)
    x isa AbstractArray && return !isempty(x) && all(known_positive, x)
    x = unwrap(x)
    v = constval(x)
    v isa Real && return isfinite(v) && v > 0
    if v isa AbstractArray
        return isconstarg(x) && !isempty(v) && all(y -> known_positive(constval(y)), v)
    end
    _has_vardomain(x) && return is_positive_domain(getmetadata(x, VarDomain))
    iscall(x) || return false
    f, args = operation(x), arguments(x)
    if f in (getindex, adjoint, transpose, vec, cumsum, diag, reshape)
        return known_positive(args[1])
    elseif f in (hcat, vcat)
        return all(known_positive, args)
    elseif f === SymbolicUtils.array_literal
        return !isempty(@view args[2:end]) && all(known_positive, @view args[2:end])
    elseif f === (*)
        # A contraction over an empty dimension is zero even for positive factors.
        nonempty(a) = (s = known_size(a); s !== nothing && all(>(0), s))
        return all(nonempty, args) && _positive_product(args)
    elseif f === broadcast
        return _positive_elementwise(constval(first(args)), args[2:end], true)
    elseif f === invprod
        return length(args) == 1 && known_positive(first(args))
    elseif f === (/) && length(args) == 2
        return all(_is_real_scalar, args) && all(known_positive, args)
    end
    return _positive_elementwise(f, args)
end

function _affine_nneg_shift_positive(args)
    saw_pos = false
    for a in args
        if _const_satisfies(a, >(0)) || known_positive(a)
            saw_pos = true
        elseif !known_nonnegative(a; strict_proof = false)
            return false
        end
    end
    return saw_pos
end

function _positive_product(args)
    saw_pos = false
    for a in args
        if _const_satisfies(a, >(0))
            continue
        elseif known_positive(a)
            saw_pos = true
        else
            return false
        end
    end
    return saw_pos
end

function _positive_elementwise(f, args, broadcasted = false)
    f === (+) && return _affine_nneg_shift_positive(args)
    f === (*) && return _positive_product(args)
    f === min && return !isempty(args) && all(known_positive, args)
    f === max && return any(known_positive, args)
    isempty(args) && return false
    x = first(args)
    # Unbroadcast, these names are matrix functions on an array argument.
    T = SymbolicUtils.symtype(x)
    (T <: Real || broadcasted && T <: AbstractArray{<:Real}) || return false
    f === (/) && return broadcasted && all(known_positive, args)
    if f === exp || f === exp2 || f === exp10 || f === LogExpFunctions.log1pexp
        return length(args) == 1
    elseif f === sqrt || f === inv
        return length(args) == 1 && known_positive(x)
    elseif f === (^)
        return length(args) == 2 && constval(args[2]) isa Real && known_positive(x)
    end
    return false
end

hasdcprule(::typeof(^)) = true

"""
    known_posdef(X)

Whether the matrix expression `X` is proven positive definite: a constant
matrix passing the exact `pd_constant`, a symbolic matrix declared with
`VarDomain` metadata `semidefinite_domain()` / `definite_domain()` (both are the
`isposdef` test), a positive constant multiple, sum or transpose of proven ones.
Anything else is unproven, and the matrix atoms that need it degrade to
`UnknownCurvature`.
"""
function known_posdef(x)
    x = unwrap(x)
    constval(x) isa AbstractMatrix && return pd_constant(x)
    _has_vardomain(x) && return is_posdef_domain(getmetadata(x, VarDomain))
    iscall(x) || return false
    f, args = linear_op(x)
    f === (+) && return all(known_posdef, args)
    f in (adjoint, transpose) && return known_posdef(args[1])
    if f === (*)
        mats = filter(a -> !(constval(a) isa Number), args)
        length(mats) == 1 || return false
        return all(a -> a === mats[1] || constval(a) > 0, args) && known_posdef(mats[1])
    end
    return false
end

"""
    known_symmetric(X)

Whether the matrix expression `X` is proven symmetric: an exactly symmetric
constant, a proven positive definite matrix, a leaf declared `symmetric_domain()`,
an assembled matrix with mirrored entries, `A + A'`, `A'A`, `A*A'`, or a scalar
multiple, sum or transpose of proven ones.
"""
function known_symmetric(x)
    x = unwrap(x)
    v = constval(x)
    if v isa AbstractMatrix
        isconstarg(x) || return false
        m = map(constval, v)
        return size(m, 1) == size(m, 2) && m == transpose(m)
    end
    known_posdef(x) && return true
    _has_vardomain(x) && return getmetadata(x, VarDomain) === symmetric_domain()
    iscall(x) || return false
    f, args = linear_op(x)
    f in (adjoint, transpose) && return known_symmetric(args[1])
    f === (+) && return all(known_symmetric, args) || transpose_pair(args)
    if f === (*)
        mats = filter(a -> !(constval(a) isa Number), args)
        length(mats) == 1 && return known_symmetric(mats[1])
        return length(args) == 2 && transpose_pair(args)
    end
    f === SymbolicUtils.array_literal && return mirrored_literal(args)
    return false
end

# A matrix plus a constant matrix or a scalar times a matrix traces to `broadcast`.
function linear_op(x)
    f, args = operation(x), arguments(x)
    f === broadcast && constval(args[1]) in (+, *) && return constval(args[1]), args[2:end]
    return f, args
end

is_transpose_of(a, b) =
    iscall(a) && operation(a) in (adjoint, transpose) && isequal(arguments(a)[1], b)
transpose_pair(args) = length(args) == 2 &&
    (is_transpose_of(args[1], args[2]) || is_transpose_of(args[2], args[1]))

function mirrored_literal(args)
    sz = constval(args[1])
    (length(sz) == 2 && sz[1] == sz[2]) || return false
    n, el = sz[1], args[2:end]
    return all(isequal(el[i + (j - 1) * n], el[j + (i - 1) * n]) for i in 1:n, j in 1:n)
end

# Exact LDLᵀ: `[5.0 11; 11 24.2]` passes float `isposdef` but has det -2⁻⁴⁸.
pd_constant(B) = exact_semidefinite(B, true)

function exact_semidefinite(B, strict::Bool)
    real_constant_matrix(B) || return false
    Bv = map(constval, constval(B))
    all(x -> x isa Union{Integer, Rational, AbstractFloat}, Bv) || return false
    size(Bv, 1) == size(Bv, 2) || return false
    A = Matrix{Rational{BigInt}}(Bv)
    A == transpose(A) || return false
    while !isempty(A)
        d = diag(A)
        any(<(0), d) && return false
        k = argmax(d)
        p = A[k, k]
        iszero(p) && return !strict && iszero(A)
        r = [1:(k - 1); (k + 1):size(A, 1)]
        a = A[r, k]
        A = A[r, r] - a * transpose(a) / p
    end
    return true
end

function real_constant_matrix(B)
    isconstarg(B) || return false
    Bv = constval(B)
    return Bv isa AbstractMatrix && all(x -> (y = constval(x); y isa Real && isfinite(y)), Bv)
end

function posdef_rule(X, sign, curvature, monotonicity)
    dom = definite_domain()
    known_posdef(X) || return makerule(dom, AnySign, UnknownCurvature, AnyMono), (X,)
    return makerule(dom, sign, curvature, monotonicity), (X,)
end

add_dcprule(real, ℂ, AnySign, Affine, Increasing)

function rel_entr(x::Real, y::Real)
    if x < 0 || y < 0
        throw(DomainError((x, y), "x and y must be positive"))
    end
    if x == 0
        return 0
    end
    return x * log(x / y)
end
Symbolics.@register_symbolic rel_entr(x::Real, y::Real)
add_dcprule(
    rel_entr,
    (HalfLine{Real, :open}(), HalfLine{Real, :open}()),
    AnySign,
    Convex,
    (AnyMono, Decreasing)
)

add_dcprule(sqrt, HalfLine(), Positive, Concave, Increasing)

Symbolics.@register_symbolic LogExpFunctions.xexpx(x::Real)

"""
    dcprule(::typeof(xexpx), x)

`x*exp(x)` is convex only on `[-2, Inf)`: at `x = -4` the second difference is
`-0.0366`, at `x = -3` it is `-0.0498`, and the inflection sits exactly at `-2`.
So unlike `log` or `sqrt`, this atom **exists** outside its declared domain and is
concave there — the same shape that made `/` establish its precondition rather
than assume it, rather than the `log`/`sqrt` case where the declared domain is
only where the function is defined at all.

Registering it unguarded would have been a false certificate the moment the atom
became reachable: until this rule existed `xexpx(s)` traced to `*` and degraded,
which is the only reason the unenforced domain never bit.
"""
function dcprule(::typeof(xexpx), x)
    args = (x,)
    known_nonnegative(x) || entrywise_sign(x) == Positive ||
        return makerule(RealLine(), AnySign, UnknownCurvature, AnyMono), args
    return makerule(HalfLine(), Positive, Convex, Increasing), args
end
hasdcprule(::typeof(xexpx)) = true

dcprule(::typeof(conv), args...) = multilinear_rule(array_domain(RealLine(), 1), args)
hasdcprule(::typeof(conv)) = true

add_dcprule(cumsum, array_domain(RealLine()), AnySign, Affine, Increasing)

add_dcprule(diagm, array_domain(RealLine(), 1), AnySign, Affine, Increasing)

add_dcprule(diag, array_domain(RealLine(), 2), AnySign, Affine, Increasing)

add_dcprule(diff, array_domain(RealLine()), AnySign, Affine, Increasing)

add_dcprule(hcat, array_domain(array_domain(RealLine(), 1), 1), AnySign, Affine, Increasing)

dcprule(::typeof(kron), args...) = multilinear_rule(array_domain(RealLine(), 2), args)
hasdcprule(::typeof(kron)) = true

add_dcprule(reshape, array_domain(RealLine(), 2), AnySign, Affine, Increasing)

add_dcprule(tril, array_domain(RealLine(), 2), AnySign, Affine, Increasing)

add_dcprule(triu, array_domain(RealLine(), 2), AnySign, Affine, Increasing)

add_dcprule(vec, array_domain(RealLine(), 2), AnySign, Affine, Increasing)

add_dcprule(vcat, array_domain(array_domain(RealLine(), 1), 1), AnySign, Affine, Increasing)

"""
    elementwise_dcprule(f, args...)

The rule for `f` applied elementwise, as under a broadcast. Defaults to `f`'s own
rule. Atoms that mean something different on a matrix than pointwise — `^` is a
matrix power, `exp` is the matrix exponential — guard against the matrix meaning
in `dcprule` and restore the scalar law here.
"""
elementwise_dcprule(f, args...) = dcprule(f, args...)
elementwise_dcprule(::typeof(^), x, i) = power_rule(x, constval(i))
elementwise_dcprule(::typeof(exp), x) = @invoke dcprule(exp::Any, x)
elementwise_dcprule(::typeof(log), x) = @invoke dcprule(log::Any, x)
elementwise_dcprule(::typeof(sqrt), x) = @invoke dcprule(sqrt::Any, x)
function elementwise_dcprule(::typeof(inv), x)
    rule = _reciprocal_rule(1, x; elementwise = true)
    isnothing(rule) && return makerule(RealLine(), AnySign, UnknownCurvature, AnyMono), (x,)
    return makerule(rule...), (x,)
end
function elementwise_dcprule(::typeof(/), num, den)
    nv = constval(num)
    nv isa Real && !iszero(nv) && !(constval(den) isa Number) || return dcprule(/, num, den)
    rule = _reciprocal_rule(nv, den; elementwise = true)
    isnothing(rule) && return dcprule(/, num, den)
    domain, sign, curv, mono = rule
    return makerule((RealLine(), domain), sign, curv, (AnyMono, mono)), (num, den)
end

"""
    dcprule(::typeof(broadcast), f, x...)

A broadcast carries its function as the first argument, so the rule is the one
`f` has when applied elementwise. Two cases are not a rule lookup: `*` has no
table entry (it is special-cased by the multiplication helpers, which pick out
the constant factor and flip the curvature on a negative one), and a broadcasted
function with no rule at all must degrade to `UnknownCurvature` rather than fail
the lookup.
"""
function dcprule(::typeof(broadcast), f, x...)
    # The broadcasted function is wrapped as a constant symbolic (e.g.
    # `broadcast(exp, z)` carries a symbolic `exp`); `constval` recovers the
    # underlying function (identity for a plain function).
    g = constval(f)
    if Symbol(g) == :*
        # Monotonicity in the non-constant factor is the direction of the
        # constant one, so that the composition check downstream reproduces the
        # flip `mul_curvature` has already applied.
        s = const_factor_sign(x)
        mono = s == Negative ? Decreasing : s == Positive ? Increasing : AnyMono
        return makerule(
                array_domain(RealLine()),
                entrywise_mul_sign(x),
                mul_curvature(x; elementwise = true),
                mono
            ),
            x
    end
    hasdcprule(g) || return no_rule(array_domain(RealLine()), x)
    return elementwise_dcprule(g, x...)
end
hasdcprule(::typeof(broadcast)) = true

# add_dcprule(broadcast, (function_domain, array_domain(RealLine())), AnySign, Affine, (AnyMono, AnyMono))

add_dcprule(Base.adjoint, array_domain(RealLine(), 1), AnySign, Affine, Increasing)
# `Base.transpose`, not `LinearAlgebra.transpose`: on Julia 1.13 the owner is
# `Base` and the name is no longer public in `LinearAlgebra`, exactly as for
# `adjoint` just above. They are the same function on every supported version.
add_dcprule(Base.transpose, array_domain(RealLine(), 1), AnySign, Affine, Increasing)

function dcprule(::typeof(Base.getindex), x, idxs...)
    args = (x, idxs...)
    s = known_nonnegative(x) ? Positive : AnySign
    return makerule(array_domain(RealLine(), 1), s, Affine, AnyMono), args
end
hasdcprule(::typeof(Base.getindex)) = true

# On Symbolics v7 / SymbolicUtils v4, reductions and maps over symbolic arrays
# trace to `SymbolicUtils.Mapreducer`/`SymbolicUtils.Mapper` operations rather
# than to `sum`/`map` themselves, so the static rule table never sees them.
# A plain sum — `mapreduce(identity, add_sum, x)`
# for any `dims`/`init` — delegates to the registered `sum` rule (an `init`
# only shifts by a constant, which preserves the affine composition), and
# `map(f, xs...)` delegates to `f`'s rule exactly like `broadcast`.
hasdcprule(::SymbolicUtils.Mapreducer{typeof(identity), typeof(Base.add_sum)}) = true
function dcprule(
        ::SymbolicUtils.Mapreducer{typeof(identity), typeof(Base.add_sum)}, args...
    )
    return dcprules_dict[sum][1], args
end

# `maximum`/`minimum` over a symbolic array reduce with `max`/`min`, so they
# trace to `Mapreducer{identity, max}` / `Mapreducer{identity, min}` and, like
# `sum`, never reach the `maximum`/`minimum` rules directly. Reducing over any
# `dims` preserves the convex-increasing / concave-increasing curvature, so
# delegate to the registered rule regardless of `dims`/`init`.
hasdcprule(::SymbolicUtils.Mapreducer{typeof(identity), typeof(max)}) = true
function dcprule(::SymbolicUtils.Mapreducer{typeof(identity), typeof(max)}, args...)
    return dcprules_dict[maximum][1], args
end

hasdcprule(::SymbolicUtils.Mapreducer{typeof(identity), typeof(min)}) = true
function dcprule(::SymbolicUtils.Mapreducer{typeof(identity), typeof(min)}, args...)
    # Through `dcprule` rather than the rule table, so the Loewner-order guard
    # applies — `minimum(sqrt(X))` reaches the reducer, never `minimum` itself.
    return dcprule(minimum, args...)
end

hasdcprule(op::SymbolicUtils.Mapper) = hasdcprule(op.f)
# `map` applies `op.f` elementwise, so it takes the elementwise rule for the same
# reason `broadcast` does.
dcprule(op::SymbolicUtils.Mapper, args...) = elementwise_dcprule(op.f, args...)

# A matrix or vector assembled from scalar expressions (`[u[1] u[2]; u[2] u[3]]`)
# traces to a `SymbolicUtils.array_literal` term whose first argument is the size
# tuple and whose remaining arguments are the elements in column-major order.
# Assembling an array is a linear map of its elements, so the construction is
# affine and monotonically increasing in each of them; without this rule the
# assembled matrix carries no curvature, which in turn blocks every atom taking a
# matrix argument (`logdet`, `eigmax`, ...) from composing.
add_dcprule(
    SymbolicUtils.array_literal, array_domain(RealLine()), AnySign, Affine, Increasing
)
