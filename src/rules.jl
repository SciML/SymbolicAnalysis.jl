"""
    Sign

Sign classification propagated by the DCP analyzer.

# Values

- `Positive`: the expression is known to be positive.
- `Negative`: the expression is known to be negative.
- `AnySign`: no sign restriction is known.

These values are accepted by [`add_dcprule`](@ref) and are returned by
`AnalysisResult.sign`.
"""
@enum Sign Positive Negative AnySign

"""
    Curvature

Euclidean curvature classification propagated by the DCP analyzer.

# Values

- `Convex`: the expression is convex.
- `Concave`: the expression is concave.
- `Affine`: the expression is both convex and concave.
- `UnknownCurvature`: no supported curvature rule applies.

These values are accepted by [`add_dcprule`](@ref) and are returned by
`AnalysisResult.curvature`.
"""
@enum Curvature Convex Concave Affine UnknownCurvature

"""
    Monotonicity

Monotonicity classification for an argument of a DCP atom.

# Values

- `Increasing`: the atom is nondecreasing in the argument.
- `Decreasing`: the atom is nonincreasing in the argument.
- `AnyMono`: the atom's monotonicity is unrestricted for the rule.

These values are accepted by [`add_dcprule`](@ref).
"""
@enum Monotonicity Increasing Decreasing AnyMono

# Symbolics v7 wraps numeric literals (multiplication coefficients, exponents,
# broadcasted functions, ...) as constant `BasicSymbolic`s, so a plain
# `arg isa Number` test no longer recognises them. `Symbolics.value` collapses a
# wrapped constant back to its underlying value (identity on already-unwrapped
# values), so use it before any `isa Number` dispatch.
constval(x) = Symbolics.value(x)

# Whether an argument is a constant rather than something to optimize over.
# Bilinear atoms (`dot`, `dotsort`, `quad_form`, `huber`'s threshold) are convex
# only in that case, and the static rule table has no way to say so.
# A constant array arrives as a wrapped `Matrix`/`Vector` — neither `issym` nor
# `iscall` — while a symbolic one arrives as an `array_literal` call, so the test
# has to look through `constval` rather than at the node kind.
function isconstarg(x)
    v = constval(x)
    v isa Number && return true
    v isa AbstractArray && return all(y -> constval(y) isa Number, v)
    return false
end

struct CustomDomain{T} <: Domain{T}
    in::Function
end

Base.in(x, c::CustomDomain) = c.in(x)
# Disambiguate against Symbolics' `in(::Num/::Symbolic, ::Domain)`, since
# `CustomDomain <: Domain` makes the symbolic-variable calls match both methods.
# `InDomainSymbolic` matches Symbolics' own dispatch type so these remain strictly
# more specific (no ambiguity).
Base.in(x::Union{Symbolics.Num, InDomainSymbolic}, c::CustomDomain) = c.in(x)
Base.in(x::NTuple{N, Union{Symbolics.Num, InDomainSymbolic}}, c::CustomDomain) where {N} = c.in(x)

function array_domain(element_domain)
    return CustomDomain{AbstractArray}() do xs
        all(in(element_domain), xs)
    end
end

function array_domain(element_domain, N)
    return CustomDomain{AbstractArray{<:Any, N}}() do xs
        ndims(xs) == N && all(in(element_domain), xs)
    end
end

"""
    symmetric_domain()

`VarDomain` value for a symbolic matrix declared symmetric (`issymmetric`).
Attach it with `SymbolicUtils.setmetadata(X, SymbolicAnalysis.VarDomain,
symmetric_domain())` to unlock the `eigmax`/`eigmin` rules, which otherwise
need a provably symmetric argument; see [`known_symmetric`](@ref).

# Examples

```jldoctest
julia> using SymbolicAnalysis, Symbolics, SymbolicUtils, LinearAlgebra

julia> @variables X[1:3, 1:3];

julia> Xs = setmetadata(X, SymbolicAnalysis.VarDomain, SymbolicAnalysis.symmetric_domain());

julia> analyze(eigmax(Xs)).curvature
Convex::Curvature = 0
```
"""
function symmetric_domain()
    return CustomDomain{AbstractArray{<:Any, 2}}(issymmetric)
end

"""
    semidefinite_domain()

`VarDomain` value for a symbolic matrix declared positive definite
(`isposdef`); the same test as [`definite_domain`](@ref). Attach it with
`SymbolicUtils.setmetadata(X, SymbolicAnalysis.VarDomain,
semidefinite_domain())` to unlock the matrix atoms restricted to the positive
definite cone (`logdet`, `trinv`, `matrix_frac`, the matrix `inv`/`log`/`sqrt`);
see [`known_posdef`](@ref).

# Examples

```jldoctest
julia> using SymbolicAnalysis, Symbolics, SymbolicUtils, LinearAlgebra

julia> @variables X[1:3, 1:3];

julia> Xd = setmetadata(X, SymbolicAnalysis.VarDomain, SymbolicAnalysis.semidefinite_domain());

julia> analyze(logdet(Xd) - tr(Xd)).curvature
Concave::Curvature = 1
```
"""
function semidefinite_domain()
    return CustomDomain{AbstractArray{<:Any, 2}}(isposdef) #not semi so needs to change
end

function negsemidefinite_domain()
    return CustomDomain{AbstractArray{<:Any, 2}}(isposdef ∘ -) #not semi so needs to change
end

"""
    definite_domain()

`VarDomain` value for a symbolic matrix declared positive definite
(`isposdef`); the same test as [`semidefinite_domain`](@ref). Attach it with
`SymbolicUtils.setmetadata(X, SymbolicAnalysis.VarDomain,
definite_domain())` to unlock the matrix atoms restricted to the positive
definite cone (`logdet`, `trinv`, `matrix_frac`, the matrix `inv`/`log`/`sqrt`);
see [`known_posdef`](@ref).

# Examples

```jldoctest
julia> using SymbolicAnalysis, Symbolics, SymbolicUtils, LinearAlgebra

julia> @variables X[1:3, 1:3];

julia> Xd = setmetadata(X, SymbolicAnalysis.VarDomain, SymbolicAnalysis.definite_domain());

julia> analyze(logdet(Xd) - tr(Xd)).curvature
Concave::Curvature = 1
```
"""
function definite_domain()
    return CustomDomain{AbstractArray{<:Any, 2}}(isposdef)
end

function negdefinite_domain()
    return CustomDomain{AbstractArray{<:Any, 2}}(isposdef ∘ -)
end

function function_domain()
    return CustomDomain{Function}(x -> typeassert(x, Function))
end

function increasing_if_positive(x)
    sign = entrywise_sign(x)
    return sign == AnySign ? AnyMono : sign == Positive ? Increasing : Decreasing
end

"""
    DCPRule

Immutable descriptor for a registered Euclidean DCP atom rule. Fields are
concretely typed so rule-table lookups do not box through `Any`.

`sign` / `curvature` are ordinarily [`Sign`](@ref) / [`Curvature`](@ref); a
small number of atoms (e.g. `perspective`) store callable placeholders instead,
matching the historical NamedTuple storage.
"""
struct DCPRule
    domain::Any
    sign::Union{Sign, Function}
    curvature::Union{Curvature, Function}
    monotonicity::Any
end

# Identity-keyed so function objects used as atom keys resolve without hashing
# through `Any`. Every entry is a `Vector{DCPRule}` — one rule for most atoms,
# several when distinct domains are registered for the same operation.
const dcprules_dict = IdDict{Any, Vector{DCPRule}}()

"""
    add_dcprule(f, domain, sign, curvature, monotonicity)

Register a Euclidean disciplined-convex-programming (DCP) rule for the
symbolic atom `f`. This is the extension point for packages that add a new
symbolic atom whose sign, curvature, and argument monotonicity are known.

Register the symbolic operation with `Symbolics.@register_symbolic` before
registering its DCP rule. The function object passed to `add_dcprule` must be
the same operation stored in the symbolic term.

# Arguments

- `f`: function used as the operation of the symbolic atom.
- `domain`: a `DomainSets.Domain` for a single argument, or a tuple of domains
  for a multi-argument atom. Domain checks use `VarDomain` metadata when it is
  attached to the symbolic arguments.
- `sign::Sign`: sign guaranteed by the atom on its declared domain.
- `curvature::Curvature`: Euclidean curvature of the atom.
- `monotonicity`: one [`Monotonicity`](@ref) value, a tuple with one value per
  argument, or a function that computes the value from an argument. A single
  value applies to every argument.

# Returns

The registered rule descriptor. Registering another rule for the same
function appends a descriptor so that distinct domains can be supported.

# Examples

```jldoctest
julia> using SymbolicAnalysis, Symbolics, DomainSets

julia> test_atom(x) = x;

julia> @register_symbolic test_atom(x)

julia> SymbolicAnalysis.add_dcprule(
           test_atom, RealLine(), SymbolicAnalysis.Positive,
           SymbolicAnalysis.Convex, SymbolicAnalysis.Increasing
       );

julia> @variables x;

julia> analyze(test_atom(x)).curvature == SymbolicAnalysis.Convex
true
```

This registration hook is public for packages extending SymbolicAnalysis. The
rule dictionaries and the `dcprule` dispatch function are implementation
details and should not be accessed directly.
"""
function add_dcprule(f, domain, sign, curvature, monotonicity)
    if !(monotonicity isa Tuple)
        monotonicity = (monotonicity,)
    end
    rule = makerule(domain, sign, curvature, monotonicity)
    if haskey(dcprules_dict, f)
        push!(dcprules_dict[f], rule)
        return dcprules_dict[f]
    else
        return dcprules_dict[f] = DCPRule[rule]
    end
end

function makerule(domain, sign, curvature, monotonicity)
    return DCPRule(domain, sign, curvature, monotonicity)
end

hasdcprule(f::Function) = haskey(dcprules_dict, f)
hasdcprule(f) = false

# Only symbolic leaves can carry a `VarDomain`, and `arguments` always yields
# `BasicSymbolic`s, so a plain type guard replaces the former
# `Symbolics.hasmetadata(::Union{Real, AbstractArray{<:Real}}, args...) = false`
# pirate and is strictly more robust (false for any non-symbolic argument).
_has_vardomain(x) = (x isa Union{Num, Symbolic}) && hasmetadata(x, VarDomain)

# Domain matching for rule selection. `ℂ` is how an atom that is unrestricted on
# the reals is spelled (`abs`, `conj`, `real`, `imag`), but DomainSets cannot
# decide `issubset(::HalfLine, ::ComplexNumbers)` — it answers `false` for some
# element types and throws a `MethodError` for others — so a real argument domain
# always matches it. Any other incomparable pair degrades to "no match".
function element_domain(d::CustomDomain)
    return hasproperty(d.in, :element_domain) ? element_domain(d.in.element_domain) : nothing
end
element_domain(d) = d

function subdomain(argdomain, ruledomain)
    ruledomain === ℂ && return true
    is_posdef_domain(argdomain) && is_real_array_domain(ruledomain) && return true
    ae, re = element_domain(argdomain), element_domain(ruledomain)
    (ae === nothing || re === nothing) && return false
    return try
        issubset(ae, re)
    catch e
        e isa MethodError ? false : rethrow()
    end
end

# Both PD domains are the same `isposdef` predicate, so `===` identifies them.
# DomainSets cannot order `CustomDomain`s; rank is unchecked because `adjoint`
# and `getindex` declare `array_domain(ℝ, 1)` but take matrices.
is_posdef_domain(d) = d === definite_domain()

function is_real_array_domain(d)
    (d === definite_domain() || d === symmetric_domain()) && return true
    return element_domain(d) === RealLine()
end

# Selected when no registered domain covers the declared argument domains. A
# missing rule is not an error: `analyze` must return a curvature for every
# well-formed expression, and `UnknownCurvature` is the conservative answer.
function no_rule(argsdomain, args)
    return makerule(argsdomain, AnySign, UnknownCurvature, AnyMono), args
end

function dcprule(f, args...)
    rules = dcprules_dict[f]
    if all(_has_vardomain, args)
        argsdomain = getmetadata.(args, Ref(VarDomain))
        for rule in rules
            if (rule.domain isa Domain) &&
                    all(subdomain.(argsdomain, Ref(rule.domain)))
                return rule, args
            elseif !(rule.domain isa Domain) &&
                    all(subdomain.(argsdomain, rule.domain))
                return rule, args
            end
        end
        return no_rule(argsdomain, args)
    else
        return rules[1], args
    end
end

### Sign ###
setsign(ex::Union{Num, Symbolic}, sign) = setmetadata(ex, Sign, sign)
setsign(ex, sign) = ex

function symbolic_sign(ex)::Sign
    # An assembled array aggregates its elements' signs, as `getsign(::AbstractArray)`
    # does for a plain container. This must win over both the fold memo and any
    # Sign metadata: `node_sign` writes the rule-table `AnySign` onto an
    # `array_literal`, but callers (e.g. `norm`'s `increasing_if_positive`) need
    # the elementwise aggregation. Argument 1 is the size tuple.
    if iscall(ex) && operation(ex) === SymbolicUtils.array_literal
        return add_sign(@view arguments(ex)[2:end])
    end
    # During the read-only fold, child results live in the memo rather than in
    # Sign metadata. Prefer the memo so rule logic that calls `getsign` on an
    # already-folded child sees the same value the Postwalk engine wrote.
    hit = fold_lookup(ex)
    hit !== nothing && return hit.sign::Sign
    if hasmetadata(ex, Sign)
        return getmetadata(ex, Sign)::Sign
    end
    return AnySign
end

# Split over `Num` and `Symbolic` instead of their union: `Num <: Real` while
# `BasicSymbolic` is not, so a union method would be ambiguous with the `Real`
# method below rather than more specific than it.
getsign(ex::Num)::Sign = symbolic_sign(unwrap(ex))
getsign(ex::Symbolic)::Sign = symbolic_sign(ex)

# `Real`, not `Union{AbstractFloat, Integer}`: Symbolics folds `-a/2` into
# `(-1//2)*a`, so a coefficient reaching here can be any real subtype.
getsign(ex::Real)::Sign = ex < 0 ? Negative : Positive

function getsign(ex::AbstractArray)::Sign
    if all(x -> getsign(x) == Negative, ex)
        return Negative
    elseif all(x -> getsign(x) == Positive, ex)
        return Positive
    else
        return AnySign
    end
end

function hassign(ex::Union{Num, Symbolic})
    hit = fold_lookup(ex isa Num ? unwrap(ex) : ex)
    hit !== nothing && return true
    return hasmetadata(ex, Sign)
end
hassign(ex) = ex isa Real

hassign(ex::typeof(Base.broadcast)) = true
getsign(ex::typeof(Base.broadcast))::Sign = Positive

function add_sign(args)
    if hassign(args)
        return getsign(args)
    end
    # Check signs without allocating intermediate arrays
    has_anysign = false
    all_negative = true
    all_positive = true
    for i in eachindex(args)
        arg = args[i]
        # The bottom-up pass annotates children before their parent, so each
        # argument already carries its sign metadata here.
        s = getsign(arg)
        if s == AnySign
            has_anysign = true
            break
        elseif s == Negative
            all_positive = false
        elseif s == Positive
            all_negative = false
        else
            all_negative = false
            all_positive = false
        end
    end
    return if has_anysign
        AnySign
    elseif all_negative
        Negative
    elseif all_positive
        Positive
    else
        AnySign
    end
end

function mul_sign(args)
    # Avoid allocating intermediate arrays
    neg_count = 0
    for arg in args
        v = constval(arg)
        s = v isa Number ? getsign(v) : getsign(arg)
        if s == AnySign
            return AnySign
        elseif s == Negative
            neg_count += 1
        end
    end
    return isodd(neg_count) ? Negative : Positive
end

# Bounded work limits for Loewner-order sign certification of Hadamard products.
# Exceeding any limit degrades soundly to `AnySign`.
const LOEWNER_PROOF_BUDGET = 1024
const LOEWNER_CONST_STRUCT_MAX_DIM = 256
const LOEWNER_CONST_EXACT_MAX_DIM = 8
const LOEWNER_CONST_MAX_BITS = 512

mutable struct _LoewnerCtx
    M::Union{AbstractManifold, Nothing}
    memo::IdDict{Any, Sign}
    budget::Int
end

_LoewnerCtx(M::Union{AbstractManifold, Nothing}) =
    _LoewnerCtx(M, IdDict{Any, Sign}(), LOEWNER_PROOF_BUDGET)

function _get_loewner_ctx(M)
    fctx = current_fold_ctx()
    if fctx !== nothing
        lctx = fctx.loewner_ctx
        if lctx === nothing || lctx.M !== M
            lctx = _LoewnerCtx(M)
            fctx.loewner_ctx = lctx
        end
        return lctx
    end
    return _LoewnerCtx(M)
end

@inline function _is_nonscalar_array(x)
    x isa AbstractArray && return ndims(x) > 0
    u = unwrap(x)
    v = constval(u)
    v isa Number && return false
    v isa AbstractArray && return ndims(v) > 0
    T = SymbolicUtils.symtype(u)
    # Check symtype before shape: registered matrix atoms on Symbolics v7 can
    # carry `symtype = Matrix{Real}` with an empty `shape = UnitRange{Int}[]`.
    T <: AbstractArray && return !(T <: AbstractArray{<:Any, 0})
    is_array_expr(u) || return false
    sh = SymbolicUtils.shape(u)
    return !(sh isa AbstractVector && isempty(sh))
end

@inline function _scalar_factor_sign(arg)::Sign
    v = constval(arg)
    v isa Real && return isfinite(v) ? getsign(v) : AnySign
    v isa Number && return AnySign
    return getsign(arg)
end

@inline _is_exact_real(y) =
    y isa Union{Integer, Rational, AbstractFloat} && isfinite(y)

@inline function _exact_real_to_rational(y, max_bits::Int)
    _is_exact_real(y) || return nothing
    if y isa AbstractFloat && !iszero(y)
        abs(Base.exponent(y)) <= max_bits || return nothing
    end
    q = Rational{BigInt}(y)
    _rational_bits_ok(q, max_bits) || return nothing
    return q
end

function _loewner_domain_sign(dom)::Sign
    if dom isa CustomDomain
        dom.in === isposdef && return Positive
        if dom.in isa ComposedFunction && dom.in.outer === isposdef &&
                dom.in.inner === (-)
            return Negative
        end
    end
    return AnySign
end

# Exact, bounded Loewner sign of a constant square real symmetric matrix.
# Never negates in the source element type (avoiding unsigned wraparound such
# as `-UInt8[1 2; 2 1]` and signed `typemin` overflow): negation happens only
# after converting to `Rational{BigInt}`.
function _loewner_const_sign(v, ctx::_LoewnerCtx)::Sign
    v isa AbstractMatrix || return AnySign
    n = size(v, 1)
    (n == size(v, 2) && 0 < n <= LOEWNER_CONST_STRUCT_MAX_DIM) || return AnySign
    ctx.budget <= 0 && return AnySign
    ctx.budget -= 1

    # Check diagonal signs first (O(n), zero allocations): rejects mixed-sign
    # diagonals and non-real/non-finite entries immediately, and determines
    # whether only Positive or only Negative is even possible.
    has_pos = false
    has_neg = false
    for i in 1:n
        d = constval(v[i, i])
        _is_exact_real(d) || return AnySign
        if d > 0
            has_pos = true
        elseif d < 0
            has_neg = true
        end
        (has_pos && has_neg) && return AnySign
    end

    if n == 1
        return has_neg ? Negative : Positive
    end

    # Diagonal matrix fast path (exact, zero BigInt allocations, any n up to
    # LOEWNER_CONST_STRUCT_MAX_DIM). `v isa Diagonal` is O(n); general matrices
    # exit on the first nonzero off-diagonal entry.
    if v isa Diagonal
        return has_neg ? Negative : Positive
    end

    is_diag = true
    for j in 1:n, i in 1:n
        i == j && continue
        e = constval(v[i, j])
        if !(_is_exact_real(e) && iszero(e))
            is_diag = false
            break
        end
    end
    if is_diag
        return has_neg ? Negative : Positive
    end
    # A symmetric PSD/NSD matrix with an all-zero diagonal must be identically zero.
    (!has_pos && !has_neg) && return AnySign

    # Rank-1 constant matrix `c * ones(n, n)` fast path (exact, zero BigInt allocs).
    c0 = constval(v[1, 1])
    if _is_exact_real(c0)
        all_eq = true
        for j in 1:n, i in 1:n
            e = constval(v[i, j])
            if !(_is_exact_real(e) && e == c0)
                all_eq = false
                break
            end
        end
        all_eq && return has_neg ? Negative : Positive
    end

    # Exact Rational{BigInt} LDLᵀ fallback, strictly bounded in dimension,
    # work budget, and rational bit length.
    n <= LOEWNER_CONST_EXACT_MAX_DIM || return AnySign
    cost = n * n * n
    ctx.budget >= cost || return AnySign
    ctx.budget -= cost

    negate = has_neg
    A = Matrix{Rational{BigInt}}(undef, n, n)
    for j in 1:n
        for i in 1:j
            aij = _exact_real_to_rational(constval(v[i, j]), LOEWNER_CONST_MAX_BITS)
            aij === nothing && return AnySign
            if i < j
                aji = _exact_real_to_rational(constval(v[j, i]), LOEWNER_CONST_MAX_BITS)
                (aji === nothing || aij != aji) && return AnySign
            end
            A[i, j] = negate ? -aij : aij
        end
    end
    return _is_psd_rational!(A; max_bits = LOEWNER_CONST_MAX_BITS) ?
        (negate ? Negative : Positive) : AnySign
end

# Only SPD-manifold geodesic rules that return a square matrix can supply a
# Loewner sign. Vectors (e.g. `diag(X)`) and reductions (e.g. `sum(X; dims=1)`)
# are excluded, and Euclidean/Lorentz rules are never consulted.
function _is_loewner_gdcp_result(u, f, M)::Bool
    M isa SymmetricPositiveDefinite || return false
    (f === LinearAlgebra.diag || f === sum) && return false
    SymbolicUtils.symtype(u) <: AbstractMatrix || return false
    sh = SymbolicUtils.shape(u)
    if sh isa AbstractVector && !isempty(sh)
        length(sh) == 2 || return false
        length(sh[1]) == length(sh[2]) || return false
    end
    return true
end

function _loewner_add_sign(args, ctx::_LoewnerCtx)::Sign
    isempty(args) && return AnySign
    s = _loewner_sign(args[1], ctx)
    s == AnySign && return AnySign
    for i in 2:length(args)
        _loewner_sign(args[i], ctx) == s || return AnySign
    end
    return s
end

function _loewner_mul_sign(args, ctx::_LoewnerCtx; elementwise::Bool)::Sign
    neg_count = 0
    array_count = 0
    for arg in args
        if _is_nonscalar_array(arg)
            array_count += 1
            (!elementwise && array_count > 1) && return AnySign
            s = _loewner_sign(arg, ctx)
            s == AnySign && return AnySign
            s == Negative && (neg_count += 1)
        else
            s = _scalar_factor_sign(arg)
            s == AnySign && return AnySign
            s == Negative && (neg_count += 1)
        end
    end
    array_count == 0 && return AnySign
    return isodd(neg_count) ? Negative : Positive
end

function _loewner_sub_sign(args, ctx::_LoewnerCtx)::Sign
    if length(args) == 1
        s = _loewner_sign(args[1], ctx)
        return s == Positive ? Negative : s == Negative ? Positive : AnySign
    elseif length(args) == 2
        s1 = _loewner_sign(args[1], ctx)
        s1 == AnySign && return AnySign
        s2 = _loewner_sign(args[2], ctx)
        return s2 == (s1 == Positive ? Negative : Positive) ? s1 : AnySign
    end
    return AnySign
end

function _loewner_div_sign(num, den, ctx::_LoewnerCtx)::Sign
    (_is_nonscalar_array(num) && !_is_nonscalar_array(den)) || return AnySign
    dv = constval(den)
    dv isa Real && iszero(dv) && return AnySign
    s1 = _loewner_sign(num, ctx)
    s1 == AnySign && return AnySign
    s2 = _scalar_factor_sign(den)
    s2 == AnySign && return AnySign
    return s1 == s2 ? Positive : Negative
end

function _loewner_sign(x, ctx::_LoewnerCtx)::Sign
    x isa Real && !(x isa Num) && return AnySign
    if x isa AbstractArray
        return _loewner_const_sign(x, ctx)
    end
    u = unwrap(x)
    hit = get(ctx.memo, u, nothing)
    hit !== nothing && return hit
    if ctx.budget <= 0
        return AnySign
    end
    ctx.budget -= 1
    res = _loewner_sign_uncached(u, ctx)
    ctx.memo[u] = res
    return res
end

function _loewner_sign_uncached(u, ctx::_LoewnerCtx)::Sign
    v = constval(u)
    v isa Number && return AnySign
    v isa AbstractArray && return _loewner_const_sign(v, ctx)
    _is_nonscalar_array(u) || return AnySign
    if issym(u)
        return _has_vardomain(u) ? _loewner_domain_sign(getmetadata(u, VarDomain)) : AnySign
    elseif iscall(u)
        f = operation(u)
        args = arguments(u)
        if f === (+)
            return _loewner_add_sign(args, ctx)
        elseif f === (-)
            return _loewner_sub_sign(args, ctx)
        elseif f === adjoint || f === transpose
            return isempty(args) ? AnySign : _loewner_sign(args[1], ctx)
        elseif f === (*)
            return _loewner_mul_sign(args, ctx; elementwise = false)
        elseif f === kron
            return _loewner_mul_sign(args, ctx; elementwise = true)
        elseif f === (/) && length(args) == 2
            return _loewner_div_sign(args[1], args[2], ctx)
        elseif f === broadcast && !isempty(args)
            bf = constval(args[1])
            bargs = @view args[2:end]
            bf === (+) && return _loewner_add_sign(bargs, ctx)
            bf === (-) && return _loewner_sub_sign(bargs, ctx)
            bf === (*) && return _loewner_mul_sign(bargs, ctx; elementwise = true)
            bf === (/) && length(bargs) == 2 &&
                return _loewner_div_sign(bargs[1], bargs[2], ctx)
            return AnySign
        elseif f === vec || f === reshape || f === tril || f === triu ||
                f === diag || f === diagm || f === cumsum || f === diff ||
                f === hcat || f === vcat || f === SymbolicUtils.array_literal ||
                f === Base.getindex || f isa SymbolicUtils.Mapper
            return AnySign
        elseif ctx.M isa SymmetricPositiveDefinite &&
                gdcp_rule_applies(f, ctx.M) &&
                gdcp_args_on_manifold(args, ctx.M) &&
                _is_loewner_gdcp_result(u, f, ctx.M)
            # Read the verified geodesic rule's sign directly rather than
            # `getsign(u)`, which may hold a Euclidean rule's sign.
            s = gdcprule(f, args...)[1].sign
            return s isa Sign ? s : AnySign
        end
    end
    return AnySign
end

# Sign of a Hadamard (broadcast `*`) product: prefer a coherent entrywise proof,
# otherwise attempt a coherent, bounded Loewner-semidefinite proof via the Schur
# product theorem. Never mix entrywise and Loewner factors.
function broadcast_mul_sign(args, M = nothing)::Sign
    s_ew = entrywise_mul_sign(args)
    s_ew != AnySign && return s_ew
    ctx = _get_loewner_ctx(M)
    return _loewner_mul_sign(args, ctx; elementwise = true)
end

# Sign of a single node whose children have already been annotated by the
# bottom-up walk. Mirrors the priority the old rule chain established through
# successive overwrites: `*`/`+` aggregation wins over a GDCP rule, which wins
# over a DCP rule, which wins over the `AnySign` default (also overwriting any
# stale metadata from a previous analysis).
#
# A GDCP rule's sign only holds on its registered manifold — `eigmax` is
# `Positive` because every eigenvalue of an SPD matrix is — so it is consulted
# only when manifold analysis was actually requested and the rule's manifold
# type matches `M`. Without that gate an SPD atom would apply in Euclidean analysis
# (`abs(eigmax(X))` Convex) and in Lorentz analysis of a vector
# (`quad_form(p, diag(1,1,-5))` Positive). It also needs every symbolic argument
# to be a point of `M`: `tr(X .- 5)` is not `Positive` just because `tr` is on
# the SPD cone.
function node_sign(ex, M = nothing)
    usegdcp = !isnothing(M)
    if iscall(ex)
        f = operation(ex)
        if f === (*)
            return mul_sign(arguments(ex))
        elseif f === (+)
            return add_sign(arguments(ex))
        elseif f === broadcast && !isempty(arguments(ex)) &&
                constval(arguments(ex)[1]) === (*)
            return broadcast_mul_sign(@view(arguments(ex)[2:end]), M)
        elseif usegdcp && gdcp_rule_applies(f, M) &&
                gdcp_args_on_manifold(arguments(ex), M)
            return gdcprule(f, arguments(ex)...)[1].sign
        elseif hasdcprule(f)
            return dcprule(f, arguments(ex)...)[1].sign
        end
    elseif issym(ex)
        if usegdcp && gdcp_rule_applies(ex, M)
            return gdcprule(ex)[1].sign
        elseif hasdcprule(ex)
            return dcprule(ex)[1].sign
        end
    end
    return AnySign
end

function propagate_sign(ex, M = nothing)
    # Work on the raw symbolic so the sign metadata survives the walk on
    # Symbolics v7 (a `Num`/`Arr` wrapper round-trips through wrap/unwrap and drops
    # it). `analyze` already unwraps; mirror that for direct callers.
    ex = SymbolicUtils.unwrap(ex)
    # A single bottom-up walk: `Postwalk` rebuilds each node from its annotated
    # children before the annotation function sees it, so every node's sign is
    # computed exactly once. Only symbols and calls are annotated — wrapped
    # constants can't carry metadata on older SymbolicUtils v4 releases, and
    # every getter already falls back correctly for them.
    return Postwalk(x -> issym(x) || iscall(x) ? setsign(x, node_sign(x, M)) : x)(ex)
end

### Curvature ###

setcurvature(ex::Union{Num, Symbolic}, curv) = setmetadata(ex, Curvature, curv)
setcurvature(ex, curv) = ex
function getcurvature(ex::Union{Num, Symbolic})::Curvature
    v = unwrap(ex)
    hit = fold_lookup(v)
    hit !== nothing && return hit.curvature
    hasmetadata(ex, Curvature) && return getmetadata(ex, Curvature)::Curvature
    # A constant-folded expression (`a - a`, `0*a`, `Num(3.0)`) is a
    # `BasicSymbolic` that is neither `issym` nor `iscall`, so the propagation
    # walk never annotates it; it is a constant, hence affine. Anything else
    # arriving here was never analyzed, and carries no certificate.
    return (issym(v) || iscall(v)) ? UnknownCurvature : Affine
end
getcurvature(ex)::Curvature = Affine

# A container is as curved as its elements, so aggregate rather than falling
# through to the `Affine` default for non-symbolic values: a plain
# `Vector{Num}`/`Matrix{Num}` of non-affine entries is not affine. Mirrors
# `getsign(::AbstractArray)`; elementwise curvatures combine as in a sum, since
# every element must hold the claimed curvature for the container to.
function getcurvature(ex::AbstractArray)::Curvature
    has_convex = false
    has_concave = false
    for e in ex
        curv = find_curvature(e)
        if curv == Affine
            continue
        elseif curv == Convex
            has_concave && return UnknownCurvature
            has_convex = true
        elseif curv == Concave
            has_convex && return UnknownCurvature
            has_concave = true
        else
            return UnknownCurvature
        end
    end
    return has_convex ? Convex : has_concave ? Concave : Affine
end
function hascurvature(ex::Union{Num, Symbolic})
    v = unwrap(ex)
    hit = fold_lookup(v)
    hit !== nothing && return true
    return hasmetadata(ex, Curvature)
end
hascurvature(ex) = ex isa Real

# Sign of the product of the constant factors of a multiplication, i.e. the
# direction in which the product is monotone in its one non-constant factor.
# `mul_sign` cannot answer this: it reads sign *metadata*, which a wrapped
# constant array never carries.
function const_factor_sign(args)
    constant_prod = one(Float64)
    for arg in args
        (issym(arg) || iscall(arg)) && continue
        constant_prod = constant_prod .* constval(arg)
    end
    return getsign(constant_prod)
end

sign_times(a::Sign, b::Sign) = a == AnySign || b == AnySign ? AnySign : a == b ? Positive : Negative

# A congruence `C * M * C'` (or no matrix factor at all) is monotone in the
# Loewner order of `M`; any other constant matrix factor reads entries of `M`.
is_congruence(left, right) = left === right === nothing ||
    left !== nothing && right !== nothing && left == adjoint(right)

# Splits a product into its non-constant factor (with a count of them), the
# product of its scalar constants, and the constant arrays on either side.
function split_product(args; elementwise = false)
    non_constant_expr = nothing
    non_constant_count = 0
    scalar = one(Float64)
    left = nothing
    right = nothing
    for arg in args
        if issym(arg) || iscall(arg)
            non_constant_count += 1
            non_constant_expr = arg
            non_constant_count > 1 && break
        else
            c = constval(arg)
            if c isa Number || elementwise
                scalar = scalar .* c
            elseif non_constant_expr === nothing
                left = left === nothing ? c : left * c
            else
                right = right === nothing ? c : right * c
            end
        end
    end
    return non_constant_expr, non_constant_count, scalar, left, right
end

# `loewner_curved` only detects a Loewner atom somewhere inside `x`; this proves
# that every non-affine part of `x` is one, combined by sums, scalar multiples,
# transposes and congruences, so that `x` carries a Loewner-order curvature.
function loewner_proven(x)
    is_loewner_matrix_term(x) && return true
    find_curvature(x) == Affine && return true
    iscall(x) || return false
    f, args = operation(x), arguments(x)
    if f === broadcast
        g, xs = constval(args[1]), args[2:end]
        g in (+, -) && return all(loewner_proven, xs)
        g === (*) || return false
        nc, count, scalar, _, _ = split_product(xs; elementwise = true)
        return count == 1 && scalar isa Number && loewner_proven(nc)
    end
    f in (+, -) && return all(loewner_proven, args)
    f in (adjoint, transpose) && return loewner_proven(args[1])
    f === (*) || return false
    nc, count, scalar, left, right = split_product(args)
    return count == 1 && scalar isa Number && is_congruence(left, right) && loewner_proven(nc)
end

"""
    mul_curvature(args; elementwise = false)

Curvature of the product of `args`, at most one of which is non-constant. A
matrix product `L * M * R` has entries `Σ L[i,k] M[k,l] R[l,j]`, so an entrywise
curvature of `M` survives only when every `L[i,k] * R[l,j]` shares a sign; a
Loewner-curved `M` survives only a scalar factor times a congruence `C * M * C'`,
and the congruence only when all of `M`'s curvature is Loewner (`loewner_proven`).
With `elementwise`, the product is a broadcast `.*` and positions do not matter.
"""
function mul_curvature(args; elementwise = false)
    non_constant_expr, non_constant_count, scalar, left, right =
        split_product(args; elementwise)
    if non_constant_count > 1
        @warn "DCP does not support multiple non-constant arguments in multiplication"
        return UnknownCurvature
    end
    non_constant_expr === nothing && return Affine

    if loewner_curved(non_constant_expr)
        scalar isa Number && is_congruence(left, right) || return UnknownCurvature
        left === right === nothing || loewner_proven(non_constant_expr) ||
            return UnknownCurvature
        coeff_sign = getsign(scalar)
    else
        coeff_sign = getsign(scalar)
        left === nothing || (coeff_sign = sign_times(coeff_sign, getsign(left)))
        right === nothing || (coeff_sign = sign_times(coeff_sign, getsign(right)))
    end
    curv = find_curvature(non_constant_expr)
    curv == Affine && return Affine
    return if coeff_sign == Negative
        curv == Convex ? Concave : curv == Concave ? Convex : curv
    elseif coeff_sign == Positive
        curv
    else
        UnknownCurvature
    end
end

function add_curvature(args)
    # Avoid allocating intermediate arrays - check curvatures in one pass
    has_convex = false
    has_concave = false
    for arg in args
        curv = find_curvature(arg)
        if curv == Affine
            continue
        elseif curv == Convex
            has_convex = true
            if has_concave
                return UnknownCurvature
            end
        elseif curv == Concave
            has_concave = true
            if has_convex
                return UnknownCurvature
            end
        else
            return UnknownCurvature
        end
    end
    if has_convex
        return Convex
    elseif has_concave
        return Concave
    else
        return Affine
    end
end

# Curvature of a single node whose children have already been annotated by the
# bottom-up walk (so the `find_curvature` recursion terminates at the children's
# cached metadata).
function node_curvature(ex)
    if iscall(ex)
        f = operation(ex)
        if f === (*)
            return mul_curvature(arguments(ex))
        elseif f === (+)
            return add_curvature(arguments(ex))
        end
    end
    return find_curvature(ex)
end

function propagate_curvature(ex)
    # See `propagate_sign`: unwrap so the curvature metadata survives the v7 walk,
    # and annotate symbols and calls in a single bottom-up pass.
    ex = SymbolicUtils.unwrap(ex)
    return Postwalk(x -> issym(x) || iscall(x) ? setcurvature(x, node_curvature(x)) : x)(ex)
end

function get_arg_property(monotonicity, i, args)
    @label start
    return if monotonicity isa Function
        monotonicity(args[i])
    elseif monotonicity isa Tuple
        # A rule may declare fewer monotonicities than the call has arguments —
        # in particular `add_dcprule` wraps a scalar monotonicity into a
        # single-entry tuple that applies to every argument — so the last
        # declared entry covers the remaining arguments.
        monotonicity = monotonicity[min(i, length(monotonicity))]
        @goto start
    else
        monotonicity
    end
end

# The DCP composition rule: an atom of curvature `target` keeps that curvature
# when every argument is affine, matches `target` under an increasing slot, or
# matches the flipped curvature under a decreasing slot.
function composes_as(target::Curvature, f_monotonicity, args)
    flipped = target == Convex ? Concave : Convex
    return all(enumerate(args)) do (i, arg)
        arg_curv = find_curvature(arg)
        arg_curv == Affine && return true
        m = get_arg_property(f_monotonicity, i, args)
        if arg_curv == target
            m == Increasing
        elseif arg_curv == flipped
            m == Decreasing
        else
            false
        end
    end
end

function find_curvature(ex)::Curvature
    if hascurvature(ex)
        return getcurvature(ex)
    end

    # A `Num` is not itself a call, so without unwrapping it would fall through to
    # the `Affine` default below and certify e.g. `exp(x)` as affine.
    if ex isa Num
        return find_curvature(Symbolics.unwrap(ex))
    end

    if iscall(ex)
        f, args = operation(ex), arguments(ex)
        any(loewner_curved, args) && !loewner_reader(f, args) && return UnknownCurvature
        if hasdcprule(f)
            rule, args = dcprule(f, args...)
        elseif f === (*)
            # `mul_curvature` handles a constant in any position and of any shape;
            # the scalar-only version this replaced read `constval(args[1])` and
            # required it to be a `Number`, so a constant *matrix* coefficient was
            # rejected and `A*x - b` did not certify while `A*x .- b` did.
            return mul_curvature(args)
        else
            return UnknownCurvature
        end
        f_curvature = rule.curvature
        f_monotonicity = rule.monotonicity

        if f_curvature == Convex
            return composes_as(Convex, f_monotonicity, args) ? Convex : UnknownCurvature
        elseif f_curvature == Concave
            return composes_as(Concave, f_monotonicity, args) ? Concave : UnknownCurvature
        elseif f_curvature == Affine
            # An affine atom composes both as a convex and as a concave one; it
            # stays affine only when both hold, i.e. every argument is affine.
            cvx = composes_as(Convex, f_monotonicity, args)
            ccv = composes_as(Concave, f_monotonicity, args)
            return cvx && ccv ? Affine : cvx ? Convex : ccv ? Concave : UnknownCurvature
        end
        return UnknownCurvature
    else
        return Affine
    end
end
