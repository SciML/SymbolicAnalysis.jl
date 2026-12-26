using SymbolicAnalysis
using SymbolicAnalysis: propagate_curvature, propagate_sign, getcurvature, getsign
using Symbolics, SymbolicAnalysis.LogExpFunctions
using Symbolics: unwrap
using LinearAlgebra, Test

@variables x y
y = setmetadata(
    y,
    SymbolicAnalysis.VarDomain,
    Symbolics.DomainSets.HalfLine{Number, :open}()
)
ex1 = exp(y) - log(y) |> unwrap
ex1 = propagate_curvature(propagate_sign(ex1))

@test getcurvature(ex1) == SymbolicAnalysis.Convex
@test getsign(ex1) == SymbolicAnalysis.AnySign

ex2 = -sqrt(x^2) |> unwrap
ex2 = propagate_curvature(propagate_sign(ex2))

@test getcurvature(ex2) == SymbolicAnalysis.UnknownCurvature
@test getsign(ex2) == SymbolicAnalysis.Negative

ex = -1 * LogExpFunctions.xlogx(x) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.Concave
@test getsign(ex) == SymbolicAnalysis.AnySign

ex = 2 * abs(x) - 1 |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.Convex
@test getsign(ex) == SymbolicAnalysis.AnySign

# x = setmetadata(x, SymbolicAnalysis.Sign, SymbolicAnalysis.Positive)
ex = abs(x)^2 |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.Convex
@test getsign(ex) == SymbolicAnalysis.Positive

ex = abs(x)^2 + abs(x)^3 |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.Convex
@test getsign(ex) == SymbolicAnalysis.Positive

@variables x[1:3] y
ex = x .- y |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.Affine
@test getsign(ex) == SymbolicAnalysis.AnySign

ex = exp.(x) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.Convex
@test getsign(ex) == SymbolicAnalysis.Positive

##vector * scalar gets simplified

@variables x y z
obj = x^2 + y^2 + z^2 |> unwrap

ex = propagate_curvature(propagate_sign(obj))
@test getcurvature(ex) == SymbolicAnalysis.Convex
@test getsign(ex) == SymbolicAnalysis.Positive

cons = [
    x + y + z ~ 10
    log1p(x)^2 - log1p(z) ≲ 0
]

ex = propagate_curvature(propagate_sign(cons[1].lhs |> unwrap))
@test getcurvature(ex) == SymbolicAnalysis.Affine

ex = propagate_curvature(propagate_sign(cons[2].lhs))
# `log1p(x)^2` is not convex: d²/dx² log(1+x)² = 2(1 - log(1+x))/(1+x)², which is
# negative for x > e - 1. This certified Convex only because `log1p` declared a
# `Negative` sign, which made `increasing_if_positive` hand `^2` a `Decreasing`
# slot. With the sign corrected to AnySign the constraint is no longer DCP.
@test getcurvature(ex) == SymbolicAnalysis.UnknownCurvature

@variables x y z

ex = SymbolicAnalysis.quad_over_lin(x - y, 1 - max(x, y)) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.Convex

# Composition-rule regressions: affine atoms over non-affine arguments,
# monotonicity tuples shorter than the argument list, and
# value-of-p-dependent curvature for norm.

@variables x y

# Single-entry monotonicity tuples apply to every argument; previously the
# second argument of max fell off the tuple (misclassified) and the concave
# branch indexed the tuple directly (min of two variables threw).
ex = max(y, x^2) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.Convex

ex = max(x^2, y) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.Convex

ex = min(x, y) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.Concave

ex = min(y, sqrt(x)) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.Concave

# Affine atoms compose as convex (concave) when their arguments do; previously
# any non-affine argument of an affine atom returned UnknownCurvature.
@variables X[1:3, 1:3]

ex = tr(exp.(X)) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.Convex

ex = tr(log.(X)) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.Concave

ex = tr(X) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.Affine

# norm(x, p) curvature depends on the value of p: convex for p >= 1, concave
# for 0 < p < 1 only on a nonnegative argument (unknown otherwise, previously
# claimed convex), and unknown for p <= 0.
@variables z[1:4]

ex = norm(z, 2) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.Convex

ex = norm(z, 0.5) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.UnknownCurvature

zpos = setmetadata(unwrap(z), SymbolicAnalysis.Sign, SymbolicAnalysis.Positive)
ex = norm(Symbolics.wrap(zpos), 0.5) |> unwrap
ex = propagate_curvature(ex)
@test getcurvature(ex) == SymbolicAnalysis.Concave

ex = norm(z, -1) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.UnknownCurvature

# sum/map over symbolic arrays trace to SymbolicUtils.Mapreducer/Mapper
# operations, not to `sum`/`map` themselves; previously they always analyzed
# as UnknownCurvature.
ex = sum(exp.(z)) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.Convex

ex = sum(log.(z)) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.Concave

ex = sum(z) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.Affine

ex = map(exp, z) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.Convex

# maximum/minimum over symbolic arrays reduce with max/min, tracing to
# SymbolicUtils.Mapreducer{identity, max}/{identity, min} rather than
# maximum/minimum; previously they analyzed as UnknownCurvature.
@variables z[1:4]

ex = maximum(z) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.Convex

ex = minimum(z) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.Concave

ex = maximum(exp.(z)) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.Convex

# logsumexp over a symbolic vector must stay an unevaluated atom — Symbolics'
# own method expands it to log(sum(exp, z)), erasing the atom and yielding
# UnknownCurvature; logsumexp itself is convex. (Also fixes the rule domain,
# which required ndims==2 and so never matched a vector.)
@variables z[1:4]

@test Symbolics.operation(LogExpFunctions.logsumexp(z) |> unwrap) === LogExpFunctions.logsumexp

ex = LogExpFunctions.logsumexp(z) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.Convex
# logistic (the sigmoid 1/(1+exp(-x))) is NOT globally convex: f'' is positive
# for x<0, zero at x=0, negative for x>0 (inflection at 0), so no single-curvature
# DCP rule is valid. The rule was dead today (logistic expands to `/`) but a latent
# trap: it must carry no rule and analyze as UnknownCurvature, not a false Convex.
@variables x
@test !SymbolicAnalysis.hasdcprule(logistic)
ex = logistic(x) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.UnknownCurvature
# eigmax/eigmin of a symbolic matrix must build symbolic atoms (Convex/Concave),
# not fall through to numeric eigmax and crash on eigvals!(::Matrix{Num}).
@variables X[1:3, 1:3]

# They are convex/concave only on symmetric matrices, which `X` is not declared to be.
XS = setmetadata(X, SymbolicAnalysis.VarDomain, SymbolicAnalysis.symmetric_domain())
for (A, c) in ((X, SymbolicAnalysis.UnknownCurvature), (XS, SymbolicAnalysis.Convex))
    ex = eigmax(A) |> unwrap
    ex = propagate_curvature(propagate_sign(ex))
    @test getcurvature(ex) == c
end
for (A, c) in ((X, SymbolicAnalysis.UnknownCurvature), (XS, SymbolicAnalysis.Concave))
    ex = eigmin(A) |> unwrap
    ex = propagate_curvature(propagate_sign(ex))
    @test getcurvature(ex) == c
end

# #156 G23: the default (p = 2) `opnorm` of a symbolic matrix reached `svdvals!` and threw.
# The spectral norm is not monotone, so only affine arguments may compose.
let A = [1.0 2 0; 0 1 3; 1 0 1], Xs = Symbolics.scalarize(X)
    for ex in (opnorm(X), opnorm(Xs), opnorm(A * X - A), opnorm(X + X'), exp(opnorm(X)))
        @test analyze(unwrap(ex)).curvature == SymbolicAnalysis.Convex
    end
    @test analyze(unwrap(opnorm(X))).sign == SymbolicAnalysis.Positive
    @test analyze(unwrap(-opnorm(X))).curvature == SymbolicAnalysis.Concave
    for ex in (opnorm(exp.(X)), opnorm(Xs .^ 2), sqrt(opnorm(X)))
        @test analyze(unwrap(ex)).curvature == SymbolicAnalysis.UnknownCurvature
    end
end

# A matrix assembled from scalar variables traces to a SymbolicUtils.array_literal
# term. Without a rule for it the assembled matrix has no curvature, so every atom
# taking a matrix argument fails to compose: logdet/eigmax of such a matrix
# analyzed as UnknownCurvature even though each entry is affine.
@variables m[1:3]
ms = Symbolics.scalarize(m)
M = [ms[1] ms[2]; ms[2] ms[3]]

# An assembled matrix is not proven positive definite.
ex = SymbolicAnalysis.logdet(M) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.UnknownCurvature

ex = -SymbolicAnalysis.logdet(M) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.UnknownCurvature

ex = eigmax(M) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.Convex

ex = tr(M) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.Affine

# The rule must not launder a non-affine entry into an affine matrix: `logdet` is
# concave with AnyMono monotonicity, so it composes only over affine arguments.
# Assembling from x^2 must therefore leave the result uncertified.
@variables q
Mq = [q^2 0.0; 0.0 q^2]
ex = SymbolicAnalysis.logdet(Mq) |> unwrap
ex = propagate_curvature(propagate_sign(ex))
@test getcurvature(ex) == SymbolicAnalysis.UnknownCurvature

# Unsound certificates (#156): these returned a curvature that was wrong in the
# permissive direction, which is worse than UnknownCurvature — a false Affine or
# Convex can route a non-convex problem to a conic solver.

# `find_curvature` fell through to Affine for a wrapped `Num` (a `Num` is not
# itself a call), so a container of non-affine expressions certified as Affine.
@variables w[1:3]
ws = Symbolics.scalarize(w)
@test SymbolicAnalysis.getcurvature(exp.(ws)) == SymbolicAnalysis.Convex
@test SymbolicAnalysis.getcurvature(log.(ws)) == SymbolicAnalysis.Concave
@test SymbolicAnalysis.find_curvature(exp(ws[1])) == SymbolicAnalysis.Convex
# a container mixing convex and concave entries has no single curvature
@test SymbolicAnalysis.getcurvature([exp(ws[1]), log(ws[2])]) ==
    SymbolicAnalysis.UnknownCurvature

# `dot` is bilinear: affine only when one side is constant. dot(x, x) is ‖x‖².
@test SymbolicAnalysis.analyze(unwrap(dot(w, w))).curvature ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(dot(ones(3), ws))).curvature ==
    SymbolicAnalysis.Affine

# The scalar power laws must not be applied to a matrix base: tr(X^2) for an
# unconstrained X is indefinite (it contains cross terms X[i,j]*X[j,i]).
@variables Xm[1:3, 1:3]
@test SymbolicAnalysis.analyze(unwrap(tr(Xm * Xm))).curvature ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(tr(Xm))).curvature == SymbolicAnalysis.Affine

# The elementwise `x .^ i` traces to `broadcast(^, x, i)` with an array base too,
# but applies the power pointwise, so the scalar laws do hold there and the
# matrix-power guard above must not reject it. Odd integer powers still need a
# nonnegative base (they exist and are nonconvex on R); even powers do not.
@test SymbolicAnalysis.analyze(unwrap(w .^ 2)).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(sum(w .^ 2))).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(sum(w .^ 3))).curvature ==
    SymbolicAnalysis.UnknownCurvature
# `Positive` on an array is not an entrywise-nonnegativity proof (matrix atoms
# reuse it for Loewner PSD), so elementwise cubes need an elementwise proof.
@test SymbolicAnalysis.analyze(unwrap(sum(exp.(w) .^ 3))).curvature ==
    SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(sum(w .^ 0.5))).curvature ==
    SymbolicAnalysis.Concave
@test SymbolicAnalysis.analyze(unwrap(sum(Xm .^ 2))).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(norm(w .^ 2, 1))).curvature ==
    SymbolicAnalysis.Convex

@testset "Elementwise matrix squares" begin
    @variables X[1:2, 1:2] Y[1:2, 1:2]
    for e in ((X .^ 2) + (Y .^ 2), 3 * (X .^ 2), (X .^ 2) .^ 3)
        r = SymbolicAnalysis.analyze(e)
        @test (r.curvature, r.sign) == (SymbolicAnalysis.Convex, SymbolicAnalysis.Positive)
    end
end

# A symbolic exponent has no fixed curvature law; it must degrade rather than throw
# from the `isinteger` comparisons.
@variables p
@test SymbolicAnalysis.analyze(unwrap(q^p)).curvature == SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(sum(w .^ p))).curvature ==
    SymbolicAnalysis.UnknownCurvature

# A wrong sign becomes a wrong curvature one level up, because
# `increasing_if_positive` turns it into a monotonicity `abs` then composes over.

# A geodesic rule's sign holds only on its manifold — `tr` is Positive on the SPD
# cone — so it must not be consulted when no manifold was passed. It was, and
# `abs(tr(X) + a^2)` certified Convex while |−2 + t²| is concave near t = 0.
@test SymbolicAnalysis.getsign(propagate_sign(unwrap(tr(Xm)))) == SymbolicAnalysis.AnySign
@test SymbolicAnalysis.getsign(propagate_sign(unwrap(eigmax(Xm)))) ==
    SymbolicAnalysis.AnySign
@test SymbolicAnalysis.analyze(unwrap(abs(tr(Xm) + x^2))).curvature ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(abs(eigmax(Xm) + x^2))).curvature ==
    SymbolicAnalysis.UnknownCurvature

# `log1p` is negative only on (-1, 0) and positive on all of (0, Inf), so the
# Negative it declared made `abs(log1p(a))` — strictly concave for a > 0 — Convex.
@test SymbolicAnalysis.getsign(propagate_sign(unwrap(log1p(x)))) ==
    SymbolicAnalysis.AnySign
@test SymbolicAnalysis.analyze(unwrap(abs(log1p(x)))).curvature ==
    SymbolicAnalysis.UnknownCurvature
# `lognormcdf` is the log of a CDF, so its Negative sign is genuine and
# `abs(lognormcdf(a)) = -lognormcdf(a)` stays Convex.
@test SymbolicAnalysis.analyze(unwrap(abs(SymbolicAnalysis.lognormcdf(x)))).curvature ==
    SymbolicAnalysis.Convex

# Directly: the squared concave atom above, numerically concave for x > e - 1
# (second difference at x = 3 is -0.0483 across h = 1e-2, 1e-3, 1e-4).
@test SymbolicAnalysis.analyze(unwrap(log1p(x)^2)).curvature ==
    SymbolicAnalysis.UnknownCurvature

# `/` had no rule at all, so every division fell through to UnknownCurvature.
# It is bilinear like `*`: DCP only when one side is constant.
@variables dn dd dv[1:3]
# a declared positive domain — `analyze` overwrites Sign metadata during
# propagation, so a VarDomain declaration is how the precondition is stated
dpos = setmetadata(
    dn, SymbolicAnalysis.VarDomain, Symbolics.DomainSets.HalfLine{Number, :open}()
)

# a nonzero constant denominator is an affine rescaling
@test SymbolicAnalysis.analyze(unwrap(dn / 2)).curvature == SymbolicAnalysis.Affine
@test SymbolicAnalysis.analyze(unwrap(exp(dn) / 2)).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(log(dn) / 2)).curvature == SymbolicAnalysis.Concave
@test SymbolicAnalysis.analyze(unwrap(exp(dn) / -2)).curvature == SymbolicAnalysis.Concave
@test SymbolicAnalysis.analyze(unwrap(exp(dn) / -2)).sign == SymbolicAnalysis.Negative
@test SymbolicAnalysis.analyze(unwrap(sum(dv) / 3)).curvature == SymbolicAnalysis.Affine

# Symbolics folds constant division into a rational coefficient, so `getsign`
# has to cover Rational — it threw a MethodError before.
@test SymbolicAnalysis.analyze(unwrap(dn / 3 + dn / 3)).curvature ==
    SymbolicAnalysis.Affine
@test SymbolicAnalysis.analyze(unwrap(-dn / 3 - dn / 3)).sign == SymbolicAnalysis.AnySign

# A constant numerator is the `inv` atom, and Symbolics rewrites `inv(x)` and
# `x^-n` through `/`, so this is also what gives negative powers their curvature.
# It fires only on an established-positive denominator: `1/x` is defined and
# concave below zero, so a sign-unknown argument gets no certificate.
@test SymbolicAnalysis.analyze(unwrap(1 / dpos)).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(1 / dpos)).sign == SymbolicAnalysis.Positive
@test SymbolicAnalysis.analyze(unwrap(-1 / dpos)).curvature == SymbolicAnalysis.Concave
@test SymbolicAnalysis.analyze(unwrap(dpos^(-2))).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(dpos^(-3))).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(1 / dn)).curvature ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(dn^(-2))).curvature ==
    SymbolicAnalysis.UnknownCurvature

# neither side constant
@test SymbolicAnalysis.analyze(unwrap(dn / dd)).curvature ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(exp(dn) / dd)).curvature ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(dn^2 / dd)).curvature ==
    SymbolicAnalysis.UnknownCurvature


# Bilinear atoms are convex only when the argument they are linear in is
# constant. The static rule table cannot express that, so each certified both
# arguments symbolic — the same defect `dot` was fixed for.
@variables bx[1:2] bv[1:2] bP[1:2, 1:2] bh
bxs = Symbolics.scalarize(bx)

# quad_form is quadratic in x but *linear* in P: `quad_form([a], [b;;])` is
# `a^2*b`, whose second difference along (1, -1) is -2.
@test SymbolicAnalysis.analyze(unwrap(SymbolicAnalysis.quad_form(bxs, collect(bP)))).curvature ==
    SymbolicAnalysis.UnknownCurvature
# A constant but indefinite P is `x[1]^2 - x[2]^2`.
@test SymbolicAnalysis.analyze(
    unwrap(SymbolicAnalysis.quad_form(bxs, [1.0 0.0; 0.0 -1.0]))
).curvature == SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(
    unwrap(SymbolicAnalysis.quad_form(bxs, [2.0 1.0; 1.0 2.0]))
).curvature == SymbolicAnalysis.Convex

# `x'Px` is nondecreasing in each x[i] over the nonnegative orthant only when P is
# *entrywise* nonnegative; positive definiteness alone does not give it. With
# P = [1 -0.9; -0.9 1] (positive definite) the composition certified
# `quad_form(exp.(v), P)` as Convex while the midpoint exceeds the chord by 1.92
# between v = [0.64, 2.0] and [1.64, 2.3]. Asserted on the rule directly: the
# end-to-end path currently degrades for an unrelated reason (an `array_literal`
# argument carries no sign, so `increasing_if_positive` yields AnyMono anyway).
@test SymbolicAnalysis.dcprule(
    SymbolicAnalysis.quad_form, bxs, [1.0 -0.9; -0.9 1.0]
)[1].monotonicity[1] === SymbolicAnalysis.AnyMono
@test SymbolicAnalysis.dcprule(
    SymbolicAnalysis.quad_form, bxs, [2.0 1.0; 1.0 2.0]
)[1].monotonicity[1] === SymbolicAnalysis.increasing_if_positive

# dotsort is a pointwise max of bilinear forms; for length-1 vectors it is x*y.
@test SymbolicAnalysis.analyze(
    unwrap(SymbolicAnalysis.dotsort(bxs, Symbolics.scalarize(bv)))
).curvature == SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(
    unwrap(SymbolicAnalysis.dotsort(bxs, [1.0, 2.0]))
).curvature == SymbolicAnalysis.Convex

# huber is concave in its threshold: for abs(x) > M it is 2M*abs(x) - M^2.
@test SymbolicAnalysis.analyze(unwrap(SymbolicAnalysis.huber(2.0, bh))).curvature ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(SymbolicAnalysis.huber(bh, 1.0))).curvature ==
    SymbolicAnalysis.Convex


# `exp(X)` on a matrix is the matrix exponential, not the scalar law applied
# pointwise. `expm` is neither operator convex nor operator monotone, so
# `sum(exp(X))` is indefinite — it fails even on SPD X with symmetric directions.
@variables ex2[1:2, 1:2] ev[1:2] ea
@test SymbolicAnalysis.analyze(unwrap(sum(exp(ex2)))).curvature ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(tr(exp(ex2)))).curvature ==
    SymbolicAnalysis.UnknownCurvature
# the elementwise form arrives through `broadcast` and keeps the scalar law
@test SymbolicAnalysis.analyze(unwrap(tr(exp.(ex2)))).curvature ==
    SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(sum(exp.(ev)))).curvature ==
    SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(exp(ea))).curvature == SymbolicAnalysis.Convex


# The matrix rules for `sqrt`, `log` and `inv` are Loewner-order statements.
# Operator concavity licenses PSD-weighted functionals — `tr(f(X))` and
# `sum(f(X)) = e'f(X)e` — but not a single entry, and the smallest entry of a
# positive definite matrix can be off-diagonal. `minimum(sqrt(X))` certified
# Concave while its second difference over the SPD cone takes both signs
# (-1.63 and +1.03 over a 400-sample probe with symmetric directions).
@variables LX[1:2, 1:2] Lv[1:2]
LXd = setmetadata(LX, SymbolicAnalysis.VarDomain, SymbolicAnalysis.semidefinite_domain())
@test SymbolicAnalysis.analyze(unwrap(minimum(sqrt(LXd)))).curvature ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(minimum(log(LXd)))).curvature ==
    SymbolicAnalysis.UnknownCurvature
# PSD-weighted consumers keep their certificates
@test SymbolicAnalysis.analyze(unwrap(tr(sqrt(LXd)))).curvature == SymbolicAnalysis.Concave
@test SymbolicAnalysis.analyze(unwrap(sum(sqrt(LXd)))).curvature == SymbolicAnalysis.Concave
@test SymbolicAnalysis.analyze(unwrap(tr(inv(LXd)))).curvature == SymbolicAnalysis.Convex
# the elementwise and vector reductions are untouched
@test SymbolicAnalysis.analyze(unwrap(minimum(log.(LX)))).curvature ==
    SymbolicAnalysis.Concave
@test SymbolicAnalysis.analyze(unwrap(minimum(Lv))).curvature == SymbolicAnalysis.Concave
# `maximum` needs no guard: for positive definite M, M[i,j] <= sqrt(M[i,i]*M[j,j])
# <= max(M[i,i], M[j,j]), so the largest entry is on the diagonal.
@test SymbolicAnalysis.analyze(unwrap(maximum(inv(LXd)))).curvature ==
    SymbolicAnalysis.Convex


# `find_curvature`'s `*` branch read `constval(args[1])` and required a `Number`,
# so a constant *matrix* coefficient was rejected: `A*x - b` did not certify while
# the broadcast `A*x .- b` did, and `norm(A*x - b)` — the least-squares objective —
# came back UnknownCurvature. It now delegates to `mul_curvature`, which handles a
# constant in any position and of any shape.
@variables lx[1:3] lx2[1:2] lXm[1:3, 1:3] la lb
lA = [1.0 2.0 3.0; 4.0 5.0 6.0]
lbv = [1.0, 2.0]
@test SymbolicAnalysis.analyze(unwrap(lA * lx - lbv)).curvature == SymbolicAnalysis.Affine
@test SymbolicAnalysis.analyze(unwrap(norm(lA * lx - lbv))).curvature ==
    SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(sum(lA * lx - lbv))).curvature ==
    SymbolicAnalysis.Affine
@test SymbolicAnalysis.analyze(unwrap(maximum(lA * lx - lbv))).curvature ==
    SymbolicAnalysis.Convex

# A linear map preserves a *curvature* only when its coefficients share a sign;
# a mixed-sign constant matrix sums convex and concave terms. An affine argument
# stays affine whatever the coefficients are.
lApos = [1.0 2.0; 3.0 4.0]
lAmix = [1.0 -2.0; 3.0 -4.0]
@test SymbolicAnalysis.analyze(unwrap(lApos * exp.(lx2))).curvature ==
    SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap((-lApos) * exp.(lx2))).curvature ==
    SymbolicAnalysis.Concave
@test SymbolicAnalysis.analyze(unwrap(lAmix * exp.(lx2))).curvature ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(lAmix * lx2)).curvature == SymbolicAnalysis.Affine

# two non-constant factors are not DCP in any position
@test SymbolicAnalysis.analyze(unwrap(la * lb)).curvature ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(lXm * lx)).curvature ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(sum(lXm * lx))).curvature ==
    SymbolicAnalysis.UnknownCurvature

# Binary `-` is increasing in its first argument; only the second is decreasing.
# A single declared monotonicity is broadcast to every slot, so `Decreasing`
# flipped the first one too and `exp.(v) .- w` — Hessian diag(exp(vᵢ)) ⪰ 0 —
# certified as Concave. Scalar `a - b` never reaches the rule (Symbolics rewrites
# it to `a + (-1)*b`); the broadcast form does.
@variables mv[1:2] mw[1:2] ma
@test SymbolicAnalysis.analyze(unwrap(mv .- mw)).curvature == SymbolicAnalysis.Affine
@test SymbolicAnalysis.analyze(unwrap(exp.(mv) .- mw)).curvature ==
    SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(sum(exp.(mv) .- mw))).curvature ==
    SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(sum(log.(mv) .- mw))).curvature ==
    SymbolicAnalysis.Concave
# convex - convex is indefinite, and unary `-` stays decreasing
@test SymbolicAnalysis.analyze(unwrap(sum(exp.(mv) .- exp.(mw)))).curvature ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(sum(.-(exp.(mv))))).curvature ==
    SymbolicAnalysis.Concave
@test SymbolicAnalysis.analyze(unwrap(-exp(ma))).curvature == SymbolicAnalysis.Concave

# `analyze` must return a curvature for every well-formed symbolic expression
# (#156, "crash instead of degrade"): each block below threw before.

# `hasdcprule(broadcast)` is unconditional while the rule forwarded to the rule
# table, so any broadcasted function without a table entry was a KeyError.
@variables bx[1:3]
@test SymbolicAnalysis.analyze(unwrap(2.0 .* bx)).curvature == SymbolicAnalysis.Affine
@test SymbolicAnalysis.analyze(unwrap(bx .* 2.0)).curvature == SymbolicAnalysis.Affine
@test SymbolicAnalysis.analyze(unwrap(sum(2.0 .* bx))).curvature == SymbolicAnalysis.Affine
@test SymbolicAnalysis.analyze(unwrap([1.0, 2.0, 3.0] .* bx)).curvature ==
    SymbolicAnalysis.Affine
@test SymbolicAnalysis.analyze(unwrap(2.0 .* exp.(bx))).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(-2.0 .* exp.(bx))).curvature ==
    SymbolicAnalysis.Concave
@test SymbolicAnalysis.analyze(unwrap(2.0 .* log.(bx))).curvature ==
    SymbolicAnalysis.Concave
# elementwise `*` of two non-constant factors is bilinear, and a broadcast of a
# function with no rule has no curvature: both must degrade, not crash.
@test SymbolicAnalysis.analyze(unwrap(bx .* bx)).curvature ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(sin.(bx))).curvature ==
    SymbolicAnalysis.UnknownCurvature
# `abs2` now has a rule, so the broadcast forwards to it and this is the
# elementwise square — Convex. The assertion covers the forwarding path; the
# genuine degradation controls above it are `bx .* bx` and `sin.(bx)`.
@test SymbolicAnalysis.analyze(unwrap(abs2.(bx))).curvature == SymbolicAnalysis.Convex
# `./` by a constant forwards to the `/` rule and is an affine rescaling — this
# assertion exists to cover that forwarding path, not to claim a degradation.
@test SymbolicAnalysis.analyze(unwrap(bx ./ 2.0)).curvature == SymbolicAnalysis.Affine
# A mixed-sign constant factor flips the curvature of some elements and not
# others, so only an affine argument survives it.
@test SymbolicAnalysis.analyze(unwrap([1.0, -2.0, 3.0] .* bx)).curvature ==
    SymbolicAnalysis.Affine
@test SymbolicAnalysis.analyze(unwrap([1.0, -2.0, 3.0] .* exp.(bx))).curvature ==
    SymbolicAnalysis.UnknownCurvature
# A broadcast power is elementwise, so the scalar power laws apply to it even
# though the base is an array.
@test SymbolicAnalysis.analyze(unwrap(bx .^ 2)).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(sum(bx .^ 2))).curvature == SymbolicAnalysis.Convex

# Odd positive powers and integer negative powers exist outside their DCP
# domain with the wrong curvature, so an undeclared real base must not certify.
# (At u=-1, u^3=-1 lies above the chord -4 between -2 and 0; u.^-1 is concave
# on (-∞, 0).) Even powers and DomainError-guarded non-integer powers are unchanged.
@variables u
@test SymbolicAnalysis.analyze(unwrap(u^3)).curvature == SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(u^3)).sign == SymbolicAnalysis.AnySign
@test SymbolicAnalysis.analyze(unwrap(u^5)).curvature == SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(u .^ 3)).curvature == SymbolicAnalysis.UnknownCurvature
# Array broadcast keeps `broadcast(^, …)` (scalar `u^-n` rewrites through `/`),
# so this is the path that hits `power_rule` for negative integer exponents.
@test SymbolicAnalysis.analyze(unwrap(bx .^ 3)).curvature == SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(bx .^ (-1))).curvature ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(bx .^ (-2))).curvature ==
    SymbolicAnalysis.UnknownCurvature
# Declared-positive / established-nonnegative bases still certify, as does the
# even-power law on R and a base that already carries a Positive sign.
@test SymbolicAnalysis.analyze(unwrap(exp(u)^3)).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(exp(u)^3)).sign == SymbolicAnalysis.Positive
@test SymbolicAnalysis.analyze(unwrap(abs(u)^3)).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(dpos^3)).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(dpos^(-1))).curvature == SymbolicAnalysis.Convex
bpos = setmetadata(
    unwrap(bx), SymbolicAnalysis.VarDomain, Symbolics.DomainSets.HalfLine{Number, :open}()
)
@test SymbolicAnalysis.analyze(unwrap(Symbolics.wrap(bpos) .^ 3)).curvature ==
    SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(Symbolics.wrap(bpos) .^ (-1))).curvature ==
    SymbolicAnalysis.Convex
# Element-domain nonnegative array: `array_domain(HalfLine(), 1)` recovers the cube.
bnneg = setmetadata(
    unwrap(bx),
    SymbolicAnalysis.VarDomain,
    SymbolicAnalysis.array_domain(Symbolics.DomainSets.HalfLine(), 1)
)
@test SymbolicAnalysis.analyze(unwrap(Symbolics.wrap(bnneg) .^ 3)).curvature ==
    SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(Symbolics.wrap(bnneg) .^ 3)).sign ==
    SymbolicAnalysis.Positive
@test SymbolicAnalysis.analyze(unwrap(exp.(bx) .^ 3)).curvature ==
    SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(abs.(bx) .^ 3)).curvature ==
    SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(u^2)).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(u^1.5)).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(u^0.5)).curvature == SymbolicAnalysis.Concave
# Huge integer exponents are outside the range Julia's `Float64^Integer`
# evaluates exactly (clamped to `Int64`), so even BigInt/UInt64 powers must not
# certify: at runtime `(-1.0)^n` is negative when the clamp turns an even `n`
# into an odd Int64.
n_huge = big(2)^64
n_uint = UInt64(1) << 63
@test SymbolicAnalysis.analyze(unwrap(u^n_huge)).curvature ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(u^n_huge)).sign == SymbolicAnalysis.AnySign
@test SymbolicAnalysis.analyze(unwrap(bx .^ n_huge)).curvature ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(u^n_uint)).curvature ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(bx .^ n_uint)).curvature ==
    SymbolicAnalysis.UnknownCurvature
# Zeroth power is the constant 1 (Affine/Positive), including broadcast.
# Scalar `u^0` constant-folds; `bx.^0` reaches `power_rule` via the elementwise path.
@test SymbolicAnalysis.analyze(unwrap(bx .^ 0)).curvature == SymbolicAnalysis.Affine
@test SymbolicAnalysis.analyze(unwrap(bx .^ 0)).sign == SymbolicAnalysis.Positive

# Matrix `Positive` under SPD / Euclidean matrix atoms is Loewner PSD, not
# entrywise ≥ 0. Entries of `inv(X)` and `X'` can be negative, so elementwise
# cubes must not certify (t^3 is concave for t < 0).
using Manifolds: SymmetricPositiveDefinite
@variables Xpsd[1:2, 1:2]
Mpsd_cube = SymmetricPositiveDefinite(2)
let r = SymbolicAnalysis.analyze(unwrap(inv(Xpsd) .^ 3), Mpsd_cube)
    @test r.curvature == SymbolicAnalysis.UnknownCurvature
    @test r.sign == SymbolicAnalysis.AnySign
end
let r = SymbolicAnalysis.analyze(unwrap(Xpsd' .^ 3), Mpsd_cube)
    @test r.curvature == SymbolicAnalysis.UnknownCurvature
    @test r.sign == SymbolicAnalysis.AnySign
end
@test SymbolicAnalysis.analyze(unwrap(sum(inv(Xpsd) .^ 3)), Mpsd_cube).curvature ==
    SymbolicAnalysis.UnknownCurvature
# Euclidean matrix sqrt is likewise PSD-not-entrywise; refuse the elementwise cube.
@test SymbolicAnalysis.analyze(unwrap(sqrt(Xpsd) .^ 3)).curvature ==
    SymbolicAnalysis.UnknownCurvature

# Symbolics folds `-c/2` into `(-1//2)*c`, so a coefficient can be a `Rational`.
@variables c d
@test SymbolicAnalysis.analyze(unwrap(-c / 2)).curvature == SymbolicAnalysis.Affine
@test SymbolicAnalysis.analyze(unwrap((1 // 2) * exp(c))).curvature ==
    SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(-exp(c) / 2)).curvature == SymbolicAnalysis.Concave

# A constant-folded expression is a `BasicSymbolic` that is neither `issym` nor
# `iscall`, so the propagation walk never annotates it.
@test SymbolicAnalysis.analyze(unwrap(c - c)).curvature == SymbolicAnalysis.Affine
@test SymbolicAnalysis.analyze(unwrap(0 * c)).curvature == SymbolicAnalysis.Affine
@test SymbolicAnalysis.analyze(unwrap(c^0)).curvature == SymbolicAnalysis.Affine
@test SymbolicAnalysis.analyze(unwrap(Num(3.0))).curvature == SymbolicAnalysis.Affine
@test SymbolicAnalysis.analyze(unwrap(exp(c) - exp(c))).curvature ==
    SymbolicAnalysis.Affine

# A symbolic exponent is not a number, so the power laws cannot branch on it.
# `c^g` with a constant base is `exp(g*log(c))`: convex, monotone with `log(c)`.
@test SymbolicAnalysis.analyze(unwrap(2^c)).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(2^c)).sign == SymbolicAnalysis.Positive
@test SymbolicAnalysis.analyze(unwrap(2.0^(c + 1))).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(2.0^exp(c))).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(0.5^(-exp(c)))).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(c^d)).curvature == SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(exp(c)^d)).curvature ==
    SymbolicAnalysis.UnknownCurvature
# `2^g` composes only with an increasing slot and `0.5^g` only with a decreasing
# one; a negative base is not real-valued for every exponent.
@test SymbolicAnalysis.analyze(unwrap(2.0^(-exp(c)))).curvature ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(0.5^exp(c))).curvature ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap((-2.0)^c)).curvature ==
    SymbolicAnalysis.UnknownCurvature

# `abs`/`conj`/`real`/`imag` are registered on ℂ, which DomainSets cannot compare
# against a `HalfLine`, so the package's own positivity annotation broke `abs`.
cpos = setmetadata(
    c, SymbolicAnalysis.VarDomain, Symbolics.DomainSets.HalfLine{Number, :open}()
)
creal = setmetadata(c, SymbolicAnalysis.VarDomain, Symbolics.DomainSets.RealLine())
@test SymbolicAnalysis.analyze(unwrap(abs(cpos))).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(abs(cpos))).sign == SymbolicAnalysis.Positive
@test SymbolicAnalysis.analyze(unwrap(abs(creal))).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(exp(abs(cpos)))).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(log(cpos))).curvature == SymbolicAnalysis.Concave
# A genuine domain mismatch still selects no rule — `log` is not concave (or
# defined) on all of the reals — but it degrades instead of throwing.
@test SymbolicAnalysis.analyze(unwrap(log(creal))).curvature ==
    SymbolicAnalysis.UnknownCurvature

# The `logdet` registration asserted `symtype(X) <: Matrix{Num}`, which no
# derived matrix expression satisfies, so `logdet` of one threw at build time.
@variables Xl[1:3, 1:3]
Xl = setmetadata(Xl, SymbolicAnalysis.VarDomain, SymbolicAnalysis.definite_domain())
Al = rand(3, 3)
@test SymbolicAnalysis.analyze(unwrap(logdet(2 * Xl))).curvature == SymbolicAnalysis.Concave
# `Al * Xl` is not symmetric, and congruence is not inferred.
@test SymbolicAnalysis.analyze(unwrap(logdet(Al * Xl))).curvature ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(logdet(Al * Xl * Al'))).curvature ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(logdet(Xl + Xl'))).curvature ==
    SymbolicAnalysis.Concave
@test SymbolicAnalysis.analyze(unwrap(-logdet(2 * Xl))).curvature == SymbolicAnalysis.Convex

# `dot`, `conv` and `kron` are linear in each argument separately but not
# jointly, so each is affine only when all but one argument is constant.
# `conv` and `kron` were registered unconditionally Affine; `dot`'s guard from
# #157 tested `issym`/`iscall`, which a *Vector* of symbolics fails, so a
# scalarized argument was read as constant.
#
# Asserted on the rules rather than through `analyze`: Symbolics expands all
# three elementwise before analysis, so the registrations are unreachable today
# and these would be false certificates only if that changed. The end-to-end
# answers are UnknownCurvature either way, via `mul_curvature`.
@variables mlx[1:3] mlX[1:2, 1:2]
mlxs = Symbolics.scalarize(mlx)
mlXu = unwrap(mlX)
mlc = [1.0, 2.0, 3.0]
mlA = [1.0 2.0; 3.0 4.0]

@test SymbolicAnalysis.dcprule(SymbolicAnalysis.conv, mlc, mlxs)[1].curvature ==
    SymbolicAnalysis.Affine
@test SymbolicAnalysis.dcprule(SymbolicAnalysis.conv, mlxs, mlxs)[1].curvature ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.dcprule(kron, mlA, mlXu)[1].curvature == SymbolicAnalysis.Affine
@test SymbolicAnalysis.dcprule(kron, mlXu, mlXu)[1].curvature ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.dcprule(dot, mlc, mlxs)[1].curvature == SymbolicAnalysis.Affine
@test SymbolicAnalysis.dcprule(dot, mlxs, mlxs)[1].curvature ==
    SymbolicAnalysis.UnknownCurvature

# the end-to-end answers, unchanged by this PR, recorded so the gap is visible
@test SymbolicAnalysis.analyze(unwrap(dot(mlc, mlxs))).curvature ==
    SymbolicAnalysis.Affine
@test SymbolicAnalysis.analyze(unwrap(SymbolicAnalysis.conv(mlc, mlxs))).curvature ==
    SymbolicAnalysis.Affine
@test SymbolicAnalysis.analyze(unwrap(SymbolicAnalysis.conv(mlxs, mlxs))).curvature ==
    SymbolicAnalysis.UnknownCurvature

# Scalar atoms that had no rule and so analyzed as UnknownCurvature (#156 G10,
# G22, G9, G11). The monotonicities are the load-bearing part: `abs2` and `cosh`
# are even, so they increase only on the nonnegative half line, and `hypot` is
# increasing in each argument only where that argument is.
@variables na nb nXm[1:3, 1:3] nv[1:3]

@test SymbolicAnalysis.analyze(unwrap(abs2(na))).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(abs2(na))).sign == SymbolicAnalysis.Positive
@test SymbolicAnalysis.analyze(unwrap(cosh(na))).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(exp2(na))).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(exp10(na))).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(expm1(na))).curvature == SymbolicAnalysis.Convex
# expm1 is negative below zero, unlike exp
@test SymbolicAnalysis.analyze(unwrap(expm1(na))).sign == SymbolicAnalysis.AnySign
@test SymbolicAnalysis.analyze(unwrap(log2(na))).curvature == SymbolicAnalysis.Concave
@test SymbolicAnalysis.analyze(unwrap(log10(na))).curvature == SymbolicAnalysis.Concave
@test SymbolicAnalysis.analyze(unwrap(hypot(na, nb))).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(hypot(na, nb))).sign == SymbolicAnalysis.Positive

# composition: an increasing-where-positive slot accepts a positive convex
# argument and refuses a concave one
@test SymbolicAnalysis.analyze(unwrap(cosh(exp(na)))).curvature == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(hypot(na, exp(nb)))).curvature ==
    SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(hypot(log(na), nb))).curvature ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(abs2(log(na)))).curvature ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(exp2(log(na)))).curvature ==
    SymbolicAnalysis.UnknownCurvature

# tril and transpose are linear, like the triu and adjoint already registered
@test SymbolicAnalysis.analyze(unwrap(tril(nXm))).curvature == SymbolicAnalysis.Affine
@test SymbolicAnalysis.analyze(unwrap(tr(tril(exp.(nXm))))).curvature ==
    SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(transpose(nv))).curvature == SymbolicAnalysis.Affine
@test SymbolicAnalysis.analyze(unwrap(sum(transpose(exp.(nv))))).curvature ==
    SymbolicAnalysis.Convex

# Atoms destroyed by tracing (#156 G7, G8, G19, G20, G21): a generic method expanded
# the registered atom before the analysis pass saw it, leaving its rule unreachable.
curv_of(ex) = SymbolicAnalysis.analyze(unwrap(ex)).curvature

@variables zv[1:4]
zvs = Symbolics.scalarize(zv)

# Only the `Arr` spelling stopped at an atom; `scalarize`/`diff` produce a `Vector`.
@test Symbolics.operation(unwrap(norm(zvs))) === norm
@test Symbolics.operation(unwrap(LogExpFunctions.logsumexp(zvs))) ===
    LogExpFunctions.logsumexp
for p in (1, 2, 3, Inf)
    @test curv_of(norm(zvs, p)) == SymbolicAnalysis.Convex
end
@test curv_of(norm(zvs)) == SymbolicAnalysis.Convex
@test curv_of(norm(diff(zv))) == SymbolicAnalysis.Convex
@test curv_of(LogExpFunctions.logsumexp(zvs)) == SymbolicAnalysis.Convex
@test curv_of(LogExpFunctions.logsumexp(exp.(zvs))) == SymbolicAnalysis.Convex
@test curv_of(norm(log.(zvs))) == SymbolicAnalysis.UnknownCurvature
@test curv_of(LogExpFunctions.logsumexp(log.(zvs))) == SymbolicAnalysis.UnknownCurvature
@test curv_of(norm(zvs, 0.5)) == SymbolicAnalysis.UnknownCurvature
@test curv_of(norm(zvs, -1)) == SymbolicAnalysis.UnknownCurvature

# The vector reaches the atom as an `array_literal`, whose rule declares a static
# `AnySign`. Reading that back instead of the elements' signs yields `AnyMono` and
# costs the three below a certificate they had while `norm` expanded to `sum(abs.(v))`.
let arg = Symbolics.arguments(propagate_sign(unwrap(norm(exp.(zvs), 1))))[1]
    @test Symbolics.operation(arg) === SymbolicAnalysis.SymbolicUtils.array_literal
    @test getsign(arg) == SymbolicAnalysis.Positive
end
let arg = Symbolics.arguments(propagate_sign(unwrap(norm(zvs, 1))))[1]
    @test getsign(arg) == SymbolicAnalysis.AnySign
end
@test curv_of(norm(exp.(zvs), 1)) == SymbolicAnalysis.Convex
@test curv_of(norm(abs.(zvs), 1)) == SymbolicAnalysis.Convex
@test curv_of(norm(exp.(zvs))) == SymbolicAnalysis.Convex

# Curvatures verified by second differences before registering: `log1pexp'' > 0` on ℝ,
# `logexpm1'' < 0` on `(0, ∞)`, a PSD Hessian for `logaddexp`, and `xexpx'' > 0` on
# `[0, ∞)` but `-0.0498` at `x = -3` — which is why that domain is a half line.
@variables s t
s_pos = Symbolics.wrap(
    setmetadata(
        unwrap(s), SymbolicAnalysis.VarDomain,
        Symbolics.DomainSets.HalfLine{Real, :open}()
    )
)

for (f, expected) in (
        (LogExpFunctions.log1pexp, SymbolicAnalysis.Convex),
        (LogExpFunctions.logexpm1, SymbolicAnalysis.Concave),
    )
    @test Symbolics.operation(unwrap(f(s))) === f
    @test curv_of(f(s)) == expected
    @test curv_of(f(s_pos)) == expected
end

# `xexpx` is the one of the three that EXISTS outside its declared domain and is
# concave there — second differences -0.0366 at x = -4 and -0.0498 at x = -3,
# inflecting exactly at -2. So it establishes the precondition instead of assuming
# it, as `/` does, and an unconstrained argument gets no certificate.
@test Symbolics.operation(unwrap(LogExpFunctions.xexpx(s))) === LogExpFunctions.xexpx
@test curv_of(LogExpFunctions.xexpx(s)) == SymbolicAnalysis.UnknownCurvature
@test curv_of(LogExpFunctions.xexpx(s_pos)) == SymbolicAnalysis.Convex
@test curv_of(LogExpFunctions.xexpx(exp(s))) == SymbolicAnalysis.Convex

@test Symbolics.operation(unwrap(LogExpFunctions.logaddexp(s, t))) ===
    LogExpFunctions.logaddexp
@test curv_of(LogExpFunctions.logaddexp(s, t)) == SymbolicAnalysis.Convex
@test curv_of(LogExpFunctions.logaddexp(s, exp(t))) == SymbolicAnalysis.Convex
@test curv_of(LogExpFunctions.logaddexp(s, log(t))) == SymbolicAnalysis.UnknownCurvature

@test curv_of(-LogExpFunctions.log1pexp(s)) == SymbolicAnalysis.Concave
@test curv_of(LogExpFunctions.log1pexp(s^2)) == SymbolicAnalysis.Convex
@test curv_of(LogExpFunctions.log1pexp(log(s))) == SymbolicAnalysis.UnknownCurvature
@test curv_of(sum(LogExpFunctions.log1pexp.(zv))) == SymbolicAnalysis.Convex
@test curv_of(LogExpFunctions.logexpm1(exp(s))) == SymbolicAnalysis.UnknownCurvature
@test curv_of(LogExpFunctions.xexpx(log(s))) == SymbolicAnalysis.UnknownCurvature

@test LogExpFunctions.log1pexp(1.0) ≈ log(1 + exp(1.0))
@test LogExpFunctions.logaddexp(1.0, 2.0) ≈ log(exp(1.0) + exp(2.0))
@test LogExpFunctions.logexpm1(1.0) ≈ log(exp(1.0) - 1)
@test LogExpFunctions.xexpx(2.0) ≈ 2.0 * exp(2.0)

# `matrix_frac` registered a stub for the nonexistent name `AbstractMatrix_frac`, so
# the atom expanded to `x' * inv(P) * x` and `canonize` handed it to `quad_form`.
@test !isdefined(SymbolicAnalysis, :AbstractMatrix_frac)
@variables mv[1:3] mP[1:3, 1:3]
@test Symbolics.operation(unwrap(SymbolicAnalysis.matrix_frac(mv, mP))) ===
    SymbolicAnalysis.matrix_frac
# `x' * inv(P) * x` is `-x'x` at `P = -I`: convex only for `P` proven positive definite
@test curv_of(SymbolicAnalysis.matrix_frac(mv, mP)) == SymbolicAnalysis.UnknownCurvature
mP = setmetadata(mP, SymbolicAnalysis.VarDomain, SymbolicAnalysis.definite_domain())
@test curv_of(SymbolicAnalysis.matrix_frac(mv, mP)) == SymbolicAnalysis.Convex
@test curv_of(SymbolicAnalysis.matrix_frac(exp.(mv), mP)) ==
    SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.matrix_frac([1.0, 2.0], [2.0 0.0; 0.0 4.0]) ≈ 1.5
# the expansion this replaces summed `x[i]^2/P[i,i]` and so reported `Positive`
@test SymbolicAnalysis.analyze(
    unwrap(SymbolicAnalysis.matrix_frac(Symbolics.scalarize(mv), Matrix(1.0I, 3, 3)))
).sign == SymbolicAnalysis.AnySign

# `xexpx` and `kldivergence` declared their domains as a *type*, so the `in` predicate
# threw instead of answering. Asserted directly, off the rule-lookup path.
let kldom = SymbolicAnalysis.dcprules_dict[SymbolicAnalysis.kldivergence][1].domain[1]
    @test [0.5, 0.25] in kldom
    @test !([0.5, -0.25] in kldom)
end
let xdom = SymbolicAnalysis.dcprule(LogExpFunctions.xexpx, unwrap(s_pos))[1].domain
    @test 0.5 in xdom
    @test !(-0.5 in xdom)
end

# Fold context must be task-local: a process-global `Ref` let concurrent SPD
# `analyze` calls poison a Euclidean one with a false Convex certificate on
# `abs(eigmax(X))`. CI runners default to one thread, so the concurrency check
# runs in a multi-threaded subprocess. Also nothing may remain after a throw.
using Manifolds: SymmetricPositiveDefinite
@testset "fold context isolation" begin
    @variables TX[1:2, 1:2]
    TX = setmetadata(TX, SymbolicAnalysis.VarDomain, SymbolicAnalysis.symmetric_domain())
    Mspd = SymmetricPositiveDefinite(2)
    e_abs = abs(eigmax(TX))
    @test analyze(e_abs).curvature == SymbolicAnalysis.UnknownCurvature
    @test analyze(e_abs, Mspd).curvature != SymbolicAnalysis.UnknownCurvature

    # Spawn a real multi-threaded Julia so Threads.@spawn can run concurrently
    # even when this parent process has Threads.nthreads() == 1.
    fold_iso_script = """
    using SymbolicAnalysis, Symbolics, Manifolds, LinearAlgebra
    n = Threads.nthreads()
    n > 1 || error("expected Threads.nthreads() > 1, got \$n")
    @variables X[1:2, 1:2]
    X = setmetadata(X, SymbolicAnalysis.VarDomain, SymbolicAnalysis.symmetric_domain())
    M = SymmetricPositiveDefinite(2)
    e = abs(eigmax(X))
    # Warm the analyze paths so the race is not masked by single-threaded compile.
    analyze(e)
    analyze(e, M)
    bad = Threads.Atomic{Int}(0)
    tot = Threads.Atomic{Int}(0)
    @sync begin
        Threads.@spawn for _ in 1:3000
            r = analyze(e)
            Threads.atomic_add!(tot, 1)
            if r.curvature != SymbolicAnalysis.UnknownCurvature
                Threads.atomic_add!(bad, 1)
            end
        end
        for _ in 1:3
            Threads.@spawn for _ in 1:3000
                analyze(e, M)
            end
        end
    end
    println("FOLD_CTX_ISOLATION nthreads=\$n tot=\$(tot[]) bad=\$(bad[])")
    """
    fold_iso_cmd = `$(Base.julia_cmd()) -t 8 --project=$(Base.active_project()) -e $(fold_iso_script)`
    fold_iso_out = read(fold_iso_cmd, String)
    fold_iso_m = match(
        r"FOLD_CTX_ISOLATION nthreads=(\d+) tot=(\d+) bad=(\d+)", fold_iso_out
    )
    @test fold_iso_m !== nothing
    @test parse(Int, fold_iso_m.captures[1]) > 1
    @test parse(Int, fold_iso_m.captures[2]) == 3000
    @test parse(Int, fold_iso_m.captures[3]) == 0
    @test SymbolicAnalysis.current_fold_ctx() === nothing
    @test analyze(e_abs).curvature == SymbolicAnalysis.UnknownCurvature

    # A throw inside `with_fold_ctx` must not leave a stale memo installed.
    poison = SymbolicAnalysis.FoldCtx(IdDict{Any, SymbolicAnalysis.NodeAnalysis}(), Mspd)
    eu = unwrap(e_abs)
    poison.memo[eu] = SymbolicAnalysis.NodeAnalysis(
        SymbolicAnalysis.Positive, SymbolicAnalysis.Convex, nothing
    )
    threw = false
    try
        SymbolicAnalysis.with_fold_ctx(poison) do
            @test SymbolicAnalysis.fold_lookup(eu) !== nothing
            error("fold-ctx-test-throw")
        end
    catch err
        threw = err isa ErrorException && occursin("fold-ctx-test-throw", err.msg)
        threw || rethrow()
    end
    @test threw
    @test SymbolicAnalysis.current_fold_ctx() === nothing
    @test SymbolicAnalysis.fold_lookup(eu) === nothing
    @test analyze(e_abs).curvature == SymbolicAnalysis.UnknownCurvature
end

# Matrix `log` declared Positive, but log(0.01I) = -log(100)·I is negative definite.
# Default `analyze(log(X))` already took the scalar AnySign rule; assert the
# array-domain table entry itself is no longer Positive.
@test all(r -> r.sign != SymbolicAnalysis.Positive, SymbolicAnalysis.dcprules_dict[log])

# `perspective(f, x, s)` inherits sign/curvature from `f` when `s > 0` is proved.
@variables px
let r = SymbolicAnalysis.analyze(unwrap(SymbolicAnalysis.perspective(exp, px, 2.0)))
    @test r.curvature == SymbolicAnalysis.Convex
    @test r.sign == SymbolicAnalysis.Positive
end
let r = SymbolicAnalysis.analyze(unwrap(SymbolicAnalysis.perspective(log, px, 2.0)))
    @test r.curvature == SymbolicAnalysis.Concave
    @test r.sign == SymbolicAnalysis.AnySign
end
let r = SymbolicAnalysis.analyze(unwrap(2 * SymbolicAnalysis.perspective(exp, px, 2.0)))
    @test r.curvature == SymbolicAnalysis.Convex
    @test r.sign == SymbolicAnalysis.Positive
end
# negativity / unknown sign of the perspective parameter is not certified
@test curv_of(SymbolicAnalysis.perspective(exp, px, -1.0)) ==
    SymbolicAnalysis.UnknownCurvature
@test curv_of(SymbolicAnalysis.perspective(exp, px, s)) ==
    SymbolicAnalysis.UnknownCurvature
# a positive VarDomain on the parameter restores the certificate
@test curv_of(SymbolicAnalysis.perspective(exp, px, s_pos)) == SymbolicAnalysis.Convex
@test curv_of(SymbolicAnalysis.perspective(log, px, s_pos)) == SymbolicAnalysis.Concave

# `inv` exists and is concave on (-∞, 0), so certify Convex/Positive only when
# the argument is known positive (same house rule as `/` and `xexpx`).
@test curv_of(Symbolics.term(inv, unwrap(s))) == SymbolicAnalysis.UnknownCurvature
@test curv_of(Symbolics.term(inv, unwrap(s_pos))) == SymbolicAnalysis.Convex
@test curv_of(SymbolicAnalysis.perspective(inv, s, 2.0)) ==
    SymbolicAnalysis.UnknownCurvature
@test curv_of(SymbolicAnalysis.perspective(inv, s, s_pos)) ==
    SymbolicAnalysis.UnknownCurvature
@test curv_of(SymbolicAnalysis.perspective(inv, s_pos, 2.0)) == SymbolicAnalysis.Convex
@test curv_of(SymbolicAnalysis.perspective(inv, s_pos, s_pos)) == SymbolicAnalysis.Convex
let r = SymbolicAnalysis.analyze(unwrap(SymbolicAnalysis.perspective(inv, s_pos, 2.0)))
    @test r.curvature == SymbolicAnalysis.Convex
    @test r.sign == SymbolicAnalysis.Positive
end

# `invprod` likewise exists for mixed-sign vectors (where `1/∏xᵢ` is concave).
@variables ipv[1:2]
@test curv_of(SymbolicAnalysis.invprod(ipv)) == SymbolicAnalysis.UnknownCurvature
ipv_pos = Symbolics.wrap(
    setmetadata(
        unwrap(ipv), SymbolicAnalysis.VarDomain,
        SymbolicAnalysis.array_domain(Symbolics.DomainSets.HalfLine{Real, :open}(), 1)
    )
)
@test curv_of(SymbolicAnalysis.invprod(ipv_pos)) == SymbolicAnalysis.Convex

# Matrix atoms exist off the PD cone, where they are not concave/convex.
let R(s) = [s 1 - s; s - 1 s]
    @test logdet(R(0.5)) < (logdet(R(0.0)) + logdet(R(1.0))) / 2
    @test real(tr(log(R(0.5)))) < (real(tr(log(R(0.0)))) + real(tr(log(R(1.0))))) / 2
    @test tr(inv(-2.0I(2))) > (tr(inv(-1.0I(2))) + tr(inv(-3.0I(2)))) / 2
end
@variables PX[1:2, 1:2] QX[1:2, 1:2] pv[1:2]
PXd = setmetadata(PX, SymbolicAnalysis.VarDomain, SymbolicAnalysis.semidefinite_domain())
for ex in (
        logdet(PX), -logdet(PX), logdet(PX) + tr(PX), logdet(2 * PX), tr(inv(PX)),
        maximum(inv(PX)), sum(inv(PX)), SymbolicAnalysis.trinv(PX), tr(log(PX)),
        sum(log(PX)), tr(sqrt(PX)), sum(sqrt(PX)), SymbolicAnalysis.matrix_frac(pv, PX),
        logdet(-PXd), logdet(PXd - [2 0; 0 2]), logdet(PXd + QX), tr(inv(PXd * PXd)),
    )
    @test curv_of(ex) == SymbolicAnalysis.UnknownCurvature
end
@test SymbolicAnalysis.analyze(unwrap(SymbolicAnalysis.trinv(PX))).sign ==
    SymbolicAnalysis.AnySign
for (ex, c) in (
        (logdet(PXd), SymbolicAnalysis.Concave), (-logdet(PXd), SymbolicAnalysis.Convex),
        (logdet(PXd) + tr(PXd), SymbolicAnalysis.Concave),
        (logdet(PXd + [1 0; 0 1]), SymbolicAnalysis.Concave),
        (tr(inv(PXd)), SymbolicAnalysis.Convex), (sum(inv(PXd)), SymbolicAnalysis.Convex),
        (SymbolicAnalysis.trinv(PXd), SymbolicAnalysis.Convex),
        (tr(log(PXd)), SymbolicAnalysis.Concave), (tr(sqrt(PXd)), SymbolicAnalysis.Concave),
        (eigmax(PXd), SymbolicAnalysis.Convex),
        (SymbolicAnalysis.matrix_frac(pv, PXd), SymbolicAnalysis.Convex),
    )
    @test curv_of(ex) == c
end
@test SymbolicAnalysis.analyze(unwrap(SymbolicAnalysis.trinv(PXd))).sign ==
    SymbolicAnalysis.Positive
# elementwise forms keep the scalar laws
@test curv_of(sum(log.(PX))) == SymbolicAnalysis.Concave
@test curv_of(sum(sqrt.(PX))) == SymbolicAnalysis.Concave

# Loewner-order curvature and PSD sign of matrix atoms are not entrywise.
let f(t) = sum(inv.(sqrt(t * [2.0 -1; -1 2]))),
        H(t) = [(t + 2) (2 - t); (2 - t) (t + 2)] / 2
    @test f(2) > (f(1) + f(3)) / 2
    @test minimum(2sqrt(H(6))) < (minimum(2sqrt(H(4))) + minimum(2sqrt(H(8)))) / 2
    @test maximum(-log(H(6))) > (maximum(-log(H(4))) + maximum(-log(H(8)))) / 2
end
@test SymbolicAnalysis.analyze(unwrap(sqrt(PXd))).sign == SymbolicAnalysis.AnySign
@test SymbolicAnalysis.analyze(unwrap(inv.(sqrt(PXd)))).sign == SymbolicAnalysis.AnySign
for ex in (
        sum(inv.(sqrt(PXd))), minimum(2sqrt(PXd)), maximum(-log(PXd)),
        sum(exp.(-sqrt(PXd))), tr([1 2; 0 1] * log(PXd)), maximum(sum(inv(PXd); dims = 1)),
        sum(log(PXd) .* log(PXd)), minimum(vec(sqrt(PXd))),
    )
    @test curv_of(ex) == SymbolicAnalysis.UnknownCurvature
end
@test curv_of(tr(-log(PXd))) == SymbolicAnalysis.Convex
@test curv_of(sum(2sqrt(PXd))) == SymbolicAnalysis.Concave
@test curv_of(tr(3 .* log(PXd) + PXd)) == SymbolicAnalysis.Concave

# A bilinear form `c' * M * d` weights entry `M[k,l]` by `c[k] * d[l]`: a
# Loewner-curved `M` keeps its curvature only under a congruence, an entrywise
# one only when every weight shares a sign.
let A = Rational{BigInt}[1 0; 0 1], B = Rational{BigInt}[2 -1; -1 2],
        f(Z) = inv(Z)[1, 2], g(Z) = [1, -1]' * (Z .^ 2) * [1, 1]
    @test f((A + B) / 2) > (f(A) + f(B)) / 2
    P, Q = zeros(Int, 2, 2), [0 0; 2 0]
    @test g((P + Q) / 2) > (g(P) + g(Q)) / 2
    h(Z) = sum([1 -1; 1 -1] * (Z .^ 2) * [1 1; 1 1])
    @test h((P + Q) / 2) > (h(P) + h(Q)) / 2
end
let h(Z) = sqrt(Z)[1, 2], A = [1.0 0; 0 1], B = [2.0 -1; -1 2]
    @test h((A + B) / 2) < (h(A) + h(B)) / 2
end
@variables BU[1:2, 1:2]
for ex in (
        [1, 0]' * inv(PXd) * [0, 1], [1, 0]' * log(PXd) * [0, 1],
        [1, 0]' * sqrt(PXd) * [0, 1], [1, 1]' * sqrt(PXd) * [1, -2],
        [1, -1]' * (BU .^ 2) * [1, 1], [1, -1]' * exp.(BU) * [1, 1],
        [1, 2]' * (BU .^ 2) * [1, -1], sum([1 -1; 1 -1] * (BU .^ 2) * [1 1; 1 1]),
    )
    @test curv_of(ex) == SymbolicAnalysis.UnknownCurvature
end
for (ex, c) in (
        ([1, -1]' * inv(PXd) * [1, -1], SymbolicAnalysis.Convex),
        ([1, 2]' * log(PXd) * [1, 2], SymbolicAnalysis.Concave),
        (tr([1 2; 3 4] * inv(PXd) * [1 2; 3 4]'), SymbolicAnalysis.Convex),
        ([1, 2]' * (BU .^ 2) * [3, 1], SymbolicAnalysis.Convex),
        ([1, 2]' * (BU .^ 2) * [-3, -1], SymbolicAnalysis.Concave),
    )
    @test curv_of(ex) == c
end

# A congruence preserves Loewner curvature, not entrywise curvature: in a factor
# mixing both it reads mixed-sign weights of the entrywise part.
let A = Rational{BigInt}[1 -1; 0 1], X0 = Matrix{Rational{BigInt}}(I, 2, 2),
        U0 = zeros(Rational{BigInt}, 2, 2), U1 = Rational{BigInt}[0 2; 0 0],
        f(U) = tr(A * (inv(X0) + U .^ 2) * A')
    @test f(U0) == 3 && f(U1) == -1
    @test f((U0 + U1) / 2) > (f(U0) + f(U1)) / 2
end
let A = [1 -1; 0 1], v = [1, -1]
    for ex in (
            tr(A * (inv(PXd) + BU .^ 2) * A'), tr(A * (sqrt(PXd) - BU .^ 2) * A'),
            v' * (inv(PXd) + BU .^ 2) * v, v' * (inv(PXd) .+ BU .^ 2) * v,
            v' * (sqrt(PXd) - exp.(BU)) * v,
        )
        @test curv_of(ex) == SymbolicAnalysis.UnknownCurvature
    end
    for ex in (
            tr(A * (inv(PXd) + BU) * A'), tr(A * (inv(PXd) - sqrt(PXd)) * A'),
            v' * (2 * inv(PXd) .+ 1) * v,
        )
        @test curv_of(ex) == SymbolicAnalysis.Convex
    end
    @test curv_of(v' * sqrt(PXd)' * v) == SymbolicAnalysis.Concave
end

# Floating-point Cholesky is not a PD proof: this matrix has determinant -2⁻⁴⁸.
let A = [5.0 11; 11 24.2]
    @test isposdef(A) && det(Rational{BigInt}.(A)) < 0
    @test curv_of(SymbolicAnalysis.matrix_frac(pv, A)) == SymbolicAnalysis.UnknownCurvature
    @test curv_of(SymbolicAnalysis.quad_form(pv, A)) == SymbolicAnalysis.UnknownCurvature
    @test curv_of(logdet(A + PX)) == SymbolicAnalysis.UnknownCurvature
end
@test curv_of(SymbolicAnalysis.matrix_frac(pv, [2.0 0; 0 4])) == SymbolicAnalysis.Convex
@test curv_of(logdet([2.0 1; 1 2] + PXd)) == SymbolicAnalysis.Concave

# `eigmax`/`eigmin` need a symmetric argument.
let A = [0.0 4; 1 0], B = Matrix(A')
    @test eigmax((A + B) / 2) > (eigmax(A) + eigmax(B)) / 2
    @test eigmin((A + B) / 2) < (eigmin(A) + eigmin(B)) / 2
end
@test curv_of(eigmax(QX)) == SymbolicAnalysis.UnknownCurvature
@test curv_of(eigmin(QX)) == SymbolicAnalysis.UnknownCurvature
@test curv_of(eigmax(QX + [1 2; 3 4])) == SymbolicAnalysis.UnknownCurvature
@test curv_of(eigmax(QX + QX')) == SymbolicAnalysis.Convex
@test curv_of(eigmin(2 * (QX + QX') + [1 2; 2 1])) == SymbolicAnalysis.Concave

# Geodesic matrix atoms carry PSD cone signs, not entrywise positivity.
let A = [2 -1 // 2; -1 // 2 2], B = [2 1; 1 2], f(Z) = sum(abs.(inv.(Z')))
    @test isposdef(A) && isposdef(B)
    @test inv.(A') == [1 // 2 -2; -2 1 // 2] && det(inv.(A')) < 0
    @test f(A) == 5 && f(B) == 3 && f((A + B) / 2) == 9 > (f(A) + f(B)) / 2
end
let M = SymmetricPositiveDefinite(2), C = [1.0 2.0; 0.0 1.0]
    @variables EX[1:2, 1:2] ev[1:2]
    for ex in (
            inv.(EX'), 1 ./ EX', -1 ./ EX', SymbolicAnalysis.xexpx.(EX'),
            SymbolicAnalysis.invprod(EX'),
        )
        r = analyze(ex, M)
        @test r.curvature == SymbolicAnalysis.UnknownCurvature
        @test r.sign == SymbolicAnalysis.AnySign
    end
    for ex in (
            sum(abs.(inv.(EX'))), sum(abs.(1 ./ EX')), sum(SymbolicAnalysis.xexpx.(EX')),
            norm(EX', 0.5), abs.(inv(EX)), norm(inv(EX)), inv(EX) .^ 2, cosh.(inv(EX)),
            abs2.(inv(EX)), norm(SymbolicAnalysis.conjugation(EX, C)),
            norm(SymbolicAnalysis.conjugation(EX, C), 0.5),
        )
        @test analyze(ex, M).curvature == SymbolicAnalysis.UnknownCurvature
    end
    for ex in (2 .* EX', EX' ./ 2)
        @test analyze(ex, M).sign == SymbolicAnalysis.AnySign
    end

    EXp = Symbolics.wrap(
        setmetadata(
            unwrap(EX), SymbolicAnalysis.VarDomain,
            Symbolics.DomainSets.HalfLine{Real, :open}()
        )
    )
    EXa = Symbolics.wrap(
        setmetadata(
            unwrap(EX), SymbolicAnalysis.VarDomain,
            SymbolicAnalysis.array_domain(Symbolics.DomainSets.HalfLine{Real, :open}(), 2)
        )
    )
    for Z in (EXp, EXa), Zp in (Z, Z'), args in ((), (M,))
        for (ex, curv, sgn) in (
                (inv.(Zp), SymbolicAnalysis.Convex, SymbolicAnalysis.Positive),
                (1 ./ Zp, SymbolicAnalysis.Convex, SymbolicAnalysis.Positive),
                (-1 ./ Zp, SymbolicAnalysis.Concave, SymbolicAnalysis.Negative),
                (SymbolicAnalysis.xexpx.(Zp), SymbolicAnalysis.Convex, SymbolicAnalysis.Positive),
                (2 .* Zp, SymbolicAnalysis.Affine, SymbolicAnalysis.Positive),
                (Zp ./ 2, SymbolicAnalysis.Affine, SymbolicAnalysis.Positive),
            )
            r = analyze(ex, args...)
            @test r.curvature == curv
            @test r.sign == sgn
        end
        @test analyze(sum(abs.(inv.(Zp))), args...).curvature == SymbolicAnalysis.Convex
        @test analyze(norm(Zp, 0.5), args...).curvature == SymbolicAnalysis.Concave
    end
    for dom in (
            Symbolics.DomainSets.HalfLine{Real, :open}(),
            SymbolicAnalysis.array_domain(Symbolics.DomainSets.HalfLine{Real, :open}(), 1),
        )
        evp = Symbolics.wrap(setmetadata(unwrap(ev), SymbolicAnalysis.VarDomain, dom))
        r = analyze(SymbolicAnalysis.invprod(evp))
        @test r.curvature == SymbolicAnalysis.Convex
        @test r.sign == SymbolicAnalysis.Positive
    end
end

# Array domain / sign must reach `getindex` and a nonnegative affine shift.
@test curv_of(inv(ipv_pos[1])) == SymbolicAnalysis.Convex
@test curv_of(Symbolics.term(inv, unwrap(ipv_pos[1]))) == SymbolicAnalysis.Convex
@test curv_of(SymbolicAnalysis.invprod(ipv_pos .+ 1)) == SymbolicAnalysis.Convex
@test curv_of(inv(s_pos + 1)) == SymbolicAnalysis.Convex
@test curv_of(inv(2 * s_pos + 1)) == SymbolicAnalysis.Convex
@test curv_of(inv(sqrt(s_pos))) == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(inv(sqrt(s_pos)))).sign == SymbolicAnalysis.Positive
@test SymbolicAnalysis.analyze(unwrap(inv(exp(x)))).sign == SymbolicAnalysis.Positive
@test curv_of(inv(abs(x))) == SymbolicAnalysis.UnknownCurvature
@test SymbolicAnalysis.analyze(unwrap(inv(abs(x)))).sign == SymbolicAnalysis.Positive
@test SymbolicAnalysis.analyze(unwrap(inv(x^2))).sign == SymbolicAnalysis.Positive
@test SymbolicAnalysis.analyze(unwrap(inv(norm(ipv)))).sign == SymbolicAnalysis.Positive
@test SymbolicAnalysis.analyze(unwrap(inv(sum(ipv_pos)^2))).sign ==
    SymbolicAnalysis.Positive
@test !SymbolicAnalysis.known_positive(unwrap(sum(ipv_pos)^2))
@test SymbolicAnalysis.analyze(unwrap(inv(1 + abs(x) + exp(y)))).sign ==
    SymbolicAnalysis.Positive
@test SymbolicAnalysis.analyze(
    unwrap(SymbolicAnalysis.perspective(exp, px, exp(s)))
).sign == SymbolicAnalysis.Positive
@test SymbolicAnalysis.analyze(
    unwrap(SymbolicAnalysis.invprod(exp.(ipv)))
).sign == SymbolicAnalysis.Positive
# `sum` / Mapreducer positivity is not trusted (`init` / empty arrays).
@test curv_of(inv(sum(ipv_pos))) == SymbolicAnalysis.UnknownCurvature
let r = SymbolicAnalysis.analyze(unwrap(inv(ipv_pos[1])))
    @test r.curvature == SymbolicAnalysis.Convex
    @test r.sign == SymbolicAnalysis.Positive
end

let
    @variables A[1:2, 1:0] B[1:0, 1:2] C[1:2, 1:2] v0[1:0]
    matrix_domain = SymbolicAnalysis.array_domain(
        Symbolics.DomainSets.HalfLine{Real, :open}(), 2
    )
    vector_domain = SymbolicAnalysis.array_domain(
        Symbolics.DomainSets.HalfLine{Real, :open}(), 1
    )
    Ap = Symbolics.wrap(setmetadata(unwrap(A), SymbolicAnalysis.VarDomain, matrix_domain))
    Bp = Symbolics.wrap(setmetadata(unwrap(B), SymbolicAnalysis.VarDomain, matrix_domain))
    Cp = Symbolics.wrap(setmetadata(unwrap(C), SymbolicAnalysis.VarDomain, matrix_domain))
    vp = Symbolics.wrap(setmetadata(unwrap(v0), SymbolicAnalysis.VarDomain, vector_domain))
    e = unwrap((Ap * Bp)[1, 1])
    @test !SymbolicAnalysis.known_positive(e)
    @test !SymbolicAnalysis.known_positive(
        Symbolics.term(exp, unwrap(Cp); type = Matrix{Real})
    )
    @test SymbolicAnalysis.dcprule(/, 1, unwrap(Cp))[1].curvature ==
        SymbolicAnalysis.UnknownCurvature
    @test SymbolicAnalysis.dcprule(inv, e)[1].curvature == SymbolicAnalysis.UnknownCurvature
    @test SymbolicAnalysis.dcprule(/, 1, e)[1].curvature == SymbolicAnalysis.UnknownCurvature
    @test SymbolicAnalysis.dcprule(
        SymbolicAnalysis.perspective, exp, unwrap(x), e
    )[1].curvature == SymbolicAnalysis.UnknownCurvature
    @test SymbolicAnalysis.dcprule(
        SymbolicAnalysis.invprod, unwrap(Ap * vp)
    )[1].curvature == SymbolicAnalysis.UnknownCurvature
end
# undeclared / mixed-sign arrays, and domains that include negatives, must not
# certify `inv`; on `[0, ∞)` it is the extended-value reciprocal.
@variables ipv_free[1:2]
@test curv_of(inv(ipv_free[1])) == SymbolicAnalysis.UnknownCurvature
@test curv_of(SymbolicAnalysis.invprod(ipv_free .+ 1)) ==
    SymbolicAnalysis.UnknownCurvature
ipv_closed = Symbolics.wrap(
    setmetadata(
        unwrap(ipv), SymbolicAnalysis.VarDomain,
        SymbolicAnalysis.array_domain(Symbolics.DomainSets.HalfLine{Real, :closed}(), 1)
    )
)
@test curv_of(inv(ipv_closed[1])) == SymbolicAnalysis.Convex
@test curv_of(SymbolicAnalysis.invprod(ipv_closed)) ==
    SymbolicAnalysis.UnknownCurvature
ipv_real = Symbolics.wrap(
    setmetadata(
        unwrap(ipv), SymbolicAnalysis.VarDomain,
        SymbolicAnalysis.array_domain(Symbolics.DomainSets.RealLine(), 1)
    )
)
@test curv_of(inv(ipv_real[1])) == SymbolicAnalysis.UnknownCurvature
s_closed = Symbolics.wrap(
    setmetadata(
        unwrap(s), SymbolicAnalysis.VarDomain,
        Symbolics.DomainSets.HalfLine{Real, :closed}()
    )
)
@test curv_of(Symbolics.term(inv, unwrap(s_closed))) == SymbolicAnalysis.Convex
@test SymbolicAnalysis.analyze(unwrap(inv(inv(s_closed)^3))).sign ==
    SymbolicAnalysis.Positive
@test !SymbolicAnalysis.known_positive(unwrap(inv(s_closed)))
@test curv_of(inv(ipv_pos[1] + (-2))) == SymbolicAnalysis.UnknownCurvature

# False-certificate reproducers: reductions ignore
# `init` / emptiness, and memoized nonnegative `Sign.Positive` must not prove
# open-half-line preconditions.
let T(f, args...) = Symbolics.term(
        f, unwrap.(args)...;
        type = f === broadcast ? Vector{Real} : Real
    )
    @variables zv0[1:0]
    zp0 = Symbolics.wrap(
        setmetadata(
            unwrap(zv0), SymbolicAnalysis.VarDomain,
            SymbolicAnalysis.array_domain(Symbolics.DomainSets.HalfLine{Real, :open}(), 1)
        )
    )
    # negative / empty reductions
    @test curv_of(inv(sum(ipv_pos; init = -10))) == SymbolicAnalysis.UnknownCurvature
    @test SymbolicAnalysis.analyze(unwrap(inv(sum(ipv_pos; init = -10)))).sign ==
        SymbolicAnalysis.AnySign
    let e = T(getindex, sum(ipv_pos; dims = 1, init = -10), 1)
        r = SymbolicAnalysis.analyze(e)
        @test r.curvature != SymbolicAnalysis.Convex
        @test r.sign != SymbolicAnalysis.Positive
    end
    let e = T(inv, T(getindex, sum(ipv_pos; dims = 1, init = -10), 1))
        r = SymbolicAnalysis.analyze(e)
        @test r.curvature == SymbolicAnalysis.UnknownCurvature
        @test r.sign == SymbolicAnalysis.AnySign
    end
    @test curv_of(inv(sum(zp0; init = -10))) == SymbolicAnalysis.UnknownCurvature
    @test curv_of(inv(sum(zp0))) == SymbolicAnalysis.UnknownCurvature
    @test curv_of(SymbolicAnalysis.invprod(sum(ipv_pos; dims = 1, init = -10.0))) ==
        SymbolicAnalysis.UnknownCurvature
    let e = T(inv, unwrap(s_pos) + T(getindex, sum(ipv_pos; dims = 1, init = -10.0), 1))
        r = SymbolicAnalysis.analyze(e)
        @test r.curvature == SymbolicAnalysis.UnknownCurvature
        @test r.sign == SymbolicAnalysis.AnySign
    end
    # zero products: Sign.Positive is nonnegative, not a strict-positivity proof
    let e = T(*, 0, s_pos)
        r = SymbolicAnalysis.analyze(e)
        @test r.sign == SymbolicAnalysis.Positive # nonnegative is fine
        @test !SymbolicAnalysis.known_positive(unwrap(e))
    end
    # `1/(0*s)` is `+∞` everywhere: the extended-value reciprocal, as `inv(t)` on `t ≥ 0`.
    let e = T(inv, T(*, 0, s_pos))
        r = SymbolicAnalysis.analyze(e)
        @test r.curvature == SymbolicAnalysis.Convex
        @test r.sign == SymbolicAnalysis.Positive
    end
    let e = T(inv, T(getindex, T(broadcast, *, 0, ipv_pos), 1))
        r = SymbolicAnalysis.analyze(e)
        @test r.curvature == SymbolicAnalysis.UnknownCurvature
        @test r.sign == SymbolicAnalysis.AnySign
    end
end

# A matrix `Positive` sign is Loewner order, so its entries inherit no sign:
# `sqrt([2 -1; -1 2])[1, 2] < 0` and `inv([2 1; 1 2])[1, 2] < 0`.
let T(f, args...; type = Real) = Symbolics.term(f, unwrap.(args)...; type)
    @variables Xg[1:2, 1:2] xg
    M = SymmetricPositiveDefinite(2)
    Xg_adj = T(adjoint, Xg; type = Matrix{Real})
    Xg_inv = T(inv, Xg; type = Matrix{Real})
    entry_cases = [
        (sqrt(Xg)[1, 2], nothing),
        (T(getindex, Xg_adj, 1, 2), M),
        (T(getindex, Xg_inv, 1, 2), M),
    ]
    for (e, Mg) in entry_cases
        @test SymbolicAnalysis.analyze(unwrap(e), Mg).sign == SymbolicAnalysis.AnySign
        for g in (LogExpFunctions.xexpx, inv)
            r = SymbolicAnalysis.analyze(T(g, e), Mg)
            @test r.curvature == SymbolicAnalysis.UnknownCurvature
            @test r.sign == SymbolicAnalysis.AnySign
        end
        @test SymbolicAnalysis.analyze(T(^, e, 3), Mg).curvature ==
            SymbolicAnalysis.UnknownCurvature
    end
    # GDCP signs describe manifold points; scalar `adjoint`/`inv` keep their DCP sign.
    for e in (T(adjoint, xg), T(inv, T(getindex, Xg_adj, 1, 2)))
        @test SymbolicAnalysis.analyze(e, M).sign == SymbolicAnalysis.AnySign
        @test SymbolicAnalysis.analyze(T(LogExpFunctions.xexpx, e), M).curvature ==
            SymbolicAnalysis.UnknownCurvature
    end
    @test SymbolicAnalysis.analyze(unwrap(tr(Xg)), M).sign == SymbolicAnalysis.Positive
    # Elementwise proofs still reach entries.
    @variables vg[1:2]
    @test SymbolicAnalysis.analyze(T(LogExpFunctions.xexpx, abs.(vg)[1])).curvature ==
        SymbolicAnalysis.Convex
    @test SymbolicAnalysis.analyze(unwrap(exp.(vg)[1])).sign == SymbolicAnalysis.Positive
end

# `tr(X .- 5)` has no sign on SPD (it is -8 at `X = I`), so element proofs on a
# positive `vp` must not certify `invprod(vp .+ tr(X .- 5))` or `inv(vp[1] + tr(X .- 5))`.
let
    @variables Xm[1:2, 1:2] vm[1:3]
    vp = Symbolics.wrap(
        setmetadata(
            unwrap(vm), SymbolicAnalysis.VarDomain,
            SymbolicAnalysis.array_domain(Symbolics.DomainSets.HalfLine{Real, :open}(), 1)
        )
    )
    M = SymmetricPositiveDefinite(2)
    a = tr(Xm .- 5)
    for e in (
            SymbolicAnalysis.invprod(vp .+ a), SymbolicAnalysis.invprod(vp .+ a .+ 1),
            inv((vp .+ a)[1]), inv(vp[1] + a),
        )
        r = SymbolicAnalysis.analyze(unwrap(e), M)
        @test r.curvature != SymbolicAnalysis.Convex
        @test r.sign == SymbolicAnalysis.AnySign
    end
    @test SymbolicAnalysis.analyze(unwrap((vp .+ a)[1]), M).sign == SymbolicAnalysis.AnySign
end

# `c/x` on a nonnegative concave `x` is convex (cvxpy's `inv_pos`), with `+∞` at 0.
let tg = Symbolics.wrap(
        setmetadata(unwrap(only(@variables tg)), SymbolicAnalysis.VarDomain, Symbolics.DomainSets.HalfLine())
    )
    for (e, curv, sgn) in [
            (inv(sqrt(tg)), SymbolicAnalysis.Convex, SymbolicAnalysis.Positive),
            (Symbolics.term(inv, unwrap(sqrt(tg))), SymbolicAnalysis.Convex, SymbolicAnalysis.Positive),
            (1 / sqrt(tg), SymbolicAnalysis.Convex, SymbolicAnalysis.Positive),
            (-2 / sqrt(tg), SymbolicAnalysis.Concave, SymbolicAnalysis.Negative),
            (1 / abs(x), SymbolicAnalysis.UnknownCurvature, SymbolicAnalysis.Positive),
            (1 / x, SymbolicAnalysis.UnknownCurvature, SymbolicAnalysis.AnySign),
            (Symbolics.term(inv, 0), SymbolicAnalysis.UnknownCurvature, SymbolicAnalysis.AnySign),
        ]
        r = SymbolicAnalysis.analyze(unwrap(e))
        @test r.curvature == curv
        @test r.sign == sgn
    end
end

# Array `Positive` is entrywise for element domains and Loewner PSD for matrix
# atoms; mixing the two proves neither. At `X = [2 -1; -1 2]`, `sqrt(X)[1, 2] < 0`,
# so `sqrt(X) + A` with `A = [0 0.1; 0.1 0]` and `sqrt(X) * I` have negative
# entries, and `norm(sqrt(X), 0.5)` violates concavity along SPD segments.
let
    @variables Xk[1:2, 1:2] Yk[1:2, 1:2] Ak[1:2, 1:2] Bk[1:2, 1:2] vk[1:3]
    nonneg(z, n) = Symbolics.wrap(
        setmetadata(
            unwrap(z), SymbolicAnalysis.VarDomain,
            SymbolicAnalysis.array_domain(Symbolics.DomainSets.HalfLine(), n)
        )
    )
    A, B, v = nonneg(Ak, 2), nonneg(Bk, 2), nonneg(vk, 1)
    M = SymmetricPositiveDefinite(2)
    for (e, Mk) in (
            (sqrt(Xk) + A, nothing), (sqrt(Xk) .+ A, nothing), (2A + sqrt(Xk), nothing),
            (sqrt(Xk) + A .* B, nothing), (sqrt(Xk) + A * B, nothing),
            (exp.(Xk) + sqrt(Yk), nothing), (sqrt(Xk) * sqrt(Yk), nothing),
            (sqrt(Xk) * A, nothing), (Xk' + A, M),
        )
        @test SymbolicAnalysis.analyze(unwrap(e), Mk).sign == SymbolicAnalysis.AnySign
    end
    for (e, Mk) in (
            (norm(sqrt(Xk), 0.5), nothing), (norm(sqrt(Xk) + A, 0.5), nothing),
            (norm(Xk' + A, 0.5), M),
        )
        @test SymbolicAnalysis.analyze(unwrap(e), Mk).curvature ==
            SymbolicAnalysis.UnknownCurvature
    end
    for e in (norm(v, 0.5), norm(A, 0.5), norm(A + B, 0.5))
        @test SymbolicAnalysis.analyze(unwrap(e)).curvature == SymbolicAnalysis.Concave
    end
    @test SymbolicAnalysis.analyze(unwrap(sqrt(Xk) + sqrt(Yk))).sign == SymbolicAnalysis.AnySign
    @test SymbolicAnalysis.analyze(unwrap(A + B)).sign == SymbolicAnalysis.Positive
    @test SymbolicAnalysis.analyze(unwrap(A * B)).sign == SymbolicAnalysis.Positive
    # Under SPD `inv(X)` is Loewner-positive, but `abs(inv(X)[1, 2])` is neither
    # convex nor geodesically convex; no norm reads a Loewner-curved matrix.
    r = SymbolicAnalysis.analyze(unwrap(abs.(inv(Xk))), M)
    @test r.curvature == SymbolicAnalysis.UnknownCurvature
    @test r.gcurvature == SymbolicAnalysis.GUnknownCurvature
    r = SymbolicAnalysis.analyze(unwrap(norm(inv(Xk))), M)
    @test r.curvature == SymbolicAnalysis.UnknownCurvature
    @test r.gcurvature == SymbolicAnalysis.GUnknownCurvature
    # Slices and maps are entrywise; at `A = [0 10; 0 0]`, `X = [2 -1; -1 2]`,
    # `A + sqrt(X)` has a negative entry, and `norm(A + inv(X))` is not convex on SPD.
    As = A[1:2, 1:2]
    for (e, Mk) in (
            (As + sqrt(Xk), nothing), (As .* sqrt(Xk), nothing), (A[:, :] .* sqrt(Xk), nothing),
            ((As + B[1:2, 1:2]) .* sqrt(Xk), nothing), (As .* inv(Xk), M), (As + inv(Xk), M),
            (map(abs, Xk) + sqrt(Yk), nothing), (map(abs, Xk) .* sqrt(Yk), nothing),
            (sqrt(Xk) ./ 2 + A, nothing),
        )
        @test SymbolicAnalysis.analyze(unwrap(e), Mk).sign == SymbolicAnalysis.AnySign
    end
    for e in (norm(As + inv(Xk)), norm(As + inv(Xk), 2))
        @test SymbolicAnalysis.analyze(unwrap(e), M).curvature != SymbolicAnalysis.Convex
    end
    for e in (As .* A, As * B[1:2, 1:2], As .+ A, map(abs, Xk) + A)
        @test SymbolicAnalysis.analyze(unwrap(e)).sign == SymbolicAnalysis.Positive
    end
    @test SymbolicAnalysis.analyze(unwrap(sqrt(Xk) ./ 2 + sqrt(Yk))).sign ==
        SymbolicAnalysis.AnySign
    @test SymbolicAnalysis.analyze(unwrap(norm(As, 0.5))).curvature == SymbolicAnalysis.Concave
end

# `norm.` is `abs` on each entry, and `sum([0 1; 1 0] .* norm.(inv(X))) = 2abs(inv(X)[1, 2])`
# is neither convex nor geodesically convex. Matrix `sqrt` of a slice has no sign.
let M = SymmetricPositiveDefinite(2), C = [0 1; 1 0]
    f(P) = sum(C .* norm.(inv(P)))
    A, B = [4 -3 // 2; -3 // 2 2], [1 // 1 0; 0 1]
    @test f((A + B) / 2) > (f(A) + f(B)) / 2
    G, H = [1.0 0; 0 1], [2.0 -1.5; -1.5 4]
    @test f(SymbolicAnalysis.Manifolds.shortest_geodesic(M, G, H, 0.5)) > (f(G) + f(H)) / 2

    @variables Xn[1:2, 1:2] An[1:3, 1:3]
    for e in (
            sum(C .* norm.(inv(Xn))), sum(C .* map(norm, inv(Xn))), sum(norm.(inv(Xn))),
            norm.(inv(Xn)), sum(C .* norm.(inv(Xn), 2)),
        )
        r = SymbolicAnalysis.analyze(unwrap(e), M)
        @test r.curvature == SymbolicAnalysis.UnknownCurvature
        @test r.gcurvature == SymbolicAnalysis.GUnknownCurvature
    end
    An_nneg = setmetadata(
        unwrap(An), SymbolicAnalysis.VarDomain,
        SymbolicAnalysis.array_domain(Symbolics.DomainSets.HalfLine(), 2)
    )
    e = sqrt(Symbolics.wrap(An_nneg)[1:2, 1:2]) + sqrt(Xn)
    @test SymbolicAnalysis.analyze(unwrap(e)).sign == SymbolicAnalysis.AnySign
end

# Elementwise proofs from `main` and from element domains hold together.
let
    @variables wv[1:2] t0
    wp = Symbolics.wrap(
        setmetadata(
            unwrap(wv), SymbolicAnalysis.VarDomain,
            SymbolicAnalysis.array_domain(Symbolics.DomainSets.HalfLine{Real, :open}(), 1)
        )
    )
    for e in (SymbolicAnalysis.invprod([1 2; 3 4] * wp), inv.(wp .+ 1), 1 ./ (2 .* wp))
        r = SymbolicAnalysis.analyze(unwrap(e))
        @test r.curvature == SymbolicAnalysis.Convex
        @test r.sign == SymbolicAnalysis.Positive
    end
    @test !SymbolicAnalysis.known_positive(unwrap([0 0; 0 0] * wp))
end
