using Manifolds, Symbolics, SymbolicAnalysis, LinearAlgebra
using Symbolics: unwrap
using SymbolicUtils: term
using Test, Zygote, ForwardDiff
using SymbolicAnalysis: propagate_sign, propagate_curvature, propagate_gcurvature

@variables X[1:5, 1:5]

M = Manifolds.SymmetricPositiveDefinite(5)

A = rand(5, 5)
A = A * A'

ex = SymbolicAnalysis.logdet(SymbolicAnalysis.conjugation(inv(X), A)) |> unwrap
ex = propagate_sign(ex)
ex = propagate_curvature(ex)
ex = propagate_gcurvature(ex, M)
SymbolicAnalysis.getcurvature(ex)
@test SymbolicAnalysis.getgcurvature(ex) == SymbolicAnalysis.GConvex

ex = SymbolicAnalysis.logdet(tr(inv(X))) |> unwrap
ex = propagate_sign(ex)
ex = propagate_curvature(ex)
ex = propagate_gcurvature(ex, M)
@test SymbolicAnalysis.getgcurvature(ex) == SymbolicAnalysis.GConvex
SymbolicAnalysis.getcurvature(ex)

@variables Sigma[1:5, 1:5]
xs = [rand(5) for i in 1:2]
ex = sum(SymbolicAnalysis.log_quad_form(x, inv(Sigma)) for x in xs) +
    1 / 5 * logdet(Sigma) |> Symbolics.unwrap
analyze_res = SymbolicAnalysis.analyze(ex, M)
@test analyze_res.gcurvature == SymbolicAnalysis.GConvex

##Brascamplieb Problem
M = SymmetricPositiveDefinite(5)
objective_expr = logdet(SymbolicAnalysis.conjugation(X, A)) - logdet(X) |> unwrap
objective_expr = SymbolicAnalysis.propagate_sign(objective_expr)
analyze_res = analyze(objective_expr, M)
@test analyze_res.gcurvature == SymbolicAnalysis.GConvex

objective_expr = SymbolicAnalysis.propagate_gcurvature(objective_expr, M)
@test SymbolicAnalysis.getgcurvature(objective_expr) == SymbolicAnalysis.GConvex

ex = SymbolicAnalysis.tr(SymbolicAnalysis.conjugation(X, A)) |> unwrap
ex = propagate_sign(ex)
ex = propagate_curvature(ex)
ex = propagate_gcurvature(ex, M)

@test analyze(ex, M).gcurvature == SymbolicAnalysis.GConvex

# using Convex

# X = Convex.Variable(5, 5)
# Y = Convex.Variable(5, 5)
# ex = sqrt(X*Y)
# vexity(ex)

## Karcher Mean
As = [rand(5, 5) for i in 1:5]
As = [As[i] * As[i]' for i in 1:5]

ex = SymbolicAnalysis.sdivergence(X, As[1]) |> unwrap
ex = SymbolicAnalysis.propagate_sign(ex)
ex = SymbolicAnalysis.propagate_gcurvature(ex, M)

@test SymbolicAnalysis.getgcurvature(ex) == SymbolicAnalysis.GConvex

ex = sum(SymbolicAnalysis.sdivergence(X, As[i]) for i in 1:5) |> Symbolics.unwrap
ex = SymbolicAnalysis.propagate_sign(ex)
ex = SymbolicAnalysis.propagate_gcurvature(ex, M)

@test SymbolicAnalysis.getgcurvature(ex) == SymbolicAnalysis.GConvex

ex = Manifolds.distance(M, As[1], X)^2 |> Symbolics.unwrap
ex = SymbolicAnalysis.propagate_sign(ex)
ex = SymbolicAnalysis.propagate_gcurvature(ex, M)

@test SymbolicAnalysis.getgcurvature(ex) == SymbolicAnalysis.GConvex

M = SymmetricPositiveDefinite(5)
objective_expr = sum(Manifolds.distance(M, As[i], X)^2 for i in 1:5) |> Symbolics.unwrap
analyze_res = analyze(objective_expr, M)
@test analyze_res.gcurvature == SymbolicAnalysis.GConvex

@variables Y[1:5, 1:5]
ex = sqrt(X * Y)
analyze_res = analyze(ex, M)
@test analyze_res.gcurvature == SymbolicAnalysis.GUnknownCurvature

# ex = exp(X*Y) |> unwrap
# ex = SymbolicAnalysis.propagate_sign(ex)
# @test_throws SymbolicUtils.RuleRewriteError SymbolicAnalysis.propagate_gcurvature(ex)

# using Manopt, Manifolds, Random, LinearAlgebra, ManifoldDiff
# using ManifoldDiff: grad_distance, prox_distance
# Random.seed!(42);

# m = 100
# σ = 0.005
# q = Matrix{Float64}(I, 5, 5) .+ 2.0
# data2 = [exp(M, q, σ * rand(M; vector_at=q)) for i in 1:m];

# f(M, x) = sum(distance(M, x, data2[i])^2 for i in 1:m)
# f(x) = sum(distance(M, x, data2[i])^2 for i in 1:m)

# using FiniteDifferences

# r_backend = ManifoldDiff.RiemannianProjectionBackend(
#     ManifoldDiff.FiniteDifferencesBackend()
# )
# gradf1_FD(M, p) = ManifoldDiff.gradient(M, f, p, r_backend)

# m1 = gradient_descent(M, f, gradf1_FD, data2[1]; maxiter=1000)

# ################################
using Optimization,
    OptimizationManopt, Symbolics, Manifolds, Random, LinearAlgebra, SymbolicAnalysis

M = SymmetricPositiveDefinite(5)
m = 100
σ = 0.005
q = Matrix{Float64}(LinearAlgebra.I(5)) .+ 2.0

data2 = [exp(M, q, σ * rand(M; vector_at = q)) for i in 1:m];

f(x, p = nothing) = sum(SymbolicAnalysis.distance(M, data2[i], x)^2 for i in 1:5)
optf = OptimizationFunction(f, Optimization.AutoZygote())
prob = OptimizationProblem(optf, data2[1]; manifold = M, structural_analysis = true)

opt = OptimizationManopt.GradientDescentOptimizer()
@time sol = solve(prob, opt, maxiters = 100)
@test sol.objective < 1.0e-2

M = SymmetricPositiveDefinite(5)
xs = [rand(5) for i in 1:5]

function f(S, p = nothing)
    return 1 / length(xs) * sum(SymbolicAnalysis.log_quad_form(x, S) for x in xs) +
        1 / 5 * logdet(inv(S))
end

optf = OptimizationFunction(f, Optimization.AutoZygote())
prob = OptimizationProblem(
    optf,
    Array{Float64}(LinearAlgebra.I(5));
    manifold = M,
    structural_analysis = true
)

opt = OptimizationManopt.GradientDescentOptimizer()
sol = solve(prob, opt, maxiters = 10)

A = randn(5, 5) #initialize random matrix
A = A * A' #make it a SPD matrix

function matsqrt(X, p = nothing) #setup objective function
    return SymbolicAnalysis.sdivergence(X, A) +
        SymbolicAnalysis.sdivergence(X, Matrix{Float64}(LinearAlgebra.I(5)))
end

optf = OptimizationFunction(matsqrt, Optimization.AutoZygote()) #setup oracles
prob = OptimizationProblem(optf, A / 2, manifold = M, structural_analysis = true) #setup problem with manifold and initial point

sol = solve(prob, GradientDescentOptimizer(), maxiters = 1000) #solve the problem
@test sqrt(A) ≈ sol.u rtol = 1.0e-3

ex = matsqrt(X) |> unwrap
ex = SymbolicAnalysis.propagate_sign(ex)
ex = SymbolicAnalysis.propagate_gcurvature(ex, M)

@test SymbolicAnalysis.getgcurvature(ex) == SymbolicAnalysis.GConvex

##Diagonal loading
@variables X[1:5, 1:5]

ex = tr(inv(X)) + logdet(X) |> unwrap
@test analyze(ex, M).gcurvature == SymbolicAnalysis.GConvex

γ = 1 / 2
ex = (tr(X + γ * I(5)))^(2) |> unwrap

@test analyze(ex, M).gcurvature == SymbolicAnalysis.GConvex

d = 10
n = 50
@variables X[1:d, 1:d]

@variables x[1:5] X[1:5, 1:5]
ex = SymbolicAnalysis.log_quad_form(x, inv(X)) |> unwrap
ex = SymbolicAnalysis.propagate_sign(ex)
ex = SymbolicAnalysis.propagate_gcurvature(ex, M)
@test SymbolicAnalysis.getgcurvature(ex) == SymbolicAnalysis.GConvex

ys = [rand(5) for i in 1:5]
ex = SymbolicAnalysis.log_quad_form(ys, X) |> unwrap
ex = SymbolicAnalysis.propagate_sign(ex)
ex = SymbolicAnalysis.propagate_gcurvature(ex, M)
@test SymbolicAnalysis.getgcurvature(ex) == SymbolicAnalysis.GConvex

ex = SymbolicAnalysis.log_quad_form(ys, inv(X)) |> unwrap
ex = SymbolicAnalysis.propagate_sign(ex)
ex = SymbolicAnalysis.propagate_gcurvature(ex, M)
@test SymbolicAnalysis.getgcurvature(ex) == SymbolicAnalysis.GConvex

ex = SymbolicAnalysis.log_quad_form(ys, X) |> unwrap
ex = SymbolicAnalysis.propagate_sign(ex)
ex = SymbolicAnalysis.propagate_gcurvature(ex, M)
@test SymbolicAnalysis.getgcurvature(ex) == SymbolicAnalysis.GConvex

ex = sum(SymbolicAnalysis.eigsummax(log(X), 2)) |> unwrap
anres = analyze(ex, M)
@test anres.gcurvature == SymbolicAnalysis.GConvex

ex = sum(SymbolicAnalysis.schatten_norm(log(X), 3)) |> unwrap
anres = analyze(ex, M)
@test anres.gcurvature == SymbolicAnalysis.GConvex

ex = exp(SymbolicAnalysis.eigsummax(log(X), 2)) |> unwrap
anres = analyze(ex, M)
@test anres.gcurvature == SymbolicAnalysis.GConvex

ex = SymbolicAnalysis.sum_log_eigmax(X, 2) |> unwrap
anres = analyze(ex, M)
@test anres.gcurvature == SymbolicAnalysis.GConvex

ex = SymbolicAnalysis.sum_log_eigmax(exp, X, 2) |> unwrap
anres = analyze(ex, M)
@test anres.gcurvature == SymbolicAnalysis.GConvex

# Witnesses use commuting endpoints, whose geodesic midpoint is the entrywise
# geometric mean, so every value is exact in BigFloat.
@testset "SPD scalar multiples, sum_log_eigmax and constant factors" begin
    @variables X2[1:2, 1:2] v[1:2] w[1:2]
    M2 = SymmetricPositiveDefinite(2)
    gmid(P, Q) = Diagonal(sqrt.(diag(P) .* diag(Q)))

    for ex in (v + w, -1.0 * v, -1.0 * v + w)
        @test analyze(ex, M2).gcurvature == SymbolicAnalysis.GLinear
    end

    # Σᵢ₌₁ᵏ f(log λᵢ) needs f convex and nondecreasing.
    P = Diagonal(exp.(big.([1 // 10, -41 // 10])))
    Q = Diagonal(exp.(big.([-41 // 10, 1 // 10])))
    slem(f, A) = f(log(maximum(diag(A))))
    for f in (abs, x -> x^2, -, log)
        @test analyze(SymbolicAnalysis.sum_log_eigmax(f, X2, 1), M2).gcurvature ==
            SymbolicAnalysis.GUnknownCurvature
    end
    for f in (abs, x -> x^2, -)
        @test slem(f, gmid(P, Q)) > (slem(f, P) + slem(f, Q)) / 2
    end
    for f in (exp, expm1, identity)
        @test analyze(SymbolicAnalysis.sum_log_eigmax(f, X2, 1), M2).gcurvature ==
            SymbolicAnalysis.GConvex
    end
    @test analyze(SymbolicAnalysis.sum_log_eigmax(X2, 1), M2).gcurvature ==
        SymbolicAnalysis.GConvex

    # `X` is Loewner geodesically convex, so a negative multiple is concave and
    # `-X + Φ(X)` has no certificate: `tr(-X + X ∘ I/2) = -tr(X)/2`.
    H = [0.5 0.0; 0.0 0.5]
    @test analyze(-1.0 * X2, M2).gcurvature == SymbolicAnalysis.GConcave
    @test analyze(-(X2 + X2), M2).gcurvature == SymbolicAnalysis.GConcave
    E = -1.0 * X2 + SymbolicAnalysis.hadamard_product(X2, H)
    for ex in (E, tr(E), sum(E))
        @test analyze(ex, M2).gcurvature == SymbolicAnalysis.GUnknownCurvature
    end
    fE(A) = -tr(A) + tr(H .* A)
    P = Diagonal(exp.(big.([-1, 0])))
    Q = Diagonal(exp.(big.([1, 0])))
    @test fE(gmid(P, Q)) > (fE(P) + fE(Q)) / 2
    # Subtraction of arrays is `broadcast(-, A, B)`, decreasing in `B`.
    # `tr(inv(X)) - tr(X)` between `I` and `4I` gives -3 at `2I` against -3.75.
    D = inv(X2) - X2
    for ex in (D, tr(D), sum(D), tr(inv(X2) .- X2))
        @test analyze(ex, M2).gcurvature == SymbolicAnalysis.GUnknownCurvature
    end
    fD(A) = tr(inv(A)) - tr(A)
    @test fD(gmid(big(1) * I(2), big(4) * I(2))) > (fD(big(1) * I(2)) + fD(big(4) * I(2))) / 2
    C2 = [1.0 0.2; 0.2 1.0]
    for ex in (
            tr(2.0 * X2), tr(X2), tr(inv(X2)), tr(X2 + X2), tr(X2 - C2), tr(inv(X2) .+ X2),
        )
        @test analyze(ex, M2).gcurvature == SymbolicAnalysis.GConvex
    end

    # Non-scalar constant factors do not commute with the point: `e₁ᵀ X⁻¹ e₂`
    # is not the constant `e₁ᵀe₂ = 0` times `X⁻¹`. Between `I` and
    # `[2 -1; -1 2]` the midpoint gives (1 - 1/√3)/2 against a chord of 1/6.
    r = analyze([1, 0]' * inv(X2) * [0, 1], M2)
    @test r.gcurvature == SymbolicAnalysis.GUnknownCurvature
    @test (1 - 1 / sqrt(big(3))) / 2 > (0 + 1 // 3) / 2
    Q = [2.0 -1.0; -1.0 2.0]
    @test inv(Manifolds.shortest_geodesic(M2, Matrix(1.0I, 2, 2), Q, 0.5))[1, 2] ≈
        (1 - 1 / sqrt(3)) / 2
    for ex in (
            tr(SymbolicAnalysis.conjugation(-1.0 * X2, [1.0 0; 0 1])),
            tr([1.0 2; 0 1] * inv(X2) * [1.0 0; 3 1]), tr([1.0 2; 0 1] * X2 * [1.0 0; 3 1]),
            tr(-1.0 * X2 * [2.0 0; 0 1]),
        )
        @test analyze(ex, M2).gcurvature == SymbolicAnalysis.GUnknownCurvature
    end
end

B = rand(5, 5)
B = B * B'
Ys = [rand(5, 5) for i in 1:5]
Ys = [Y * Y' for Y in Ys]
ex = tr(SymbolicAnalysis.affine_map(SymbolicAnalysis.conjugation, X, B, Ys[1])) |> unwrap
anres = analyze(ex, M)
@test anres.gcurvature == SymbolicAnalysis.GConvex

ex = SymbolicAnalysis.hadamard_product(X, B) |> unwrap
anres = analyze(ex, M)
@test anres.gcurvature == SymbolicAnalysis.GConvex

A = rand(5, 5)
A = A * A'
ex = logdet(SymbolicAnalysis.affine_map(SymbolicAnalysis.hadamard_product, X, A, B)) |>
    unwrap
anres = analyze(ex, M)
@test anres.gcurvature == SymbolicAnalysis.GConvex

# The manifold-conditional signs in the geodesic rule table are gated on `M` being
# passed, so `analyze(ex, M)` must still see them (`tr` is Positive on the SPD cone).
@test analyze(tr(X), M).sign == SymbolicAnalysis.Positive
@test analyze(eigmax(X), M).sign == SymbolicAnalysis.Positive
@test analyze(tr(X)).sign == SymbolicAnalysis.AnySign

# A Euclidean rule does not imply a geodesic one. `find_gcurvature` used to fall
# back to the Euclidean rule table for any atom without a geodesic rule and treat
# that curvature as geodesic, which certified `eigmin(X)` GConcave on the SPD cone
# from its Euclidean Concave. Refuted: between A and B below, both SPD, the
# geodesic midpoint gives eigmin 2.3890 against a chord of 3.8712 — below the
# chord, so concavity fails.
@test analyze(unwrap(eigmin(X)), M).gcurvature == SymbolicAnalysis.GUnknownCurvature
@test analyze(unwrap(sqrt(X)), M).gcurvature == SymbolicAnalysis.GUnknownCurvature
@test analyze(unwrap(norm(X)), M).gcurvature == SymbolicAnalysis.GUnknownCurvature

# the numeric witness, so the assertion above is not just a recorded opinion
let A = [7.7517 1.132; 1.132 8.8903], B = [2.8936 0.3831; 0.3831 0.7551]
    M2 = Manifolds.SymmetricPositiveDefinite(2)
    γ = Manifolds.shortest_geodesic(M2, A, B, 0.5)
    @test eigmin(Symmetric(γ)) < (eigmin(Symmetric(A)) + eigmin(Symmetric(B))) / 2
end

# Atoms with a real geodesic rule keep it, and a Euclidean rule may still supply a
# composition over an argument that already carries one.
@test analyze(unwrap(tr(X)), M).gcurvature == SymbolicAnalysis.GConvex
@test analyze(unwrap(eigmax(X)), M).gcurvature == SymbolicAnalysis.GConvex
@test analyze(unwrap(logdet(X)), M).gcurvature == SymbolicAnalysis.GLinear
@test analyze(unwrap(log(tr(X))), M).gcurvature == SymbolicAnalysis.GConvex

# `logdet` on SPD is GLinear but not nonnegative (logdet(0.01I₂) ≈ -9.21). The
# false Positive sign certified `abs(logdet(X)+tr(X))` as GConvex; a geodesic
# midpoint can sit above the chord (convexity requires ≤).
@variables X2[1:2, 1:2]
M2 = SymmetricPositiveDefinite(2)
@test analyze(logdet(X2), M2).sign != SymbolicAnalysis.Positive
@test analyze(abs(logdet(X2) + tr(X2)), M2).gcurvature != SymbolicAnalysis.GConvex
let A = [
        0.19439548280694857 -0.027683931785232742;
        -0.027683931785232742 0.01892741465443008
    ],
        B = [
        0.9010733896285387 -1.365891310427168;
        -1.365891310427168 2.105439954050302
    ]
    f = P -> abs(logdet(P) + tr(P))
    γ = Manifolds.shortest_geodesic(M2, A, B, 0.5)
    @test f(γ) > (f(A) + f(B)) / 2
end
# Same false-Positive class: log(y'Xy) and sum(log λᵢ) go negative near 0.
@test analyze(SymbolicAnalysis.log_quad_form([1.0, 0.0], X2), M2).sign !=
    SymbolicAnalysis.Positive
@test analyze(SymbolicAnalysis.sum_log_eigmax(X2, 2), M2).sign !=
    SymbolicAnalysis.Positive

# Matrix products of Loewner-positive (SPD) factors are not PSD or entrywise
# positive in general, so `mul_sign` must not combine their signs with scalar
# sign arithmetic.
let D = [1 0; 0 -1], X_val = [5.0 -2.0; -2.0 1.0]
    @test isposdef(X_val)
    val = inv(X_val) * (D' * inv(X_val) * D)
    @test val ≈ [-3.0 8.0; -8.0 21.0]
    @test val[1, 1] < 0
    ex = inv(X2) * SymbolicAnalysis.conjugation(inv(X2), D)
    @test analyze(ex, M2).sign == SymbolicAnalysis.AnySign
    @test SymbolicAnalysis.getsign(SymbolicAnalysis.propagate_sign(unwrap(ex), M2)) ==
        SymbolicAnalysis.AnySign
end
@variables Y2[1:2, 1:2]
@test analyze(inv(X2) * inv(Y2), M2).sign == SymbolicAnalysis.AnySign
@test analyze(inv(X2) * inv(X2)', M2).sign == SymbolicAnalysis.AnySign
@test analyze(2 * inv(X2), M2).sign == SymbolicAnalysis.Positive
@test analyze(-2 * inv(X2), M2).sign == SymbolicAnalysis.Negative

# Broadcast rules that consume an aggregate Loewner-PSD sign do not establish
# entrywise nonnegativity for matrix multiplication.
let X_rat = [5 // 1 2; 2 1], inv_X = [1 // 1 -2; -2 5], exp_Y = [2 // 1 1; 1 2]
    @test X_rat * inv_X == [1 0; 0 1]
    @test X_rat[1, 1] > 0 && det(X_rat) > 0
    prod_val = (1 .// inv_X) * exp_Y
    @test prod_val == [3 // 2 0; -4 // 5 -1 // 10]
    @test prod_val[2, 2] < 0
    for lhs in (1 ./ inv(X2), X2 .^ 3, inv(X2) .^ (-1), inv(X2) .^ 1)
        @test !SymbolicAnalysis.is_entrywise_nonnegative(unwrap(lhs))
        ex = lhs * exp.(Y2)
        @test analyze(ex, M2).sign == SymbolicAnalysis.AnySign
        @test SymbolicAnalysis.getsign(SymbolicAnalysis.propagate_sign(unwrap(ex), M2)) ==
            SymbolicAnalysis.AnySign
    end
end

_test_myconj(X, B) = B' * X * B
Symbolics.@register_symbolic _test_myconj(X::AbstractMatrix, B::AbstractMatrix)::Matrix{Real}
SymbolicAnalysis.add_gdcprule(
    _test_myconj, SymmetricPositiveDefinite,
    SymbolicAnalysis.Positive, SymbolicAnalysis.GConvex, SymbolicAnalysis.GIncreasing
)
let B = [1 0; 0 -1], inv_X = [1 // 1 -2; -2 5]
    @test inv_X * (B' * inv_X * B) == [-3 -8; 8 21]
    atom_call = _test_myconj(inv(X2), B)
    @test SymbolicAnalysis.is_nonscalar_array(unwrap(atom_call))
    ex_reg = inv(X2) * atom_call
    @test analyze(ex_reg, M2).sign == SymbolicAnalysis.AnySign
    @test SymbolicAnalysis.getsign(SymbolicAnalysis.propagate_sign(unwrap(ex_reg), M2)) ==
        SymbolicAnalysis.AnySign
    raw_conj = SymbolicAnalysis.SymbolicUtils.term(
        _test_myconj, unwrap(inv(X2)), B; type = Matrix{Real}
    )
    ex_raw = SymbolicAnalysis.SymbolicUtils.term(
        *, unwrap(inv(X2)), raw_conj; type = Matrix{Real}
    )
    @test analyze(ex_raw, M2).sign == SymbolicAnalysis.AnySign
    @test SymbolicAnalysis.getsign(SymbolicAnalysis.propagate_sign(ex_raw, M2)) ==
        SymbolicAnalysis.AnySign
end

for (p, expected) in (
        (big(2)^64, SymbolicAnalysis.Positive),
        (big(2)^64 + 1, SymbolicAnalysis.AnySign),
        (1.0e20, SymbolicAnalysis.Positive),
        (Inf, SymbolicAnalysis.AnySign),
        (NaN, SymbolicAnalysis.AnySign),
    )
    if isfinite(p)
        @test [1 0; 0 1] .^ p == [1 0; 0 1]
    end
    ex_pow = (X2 .^ p) * exp.(Y2)
    @test analyze(ex_pow, M2).sign == expected
    @test SymbolicAnalysis.getsign(SymbolicAnalysis.propagate_sign(unwrap(ex_pow), M2)) ==
        expected
end

_test_raw_matrix(t) = exp(t) * [1 2; 2 5]
SymbolicAnalysis.add_gdcprule(
    _test_raw_matrix, SymmetricPositiveDefinite,
    SymbolicAnalysis.Positive, SymbolicAnalysis.GConvex, SymbolicAnalysis.GIncreasing
)
let inv_X = [1 // 1 -2; -2 5], C = [1 // 1 2; 2 5]
    @test inv_X * C == [-3 -8; 8 21]
    @variables s_raw
    q_raw = SymbolicAnalysis.SymbolicUtils.term(
        _test_raw_matrix, unwrap(s_raw); type = Matrix{Real}
    )
    ex_unreg = SymbolicAnalysis.SymbolicUtils.term(
        *, unwrap(inv(X2)), q_raw; type = Matrix{Real}
    )
    @test analyze(ex_unreg, M2).sign == SymbolicAnalysis.AnySign
    prop_unreg = SymbolicAnalysis.propagate_sign(ex_unreg, M2)
    @test SymbolicAnalysis.getsign(prop_unreg) == SymbolicAnalysis.AnySign
    for a in SymbolicAnalysis.SymbolicUtils.arguments(prop_unreg)
        @test SymbolicAnalysis.is_nonscalar_array(a)
    end
end

# Hadamard multiplication does not combine a Loewner-PSD factor with an entrywise-signed factor.
let Xv = [5 // 1 2; 2 1], Yv = [2 // 1 1; 1 2]
    @test isposdef(Xv) && isposdef(Yv)
    F = inv(Xv) .* triu(abs.(Yv .- 2))
    @test F == [0 -2; 0 0]
    @test dot([1, 1], F * [1, 1]) == -2
    @test dot([1, -1], F * [1, -1]) == 2
    for rhs in (
            triu(abs.(Y2 .- 2)),
            -triu(abs.(Y2 .- 2)),
            -exp.(Y2),
            Y2 .^ 2,
        )
        ex_had = inv(X2) .* rhs
        @test analyze(ex_had, M2).sign == SymbolicAnalysis.AnySign
        @test SymbolicAnalysis.getsign(SymbolicAnalysis.propagate_sign(unwrap(ex_had), M2)) ==
            SymbolicAnalysis.AnySign
    end
end

# `propagate_sign` must preserve each call node's own symtype and shape when the
# same operation is applied to scalars and to differently shaped arrays.
let
    @variables s_spd X3[1:3, 1:3]
    @test sqrt(4) + tr(sqrt([4.0 0; 0 9])) == 7
    # A matrix `sqrt` carries no sign, so only the `inv` cases certify one.
    for (ex_sc, expected) in (
            (sqrt(s_spd) + tr(sqrt(X2)), SymbolicAnalysis.AnySign),
            (sqrt(s_spd) * tr(sqrt(X2)), SymbolicAnalysis.AnySign),
            (sqrt(s_spd) + tr(sqrt(X2)) + tr(sqrt(X3)), SymbolicAnalysis.AnySign),
            (sqrt(s_spd) + tr(inv(X2)), SymbolicAnalysis.Positive),
            (sqrt(s_spd) * tr(inv(X2)), SymbolicAnalysis.Positive),
        )
        @test analyze(ex_sc, M2).sign == expected
        p_sc = SymbolicAnalysis.propagate_sign(unwrap(ex_sc), M2)
        @test SymbolicAnalysis.SymbolicUtils.symtype(p_sc) <: Real
        @test isempty(SymbolicAnalysis.SymbolicUtils.shape(p_sc))
        @test SymbolicAnalysis.getsign(p_sc) == expected
    end
    for (ex_mat, expected) in (
            (sqrt(s_spd) * sqrt(X2), SymbolicAnalysis.AnySign),
            (sqrt(s_spd) .* sqrt(X2), SymbolicAnalysis.AnySign),
            (sqrt(s_spd) * inv(X2), SymbolicAnalysis.Positive),
        )
        @test analyze(ex_mat, M2).sign == expected
        p_mat = SymbolicAnalysis.propagate_sign(unwrap(ex_mat), M2)
        @test SymbolicAnalysis.SymbolicUtils.symtype(p_mat) <: AbstractMatrix
        @test SymbolicAnalysis.SymbolicUtils.shape(p_mat) == [1:2, 1:2]
        @test SymbolicAnalysis.getsign(p_mat) == expected
    end
    q_sc = SymbolicAnalysis.SymbolicUtils.term(
        _test_raw_matrix, unwrap(s_spd); type = Real, shape = UnitRange{Int}[]
    )
    q_m2 = SymbolicAnalysis.SymbolicUtils.term(
        _test_raw_matrix, unwrap(s_spd); type = Matrix{Real}, shape = [1:2, 1:2]
    )
    q_m3 = SymbolicAnalysis.SymbolicUtils.term(
        _test_raw_matrix, unwrap(s_spd); type = Matrix{Real}, shape = [1:3, 1:3]
    )
    ex_multi = q_sc + tr(q_m2) + tr(q_m3)
    p_multi = SymbolicAnalysis.propagate_sign(ex_multi, M2)
    @test SymbolicAnalysis.SymbolicUtils.symtype(p_multi) <: Real
    @test isempty(SymbolicAnalysis.SymbolicUtils.shape(p_multi))
    @test SymbolicAnalysis.getsign(p_multi) == SymbolicAnalysis.AnySign
end

# Geodesic rules hold only at a point of the manifold: `tr(X .- 5)` can be
# negative on the SPD cone, and `tr(-X) = -tr(X)` is geodesically concave.
@testset "GDCP rules need a manifold-point argument" begin
    @variables X2[1:2, 1:2]
    xexpx = SymbolicAnalysis.LogExpFunctions.xexpx
    M2 = SymmetricPositiveDefinite(2)
    not_positive = [
        tr(X2 .- 5), tr(X2 - 5 * I(2)), tr(-X2), eigmax(-X2), tr(-X2 + I(2)),
        SymbolicAnalysis.eigsummax(log(X2), 1),
    ]
    for ex in not_positive
        @test analyze(ex, M2).sign != SymbolicAnalysis.Positive
    end
    not_convex = [
        xexpx(tr(X2 .- 5)), inv(tr(X2 .- 5)), xexpx(tr(X2 - 5 * I(2))), xexpx(tr(-X2)),
        abs(eigmax(-X2)), eigmax(-X2)^2,
    ]
    for ex in not_convex
        @test analyze(ex, M2).curvature != SymbolicAnalysis.Convex
    end
    not_gconvex = [
        tr(-X2), eigmax(-X2), tr(sin.(X2)), tr(-X2 + I(2)), tr(inv(-X2)),
        tr(inv(X2 .- 5)), tr(inv(X2 + I(2))), xexpx(tr(X2 .- 5)), tr(X2 - 5 * I(2))^2,
        abs(eigmax(-X2)), SymbolicAnalysis.eigsummax(log(X2), 1)^2,
        log(tr(X2 - I(2))),
    ]
    for ex in not_gconvex
        @test analyze(ex, M2).gcurvature != SymbolicAnalysis.GConvex
    end
    # A point's isometric images and PSD shifts keep the rule.
    for ex in [tr(X2), tr(inv(X2)), tr(2 * X2), tr(X2 + 0.5 * I(2)), eigmax(inv(X2))]
        @test analyze(ex, M2).sign == SymbolicAnalysis.Positive
    end
    for ex in [tr(inv(X2))^2, tr(2 * X2)^2, tr(X2 + 0.5 * I(2))^2, logdet(X2 + I(2))]
        @test analyze(ex, M2).gcurvature == SymbolicAnalysis.GConvex
    end
    Cns = [0.0 3.0; 0.0 0.0]
    for ex in [
            eigmax(X2 + Cns), eigmax(X2 .+ Cns), eigmax(X2 .- [0.0, 3.0]),
            SymbolicAnalysis.eigsummax(X2 + Cns, 1),
        ]
        @test analyze(ex, M2).gcurvature != SymbolicAnalysis.GConvex
    end
    @test analyze(eigmax(X2 .- 5), M2).gcurvature == SymbolicAnalysis.GConvex
    @test analyze(eigmax(X2 + [1.0 4.0; 4.0 -2.0]), M2).gcurvature ==
        SymbolicAnalysis.GConvex
    @test analyze(tr(X2), Lorentz(2)).sign != SymbolicAnalysis.Positive

    A = [0.5 0.1; 0.1 0.3]
    B = [4.0 -1.0; -1.0 3.0]
    @test tr(A .- 5) < 0
    γ = Manifolds.shortest_geodesic(M2, A, B, 0.5)
    @test tr(-γ) > (tr(-A) + tr(-B)) / 2
    xe = P -> (t = tr(P .- 5); t * exp(t))
    @test xe((A + B) / 2) > (xe(A) + xe(B)) / 2

    # det(Cind) = -1//10^18 but float.(Cind) rounds to the singular PSD ones(2, 2).
    Cind = [1 // 1 1 // 1; 1 // 1 (big(10)^18 - 1) // big(10)^18]
    @test analyze(tr(inv(X2 + Cind)), M2).sign != SymbolicAnalysis.Positive
    P = Matrix{Rational{BigInt}}(I, 2, 2) / (4 * big(10)^18)
    @test tr(inv(P + Cind)) < 0
    @test analyze(tr(inv(X2 + [1 // 1 1 // 2; 1 // 2 1 // 1])), M2).sign ==
        SymbolicAnalysis.Positive
    @test !SymbolicAnalysis.psd_const([1.0 1.0; 1.0 1 - eps() / 2])
    @test !SymbolicAnalysis.psd_const([Inf 0.0; 0.0 1.0])
    @test SymbolicAnalysis.psd_const([1 0; 0 0])

    # Against the principal-minor criteria, over every symmetric 3×3 matrix with
    # entries in -1:2 (definite, singular, indefinite and zero-pivot cases).
    minor(A, i) = det(Rational{BigInt}.(A[i, i]))
    mismatches = count(Iterators.product(ntuple(_ -> -1:2, 6)...)) do (a, b, c, d, e, f)
        A = [a b c; b d e; c e f]
        psd = all(>=(0), (minor(A, i) for i in ([1], [2], [3], [1, 2], [1, 3], [2, 3], 1:3)))
        pd = all(>(0), (minor(A, 1:k) for k in 1:3))
        SymbolicAnalysis.psd_const(A) != psd || SymbolicAnalysis.pd_constant(A) != pd
    end
    @test mismatches == 0

    for T in (Float16, Float32, Float64, BigFloat, Rational{Int}, Int, BigInt)
        @test SymbolicAnalysis.pd_constant(T[2 1; 1 2])
        @test !SymbolicAnalysis.pd_constant(T[1 1; 1 1])
        @test SymbolicAnalysis.psd_const(T[1 1; 1 1])
        @test !SymbolicAnalysis.psd_const(T[1 2; 2 1])
        @test !SymbolicAnalysis.psd_const(T[1 1; 0 1])
        @test !SymbolicAnalysis.psd_const(T[1 0 0; 0 1 0])
    end
    @test SymbolicAnalysis.pd_constant(Bool[1 0; 0 1])
    @test SymbolicAnalysis.pd_constant([1 // 3 1 // 7; 1 // 7 1 // 11])
    @test SymbolicAnalysis.pd_constant([floatmax() 0.0; 0.0 nextfloat(0.0)])
    @test !SymbolicAnalysis.psd_const([nextfloat(0.0) 1.0; 1.0 floatmax() / 2^60])
    for x in (NaN, Inf, -Inf, 1 // 0)
        @test !SymbolicAnalysis.psd_const([x 0; 0 1])
        @test !SymbolicAnalysis.pd_constant([x 0; 0 1])
    end

    # Curvature, like sign, needs each symbolic argument to be a point of `M`.
    @variables Y3[1:3, 1:3] p3[1:3]
    for (ex, M) in [
            (tr(Y3), M2), (tr(inv(Y3)), M2), (logdet(Y3 + I(3)), M2),
            (logdet(X2 + I(2)), Lorentz(2)), (log(tr(p3)), Lorentz(2)),
        ]
        @test analyze(ex, M).gcurvature == SymbolicAnalysis.GUnknownCurvature
    end
    @test analyze(tr(Y3), SymmetricPositiveDefinite(3)).gcurvature == SymbolicAnalysis.GConvex
    for ex in [SymbolicAnalysis.sdivergence(inv(X2), Y3), SymbolicAnalysis.sdivergence(Y3, inv(X2))]
        @test analyze(ex, M2).gcurvature == SymbolicAnalysis.GUnknownCurvature
    end

    # Non-point arguments of the SPD special cases must be constants.
    v = [sin(X2[1, 1]), 0]
    @test analyze(log(SymbolicAnalysis.quad_form(v, X2)), M2).gcurvature ==
        SymbolicAnalysis.GUnknownCurvature
    lq = P -> (w = [sin(P[1, 1]), 0]; log(dot(w, P * w)))
    I2 = Matrix(1.0I, 2, 2)
    @test lq(Manifolds.shortest_geodesic(M2, I2, 2I2, 0.5)) > (lq(I2) + lq(2I2)) / 2
    @test analyze(log(SymbolicAnalysis.quad_form([1.0, 2.0], X2)), M2).gcurvature ==
        SymbolicAnalysis.GConvex

    # A free parameter is admitted only if its known size fits its role.
    @variables v2[1:2] v3[1:3]
    for ex in [
            SymbolicAnalysis.log_quad_form(v3, X2), SymbolicAnalysis.quad_form(v3, X2),
            log(SymbolicAnalysis.quad_form(v3, X2)), SymbolicAnalysis.log_quad_form(v3, inv(X2)),
        ]
        @test analyze(ex, M2).gcurvature == SymbolicAnalysis.GUnknownCurvature
    end
    for ex in [
            SymbolicAnalysis.log_quad_form(v2, X2), SymbolicAnalysis.quad_form(v2, X2),
            log(SymbolicAnalysis.quad_form(v2, X2)),
        ]
        @test analyze(ex, M2).gcurvature == SymbolicAnalysis.GConvex
    end
    @variables z0[fill(1:1, 0)...]
    for y in [z0, X2, [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]]
        @test analyze(SymbolicAnalysis.log_quad_form(y, X2), M2).gcurvature ==
            SymbolicAnalysis.GUnknownCurvature
    end
    for ys in ([[1.0, 0.0]], [[1.0, 0.0], [0.0, 1.0]], [[1.0, 0.0], [0.0, 1.0], [1.0, 1.0]])
        @test analyze(SymbolicAnalysis.log_quad_form(ys, X2), M2).gcurvature ==
            SymbolicAnalysis.GConvex
    end
end

@testset "GDCP conjugation with arbitrary-precision constants" begin
    @variables X2[1:2, 1:2]
    M2 = SymmetricPositiveDefinite(2)
    @testset "Element type $T" for T in (BigFloat, Rational{BigInt})
        for B in (Matrix{T}(I, 2, 2), T[0 1; 1 0], T(2)^(-2000) * Matrix{T}(I, 2, 2))
            result = analyze(tr(SymbolicAnalysis.conjugation(X2, B)), M2)
            @test result.sign == SymbolicAnalysis.Positive
            @test result.gcurvature == SymbolicAnalysis.GConvex
        end
        for B in (zeros(T, 2, 2), T[1 2; 2 4])
            result = analyze(tr(inv(SymbolicAnalysis.conjugation(X2, B))), M2)
            @test result.gcurvature == SymbolicAnalysis.GUnknownCurvature
        end
    end
end

@testset "GDCP conjugation with BigInt constants matches Float64" begin
    @variables X2[1:2, 1:2]
    M2 = SymmetricPositiveDefinite(2)
    @testset "Element type $T" for T in (Float64, BigInt)
        for B in (Matrix{T}(I, 2, 2), T[0 1; 1 0])
            result = analyze(tr(SymbolicAnalysis.conjugation(X2, B)), M2)
            @test result.sign == SymbolicAnalysis.Positive
            @test result.gcurvature == SymbolicAnalysis.GConvex
        end
        for B in (zeros(T, 2, 2), T[1 2; 2 4])
            result = analyze(tr(inv(SymbolicAnalysis.conjugation(X2, B))), M2)
            @test result.gcurvature == SymbolicAnalysis.GUnknownCurvature
        end
    end
    B = big(2)^2000 * Matrix{BigInt}(I, 2, 2)
    result = analyze(tr(SymbolicAnalysis.conjugation(X2, B)), M2)
    @test result.sign == SymbolicAnalysis.Positive
    @test result.gcurvature == SymbolicAnalysis.GConvex
end

# For p = -1, A = diag(eᵘ, e⁻ᵘ) and B = diag(e⁻ᵘ, eᵘ) have geodesic midpoint
# I, and the midpoint value 1/2 exceeds the chord 1/(2 cosh u).
@testset "schatten_norm p-gate" begin
    @variables Xs[1:2, 1:2]
    Ms = SymmetricPositiveDefinite(2)
    for Xarg in (Xs, log(Xs))
        ex = term(SymbolicAnalysis.schatten_norm, unwrap(Xarg); type = Real)
        @test analyze(ex, Ms).gcurvature == SymbolicAnalysis.GConvex
    end
    for p in (0, 1, 2, 3)
        r = analyze(SymbolicAnalysis.schatten_norm(Xs, p), Ms)
        @test r.gcurvature == SymbolicAnalysis.GConvex
        @test r.sign == SymbolicAnalysis.Positive
    end
    for p in (-1, -2)
        r = analyze(SymbolicAnalysis.schatten_norm(Xs, p), Ms)
        @test r.gcurvature == SymbolicAnalysis.GUnknownCurvature
        @test r.sign == SymbolicAnalysis.Positive
    end
    @test analyze(
        unwrap(sum(SymbolicAnalysis.schatten_norm(log(Xs), 3))), Ms
    ).gcurvature == SymbolicAnalysis.GConvex
    for p in (0, -1)
        @test analyze(
            unwrap(sum(SymbolicAnalysis.schatten_norm(log(Xs), p))), Ms
        ).gcurvature == SymbolicAnalysis.GUnknownCurvature
    end
    let u = 1.2,
            A = Diagonal([exp(u), exp(-u)]),
            B = Diagonal([exp(-u), exp(u)]),
            f = P -> norm(eigvals(Symmetric(Matrix(P))), -1)
        γ = Manifolds.shortest_geodesic(Ms, Matrix(A), Matrix(B), 0.5)
        @test f(γ) > (f(A) + f(B)) / 2
    end
end
