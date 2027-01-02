using SymbolicAnalysis
using SymbolicAnalysis: getsign, hassign, getcurvature, hascurvature, getgcurvature,
    hasgcurvature,
    add_sign, mul_sign, add_curvature, mul_curvature,
    add_gcurvature, mul_gcurvature,
    Sign, Positive, Negative, AnySign,
    Curvature, Convex, Concave, Affine, UnknownCurvature,
    GCurvature, GConvex, GConcave, GLinear, GUnknownCurvature
using Symbolics
using Test
using AllocCheck
using Manifolds: Lorentz, SymmetricPositiveDefinite
using Random: MersenneTwister

# Test that sign/curvature accessor functions don't allocate
@testset "Allocation-free accessors" begin
    @variables x y z

    # Create expressions with metadata set
    ex_pos = SymbolicAnalysis.setsign(x, Positive)
    ex_neg = SymbolicAnalysis.setsign(y, Negative)

    # Test getsign doesn't allocate on numeric types
    @test (@allocations getsign(1.0)) == 0
    @test (@allocations getsign(-5)) == 0

    # Test hassign doesn't allocate on numeric types
    @test (@allocations hassign(1.0)) == 0
    @test (@allocations hassign(-5)) == 0

    # Test getcurvature doesn't allocate on numeric types
    @test (@allocations getcurvature(1.0)) == 0
    @test (@allocations getcurvature(-5)) == 0

    # Test hascurvature doesn't allocate on numeric types
    @test (@allocations hascurvature(1.0)) == 0
    @test (@allocations hascurvature(-5)) == 0

    # Test getgcurvature doesn't allocate on numeric types
    @test (@allocations getgcurvature(1.0)) == 0
    @test (@allocations getgcurvature(-5)) == 0

    # Test hasgcurvature doesn't allocate on numeric types
    @test (@allocations hasgcurvature(1.0)) == 0
    @test (@allocations hasgcurvature(-5)) == 0
end

@testset "Low allocation sign operations" begin
    # Test mul_sign with numeric arguments
    numeric_args = [1.0, -2.0, 3.0]
    # Warm up
    mul_sign(numeric_args)
    allocs = @allocations mul_sign(numeric_args)
    @test allocs <= 3  # Allow minimal allocations for iteration

    @variables AX[1:2, 1:2] AY[1:2, 1:2]
    dag = exp.(AX)
    for _ in 1:12
        dag = (dag .+ dag) .+ (dag .+ exp.(AY))
    end
    dag_args = Symbolics.unwrap.([dag, dag])
    @test mul_sign(dag_args) == Positive
    @test (@allocated mul_sign(dag_args)) < 16_000
end

@testset "Low allocation curvature operations" begin
    # Test with numeric arguments (should be Affine)
    numeric_args = [1.0, 2.0, 3.0]
    # Warm up
    add_curvature(numeric_args)
    mul_curvature(numeric_args)

    allocs_add = @allocations add_curvature(numeric_args)
    allocs_mul = @allocations mul_curvature(numeric_args)

    @test allocs_add <= 3
    @test allocs_mul <= 3
end

@testset "Low allocation gcurvature operations" begin
    # Test with numeric arguments (should be GLinear)
    numeric_args = [1.0, 2.0, 3.0]
    # Warm up
    add_gcurvature(numeric_args)
    mul_gcurvature(numeric_args)

    allocs_add = @allocations add_gcurvature(numeric_args)
    allocs_mul = @allocations mul_gcurvature(numeric_args)

    @test allocs_add <= 3
    @test allocs_mul <= 3
end

@testset "Analysis allocation scaling" begin
    # Regression guard for the single-pass propagation engine: the old
    # rule-rewriting engine allocated ~14 MB analyzing this expression, the
    # single-pass walk ~1.2 MB. Generous headroom over the latter so the test
    # only trips on a return to per-node rewriting, not on minor churn.
    vars = Symbolics.variables(:q, 1:200)
    ex = Symbolics.unwrap(sum(exp(v) + v^2 for v in vars))
    res = SymbolicAnalysis.analyze(ex)
    @test res.curvature == Convex
    @test (@allocated SymbolicAnalysis.analyze(ex)) < 8_000_000
end

@testset "Lorentz quadratic certification allocations" begin
    d = 40
    @variables p[1:(d + 1)]
    X = randn(MersenneTwister(204), 4d, d + 1)
    ex = SymbolicAnalysis.lorentz_least_squares(X, zeros(4d), p)
    M = Lorentz(d)
    analyze(ex, M)
    @test (@allocated analyze(ex, M)) < 45_000_000

    ex = SymbolicAnalysis.lorentz_homogeneous_quadratic(X' * X, p)
    M = SymmetricPositiveDefinite(d)
    analyze(ex, M)
    @test (@allocated analyze(ex, M)) < 100_000
end

@testset "Dense Lorentz certification allocations" begin
    for d in (80, 160)
        @variables p[1:(d + 1)]
        M = Lorentz(d)
        X = randn(MersenneTwister(204), 4d, d + 1)
        ex = lorentz_least_squares(X, zeros(4d), p)
        @test analyze(ex, M).gcurvature == GConvex
        @test (@allocated analyze(ex, M)) < (d == 80 ? 120_000_000 : 160_000_000)

        if d == 80
            block = [X[:, 1:d] zeros(4d); zeros(1, d) 1.0]
            ex = lorentz_least_squares(block, zeros(4d + 1), p)
            @test analyze(ex, M).gcurvature == GConvex
            @test (@allocated analyze(ex, M)) < 50_000_000

            ex = lorentz_homogeneous_quadratic(block' * block, p)
            @test analyze(ex, M).gcurvature == GConvex
            @test (@allocated analyze(ex, M)) < 50_000_000
        end
    end
end
