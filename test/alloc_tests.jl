using SymbolicAnalysis
using SymbolicAnalysis: getsign, hassign, getcurvature, hascurvature, getgcurvature,
    hasgcurvature,
    add_sign, mul_sign, add_curvature, mul_curvature,
    add_gcurvature, mul_gcurvature,
    Sign, Positive, Negative, AnySign,
    Curvature, Convex, Concave, Affine, UnknownCurvature,
    GCurvature, GConvex, GConcave, GLinear, GUnknownCurvature
using Symbolics
using Manifolds
using LinearAlgebra
using Random
using Test
using AllocCheck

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

    # Dense 40x40 constant in a Loewner Hadamard product must not trigger
    # unbounded exact rational elimination (~76.7 MB in the unguarded attempt).
    Random.seed!(42)
    A40 = randn(40, 40)
    C40 = A40 * A40' + I
    @variables X40[1:40, 1:40]
    M40 = SymmetricPositiveDefinite(40)
    ex40 = inv(X40) .* C40
    @test SymbolicAnalysis.analyze(ex40, M40).sign == AnySign
    SymbolicAnalysis.analyze(ex40, M40)
    @test (@allocated SymbolicAnalysis.analyze(ex40, M40)) < 250_000

    # Shared Loewner DAG must be proven once per subexpression identity (linear,
    # not exponential, allocation growth when doubling levels).
    @variables LX[1:2, 1:2] LY[1:2, 1:2]
    M2 = SymmetricPositiveDefinite(2)
    function build_loewner_dag(levels)
        a = inv(LX)
        b = inv(LY)
        for _ in 1:levels
            a, b = a .+ b, b .+ a
        end
        return Symbolics.unwrap(a .* inv(LX))
    end
    ex20 = build_loewner_dag(20)
    ex40_dag = build_loewner_dag(40)
    @test SymbolicAnalysis.analyze_fold(ex20, M2).sign == Positive
    @test SymbolicAnalysis.analyze_fold(ex40_dag, M2).sign == Positive
    SymbolicAnalysis.analyze_fold(ex20, M2)
    SymbolicAnalysis.analyze_fold(ex40_dag, M2)
    alloc20 = @allocated SymbolicAnalysis.analyze_fold(ex20, M2)
    alloc40 = @allocated SymbolicAnalysis.analyze_fold(ex40_dag, M2)
    @test alloc20 < 1_000_000
    @test alloc40 < 3 * alloc20
end
