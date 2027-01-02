using SymbolicAnalysis, Aqua, JET, SciMLTesting

const SA = SymbolicAnalysis

# SymbolicAnalysis's entire purpose is to teach the symbolic-analysis machinery
# about existing functions: it registers DCP/gDCP curvature methods (and the
# Symbolics traversal/symtype/shape hooks they need) on functions owned by Base,
# LinearAlgebra, Symbolics/SymbolicUtils, Manifolds and LogExpFunctions. Those are
# intentional, by-design extensions of non-owned functions, so they are declared to
# Aqua's piracy check via `treat_as_own`. This is the only Aqua exception the
# package needs; ambiguities, stale-deps, etc. all pass cleanly.
const SYMBOLIC_OWN = Any[
    Base.:*, Base.log, Base.sqrt,
    SA.Symbolics.promote_symtype,
    SA.SymbolicUtils.promote_shape,
    SA.Manifolds.distance, SA.LogExpFunctions.xlogx, SA.LogExpFunctions.logsumexp,
    SA.LogExpFunctions.xexpx, SA.LogExpFunctions.log1pexp,
    SA.LogExpFunctions.logaddexp, SA.LogExpFunctions.logexpm1,
]

run_qa(
    SymbolicAnalysis;
    Aqua = Aqua,
    JET = JET,
    # These Base reduction/lowering functions are the operation identities stored
    # in Symbolics terms; Base provides no public spelling for either identity.
    ei_kwargs = (;
        all_qualified_accesses_are_public = (; ignore = (:add_sum, :literal_pow)),
        # `Domain` is the owner type for DomainSets domains, but IntervalSets does
        # not declare it public. SymbolicAnalysis must subtype it for set dispatch.
        all_explicit_imports_are_public = (; ignore = (:Domain,)),
    ),
    jet = true,
    aqua_kwargs = (; piracies = (; treat_as_own = SYMBOLIC_OWN)),
    jet_kwargs = (; target_modules = (SymbolicAnalysis,), mode = :typo),
)

JET.@test_opt target_modules = (SA,) SA.fold_lookup(:x)
JET.@test_opt target_modules = (SA,) SA.bareiss_semidefinite!(BigInt[2 1; 1 2], true)
JET.@test_opt target_modules = (SA,) SA.lorentz_gram_posdef(BigInt[2 1; 1 2; 1 3])
