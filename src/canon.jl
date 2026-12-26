# Symbolics flattens these products to a single `*` term.
const CANON_RULES = SymbolicUtils.Chain(
    [
        @rule adjoint(~x) * ~Y * ~x => quad_form(~x, ~Y)
        @rule adjoint(~B) * ~X * ~B => conjugation(~X, ~B)
    ]
)
const CANON_POSTWALK = SymbolicUtils.Postwalk(CANON_RULES)
const CANON_PREWALK = SymbolicUtils.Prewalk(CANON_RULES)

function canonize(ex)
    try
        ex = CANON_POSTWALK(ex)
        ex = CANON_PREWALK(ex)
        return ex
    catch
        return ex
    end
end
