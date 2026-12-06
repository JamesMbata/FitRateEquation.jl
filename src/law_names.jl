# Rate-law naming. Every registered consensus law is declared once, as a `LawSpec` (which product
# releases are steady-state, which rapid-equilibrium dead-end complexes it carries), and its
# NAME is generated from that spec, so a name cannot drift from the mechanism it labels.
#
# Grammar (docs: README "Which rate law you're fitting"):
#
#   law name  :=  release { "_" deadend }
#   release   :=  "re"                                  all product releases rapid-equilibrium
#              |  ss<Product> { "_" ss<Product> }        each steady-state release, in release order
#   deadend   :=  <ligand> "E" { <bound ligand> }        e.g. atpE (ATP on free E), nadphEg6p
#
# Catalysis is always the steady-state gauge step and is never encoded. Metabolites inside a
# dead-end token are lowercase; the capital E (the enzyme) is the only uppercase letter in it.
# Dead-end tokens are sorted as plain strings; bound ligands within a token are sorted.

"""
    LawSpec(release_ss, deadends, forms)

One consensus law. `release_ss`: the product-release steps that are steady-state, in release
order (`[:NADPH]`; empty means every release is rapid-equilibrium). `deadends`: `(forms,
ligand)` pairs in the shape `_deadends` takes. `forms`: open enzyme form => ligands bound on it,
used only to spell dead-end tokens.
"""
struct LawSpec
    release_ss::Vector{Symbol}
    deadends::Vector{Tuple{Vector{Symbol},Symbol}}
    forms::Dict{Symbol,Vector{Symbol}}
end
LawSpec(release_ss::AbstractVector, deadends::AbstractVector, forms::AbstractDict) =
    LawSpec(Vector{Symbol}(release_ss),
            Vector{Tuple{Vector{Symbol},Symbol}}(deadends),
            Dict{Symbol,Vector{Symbol}}(forms))

"The release part of a law name: `re`, or one `ss<Product>` per steady-state release."
law_release_token(spec::LawSpec) =
    isempty(spec.release_ss) ? "re" : join(("ss" * String(p) for p in spec.release_ss), "_")

"The sorted dead-end tokens of a law, e.g. `[\"atpE\", \"atpEg6p\", \"nadphEg6p\"]`."
function law_deadend_tokens(spec::LawSpec)
    toks = String[]
    for (forms, lig) in spec.deadends, f in forms
        haskey(spec.forms, f) || error("law_deadend_tokens: no bound-ligand entry for form $f")
        bound = sort!(lowercase.(String.(spec.forms[f])))
        push!(toks, lowercase(String(lig)) * "E" * join(bound))
    end
    allunique(toks) ||
        error("law_deadend_tokens: two dead-end complexes spell the same token in $(toks)")
    sort!(toks)
end

"The canonical name of a law, generated from its spec."
law_name(spec::LawSpec) = Symbol(join(vcat(law_release_token(spec), law_deadend_tokens(spec)), "_"))

# -----------------------------------------------------------------------------------------
#   Aliases: the pre-0.12.0 names still resolve (with a once-per-name deprecation warning).
#   `:default` is the law a run uses when no variant is named (`deploy_variant`). `:_deploy` is
#   the internal "no variant given" sentinel several Cha functions default to; it passes through.
# -----------------------------------------------------------------------------------------
const _ALIAS_WARNED = Set{Tuple{Symbol,Symbol}}()
_reset_alias_warnings!() = empty!(_ALIAS_WARNED)

_registered_names(enz::Symbol) = Symbol[Symbol(x.name) for x in _wiring(enz).variants]

"""
    canonical_variant(enzyme, name) -> Symbol

Resolve a law name to its canonical name. Canonical names and `:_deploy` pass through;
`:default` is the enzyme's default law; a pre-0.12.0 name maps to its canonical name with a
deprecation warning (once per name per session); anything else is an error listing the
registered names. Idempotent.
"""
function canonical_variant(enz::Symbol, v::Symbol)
    v === :_deploy && return v
    v === :default && return deploy_variant(enz)
    w = _wiring(enz)
    v in _registered_names(enz) && return v
    if haskey(w.aliases, v)
        new = w.aliases[v]
        if (enz, v) ∉ _ALIAS_WARNED
            push!(_ALIAS_WARNED, (enz, v))
            @warn "FitRateEquation: the $enz law name `:$v` is deprecated; use `:$new` (see `describe_law`)."
        end
        return new
    end
    error("unknown $enz law `:$v`; registered laws: $(join(repr.(_registered_names(enz)), ", ")) " *
          "(also `:default` and the deprecated aliases $(join(repr.(sort(collect(keys(w.aliases)))), ", ")))")
end

"A canonical name plus every deprecated alias that resolves to it (for readers matching CSV strings)."
law_spellings(enz::Symbol, canonical::Symbol) =
    vcat(canonical, sort!(Symbol[old for (old, new) in _wiring(enz).aliases if new === canonical]))

"""
    describe_law(enzyme, name) -> NamedTuple

What a law is: its canonical name, release regime, dead-end tokens, deprecated alias(es) and
the row filter a run applies to the corpus.
"""
function describe_law(enz::Symbol, name::Symbol)
    c = canonical_variant(enz, name)
    v = only(filter(x -> Symbol(x.name) === c, _wiring(enz).variants))
    (name = c,
     release = isempty(v.spec.release_ss) ? "all releases rapid-equilibrium" :
               "steady-state release of " * join(String.(v.spec.release_ss), " and "),
     deadends = law_deadend_tokens(v.spec),
     old_names = law_spellings(enz, c)[2:end],
     row_filter = nameof(variant_profile(enz, c).row_filter))
end
