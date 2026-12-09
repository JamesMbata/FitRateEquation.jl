################################################################################
#                 ENZYMERATES NAME LAYER (FRE vocabulary <-> upstream)           #
################################################################################
#
# FRE's vocabulary is EnzymeRates 0.5.0's composition-semantic parameter naming:
#   K_<ligand>_<form>          RE binding (dissociation) constant, e.g. K_G6P_ENADP
#   koff_<ligand>_<form>       SS release (off) rate,                e.g. koff_NADPH_E
#   kon_<ligand>_<form>        SS binding (on) rate,                 e.g. kon_NADPH_E
#   k_<from>_to_<to>           SS chemistry rate,                    e.g. k_EG6PNADP_to_ENADPHPGLn
# The Cha derivations, the deploy maps, micro_parameters.jl keys and every downstream
# consumer (PentosePhosphatePathway.jl param names) are written in it. EnzymeRates >= 0.6
# names every constant structurally after its reaction (`K_<complex>_to_<form>_<ligand>`,
# `k_<a>_to_<b>`), so this layer translates at the boundary: every FRE call that hands
# EnzymeRates a parameter NamedTuple, or reads parameter symbols back from it, goes through
# the `er_*` functions below. Parameter order is ASCII-sorted FRE names (0.5.0's order), so
# free vectors and fixtures keep their positions. test/test_enzymerates_names.jl replays a
# 0.5.0-generated oracle (names, order, step view, rate values) against this layer, and
# test/test_er_derivation_oracle.jl replays the 0.9.1 denominator / dependent-constant values.
#
# This file is the ONLY place FRE reaches into EnzymeRates' derivation (`Derivation._solve`,
# `Derivation._law`) and reads the fields of its public `Mechanism` / `CatalyticScheme` /
# `Step` types. EnzymeRates 0.11/0.12 exposes the rate law only as a compiled function, so
# the pieces FRE's Cha pipeline needs beyond it (which constants are independent, the
# Haldane / Wegscheider relations, the denominator polynomial) are read here.
#
# THE FRE BASIS.  Upstream picks the independent constants of a mechanism by its own
# elimination order. 0.9.1's choice for the one Wegscheider cycle of every registered FRE
# mechanism (the substrate-binding square) differs from 0.11/0.12's, and FRE's fitted vector,
# `free_params`, and every fixture are written in 0.9.1's. `_fre_basis` therefore re-solves
# each upstream Wegscheider relation for 0.9.1's member (the highest-numbered constant of the
# relation that is not a release to free enzyme), by exact rational substitution into every
# other relation. Upstream is then handed ITS independents, computed from FRE's.

const _Der = EnzymeRates.Derivation

"""
    legacy_param_name(s::Symbol, modifiers = ()) -> Symbol

Translate one upstream (structural) parameter name to FRE's (0.5.0) name. A ligand listed in
`modifiers` (a dead-end inhibitor that binds the catalytic site, declared `modifiers:` in the
mechanism) carries FRE's `inh` tag in the translated name (`K_ATPinh_E`).
"""
function legacy_param_name(s::Symbol, modifiers = ())
    s in (:Keq, :E_total) && return s
    mt = match(r"^(K|k)_(.+)_to_(.+)$", String(s))
    mt === nothing && error("legacy_param_name: unrecognized parameter name $s")
    kind, a, b = mt.captures
    as, bs = split(a, '_'), split(b, '_')
    lig(x) = Symbol(x) in modifiers ? string(x, "inh") : String(x)
    if kind == "K"
        # RE constants are named in the release direction: complex -> form + ligand.
        (length(as) == 1 && length(bs) == 2) ||
            error("legacy_param_name: $s is not a binding constant (no 0.5.0 form)")
        return Symbol("K_", lig(bs[2]), "_", bs[1])
    end
    length(as) == 1 && length(bs) == 1 && return s                   # chemistry
    length(as) == 1 && length(bs) == 2 && return Symbol("koff_", lig(bs[2]), "_", bs[1])
    length(as) == 2 && length(bs) == 1 && return Symbol("kon_", lig(as[2]), "_", as[1])
    error("legacy_param_name: unrecognized rate-constant shape $s")
end

# ---------------------------------------------------------------------------------------
# Relations in log space: a dependent constant d satisfies
#     log d = keq * log(Keq) + sum_i f_i * log(x_i)
# over independents x_i. A `_Rel` holds (keq, factors) with exact rational exponents.
# ---------------------------------------------------------------------------------------
const _Rat = Rational{Int}
struct _Rel
    keq::_Rat
    factors::Dict{Symbol,_Rat}
end

"A release to free enzyme (`K_<complex>_to_E_<ligand>`): never made dependent by FRE's basis."
_releases_to_free_enzyme(s::Symbol) = occursin(r"^K_[^_]+_to_E_[^_]+$", String(s))

"""
    _fre_basis(s, names) -> (indep::Vector{Symbol}, rels::Dict{Symbol,_Rel})

Re-solve the upstream joint solve `s` in FRE's basis: the independents and the relations of
every dependent constant (Haldane and Wegscheider; kinetic-group pins are not constants of
the rate law). All names are upstream names.
"""
function _fre_basis(s)
    nm = s.names
    pos = Dict(n => i for (i, n) in enumerate(nm))
    rels = Dict{Symbol,_Rel}()
    wegs = Symbol[]
    for d in s.dependents
        d.label === :kinetic_group && continue
        n = nm[d.col]
        rels[n] = _Rel(_Rat(d.keq), Dict{Symbol,_Rat}(nm[i] => _Rat(e) for (i, e) in d.factors))
        d.label === :wegscheider && push!(wegs, n)
    end
    indep = Symbol[nm[i] for i in s.independents]
    for p in wegs
        haskey(rels, p) || continue
        r = rels[p]
        pool = [c for c in [p; collect(keys(r.factors))] if !_releases_to_free_enzyme(c)]
        isempty(pool) && continue
        c = pool[argmax([pos[x] for x in pool])]
        c === p && continue
        # Solve   log p = keq*logKeq + sum f_i log x_i   for c (exponent e_c):
        #   log c = (1/e_c) log p - sum_{i != c} (f_i/e_c) log x_i - (keq/e_c) log Keq
        ec = r.factors[c]
        newf = Dict{Symbol,_Rat}(p => 1 // ec)
        for (x, f) in r.factors
            x === c || (newf[x] = -f // ec)
        end
        crel = _Rel(-r.keq // ec, newf)
        delete!(rels, p)
        # c leaves the independents, p joins them.
        indep = [x === c ? p : x for x in indep]
        # Substitute c in every remaining relation.
        for (n, rr) in collect(rels)
            g = get(rr.factors, c, _Rat(0))
            iszero(g) && continue
            f2 = copy(rr.factors); delete!(f2, c)
            for (x, f) in crel.factors
                f2[x] = get(f2, x, _Rat(0)) + g * f
                iszero(f2[x]) && delete!(f2, x)
            end
            rels[n] = _Rel(rr.keq + g * crel.keq, f2)
        end
        rels[c] = crel
    end
    indep, rels
end

# Per-mechanism translation, cached by mechanism value (identity first: callers hold the
# same Mechanism object across a fit, and hashing one is not free).
const _ER_ID_CACHE = IdDict{Any,Any}()
const _ER_NAME_CACHE = Dict{Any,Any}()
const _ER_NAME_LOCK = ReentrantLock()

"Names of the metabolites declared `modifiers:` (neither substrate nor product)."
function _modifier_names(m)
    c = m.catalytic
    [c.metabolites[i] for i in eachindex(c.metabolites)
     if !(i in c.substrates) && !(i in c.products)]
end

function _er_names(m)
    lock(_ER_NAME_LOCK) do
        get!(_ER_ID_CACHE, m) do
            get!(_ER_NAME_CACHE, m) do
                _Der._is_allosteric(m) &&
                    error("FitRateEquation: allosteric mechanisms are not supported")
                s = _Der._solve(m)
                mods = _modifier_names(m)
                indep, rels = _fre_basis(s)
                up = Tuple(Symbol[s.names[i] for i in s.independents])
                # Translate only the constants the law uses (an RE isomerization constant
                # has no 0.5.0 form and is never an independent or a dependent of FRE's).
                used = unique!([indep; collect(keys(rels)); collect(up)])
                fre = Dict{Symbol,Symbol}(n => legacy_param_name(n, mods) for n in used)
                allunique(values(fre)) ||
                    error("legacy name collision in $(m): $(collect(values(fre)))")
                sorted = Tuple(sort([fre[n] for n in indep]; by = String))
                indepset = Set(indep)
                # Upstream independents that FRE's basis treats as dependent.
                up_rel = Dict{Symbol,_Rel}(u => rels[u] for u in up if !(u in indepset))
                # Every remaining relation is a dependent of FRE's basis, FRE-named, sorted.
                dep = sort([fre[n] => r for (n, r) in rels]; by = x -> String(first(x)))
                (up = up, fre = fre, indep = indep, sorted = sorted, up_rel = up_rel,
                 rels = rels, dep = dep, rate = EnzymeRates.compile_rate_equation(m),
                 mods = mods, law = Ref{Any}(nothing))
            end
        end
    end
end

"Fitted parameter names in FRE vocabulary, ASCII-sorted (EnzymeRates 0.5.0's order)."
er_fitted_params(m) = _er_names(m).sorted

"All rate_equation parameter names in FRE vocabulary: fitted, then Keq and E_total."
er_parameters(m) = (er_fitted_params(m)..., :Keq, :E_total)

"Names of the dependent constants (Haldane / Wegscheider) in FRE's basis, FRE vocabulary."
er_dependent_params(m) = Tuple(first.(_er_names(m).dep))

_pow(x, e::_Rat) = isone(denominator(e)) ? x^numerator(e) : x^(numerator(e) / denominator(e))

# value of a relation at FRE-named independents `p` (and `p.Keq`)
function _rel_value(n, r::_Rel, p::NamedTuple)
    v = _pow(p.Keq, r.keq)
    for (x, f) in r.factors
        v = v * _pow(getfield(p, n.fre[x]), f)
    end
    v
end

"Upstream independents' values (upstream order) from an FRE-vocabulary params NamedTuple."
function _upstream_values(n, p::NamedTuple)
    map(n.up) do u
        r = get(n.up_rel, u, nothing)
        r === nothing ? getfield(p, n.fre[u]) : _rel_value(n, r, p)
    end
end

"Re-key an FRE-vocabulary params NamedTuple into upstream names and order (AD-safe)."
function _to_upstream(m, p::NamedTuple)
    n = _er_names(m)
    NamedTuple{(n.up..., :Keq, :E_total)}((_upstream_values(n, p)..., p.Keq, p.E_total))
end

"EnzymeRates' rate law (per `E_total`) with an FRE-vocabulary params NamedTuple."
function er_rate_equation(m, concs, p::NamedTuple)
    n = _er_names(m)
    up = NamedTuple{n.up}(_upstream_values(n, p))
    n.rate(concs, up, p.Keq) * p.E_total
end

"""
    er_dependent_values(m, p) -> Dict{Symbol,Real}

The value of every dependent constant (FRE's basis, FRE vocabulary) from the FRE-vocabulary
`p` (independents and `Keq`), by its Haldane / Wegscheider relation.
"""
function er_dependent_values(m, p::NamedTuple)
    n = _er_names(m)
    Dict(name => _rel_value(n, r, p) for (name, r) in n.dep)
end

"""
    er_denominator_terms(m) -> Vector{NamedTuple{(:conc, :coeff, :k)}}

The rate law's denominator polynomial, one entry per term: `conc` = the concentration monomial
(sorted `metabolite => power` pairs, empty for the free-enzyme term), `coeff` = its integer
coefficient, `k` = the rate-constant monomial as `name => exponent` pairs in FRE vocabulary
(exponents are exact rationals; `:Keq` may appear). EnzymeRates >= 0.10 writes the law over its
independent constants only, so every `k` name is an upstream independent; for the one tied pair
that FRE's basis swaps (see `_fre_basis`) the name is that upstream independent's FRE name.
Derived once per mechanism.
"""
function er_denominator_terms(m)
    n = _er_names(m)
    T = n.law[]
    if T === nothing
        L = _Der._law(m, _Der._solve(m))
        vars = L.vars
        T = map(collect(L.D.terms)) do (mono, c)
            conc = Pair{Symbol,Int}[vars.names[i] => Int(e) for (i, e) in mono if vars.conc[i]]
            k = Pair{Symbol,_Rat}[(vars.names[i] === :Keq ? :Keq : n.fre[vars.names[i]]) => _Rat(e)
                                  for (i, e) in mono if !vars.conc[i]]
            (conc = sort!(conc; by = first), coeff = c, k = sort!(k; by = first))
        end
        n.law[] = T
    end
    T
end

"""
    er_denominator_bins(m, p) -> Dict{Vector{Pair{Symbol,Int}}, Float64}

The denominator at the FRE-vocabulary params `p` (independents and `Keq`), summed by
concentration monomial: key = the `conc` monomial of `er_denominator_terms` (empty = the
concentration-free, free-enzyme term), value = the numeric coefficient with every rate constant
substituted.
"""
function er_denominator_bins(m, p::NamedTuple)
    n = _er_names(m)
    # FRE-vocabulary value of every constant the terms use: independents are in `p`; an
    # upstream independent FRE treats as dependent comes from its relation.
    byfre = Dict{Symbol,Any}(n.fre[u] => v for (u, v) in zip(n.up, _upstream_values(n, p)))
    byfre[:Keq] = p.Keq
    bins = Dict{Vector{Pair{Symbol,Int}},Float64}()
    for t in er_denominator_terms(m)
        val = float(t.coeff)
        for (k, e) in t.k
            val *= float(_pow(byfre[k], e))
        end
        bins[t.conc] = get(bins, t.conc, 0.0) + val
    end
    bins
end

"Elementary steps as 0.5.0's `reactions`: ((form, consumed...), (form, released...), is_eq, group)."
function er_reactions(m)
    c = m.catalytic
    mets, forms = c.metabolites, c.enzyme_forms
    Tuple(((forms[st.from], (mets[i] for i in st.taken_up)...),
           (forms[st.to], (mets[i] for i in st.given_off)...),
           st.rapid_equilibrium, st.kinetic_group) for st in c.steps)
end

"Substrate names, as 0.5.0's `substrates(mechanism)`."
er_substrates(m) = Tuple(m.catalytic.metabolites[i] for i in m.catalytic.substrates)
