# =========================================================================================
#         Direct macro-constant fit coordinates for the Cha-form rate laws
# =========================================================================================
#
# The new Cha fit optimizes the NAMED forward shape constants DIRECTLY through `cha_rate_*`
# (retiring the coeff-space coordinate set). Under the per-(Article,Fig) mean-centered
# log-ratio loss the overall Vmax is GAUGED OUT, so the kinetic-scale parameters are FIXED,
# not fit:
#   - kf = 1.0, Et = 1.0          (kcat=1 / unit-enzyme gauge)
#   - the promoted SS-release rate (`release_rate`: koffQ for G6PD, the Ru5P-release koff for
#     PGD) is fixed at CHA_DEPLOY_RELEASE_RATE, the same value the law is deployed and plotted
#     at -- NOT a fit coord,
#   - the promoted-release on-rate (konQ / kon) is DERIVED from `release_rate / release_eq`,
#   - kr (reverse catalysis) is HALDANE-determined from `keq` -- NOT a free fit coord.
#
# So the FREE fit coordinates (`cha_coords`) are exactly the data-identifiable forward shape
# constants. `cha_macro_tuple` assembles the FULL named tuple `cha_rate_*` consumes from
# (free coords + gauge/fiber/Haldane inputs); `cha_haldane_kr` returns the kr making the
# law's apparent Keq equal `keq`.
#
# RELEASE-EQUILIBRIUM (`release_eq`) -- the promoted step's koff/kon -- is enzyme-specific:
#   - G6PD: the single promoted release IS the NADPH release, so the release equilibrium
#     EQUALS Km_NADPH_rev (a free coord). `release_eq` defaults to coords[:Km_NADPH_rev]
#     and konQ = release_rate / Km_NADPH_rev. One constant serves both Haldane and konQ.
#   - PGD: the promoted release is Ru5P, whose equilibrium KdRu = koff/kon is DISTINCT from
#     Km_NADPH_rev (the NADPH-release RE equilibrium, K8). KdRu is a NUISANCE DOF:
#     unidentifiable on forward+product-inhibition data (the parity gate), reported
#     unconstrained, never pinned (mirrors the enzymes/pgd.jl reverse-Km Dalziel framing).
#     It is therefore a FIXED healthy fiber `release_eq` (default `CHA_KDRU_DEFAULT`), and
#     Km_NADPH_rev (a free coord) enters the Haldane formula AND the bare-[NADPH] reverse
#     term INDEPENDENTLY of KdRu.
#
# Haldane closed forms (verified vs the readoff to rtol 1e-8; derivations/cha_derive_*.py
# Property 4, on the physical fiber kon = release_rate / release_eq):
#   G6PD: kr = Kd_6PGLn * Km_NADPH_rev * kf / (Kd_NADP * Kd_G6P * alpha * keq)
#   PGD:  kr = Kd_CO2  * Km_NADPH_rev * KdRu * kf / (Kd_NADP * Kd_PGA * alpha * keq)
# (PGD: BOTH Km_NADPH_rev [coord] and KdRu [release_eq] appear.)
# =========================================================================================

module ChaFit

export cha_coords, cha_form, cha_macro_tuple, cha_haldane_kr, CHA_KDRU_DEFAULT
export cha_centered_logratio_loss, cha_absolute_logratio_loss
export cha_fit_candidate, cha_coord_bounds
export cha_apparent_km, cha_specificity, CHA_DEPLOY_RELEASE_RATE, CHA_ABS_RELEASE_RATE
export resolve_cha_pins

# Parent-relative imports so ChaFit composes BOTH as a Main-level module (tests, where the
# parents are Main.ChaLaws / Main.FitRateEquation) AND as a FitRateEquation submodule
# (pipeline). The test header includes cha_laws.jl before cha_fit.jl, so `..ChaLaws` exists.
using ..ChaLaws
using ..FitRateEquation

# CMA-ES multi-start machinery (same package symbols coeff_fit.jl uses). ChaFit is its own
# module so these are imported here directly rather than inherited from FitRateEquation.
using CMAEvolutionStrategy: minimize, xbest, fbest
using Random, LinearAlgebra
using Statistics: median

# Healthy Ru5P-release equilibrium nuisance default (KdRu = koff/kon) for PGD. Ru5P release is
# the one promoted SS release (not Topham 1986's slow step, which they place before Ru5P
# release, p. 566; see src/enzymes/pgd.jl); on the forward+product-inhibition parity gate
# the reverse arm is ~0, so KdRu is inert there and the exact value affects only the
# diagnostic both-product shape. Chosen as a neutral mid-band dimensionless release
# equilibrium (observed readoff KdRu spans ~1e-2..1e0 in these rate-constant-ratio units).
const CHA_KDRU_DEFAULT = 1.0

# -----------------------------------------------------------------------------------------
#   Cha forms: which closed-form law a registered law fits, and its free fit coordinates.
#   Both are DERIVED from the law's spec (src/law_names.jl): its steady-state product releases
#   pick the Cha law, and each of its dead-end complexes adds one coordinate. So a registered
#   law either fits exactly its own mechanism (test_cha_forms.jl checks every one against
#   EnzymeRates) or is refused; it can never fall through to another law. (Before 0.13.0 the
#   law and coords came from name checks, and PGD `re_atpE_atpEnadp`,
#   `re_atpE_atpEnadp_nadphEpga`, `ssRu5P_ssNADPH_atpE_atpEnadp` and G6PD
#   `re_atpE_atpEg6p_nadphEg6p` silently fit the default law.)
#
#   Each form: `release_ss` (the law's steady-state releases), `law`, `core` (the coords every
#   law of the form carries) and `deadends` (dead-end token => coord). `order` is the canonical
#   coordinate order, the order of the CMA-ES vector: existing laws' orders must not change.
#   Free fit coordinates exclude the gauge (kf, Et), the fixed release rate (koffQ / koff and its
#   on-rate) and the Haldane-determined reverse catalysis kr.
# -----------------------------------------------------------------------------------------
const _CHA_FORMS = Dict{Symbol,Vector{NamedTuple}}(
    :G6PD => [
        (release_ss = [:NADPH], law = cha_rate_G6PD,
         order = [:Kd_NADP, :Kd_G6P, :Kd_6PGLn, :alpha, :Ki_NADPH, :Ki_ATP, :Ki_ATP_EG,
                  :Km_NADPH_rev],
         core = [:Kd_NADP, :Kd_G6P, :Kd_6PGLn, :alpha, :Km_NADPH_rev],
         deadends = Dict("nadphEg6p" => :Ki_NADPH, "atpE" => :Ki_ATP, "atpEg6p" => :Ki_ATP_EG)),
        # Fully-RE (fiber-free): no promoted release, no dead ends. Kd_NADPH is the single
        # competitive NADPH constant (forward inhibition and reverse release).
        (release_ss = Symbol[], law = cha_rate_G6PD_fullRE,
         order = [:Kd_NADP, :Kd_G6P, :alpha, :Kd_NADPH, :Kd_6PGLn],
         core = [:Kd_NADP, :Kd_G6P, :alpha, :Kd_NADPH, :Kd_6PGLn],
         deadends = Dict{String,Symbol}()),
    ],
    :PGD => [
        (release_ss = [:Ru5P], law = cha_rate_PGD,
         order = [:Kd_NADP, :Kd_PGA, :alpha, :Kd_CO2, :Ki_NADPH, :Ki_ATP, :Ki_ATP_EN,
                  :Ki_ATP_EP, :Km_NADPH_rev],
         core = [:Kd_NADP, :Kd_PGA, :alpha, :Kd_CO2, :Km_NADPH_rev],
         deadends = Dict("nadphEpga" => :Ki_NADPH, "atpE" => :Ki_ATP, "atpEnadp" => :Ki_ATP_EN,
                         "atpEpga" => :Ki_ATP_EP)),
        # Fully-RE (fiber-free): no promoted release, no separate reverse Km. Kd_NADPH is the
        # single competitive NADPH constant (Km_NADPH_rev ≡ Kd_NADPH); Kd_Ru5P is a real RE coord.
        (release_ss = Symbol[], law = cha_rate_PGD_fullRE,
         order = [:Kd_NADP, :Kd_PGA, :alpha, :Kd_NADPH, :Kd_Ru5P, :Kd_CO2, :Ki_ATP, :Ki_ATP_EN,
                  :Ki_NADPH],
         core = [:Kd_NADP, :Kd_PGA, :alpha, :Kd_NADPH, :Kd_Ru5P, :Kd_CO2],
         deadends = Dict("atpE" => :Ki_ATP, "atpEnadp" => :Ki_ATP_EN, "nadphEpga" => :Ki_NADPH)),
    ],
)

# The registered spec of a law (`:_deploy` = the enzyme's default law).
function _law_spec(enzyme::Symbol, variant::Symbol)
    haskey(_CHA_FORMS, enzyme) ||
        error("cha_coords: unknown enzyme $enzyme (expected :G6PD or :PGD)")
    v = FitRateEquation.canonical_variant(enzyme, variant)
    v === :_deploy && (v = FitRateEquation.deploy_variant(enzyme))
    only(x.spec for x in FitRateEquation.consensus_variants(enzyme) if Symbol(x.name) === v), v
end

_release_token(release_ss) = FitRateEquation.law_release_token(FitRateEquation.LawSpec(
    release_ss, Tuple{Vector{Symbol},Symbol}[], Dict{Symbol,Vector{Symbol}}()))

"""
    cha_form(enzyme, variant) -> (law, coords)

The closed-form Cha law a registered law fits and its free fit coordinates (relative scale), both
derived from the law's spec. Errors for a law that no Cha law implements.
"""
function cha_form(enzyme::Symbol, variant::Symbol = :_deploy)
    spec, name = _law_spec(enzyme, variant)
    i = findfirst(f -> f.release_ss == spec.release_ss, _CHA_FORMS[enzyme])
    regime = FitRateEquation.law_release_token(spec)
    i === nothing && error("the $enzyme law `:$name` has no Cha-form rate law: no closed-form " *
        "law implements its steady-state releases ($regime). FitRateEquation fits only " *
        join((_release_token(f.release_ss) for f in _CHA_FORMS[enzyme]), " or ") *
        " laws of $enzyme.")
    form = _CHA_FORMS[enzyme][i]
    have = Set(form.core)
    for tok in FitRateEquation.law_deadend_tokens(spec)
        haskey(form.deadends, tok) || error("the $enzyme law `:$name` has no Cha-form rate law: " *
            "the $regime Cha law does not implement its dead-end `$tok`.")
        push!(have, form.deadends[tok])
    end
    form.law, filter(in(have), form.order)
end

# `scale=:absolute` appends the turnover coord `:kcat` for G6PD (the single source of truth
# for the parameter vector — bounds, the CMA-ES vector, pins, and _assert_pin_is_coord all key
# off this). For every relative-mode caller (the default) the returned coord set is unchanged.
function cha_coords(enzyme::Symbol, variant::Symbol=:_deploy; scale::Symbol=:relative)
    base = cha_form(enzyme, variant)[2]
    (enzyme === :G6PD && scale === :absolute) ? vcat(base, :kcat) : base
end

# -----------------------------------------------------------------------------------------
#   Haldane kr: the reverse catalysis rate making the law's apparent Keq equal `keq`.
#   `release_eq` is the promoted-step release equilibrium (koff/kon):
#     G6PD -> Km_NADPH_rev (single NADPH-release promoted step),
#     PGD  -> KdRu (Ru5P-release equilibrium, distinct from Km_NADPH_rev).
# -----------------------------------------------------------------------------------------
function cha_haldane_kr(enzyme::Symbol, coords::AbstractDict; keq::Real, release_rate::Real,
                        kf::Real, variant::Symbol = :_deploy,
                        release_eq::Real = _default_release_eq(enzyme, coords, variant))
    _haldane_kr(_cha_law(enzyme, variant), coords, keq, kf, release_eq)
end

# The rate law an (enzyme, variant) fits. Everything enzyme-specific in the loss below dispatches
# on this function's type, so choosing the law once fixes the types of the whole row loop. Taking
# these choices at run time from `enzyme::Symbol` on every row is what made the loss slow.
_cha_law(enzyme::Symbol, variant::Symbol = :_deploy) = cha_form(enzyme, variant)[1]

# Keq_app = Kd_6PGLn * Km_NADPH_rev * kf / (Kd_NADP * Kd_G6P * alpha * kr).
# release_eq == Km_NADPH_rev on the G6PD fiber.
@inline _haldane_kr(::typeof(cha_rate_G6PD), coords, keq, kf, release_eq) =
    coords[:Kd_6PGLn] * release_eq * kf /
    (coords[:Kd_NADP] * coords[:Kd_G6P] * coords[:alpha] * keq)

# Keq_app = Kd_CO2 * Km_NADPH_rev * KdRu * kf / (Kd_NADP * Kd_PGA * alpha * kr).
# Km_NADPH_rev (coord) and KdRu (release_eq) enter independently.
@inline _haldane_kr(::typeof(cha_rate_PGD), coords, keq, kf, release_eq) =
    coords[:Kd_CO2] * coords[:Km_NADPH_rev] * release_eq * kf /
    (coords[:Kd_NADP] * coords[:Kd_PGA] * coords[:alpha] * keq)

# Fully-RE PGD: no promoted-release fiber. Haldane comes straight from the RE dissociation
# constants: kr = kf·Kd_NADPH·Kd_Ru5P·Kd_CO2 / (Keq·α·Kd_NADP·Kd_PGA). release_eq is inert here
# (fiber-free); it is accepted for signature parity with the cha_base call.
@inline _haldane_kr(::typeof(cha_rate_PGD_fullRE), coords, keq, kf, release_eq) =
    coords[:Kd_NADPH] * coords[:Kd_Ru5P] * coords[:Kd_CO2] * kf /
    (coords[:Kd_NADP] * coords[:Kd_PGA] * coords[:alpha] * keq)

# Fully-RE G6PD: no promoted-release fiber. kr = kf·Kd_NADPH·Kd_6PGLn / (Keq·α·Kd_NADP·Kd_G6P).
# release_eq is inert here (fiber-free); accepted for signature parity.
@inline _haldane_kr(::typeof(cha_rate_G6PD_fullRE), coords, keq, kf, release_eq) =
    coords[:Kd_NADPH] * coords[:Kd_6PGLn] * kf /
    (coords[:Kd_NADP] * coords[:Kd_G6P] * coords[:alpha] * keq)

# True for the fully-RE laws, which have no promoted SS-release fiber (C = 1).
_fiber_free(::Union{typeof(cha_rate_PGD_fullRE),typeof(cha_rate_G6PD_fullRE)}) = true
_fiber_free(::Any) = false

# Default release equilibrium per (enzyme, variant) law (see module header).
_default_release_eq(enzyme::Symbol, coords, variant::Symbol = :_deploy) =
    _default_release_eq(_cha_law(enzyme, variant), coords)
@inline _default_release_eq(::typeof(cha_rate_G6PD), coords) = coords[:Km_NADPH_rev]
@inline _default_release_eq(::Union{typeof(cha_rate_PGD),typeof(cha_rate_PGD_fullRE)}, coords) =
    CHA_KDRU_DEFAULT
# G6PD :full_re has no promoted release, so its release equilibrium is inert (never read).
@inline _default_release_eq(::typeof(cha_rate_G6PD_fullRE), coords) = 1.0

# -----------------------------------------------------------------------------------------
#   Assemble the FULL named tuple `cha_rate_*` consumes from (free coords + gauge/fiber/
#   Haldane inputs). Defaults give the fit-and-deploy law (kf=Et=1, CHA_DEPLOY_RELEASE_RATE,
#   per-enzyme release_eq, Haldane kr); the round-trip test overrides them with the readoff's
#   actual values.
# -----------------------------------------------------------------------------------------
function cha_macro_tuple(enzyme::Symbol, coords::AbstractDict; keq::Real,
                         kf::Real = 1.0, Et::Real = 1.0,
                         release_rate::Real = _default_release_rate(enzyme),
                         variant::Symbol = :_deploy,
                         release_eq::Real = _default_release_eq(enzyme, coords, variant),
                         kr::Union{Nothing,Real} = nothing)
    _macro_tuple(_cha_law(enzyme, variant), coords, keq, kf, Et, release_rate, release_eq, kr)
end

# `coords` is a Dict (public callers) or a NamedTuple (the fit objective, whose field names are
# known to the compiler, which is what makes these tuples concretely typed).
@inline _resolve_kr(::Nothing, law, coords, keq, kf, release_eq) =
    _haldane_kr(law, coords, keq, kf, release_eq)
@inline _resolve_kr(kr::Real, law, coords, keq, kf, release_eq) = kr

@inline function _macro_tuple(law::typeof(cha_rate_G6PD), coords, keq, kf, Et, release_rate,
                              release_eq, kr)
    krv = _resolve_kr(kr, law, coords, keq, kf, release_eq)
    koffQ = release_rate
    konQ  = koffQ / release_eq           # release_eq == Km_NADPH_rev on the G6PD fiber
    (; Kd_NADP   = coords[:Kd_NADP],
       Kd_G6P    = coords[:Kd_G6P],
       Kd_6PGLn  = coords[:Kd_6PGLn],
       alpha     = coords[:alpha],
       Km_NADPH_rev = coords[:Km_NADPH_rev],
       Ki_NADPH  = get(coords, :Ki_NADPH,  Inf),
       Ki_ATP    = get(coords, :Ki_ATP,    Inf),
       Ki_ATP_EG = get(coords, :Ki_ATP_EG, Inf),
       koffQ = koffQ, konQ = konQ, kf = kf, kr = krv, Et = Et,
       Keq = keq)
end

@inline function _macro_tuple(law::typeof(cha_rate_PGD), coords, keq, kf, Et, release_rate,
                              release_eq, kr)
    krv = _resolve_kr(kr, law, coords, keq, kf, release_eq)
    koff = release_rate
    kon  = koff / release_eq             # release_eq == KdRu (Ru5P-release equilibrium)
    (; Kd_NADP   = coords[:Kd_NADP],
       Kd_PGA    = coords[:Kd_PGA],
       alpha     = coords[:alpha],
       Kd_CO2    = coords[:Kd_CO2],
       Km_NADPH_rev = coords[:Km_NADPH_rev],
       Ki_NADPH  = get(coords, :Ki_NADPH,  Inf),
       Ki_ATP    = get(coords, :Ki_ATP,    Inf),   # Inf for :no_atp (term absent)
       Ki_ATP_EN = get(coords, :Ki_ATP_EN, Inf),
       koff = koff, kon = kon, kf = kf, kr = krv, Et = Et,
       Keq = keq) |>
    # ATP on E·PGA (the ATP-vs-NADP+ law only). Appended only when it is a coord, so every other
    # law's tuple keeps its fields (frozen-loss test); cha_rate_PGD defaults it to Inf.
    t -> _with_dead_end(t, coords, :Ki_ATP_EP)
end

# PGD fully-RE variant: NO promoted SS-release fiber (no koff/kon; C=1). The reverse arm is
# carried entirely by the Haldane kr; the product Kd's (Kd_NADPH/Kd_Ru5P/Kd_CO2) are real coords.
# Effector dead-ends are appended ONLY when present as coords (default OFF → law uses Inf).
@inline function _macro_tuple(law::typeof(cha_rate_PGD_fullRE), coords, keq, kf, Et, release_rate,
                              release_eq, kr)
    krv = _resolve_kr(kr, law, coords, keq, kf, release_eq)
    tup = (; Kd_NADP  = coords[:Kd_NADP],
             Kd_PGA   = coords[:Kd_PGA],
             alpha    = coords[:alpha],
             Kd_NADPH = coords[:Kd_NADPH],
             Kd_Ru5P  = coords[:Kd_Ru5P],
             Kd_CO2   = coords[:Kd_CO2],
             kf = kf, kr = krv, Et = Et, Keq = keq)
    tup = _with_dead_end(tup, coords, :Ki_ATP)
    tup = _with_dead_end(tup, coords, :Ki_ATP_EN)
    _with_dead_end(tup, coords, :Ki_NADPH)
end

# G6PD fully-RE variant: NO promoted SS-release fiber (no koffQ/konQ; C = 1), no dead ends. The
# reverse arm is carried entirely by the Haldane kr.
@inline function _macro_tuple(law::typeof(cha_rate_G6PD_fullRE), coords, keq, kf, Et,
                              release_rate, release_eq, kr)
    krv = _resolve_kr(kr, law, coords, keq, kf, release_eq)
    (; Kd_NADP  = coords[:Kd_NADP],
       Kd_G6P   = coords[:Kd_G6P],
       alpha    = coords[:alpha],
       Kd_NADPH = coords[:Kd_NADPH],
       Kd_6PGLn = coords[:Kd_6PGLn],
       kf = kf, kr = krv, Et = Et, Keq = keq)
end

Base.@constprop :aggressive @inline _with_dead_end(tup, coords, s::Symbol) =
    haskey(coords, s) ? merge(tup, NamedTuple{(s,)}((coords[s],))) : tup

# -----------------------------------------------------------------------------------------
#   Cha-form centered log-ratio loss. The Cha twin of coeff_centered_logratio_loss
#   (coeff_fit.jl): IDENTICAL per-(Article,Fig) centered-loss arithmetic (sign/finite
#   penalty, per-group mean-centering, total/n), only the forward-rate evaluation differs --
#   the Cha law cha_rate_* through the macro tuple assembled from the named coordinates, the
#   gauge (kf, Et), the fixed release rate (release_rate), its release equilibrium (release_eq,
#   used for the on-rate and -- on the G6PD fiber -- the Haldane), and the Haldane kr.
#
#   Defaults match cha_macro_tuple so the loss and the tuple agree: kf=Et=1,
#   CHA_DEPLOY_RELEASE_RATE, per-enzyme release_eq, Haldane kr.
#
#   `keq`: `nothing` (default) -> PER-FIGURE keq, built once per (Article,Fig) group from
#   that figure's own (asserted-uniform) `d.keq`. A scalar `keq` reproduces the old
#   single-macro-tuple-for-the-whole-dataset behavior EXACTLY (every figure builds the same
#   tuple from the same scalar). The within-(Article,Fig)-uniform keq is cancelled by the
#   per-group centering (same argument as coeff_centered_logratio_loss -- see coeff_fit.jl
#   header) ONLY when keq truly is uniform within the dataset; per-figure keq is exactly the
#   generalization that keeps that per-group-uniform property while letting keq vary ACROSS
#   figures.
# -----------------------------------------------------------------------------------------
# What a loss needs from a Dataset that does not change between evaluations, worked out once:
# the law, the per-group row-index sets in `unique(d.group)` order, each group's keq (a scalar
# override if given, else the figure's own uniform d.keq), and two buffers the objective reuses.
# It owns those buffers, so one instance must not be evaluated from two threads at once.
struct _ChaLossData{L,D<:Dataset}
    law::L
    d::D
    groups::Vector{Vector{Int}}
    group_keq::Vector{Float64}
    logratio::Vector{Float64}
    finite::Vector{Float64}
end

function _ChaLossData(enzyme::Symbol, d::Dataset, keq::Union{Nothing,Real}, variant::Symbol)
    groups = [findall(==(g), d.group) for g in unique(d.group)]
    group_keq = map(groups) do idx
        keq === nothing || return float(keq)
        ks = unique(d.keq[idx])
        length(ks) == 1 ||
            error("_ChaLossData: keq not uniform within figure $(d.group[idx[1]]): $ks")
        ks[1]
    end
    finite = sizehint!(Float64[], maximum(length, groups; init=0))
    _ChaLossData(_cha_law(enzyme, variant), d, groups, group_keq, fill(NaN, nrows(d)), finite)
end

# SHARED per-row core: the group loop, macro-tuple assembly, cha_rate_* evaluation, and the
# sign/finite `_SIGN_PENALTY` bookkeeping — everything both the centered (variance) and absolute
# (uncentered) aggregators need. Fills `logratio` (per-row `log|pred| - log|obs|`, NaN on the
# sign/finite penalty branch) and returns the penalty. This is THE arithmetic that must never
# drift between modes. It performs NO mean-centering — each aggregator applies its own reduction.
function _fill_logratios!(logratio, data::_ChaLossData, coords, kf, Et, release_rate, release_eq, kr)
    penalty = 0.0
    for (idx, keq) in zip(data.groups, data.group_keq)
        m = _macro_tuple(data.law, coords, keq, kf, Et, release_rate, release_eq, kr)
        penalty = _fill_group_logratios!(logratio, data.law, m, data.d, idx, penalty)
    end
    penalty
end

# Function barrier: compiled for the concrete law and macro tuple, so no row dispatches at run
# time even when a public caller's coords Dict left `m` with an abstract inferred type.
function _fill_group_logratios!(logratio, law::L, m, d::Dataset, idx, penalty) where {L}
    for i in idx
        vunit = law(m; _law_row_kwargs(law, d.concs[i])...)
        # Per-row enzyme concentration is a LINEAR prefactor (v = Et·kcat·f): the macro
        # tuple stays at the unit gauge (scalar Et kwarg, default 1.0) and d.Et[i] scales
        # the prediction. NaN (relative mode / no [G6PD] column) => 1.0, a strict no-op —
        # so the centered path is byte-identical (locked by test_cha_fit.jl fold-order test).
        eti = isnan(d.Et[i]) ? 1.0 : d.Et[i]
        v = eti * vunit
        o = d.rate[i]
        if !isfinite(v) || v == 0 || sign(v) != sign(o)
            penalty += _SIGN_PENALTY
            logratio[i] = NaN
        else
            logratio[i] = log(abs(v)) - log(abs(o))
        end
    end
    penalty
end

# Fills caller-owned `logratio`, returning `(penalty, groups)`. Row-level access for tests.
function _cha_row_logratios!(logratio, enzyme::Symbol, mech, d::Dataset, coords::AbstractDict;
                             keq::Union{Nothing,Real}=nothing, kf::Real = 1.0, Et::Real = 1.0,
                             release_rate::Real = _default_release_rate(enzyme),
                             variant::Symbol = :_deploy,
                             release_eq::Real = _default_release_eq(enzyme, coords, variant),
                             kr::Union{Nothing,Real} = nothing)
    data = _ChaLossData(enzyme, d, keq, variant)
    penalty = _fill_logratios!(logratio, data, coords, kf, Et, release_rate, release_eq, kr)
    (penalty, data.groups)
end

# CENTERED reduction: per-(Article,Fig) mean-centered variance of the shared core's log-ratios.
# The fold order is byte-identical to the pre-refactor two-loop structure — `total = penalty`
# first, THEN each group's variance added in `groups` order — because float addition is not
# associative (locked bitwise by test_cha_fit.jl's fold-order test). An empty group is skipped,
# exactly reproducing the old `+= 0.0` no-op for finite `total`. `sum` stays on a Vector rather
# than a hand-written loop: it reassociates additions, so a plain loop can differ in the last bits.
function _centered_loss(data::_ChaLossData, penalty)
    total = penalty
    finite = data.finite
    for idx in data.groups
        empty!(finite)
        for i in idx
            x = data.logratio[i]
            isfinite(x) && push!(finite, x)
        end
        isempty(finite) && continue
        μ = sum(finite) / length(finite)
        total += sum(x -> (x - μ)^2, finite)
    end
    total / nrows(data.d)
end

# ABSOLUTE reduction: UNCENTERED sum-of-squares of the shared core's log-ratios.
function _absolute_loss(data::_ChaLossData, penalty)
    total = penalty
    for x in data.logratio
        isfinite(x) && (total += x * x)
    end
    total / nrows(data.d)
end

function cha_centered_logratio_loss(enzyme::Symbol, mech, d::Dataset,
                                    coords::AbstractDict; keq::Union{Nothing,Real}=nothing,
                                    kf::Real = 1.0, Et::Real = 1.0,
                                    release_rate::Real = _default_release_rate(enzyme),
                                    variant::Symbol = :_deploy,
                                    release_eq::Real = _default_release_eq(enzyme, coords, variant),
                                    kr::Union{Nothing,Real} = nothing)
    data = _ChaLossData(enzyme, d, keq, variant)
    _centered_loss(data, _fill_logratios!(data.logratio, data, coords, kf, Et, release_rate,
                                          release_eq, kr))
end

# Unlike the centered loss, the ABSOLUTE loss does NOT subtract a per-group mean, so
# between-condition absolute rate magnitudes become discriminating signal (§2 of the design).
# Per-row `d.Et` enters the core as a linear prefactor and the caller supplies `kf = kcat` at
# `release_rate = CHA_ABS_RELEASE_RATE` (fiber-free C = 1). The scalar `Et` gauge stays 1.0 — the
# per-row scale lives in `d.Et`.
function cha_absolute_logratio_loss(enzyme::Symbol, mech, d::Dataset, coords::AbstractDict;
        keq::Union{Nothing,Real}=nothing, kf::Real=1.0,
        release_rate::Real = CHA_ABS_RELEASE_RATE, variant::Symbol=:_deploy,
        release_eq::Real = _default_release_eq(enzyme, coords, variant),
        kr::Union{Nothing,Real}=nothing)
    data = _ChaLossData(enzyme, d, keq, variant)
    _absolute_loss(data, _fill_logratios!(data.logratio, data, coords, kf, 1.0, release_rate,
                                          release_eq, kr))
end

# Scale-aware scoring of a FITTED coords Dict (as returned by cha_fit_candidate). This is the
# single source of truth for CV fold scoring in run.jl: absolute mode pops :kcat and scores
# with the uncentered absolute loss at kf=kcat (fiber-free release rate); relative uses the
# centered loss. Without this a CV fold in absolute mode would score fit.coords (which carries
# :kcat) through the CENTERED loss, silently discarding the scale it exists to measure.
function cha_score_loss(enzyme::Symbol, mech, d::Dataset, coords::AbstractDict;
                        keq::Union{Nothing,Real}=nothing, variant::Symbol=:_deploy,
                        scale::Symbol=:relative)
    if scale === :absolute
        c = Dict(coords)
        kcat = pop!(c, :kcat)
        return cha_absolute_logratio_loss(enzyme, mech, d, c; keq=keq, kf=kcat,
                                          release_rate=CHA_ABS_RELEASE_RATE, variant=variant)
    end
    cha_centered_logratio_loss(enzyme, mech, d, coords; keq=keq, variant=variant)
end

# Map a per-row concentration NamedTuple to the keyword args of the enzyme's Cha law,
# pulling each metabolite by field name (absent field => 0.0, the law's "species absent").
_cha_field(cc, s) = hasproperty(cc, s) ? getproperty(cc, s) : 0.0
_cha_row_kwargs(enzyme::Symbol, cc) = _law_row_kwargs(_cha_law(enzyme), cc)
@inline _law_row_kwargs(::Union{typeof(cha_rate_G6PD),typeof(cha_rate_G6PD_fullRE)}, cc) =
    (NADP = _cha_field(cc, :NADP), G6P = _cha_field(cc, :G6P),
     NADPH = _cha_field(cc, :NADPH), PGLn = _cha_field(cc, :PGLn),
     ATP = _cha_field(cc, :ATP))
@inline _law_row_kwargs(::Union{typeof(cha_rate_PGD),typeof(cha_rate_PGD_fullRE)}, cc) =
    (NADP = _cha_field(cc, :NADP), PGA = _cha_field(cc, :PGA),
     Ru5P = _cha_field(cc, :Ru5P), CO2 = _cha_field(cc, :CO2),
     NADPH = _cha_field(cc, :NADPH), ATP = _cha_field(cc, :ATP))

# THE promoted-release rate: the fit, the deployed law (micro_parameters.jl, the cha_deploy_micro
# default), the Km readoff and the plotted curves all use this one value, so the emitted constants
# are the fitted law. It is a CONVENTION (release fast relative to catalysis, C = 1 + kf/r ~ 1 on
# the kf = 1 gauge), not a measurement. The rate is free only if alpha moves with it: in the
# forward law (P = 0) the shape depends on alpha/C, so the data pin alpha/C (hence Km = alpha*Kd/C)
# and evaluating the same alpha at a different rate is a different law. Fits before 0.10.0 ran at
# r = 1 (C = 2) and deployed that alpha at r = 1e3, doubling every apparent Km. On the G6PD corpus
# a full refit fits equally well at any r; on the PGD corpus it does not (AGENTS.md).
const CHA_DEPLOY_RELEASE_RATE = 1.0e3

_default_release_rate(enzyme::Symbol) =
    enzyme in (:G6PD, :PGD) ? CHA_DEPLOY_RELEASE_RATE :
    error("_default_release_rate: unknown enzyme $enzyme")

# ABSOLUTE-mode release rate. Large enough that the SS-release fiber factor C = 1 + kf/koffQ ≈ 1
# across the whole kcat bound (kf ≤ 1000), so kcat ≡ kf and Km ≡ α·Kd exactly (fiber-free).
# Forward-only absolute data (P = PGLn = 0) makes this exact and numerically safe: the fiber
# term kf·gAB/koffQ → 0, and konQ enters cha_rate_G6PD only as konQ/koffQ = 1/Km_NADPH_rev
# (independent of the release-rate magnitude), so 1e8 introduces no large-number instability.
const CHA_ABS_RELEASE_RATE = 1.0e8

# -----------------------------------------------------------------------------------------
#   Biophysical log10 bounds (lo, hi) aligned to cha_coords(enzyme). The Kd_*/Ki_*/Km_*_rev
#   shape constants get -9..0 (1 nM .. 1 M), mirroring coord_bounds (coeff_fit.jl). :alpha is
#   a dimensionless interaction factor, NOT a dissociation constant, so it gets a bounded
#   interaction range -2..2 (0.01 .. 100) instead.
# -----------------------------------------------------------------------------------------
function cha_coord_bounds(enzyme::Symbol, variant::Symbol=:_deploy; scale::Symbol=:relative)
    coords = cha_coords(enzyme, variant; scale=scale)
    lo = Float64[]; hi = Float64[]
    for s in coords
        if s === :alpha
            push!(lo, -2.0); push!(hi, 2.0)
        elseif s === :split_ratio
            # √(Kc·Kn)/Keff ∈ [2, 1000] in log10. The floor log10(2) is the real-roots
            # constraint (split_ratio = 2 ⇒ Kc = Kn, the single-site point; > 2 ⇒ two sites).
            push!(lo, log10(2.0)); push!(hi, 3.0)
        elseif s === :kcat
            # Turnover in s⁻¹: [10, 1000] (log10 [1, 3]). The SA-derived ~178 s⁻¹ and the
            # 150–250 s⁻¹ literature band are a REPORT-time verdict, never a clamp.
            push!(lo, 1.0); push!(hi, 3.0)
        else
            push!(lo, -9.0); push!(hi, 0.0)
        end
    end
    lo, hi
end

# -----------------------------------------------------------------------------------------
#   APPARENT Michaelis constant readoff. The substrate Km's are NOT fit coords -- they are
#   DERIVED from the Cha shape constants and the gauge:
#       Km = alpha * Kd / C,   C = 1 + kf/release_rate
#   (release_rate is the promoted SS-release rate -- koffQ for G6PD, the Ru5P-release koff for
#   PGD; on the gauge kf=1.0). `which` selects:
#       :Km_PGA  -> alpha*Kd_PGA/C   (PGD apparent PGA Michaelis constant)
#       :Km_NADP -> alpha*Kd_NADP/C  (PGD or G6PD apparent NADP Michaelis constant)
#       :Km_G6P  -> alpha*Kd_G6P/C   (G6PD apparent G6P Michaelis constant)
#   `release_rate` defaults to `CHA_DEPLOY_RELEASE_RATE`, the rate the law is fit and deployed at,
#   so the readoff is the half-saturation of the fitted law. Passing another release_rate reads
#   the same alpha at a rate it was not fit at, which describes a different law.
# -----------------------------------------------------------------------------------------
function cha_apparent_km(enzyme::Symbol, coords::AbstractDict, which::Symbol;
                         kf::Real = 1.0,
                         release_rate::Real = CHA_DEPLOY_RELEASE_RATE,
                         variant::Symbol = :_deploy)
    # Fully-RE PGD and G6PD are fiber-free: C = 1, so apparent Km == alpha*Kd exactly.
    C = _fiber_free(_cha_law(enzyme, variant)) ? 1.0 : 1 + kf / release_rate
    kd = which === :Km_PGA  ? coords[:Kd_PGA] :
         which === :Km_NADP ? coords[:Kd_NADP] :
         which === :Km_G6P  ? coords[:Kd_G6P] :
         error("cha_apparent_km: unknown apparent Km $which (expected :Km_PGA/:Km_NADP/:Km_G6P)")
    coords[:alpha] * kd / C
end

# SPECIFICITY constant kcat/Km = kf/(alpha*Kd) for a substrate. At FIXED alpha the release rate
# cancels out of this ratio (kcat=kf*r/(kf+r), Km=alpha*Kd*r/(kf+r)), but that is arithmetic, not
# an invariant of the data: a refit at another rate moves alpha to hold alpha/C, and this value
# moves with it. Under the centered loss the overall scale is gauged out, so its absolute value
# means nothing beyond the kf=1 gauge; Km is the constant the corpus pins. `which` selects the
# substrate exactly as `cha_apparent_km`. Units: 1/M on the kf=1 gauge.
function cha_specificity(enzyme::Symbol, coords::AbstractDict, which::Symbol; kf::Real = 1.0)
    kd = which === :Km_PGA  ? coords[:Kd_PGA] :
         which === :Km_NADP ? coords[:Kd_NADP] :
         which === :Km_G6P  ? coords[:Kd_G6P] :
         error("cha_specificity: unknown substrate $which (expected :Km_PGA/:Km_NADP/:Km_G6P)")
    kf / (coords[:alpha] * kd)
end

# The objective CMA-ES minimizes: log10 coords -> loss, with no allocation and no run-time
# dispatch. The coordinate names `S` live in the type, so coords become a NamedTuple the compiler
# can see through. Pins override certain coordinates at fixed log10 values (Mode-2 twin of
# _coeff_loss_with_pins, coeff_fit.jl). Absolute objectives carry :kcat as a coord and pass it as
# kf at the fiber-free release rate (C=1). test_loss_speed.jl gates all of this.
struct _ChaObjective{S,N,Absolute,D<:_ChaLossData}
    data::D
    is_pinned::NTuple{N,Bool}
    pin_log10::NTuple{N,Float64}
    release_rate::Float64
end

function _cha_objective(enzyme::Symbol, d::Dataset, coords_syms, pins::AbstractDict;
                        keq::Union{Nothing,Real}=nothing, variant::Symbol=:_deploy,
                        scale::Symbol=:relative,
                        release_rate::Real = scale === :absolute ? CHA_ABS_RELEASE_RATE :
                                                                   _default_release_rate(enzyme))
    absolute = scale === :absolute
    absolute && !(:kcat in coords_syms) &&
        error("_cha_objective: absolute scale needs a :kcat coord, got $(coords_syms)")
    S = Tuple(coords_syms)
    data = _ChaLossData(enzyme, d, keq, variant)
    is_pinned = map(s -> haskey(pins, s), S)
    pin_log10 = map(s -> Float64(get(pins, s, NaN)), S)
    _ChaObjective{S,length(S),absolute,typeof(data)}(data, is_pinned, pin_log10, float(release_rate))
end

@inline _coords_at(o::_ChaObjective{S,N}, u) where {S,N} =
    NamedTuple{S}(ntuple(i -> 10 ^ (o.is_pinned[i] ? o.pin_log10[i] : u[i]), Val(N)))

function (o::_ChaObjective{S,N,false})(u) where {S,N}
    coords = _coords_at(o, u)
    data = o.data
    release_eq = _default_release_eq(data.law, coords)
    _centered_loss(data, _fill_logratios!(data.logratio, data, coords, 1.0, 1.0, o.release_rate,
                                          release_eq, nothing))
end

function (o::_ChaObjective{S,N,true})(u) where {S,N}
    coords = _coords_at(o, u)
    data = o.data
    release_eq = _default_release_eq(data.law, coords)
    _absolute_loss(data, _fill_logratios!(data.logratio, data, coords, coords[:kcat], 1.0,
                                          o.release_rate, release_eq, nothing))
end

# -----------------------------------------------------------------------------------------
#   CMA-ES multi-start basin-hopping over cha_coords(enzyme) in LOG10 space. Mirrors
#   coeff_fit_candidate (coeff_fit.jl) EXACTLY: hermetic per-restart seed hash((seed,r)),
#   MersenneTwister-seeded uniform x0, maxiter/maxtime bounds, verbosity=0, best-of-restarts
#   pick, restarts NamedTuple vector, and the post-fit pin-overwrite. The determinism scheme
#   is preserved so the pipeline's pmap/seed contract is unchanged. Only the objective differs
#   -- it threads through the Cha law (cha_centered_logratio_loss) over the named coords.
#   Returns (coords::Dict, loss, restarts).
# -----------------------------------------------------------------------------------------
function cha_fit_candidate(enzyme::Symbol, mech, d::Dataset; n_restarts::Int=8,
                           maxiter::Int=1_000_000, maxtime::Real=20.0, seed::Int=1,
                           keq::Union{Nothing,Real}=nothing,
                           pins::Dict{Symbol,Float64}=Dict{Symbol,Float64}(),
                           variant::Symbol=:_deploy, scale::Symbol=:relative)
    coords_syms = cha_coords(enzyme, variant; scale=scale)
    lo, hi = cha_coord_bounds(enzyme, variant; scale=scale)
    objective = _cha_objective(enzyme, d, coords_syms, pins; keq=keq, variant=variant, scale=scale)
    best = (u=fill(NaN, length(coords_syms)), loss=Inf)
    endpoints = Vector{Float64}[]
    losses = Float64[]
    for r in 1:n_restarts
        s   = hash((seed, r)) % UInt64
        rng = Random.MersenneTwister(s)
        x0  = lo .+ (hi .- lo) .* rand(rng, length(coords_syms))
        o   = minimize(objective, x0, 0.1; lower=lo, upper=hi,
                       maxiter=maxiter, maxtime=maxtime, seed=s, verbosity=0)
        u   = collect(xbest(o))
        push!(endpoints, u)
        push!(losses, fbest(o))
        if fbest(o) < best.loss
            best = (u=u, loss=fbest(o))
        end
    end
    restarts = NamedTuple[(loss=losses[i], dist=norm(endpoints[i] .- best.u))
                          for i in eachindex(endpoints)]
    # Overwrite pinned coordinates with their pinned values (CMA-ES searched them but the
    # loss ignored them -- the raw optimizer value is meaningless).
    final = copy(best.u)
    for (idx, k) in enumerate(coords_syms)
        haskey(pins, k) && (final[idx] = pins[k])
    end
    coords = Dict(coords_syms .=> 10 .^ final)
    (coords=coords, loss=best.loss, restarts=restarts)
end

# -----------------------------------------------------------------------------------------
#   ERROR-on-no-op GUARD (carried over from pins.jl::resolve_pins). Every name a Cha pin
#   intends to clamp MUST be a member of cha_coords(enzyme); a pin that silently no-ops would
#   let the report label a constant :literature_pinned while the fit ignored it (report and
#   fit decouple). All names resolve_cha_pins emits ARE coords on the happy path, so this only
#   fires on a future coord-set change.
# -----------------------------------------------------------------------------------------
function _assert_pin_is_coord(enzyme::Symbol, name::Symbol, variant::Symbol=:_deploy;
                              scale::Symbol=:relative)
    name in cha_coords(enzyme, variant; scale=scale) && return nothing
    error("resolve_cha_pins: intended pin :$name (enzyme=$enzyme) is NOT a member of " *
          "cha_coords($enzyme) — the pin would be a silent no-op while the report still labels " *
          "it :literature_pinned at the anchor (report and fit disagree). Add :$name to " *
          "cha_coords, or remove it from the Cha pin set.")
end

# -----------------------------------------------------------------------------------------
#   Cha-path MODE-PIN resolution (the hard coord-pins). Returns Dict{cha_coord => log10(M)}.
#   Literature values come from FitRateEquation._lit_values(enzyme) (macro-name => log10(M)).
#
#   Pin rules (only names that ARE members of cha_coords(enzyme) are emitted; the guard
#   _assert_pin_is_coord protects against a future coord-set change):
#
#   ALL MODES (incl. Mode 1), OPT-IN — the reverse-channel anchor:
#     - G6PD, only when `anchor_reverse=true`: pin :Km_NADPH_rev to lit[:Km_NADPH_rev]
#       (3.9µM, Gordon 1995, measured against the γ-lactone analogue). It protects the
#       Ki_NADPH cross-term identifiability where the data cannot (Task 8: on the forward-only
#       565-row corpus, leaving Km_NADPH_rev free let the [G6P·NADPH] dead-end Ki_NADPH trade
#       off with the bare-[NADPH] productive-release channel, railing Ki_NADPH; anchoring it
#       de-conflated Ki_NADPH to ~24µM). DEFAULT `anchor_reverse=false` (2026-11-03, 0.9.0):
#       Km_NADPH_rev is fit from the data; whether the forward NADPH-inhibition coord came out
#       identified is checked per fit (run.jl `_nadph_unidentified`, the NOT DEPLOYABLE
#       banner). Separating the two NADPH terms from data needs NADPH series at >= 2 G6P
#       levels (or NADPH-varied reverse data). Kd_6PGLn is always FREE.
#     - PGD: nothing always-anchored. PGD's reverse constants have no literature values
#       (Dalziel nuisance) so they are left free/unconstrained.
#
#   MODE 2 — additionally pin the forward inhibition constants to literature:
#     - both enzymes: :Ki_NADPH → lit[:Ki_NADPH] (G6PD 15µM; PGD 17µM). In Mode 1 Ki_NADPH is
#       left FREE: G6PD Mode-1 data-identifies it (Km_NADPH_rev is fit unless anchor_reverse);
#       PGD Mode-1 fit at the deploy koff (0.10.0) data-identifies it too (~22 µM), but that
#       fit depends on the fixed koff and KdRu, so it is not established.
#     - G6PD only: :Ki_ATP → lit[:Ki_ATP]. PGD Mode 2 pins Ki_NADPH ALONE, so it isolates that
#       one literature constant (2026-10-21: the PGD corpus carries no ATP, the Ki_ATP pin was
#       fit-inert, and the Km_PGA soft anchor and the Mode-3 Km_PGA override were retired).
# -----------------------------------------------------------------------------------------
function resolve_cha_pins(enzyme::Symbol, variant::Symbol, mode::Symbol;
        anchor_reverse::Bool=false, extra::Dict{Symbol,Float64}=Dict{Symbol,Float64}(),
        scale::Symbol=:relative)
    lit    = FitRateEquation._lit_values(enzyme)
    coords = cha_coords(enzyme, variant; scale=scale)
    pins   = Dict{Symbol,Float64}()

    # Emit a pin only after asserting the name is a real coord (ERROR-on-no-op). The literature
    # value MUST exist for any name we intend to pin; a missing lit entry is also a no-op risk.
    function _pin!(name::Symbol)
        _assert_pin_is_coord(enzyme, name, variant; scale=scale)
        haskey(lit, name) || error("resolve_cha_pins: intended pin :$name (enzyme=$enzyme, " *
            "mode=$mode) has no literature value in _lit_values($enzyme) — cannot anchor it.")
        pins[name] = lit[name]
        return nothing
    end

    # Merge the caller's explicit `extra` pins (coord ⇒ log10 value) OVER the mode-derived pins,
    # each guarded by _assert_pin_is_coord (errors on a non-coord / silent no-op). This is how
    # the absolute-mode ladder pins reverse/degenerate constants to data-determined values from
    # a prior relative fit. Applied on EVERY return path (below).
    function _finish(p)
        for (k, v) in extra
            _assert_pin_is_coord(enzyme, k, variant; scale=scale)
            p[k] = v
        end
        p
    end

    # ALL MODES, opt-in: anchor the reverse channel where it is a coord with a lit value.
    # Default `anchor_reverse=false` leaves it FREE (fit from data; see the header above).
    anchor_reverse && enzyme === :G6PD && (:Km_NADPH_rev in coords) && _pin!(:Km_NADPH_rev)

    # MODE 2: additionally pin the forward inhibition constants to literature.
    if mode === :mode2
        enzyme === :G6PD && (:Ki_ATP in coords) && _pin!(:Ki_ATP)
        (:Ki_NADPH in coords) && _pin!(:Ki_NADPH)
    elseif mode !== :mode1
        error("resolve_cha_pins: unknown mode :$mode (expected :mode1 or :mode2)")
    end

    _finish(pins)
end

end # module ChaFit
