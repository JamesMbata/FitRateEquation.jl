# G6PD consensus wiring (random Bi-Bi RE; SS NADPH-release de-conflation variant).
# ATP competitive vs NADP -> binds open-dinucleotide forms [E, E_G].
# NADPH dead-end: on [:E_G] ONLY (option B, 2026-06-09; E_N + free-E E·NADPH dropped).
# Rationale: the free-E E·NADPH dead-end is the REVERSE of the productive NADPH release
# (double-counts NADPH binding to free E) and is non-identifiable (the decoupled forward
# DOF never reaches the forward band — the PGD-V3 result). Keeping it makes the bare-[NADPH]
# competitive coefficient a 2-knob lump (release K7 + dead-end K10) that cannot be cleanly
# ODE-pinned. Dropping it leaves the release K7 as the SOLE bare-[NADPH] term => forward
# Ki_NADPH is a clean single knob (= K7), pinnable in the ODE the PGD k7r way. The E_G
# dead-end (E·G6P·NADPH, noncompetitive vs G6P) is the physiologically load-bearing one
# (Wang 2002 Fig 4; §15.1) and is KEPT. See docs/G6PD_session_context.md (2026-06-09).

const _G6PD_ATP_FORMS   = [:E, :E_G]
const _G6PD_NADPH_FORMS = [:E_G]

# Ligands bound on each open enzyme form, for spelling dead-end tokens in law names.
const _G6PD_FORMS = Dict{Symbol,Vector{Symbol}}(:E => Symbol[], :E_G => [:G6P], :E_N => [:NADP])

# The registered laws, declared once as specs; each law's NAME is generated from its spec
# (src/law_names.jl), and the mechanism is built from the same spec by `_g6pd_mech`.
#   release_ss = [:NADPH]: NADPH release is steady-state (the promoted SS release, step 7);
#                [] : every release is rapid-equilibrium.
# Catalysis is always the steady-state gauge step. The role keys below are the pre-0.12.0 names.
# ORDER MATTERS: `v1_mechanism`/`v2_mechanism` index the first two entries (RE, then SS).
_g6pd_law(release_ss, deadends) = LawSpec(release_ss, deadends, _G6PD_FORMS)
const _G6PD_SPECS = (
    # ATP competitive vs NADP -> binds the open-dinucleotide forms [E, E_G]; NADPH dead-end on
    # [:E_G] ONLY (option B, 2026-06-09; E_N + free-E E·NADPH dropped). Rationale: the free-E
    # E·NADPH dead-end is the REVERSE of the productive NADPH release (double-counts NADPH binding
    # to free E) and is non-identifiable; keeping it makes the bare-[NADPH] competitive
    # coefficient a 2-knob lump (release K7 + dead-end K10) that cannot be cleanly ODE-pinned.
    # Dropping it leaves K7 as the SOLE bare-[NADPH] term => forward Ki_NADPH is a clean single
    # knob (= K7). The E_G dead-end (E·G6P·NADPH, noncompetitive vs G6P) is the physiologically
    # load-bearing one (Wang 2002 Fig 4; §15.1) and is KEPT. See docs/G6PD_session_context.md.
    # RE_rate_eq: these dead-ends with NADPH release taken to its rapid-equilibrium limit (a
    # conflation diagnostic; it keeps the dead-ends, so it is NOT the fully-RE law, see full_re).
    RE_rate_eq               = _g6pd_law(Symbol[], [(_G6PD_ATP_FORMS, :ATP), (_G6PD_NADPH_FORMS, :NADPH)]),
    # SS_NADPH_release_rate_eq: the same dead-ends with NADPH release steady-state (the default law).
    SS_NADPH_release_rate_eq = _g6pd_law([:NADPH], [(_G6PD_ATP_FORMS, :ATP), (_G6PD_NADPH_FORMS, :NADPH)]),
    # ATP-free consensus (:no_atp): the ATP dead-ends DROPPED (NADPH dead-end on E·G6P kept); the
    # exact Ki_ATP,Ki_ATP_EG -> Inf limit of the default law. ATP is no longer a metabolite.
    no_atp                   = _g6pd_law([:NADPH], [(_G6PD_NADPH_FORMS, :NADPH)]),
    # Three dead-end-dropped ablations, each an exact ∞-limit of the default law. Unlike no_atp
    # they keep E·ATP (K8=Ki_ATP), so ATP stays a regulator. See docs/G6PD_kinetics_literature.md
    # §2.3/§15.4/§17.
    # Drop ONLY E·G6P·NADPH (Ki_NADPH -> ∞): tests whether the bare-[NADPH] reverse-release channel
    # alone (anchor_reverse=false at fit time) can carry the forward NADPH product inhibition.
    no_g6p_nadph_deadend     = _g6pd_law([:NADPH], [(_G6PD_ATP_FORMS, :ATP)]),
    # Drop ONLY E·G6P·ATP (Ki_ATP_EG -> ∞): ATP restricted to free E. The literature Ki_ATP_EG
    # (Ninfali 1996, ATP·Mg uncompetitive vs G6P) is ≈30 mM, superphysiological: expect droppable.
    no_g6p_atp_deadend       = _g6pd_law([:NADPH], [([:E], :ATP), (_G6PD_NADPH_FORMS, :NADPH)]),
    # Drop BOTH: keeps only the free-E ATP dead-end (K8=Ki_ATP).
    no_g6p_both_deadends     = _g6pd_law([:NADPH], [([:E], :ATP)]),
    # Fully rapid-equilibrium (:full_re): catalysis is the only SS step, NO dead ends and NO ATP
    # term. PGLn is released first and NADPH last, so NADPH binds FREE E: one competitive constant
    # (Kd_NADPH = K_NADPH_E) serves both the forward product inhibition and the reverse release.
    full_re                  = _g6pd_law(Symbol[], Tuple{Vector{Symbol},Symbol}[]),
)

# Canonical law names by role (the role keys are the pre-0.12.0 names, kept for the alias table).
const G6PD_LAWS = map(law_name, _G6PD_SPECS)

# The G6PD mechanism of a spec: the random-Bi-Bi skeleton, NADPH release steady-state or
# rapid-equilibrium, plus the spec's rapid-equilibrium dead-end steps. ATP is a regulator iff a
# dead-end ligand is ATP.
function _g6pd_mech(spec::LawSpec)
    nadph_release_op = :NADPH in spec.release_ss ? :(<-->) : :(⇌)
    extra = _deadends(spec.deadends)
    regs = any(d -> d[2] === :ATP, spec.deadends) ? [:ATP] : Symbol[]
    _mech([:NADP, :G6P], [:NADPH, :PGLn], vcat([
        ([:E, :NADP],   [:E_N],  :(⇌)),
        ([:E, :G6P],    [:E_G],  :(⇌)),
        ([:E_N, :G6P],  [:E_NB], :(⇌)),
        ([:E_G, :NADP], [:E_NB], :(⇌)),
        ([:E_NB],       [:E_C],  :(<-->)),            # catalysis (forced SS, gauge anchor)
        ([:E_C], [:E_H, :PGLn],  :(⇌)),               # PGLn release (RE, first out)
        ([:E_H], [:E, :NADPH],   nadph_release_op),   # NADPH release (last): ⇌ / <-->
    ], extra); regs=regs)
end

const _G6PD_KI_MAP = Dict{MonoKey,Symbol}(
    [:ATP   => 1] => :Ki_ATP,
    [:PGLn  => 1] => :Ki_6PGLn,
)
# Forward Ki_NADPH is the noncompetitive dead-end on E·G6P: read as the cross-term
# ratio g[G6P]/g[G6P·NADPH], NOT the bare [NADPH] term (= reverse release Km). The cross
# monomial is sorted by symbol (:G6P < :NADPH) to match `er_denominator_terms`.
const _G6PD_KI_RATIO = Dict{Symbol,Tuple{MonoKey,MonoKey}}(
    :Ki_NADPH => ([:G6P => 1], [:G6P => 1, :NADPH => 1]),
)
const _G6PD_KD_MAP = Dict{MonoKey,Symbol}(
    [:NADP => 1] => :Kd_NADP,
    [:G6P  => 1] => :Kd_G6P,
)
const _G6PD_KM_RATIO = Dict{MonoKey,Tuple{Symbol,MonoKey}}(
    [:NADP => 1] => (:Km_NADP, [:G6P => 1]),
    [:G6P  => 1] => (:Km_G6P,  [:NADP => 1]),
)
const _G6PD_SUBSTRATE_PAIR = MonoKey([:G6P => 1, :NADP => 1])   # sorted (G6P < NADP)

register_enzyme!(EnzymeWiring(
    :G6PD, :G6P,
    [(name=law_name(spec), mech=_g6pd_mech(spec), spec=spec) for spec in _G6PD_SPECS],
    Dict{Symbol,Float64}(
        # 6-phospho-δ-gluconolactone (the TRUE product) reverse-reaction Km, Beutler & Kuhl 1986
        # Fig 2a (1027 ± 183 µM, pH 7.0, 25 °C). Was 200 µM, the mean of the γ-lactone analogue
        # Kms (Beutler 266, Gordon 1995 138 µM), until the corpus went δ-only (2026-11-03).
        # REFERENCE ONLY: resolve_cha_pins never pins it (the Cha coord Kd_6PGLn is fit free in
        # every variant and mode), and pinning it would double-count — it is Beutler's own fit
        # of the Fig 2a rows the bundled corpus carries.
        :Ki_6PGLn     => log10(1.027e-3),
        :Ki_ATP       => log10(1.5e-3),
        :Km_NADPH_rev => log10(3.9e-6),
        # Forward product-inhibition Ki_NADPH for the literature-anchored deploy
        # (~15 µM; kinetics-literature band 9–24 µM). Distinct from the conflated-reverse
        # value the FIT reads (~2.3 µM); see `conflated` below and 3.4b classification.
        :Ki_NADPH     => log10(15e-6),
    ),
    Dict{Symbol,Vector{Symbol}}(
        G6PD_LAWS.SS_NADPH_release_rate_eq => [:Ki_6PGLn, :Ki_ATP, :Km_NADPH_rev],
        G6PD_LAWS.RE_rate_eq               => [:Ki_6PGLn, :Ki_ATP],
    ),
    _G6PD_KI_MAP, _G6PD_KD_MAP, _G6PD_KM_RATIO, _G6PD_SUBSTRATE_PAIR;
    # Forward Ki_NADPH is now read from the noncompetitive dead-end CROSS term on E·G6P
    # (g[G6P]/g[G6P·NADPH]), distinct from the bare [NADPH] reverse-release Km. This
    # de-conflates the forward Ki from the reverse Km, so it is no longer reported as
    # :conflated_reverse. See docs/G6PD_session_context.md and the forward-Ki cross-term plan.
    ki_ratio = _G6PD_KI_RATIO,
    # Pre-0.12.0 names (the role keys of _G6PD_SPECS) resolve to the canonical names.
    aliases = Dict{Symbol,Symbol}(k => v for (k, v) in pairs(G6PD_LAWS)),
))

# Back-compat: tests reference `FitRateEquation.LIT_VALUES[:Km_NADPH_rev]` directly.
const LIT_VALUES = _wiring(:G6PD).lit_values
