# PGD consensus wiring — random-binding / ordered-release Bi-Ter.
# Substrate binding random (NADP, PGA); product release ordered CO2 -> Ru5P -> NADPH
# (NADPH last: bound first in reverse on free E => competitive vs NADP, and forward
# Ki_NADPH ≡ reverse Km_NADPH in V1, separated in V2). ATP competitive vs PGA =>
# binds the PGA-free forms [E, E_N]. No product dead-ends (Problem 5 / Sessions 41-42).

const _PGD_ATP_FORMS = [:E, :E_N]

# `ru5p_op`/`nadph_op` toggle the Ru5P and NADPH release steps RE(⇌) vs SS(<-->).
# V1 = both RE. V2 = both SS: NADPH-release SS de-conflates forward Ki_NADPH from reverse
# Km_NADPH, and Ru5P-release SS is REQUIRED for a working apparent-constant gauge — the
# 3-product ordered release (CO2->Ru5P->NADPH) otherwise leaves two RE steps between the
# catalysis-SS gauge anchor and the NADPH-SS step (SS->RE->RE->SS), which has NO free-enzyme
# denominator term (gauged_denominator_coeffs needs one). Making Ru5P-release SS too
# (SS->RE->SS->SS) restores the free-E term + a finite rate. The Ru5P-release reverse
# constant is a nuisance DOF (unidentifiable on forward data; reported unconstrained, not
# pinned). See the spec's "Why V2 also makes Ru5P-release SS (3-product gauge constraint)".
# (Corrected 2026-11-06: this said the Ru5P SS step "is biochemically correct (Topham 1986:
# E·Ru5P isomerization/release is rate-limiting)". Topham, Matthews & Dalziel 1986 (Eur J
# Biochem 156, p. 566) place a slow, possibly rate-limiting step after hydride transfer and
# BEFORE Ru5P release: CO2 dissociation in their Scheme 1, or decarboxylation, or isomerization
# of E·NADPH·Ru5P·CO2, with half-of-the-sites reactivity as the alternative reading. Price &
# Cook 1996 (pp. 215, 219) put it in central-complex interconversion, with hydride transfer at
# least partly limiting. Neither supports a slow Ru5P release, so this SS step rests only on
# the gauge argument above.)
# Ligands bound on each open enzyme form, for spelling dead-end tokens in law names.
const _PGD_FORMS = Dict{Symbol,Vector{Symbol}}(:E => Symbol[], :E_G => [:PGA], :E_N => [:NADP])

# V3 forward de-conflation: NADPH binds the E·PGA form [:E_G] as a rapid-equilibrium
# DEAD-END (its own micro-K, pendant node). On E·PGA => noncompetitive vs PGA
# (Cottreau/Weisz). The free-E dead-end (E·NADPH) is DROPPED (2026-06-10, mirroring the
# G6PD option-B change): it is the REVERSE of the productive NADPH release and lumps the
# bare-[NADPH] competitive coeff into a 2-knob term (release + dead-end). With only the
# E·PGA dead-end, the bare [NADPH] term is a CLEAN reverse Km and the [PGA·NADPH] cross
# term is the CLEAN forward-Ki slot (read as the ki-ratio g[PGA]/g[PGA·NADPH], see
# _PGD_KI_RATIO).
const _PGD_NADPH_FWD_FORMS = [:E_G]

# The NADP+-free forms, where ATP binds when it competes with NADP+ instead of PGA.
const _PGD_ATP_NADP_POCKET_FORMS = [:E, :E_G]

# The registered laws, declared once as specs; each law's NAME is generated from its spec
# (src/law_names.jl), and the mechanism is built from the same spec by `_pgd_mech`.
#   release_ss: the steady-state product releases in release order (CO2 is released first, always
#   rapid-equilibrium; then Ru5P; then NADPH); [] = every release rapid-equilibrium.
# Catalysis is always the steady-state gauge step. The role keys below are the pre-0.12.0 names.
# ORDER MATTERS: keep the registration order stable (tests and fingerprints index by position).
_pgd_law(release_ss, deadends) = LawSpec(release_ss, deadends, _PGD_FORMS)
const _PGD_SPECS = (
    # V1: ATP competitive vs PGA (binds the PGA-free forms [E, E_N]); every release RE.
    RE_rate_eq               = _pgd_law(Symbol[], [(_PGD_ATP_FORMS, :ATP)]),
    # V2: both Ru5P and NADPH release SS. NADPH-release SS de-conflates forward Ki_NADPH from
    # reverse Km_NADPH, and Ru5P-release SS is REQUIRED for a working apparent-constant gauge (the
    # 3-product ordered release otherwise leaves two RE steps between the catalysis-SS gauge
    # anchor and the NADPH-SS step, which has no free-enzyme denominator term). See the note above.
    SS_NADPH_release_rate_eq = _pgd_law([:Ru5P, :NADPH], [(_PGD_ATP_FORMS, :ATP)]),
    # V3: V1 plus the E·PGA NADPH dead-end, built on the RE base (no SS steps) so the free-E gauge
    # term survives and the REC-4 freeze holds. (Pre-0.12.0 name: "+NADPH_deadend_rate_eq".)
    v3_nadph_deadend         = _pgd_law(Symbol[], [(_PGD_ATP_FORMS, :ATP), (_PGD_NADPH_FWD_FORMS, :NADPH)]),
    # Cha base: Topham asymmetric-random Bi-Ter with the ONE gauge-mandated SS release (Ru5P) + the
    # V3 E·PGA NADPH dead-end (clean fwd-Ki/rev-Km channel). CO2 + NADPH release stay RE (PGD NADPH
    # release is fast >800/s, base-only, no promotion). Topham 1986 is the source of the topology
    # (random binding, ordered release), not of the RE/SS assignment: it rejects RE binary
    # complexes in TEA (p. 565), and its Scheme 1 needs the slow step to be CO2 release if it is a
    # release step (p. 566). The >800/s is binary E·NADPH only.
    # (Corrected 2026-11-06: this said "Ru5P, Topham rate-limiting"; see the note above.)
    cha_base                 = _pgd_law([:Ru5P], [(_PGD_ATP_FORMS, :ATP), (_PGD_NADPH_FWD_FORMS, :NADPH)]),
    # Fully-RE core (:full_re): V1's topology (random RE substrate binding, SS catalysis gauge,
    # ordered RE product release CO2->Ru5P->NADPH) with the ATP dead-end effectors OFF (the
    # config-gated default of the fully-RE law). free_params = the 6 RE dissociation constants only
    # (no K_ATPinh_*), so the :full_re fit's 6 core coords map bijectively (cha_deploy_micro branch).
    full_re                  = _pgd_law(Symbol[], Tuple{Vector{Symbol},Symbol}[]),
    # ATP-free (:no_atp): cha_base with BOTH ATP dead-ends dropped (NADPH dead-end on E·PGA kept);
    # the exact Ki_ATP,Ki_ATP_EN -> Inf limit of cha_base. No ATP regulator. Evaluation-only: the
    # literature ATP inhibition is not supported by the (ATP-free) corpus or by preliminary bench
    # data, so this fits the consensus law without the effectively-pinned ATP terms.
    no_atp                   = _pgd_law([:Ru5P], [(_PGD_NADPH_FWD_FORMS, :NADPH)]),
    # ATP vs NADP+ (0.13.0): cha_base with ATP moved from the PGA pocket to the NADP+ pocket, so
    # it binds the NADP+-free forms [E, E·PGA] and is competitive vs NADP+ (cha_base binds
    # [E, E·NADP], competitive vs PGA). Cottreau 1975 Fig 15A alone cannot tell the two sites
    # apart; the 2026-11-18 best-CV beam law put ATP against NADP+. Evaluation-only.
    # A new law: its role key is not a pre-0.12.0 name, so it is not a deprecated alias.
    atp_nadp_pocket          = _pgd_law([:Ru5P], [(_PGD_ATP_NADP_POCKET_FORMS, :ATP),
                                                  (_PGD_NADPH_FWD_FORMS, :NADPH)]),
)

# Canonical law names by role (the role keys are the pre-0.12.0 names, kept for the alias table,
# except `v3_nadph_deadend`, whose pre-0.12.0 name was "+NADPH_deadend_rate_eq").
const PGD_LAWS = map(law_name, _PGD_SPECS)

# The PGD mechanism of a spec: the random-binding / ordered-release Bi-Ter skeleton with each
# release step steady-state or rapid-equilibrium, plus the spec's rapid-equilibrium dead-end
# steps. ATP is a regulator iff a dead-end ligand is ATP.
function _pgd_mech(spec::LawSpec)
    ru5p_op  = :Ru5P  in spec.release_ss ? :(<-->) : :(⇌)
    nadph_op = :NADPH in spec.release_ss ? :(<-->) : :(⇌)
    extra = _deadends(spec.deadends)
    regs = any(d -> d[2] === :ATP, spec.deadends) ? [:ATP] : Symbol[]
    _mech([:NADP, :PGA], [:Ru5P, :CO2, :NADPH], vcat([
        ([:E, :NADP],   [:E_N],  :(⇌)),               # NADP binds free E   ┐ random
        ([:E, :PGA],    [:E_G],  :(⇌)),               # PGA binds free E    │ substrate
        ([:E_N, :PGA],  [:E_NB], :(⇌)),               # PGA binds E·NADP    │ binding
        ([:E_G, :NADP], [:E_NB], :(⇌)),               # NADP binds E·PGA    ┘
        ([:E_NB],       [:E_C],  :(<-->)),            # catalysis (forced SS, gauge anchor)
        ([:E_C], [:E_1, :CO2],   :(⇌)),               # CO2 release  (RE, first out)
        ([:E_1], [:E_2, :Ru5P],  ru5p_op),            # Ru5P release: ⇌ / <-->
        ([:E_2], [:E, :NADPH],   nadph_op),           # NADPH release (last): ⇌ / <-->
    ], extra); regs=regs)
end

const _PGD_KI_MAP = Dict{MonoKey,Symbol}(
    [:Ru5P  => 1] => :Ki_Ru5P,
    [:CO2   => 1] => :Ki_CO2,
    [:ATP   => 1] => :Ki_ATP,
)
# Forward Ki_NADPH is the noncompetitive dead-end on E·PGA: read as the cross-term ratio
# g[PGA]/g[PGA·NADPH], NOT the bare [NADPH] term (= reverse release Km). The cross
# monomial is sorted by symbol (:NADPH < :PGA) to match `er_denominator_terms`.
const _PGD_KI_RATIO = Dict{Symbol,Tuple{MonoKey,MonoKey}}(
    :Ki_NADPH => ([:PGA => 1], [:NADPH => 1, :PGA => 1]),
)
const _PGD_KD_MAP = Dict{MonoKey,Symbol}(
    [:NADP => 1] => :Kd_NADP,
    [:PGA  => 1] => :Kd_PGA,
)
const _PGD_KM_RATIO = Dict{MonoKey,Tuple{Symbol,MonoKey}}(
    [:NADP => 1] => (:Km_NADP, [:PGA  => 1]),
    [:PGA  => 1] => (:Km_PGA,  [:NADP => 1]),
)
const _PGD_SUBSTRATE_PAIR = MonoKey([:NADP => 1, :PGA => 1])   # sorted (NADP < PGA)

##########################################################################################
# FROZEN DECISION (panel review 2026-06-07; notes/2026-06-07_pgd-ki-nadph-deconflation-
# panel-review.md): do NOT add steady-state release steps to de-conflate forward Ki_NADPH.
# Proven inert — the Villet-downweight probe showed Ki_NADPH stays ~0.66 µM with all reverse
# rows removed. The blocker is the shared E·NADPH symbol + corpus geometry, not SS-step count.
# The only de-conflation route is a DECOUPLED forward symbol (V3, +NADPH_deadend_rate_eq) or
# bench data. See test_rec4_topology_freeze.jl.
##########################################################################################
register_enzyme!(EnzymeWiring(
    :PGD, :PGA,
    [(name=law_name(spec), mech=_pgd_mech(spec), spec=spec) for spec in _PGD_SPECS],
    # PGD's only literature pin (Mode 2): the forward product-inhibition Ki_NADPH (Cottreau
    # 17 µM), read from the noncompetitive E·PGA dead-end cross term (ki-ratio
    # g[PGA]/g[PGA·NADPH]), de-conflated from the reverse Km. The Ki_ATP pin and the Km_PGA
    # Mode-3 override were retired 2026-10-21 (the corpus carries no ATP; Mode 3 removed).
    Dict{Symbol,Float64}(
        :Ki_NADPH => log10(17e-6),
    ),
    Dict{Symbol,Vector{Symbol}}(),   # pin_table is read for G6PD only (resolve_cha_pins owns PGD's)
    _PGD_KI_MAP, _PGD_KD_MAP, _PGD_KM_RATIO, _PGD_SUBSTRATE_PAIR;
    # Forward Ki_NADPH read from the noncompetitive E·PGA dead-end CROSS term
    # (g[PGA]/g[PGA·NADPH]) on V3, distinct from the bare [NADPH] reverse-release Km. V1/V2
    # have no [PGA·NADPH] monomial, so they carry no forward Ki_NADPH coord (handled by the
    # coord gating). This replaces the obsolete ki_micro_direct free-E dead-end read.
    ki_ratio = _PGD_KI_RATIO,
    # Pre-0.12.0 names resolve to the canonical names: the role keys of _PGD_SPECS, except the V3
    # law, whose old name was "+NADPH_deadend_rate_eq".
    aliases = merge(
        Dict{Symbol,Symbol}(k => v for (k, v) in pairs(PGD_LAWS)
                            if k ∉ (:v3_nadph_deadend, :atp_nadp_pocket)),
        Dict{Symbol,Symbol}(Symbol("+NADPH_deadend_rate_eq") => PGD_LAWS.v3_nadph_deadend)),
))
