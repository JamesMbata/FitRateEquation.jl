# The law FRE fits for a registered variant is the law that variant's mechanism defines.
#
# Before 0.13.0 the Cha path picked its rate law and its coordinates from hard-coded name checks,
# so a registered law without its own branch silently fell through to the default law: PGD
# `re_atpE_atpEnadp` (old `RE_rate_eq`), `re_atpE_atpEnadp_nadphEpga` (old
# `+NADPH_deadend_rate_eq`) and `ssRu5P_ssNADPH_atpE_atpEnadp` (old `SS_NADPH_release_rate_eq`)
# all fit `cha_base`, and G6PD `re_atpE_atpEg6p_nadphEg6p` (old `RE_rate_eq`) fit the default
# G6PD law. This test pins the invariant that rules that out: for EVERY registered law, either
# the Cha path refuses it (no Cha form), or the Cha law it fits, deployed through
# cha_deploy_micro, reproduces the law's own EnzymeRates mechanism to rtol 1e-9.
using FitRateEquation
using EnzymeRates
using Random
using Test

using FitRateEquation.ChaFit
using FitRateEquation.ChaDeploy

const _FORMS_KEQ = Dict(:G6PD => 13.7, :PGD => 0.17)

# Laws with no Cha form: their steady-state releases (PGD Ru5P + NADPH) or their dead-ends on a
# fully-RE base (G6PD) are not implemented by any closed-form Cha law.
const _NO_CHA_FORM = Set([(:PGD, :ssRu5P_ssNADPH_atpE_atpEnadp),
                          (:G6PD, :re_atpE_atpEg6p_nadphEg6p)])

# A random point in the law's own coordinates: Kd/Ki/Km in [1 µM, 1 mM], alpha in [0.1, 10].
function _random_coords(rng, syms)
    Dict{Symbol,Float64}(s => (s === :alpha ? 10.0^(-1 + 2rand(rng)) :
                                10.0^(-6 + 3rand(rng))) for s in syms)
end

@testset "every registered law: Cha law == its mechanism, or refused" begin
    rng = Xoshiro(20261206)
    for enz in (:G6PD, :PGD), v in FitRateEquation.consensus_variants(enz)
        name = Symbol(v.name)
        @testset "$enz $name" begin
            if (enz, name) in _NO_CHA_FORM
                @test_throws ErrorException ChaFit.cha_coords(enz, name)
                continue
            end
            m    = v.mech
            mets = Tuple(EnzymeRates.metabolites(m))
            keq  = _FORMS_KEQ[enz]
            syms = ChaFit.cha_coords(enz, name)
            for _ in 1:4
                coords = _random_coords(rng, syms)
                mac    = ChaFit.cha_macro_tuple(enz, coords; keq=keq, variant=name)
                law    = ChaFit._cha_law(enz, name)
                logθ   = cha_deploy_micro(enz, m, coords; keq=keq, variant=name)
                bp     = build_params(m, logθ; keq=keq)
                for _ in 1:4
                    c  = Dict(s => 10.0^(-7 + 4rand(rng)) for s in mets)
                    cc = NamedTuple{mets}(Tuple(c[s] for s in mets))
                    vref = law(mac; ChaFit._law_row_kwargs(law, cc)...)
                    vmic = er_rate_equation(m, cc, bp)
                    @test isapprox(vmic, vref; rtol=1e-9)
                end
            end
        end
    end
end

@testset "a law with no Cha form is refused before any fit" begin
    err = try ChaFit.cha_coords(:PGD, :ssRu5P_ssNADPH_atpE_atpEnadp); nothing catch e; e end
    @test err isa ErrorException
    @test occursin("no Cha-form", err.msg)
    err = try ChaFit.cha_coords(:G6PD, :re_atpE_atpEg6p_nadphEg6p); nothing catch e; e end
    @test err isa ErrorException
    @test occursin("no Cha-form", err.msg)
end

@testset "the fully-RE PGD laws carry their dead-ends as coords" begin
    P = FitRateEquation.PGD_LAWS
    @test ChaFit._cha_law(:PGD, P.RE_rate_eq) === FitRateEquation.ChaLaws.cha_rate_PGD_fullRE
    @test ChaFit.cha_coords(:PGD, P.RE_rate_eq) ==
          [:Kd_NADP, :Kd_PGA, :alpha, :Kd_NADPH, :Kd_Ru5P, :Kd_CO2, :Ki_ATP, :Ki_ATP_EN]
    @test ChaFit.cha_coords(:PGD, P.v3_nadph_deadend) ==
          [:Kd_NADP, :Kd_PGA, :alpha, :Kd_NADPH, :Kd_Ru5P, :Kd_CO2, :Ki_ATP, :Ki_ATP_EN, :Ki_NADPH]
    # Unchanged: the default, ATP-free and effectors-off laws keep their coordinate order.
    @test ChaFit.cha_coords(:PGD, P.cha_base) ==
          [:Kd_NADP, :Kd_PGA, :alpha, :Kd_CO2, :Ki_NADPH, :Ki_ATP, :Ki_ATP_EN, :Km_NADPH_rev]
    @test ChaFit.cha_coords(:PGD, P.no_atp) ==
          [:Kd_NADP, :Kd_PGA, :alpha, :Kd_CO2, :Ki_NADPH, :Km_NADPH_rev]
    @test ChaFit.cha_coords(:PGD, P.full_re) ==
          [:Kd_NADP, :Kd_PGA, :alpha, :Kd_NADPH, :Kd_Ru5P, :Kd_CO2]
end
