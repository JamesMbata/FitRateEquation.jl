# PGD `ssRu5P_atpE_atpEpga_nadphEpga` (0.13.0): the default law with ATP moved from the PGA
# pocket to the NADP+ pocket. ATP binds the NADP+-free forms (free E and E·PGA), so it is
# competitive vs NADP+: high NADP+ relieves it, high PGA does not. The default law
# (`ssRu5P_atpE_atpEnadp_nadphEpga`) binds ATP on free E and E·NADP+ (competitive vs PGA).
# The exactness of the Cha law against the EnzymeRates mechanism is checked for every registered
# law in test_cha_forms.jl; this file checks the law's identity and its ATP topology.
using FitRateEquation
using Test

using FitRateEquation.ChaFit

const _POCKET = :ssRu5P_atpE_atpEpga_nadphEpga

@testset "PGD ATP-vs-NADP+ law" begin
    @test _POCKET in [Symbol(v.name) for v in FitRateEquation.consensus_variants(:PGD)]
    @test FitRateEquation.PGD_LAWS.atp_nadp_pocket === _POCKET
    # A new law has no pre-0.12.0 name, so it is not in the deprecated-alias table.
    @test !haskey(FitRateEquation._wiring(:PGD).aliases, :atp_nadp_pocket)
    @test ChaFit._cha_law(:PGD, _POCKET) === FitRateEquation.ChaLaws.cha_rate_PGD
    @test ChaFit.cha_coords(:PGD, _POCKET) ==
          [:Kd_NADP, :Kd_PGA, :alpha, :Kd_CO2, :Ki_NADPH, :Ki_ATP, :Ki_ATP_EP, :Km_NADPH_rev]
    @test FitRateEquation.variant_profile(:PGD, _POCKET).row_filter === identity

    coords = Dict(:Kd_NADP => 5e-6, :Kd_PGA => 30e-6, :alpha => 1.0, :Kd_CO2 => 1e-2,
                  :Ki_NADPH => 20e-6, :Ki_ATP => 1e-3, :Ki_ATP_EP => 1e-3, :Km_NADPH_rev => 5e-6)
    m = ChaFit.cha_macro_tuple(:PGD, coords; keq = 0.17, variant = _POCKET)
    v(; NADP, PGA, ATP) = FitRateEquation.ChaLaws.cha_rate_PGD(m; NADP, PGA, ATP)
    inhib(NADP, PGA) = v(; NADP, PGA, ATP = 5e-3) / v(; NADP, PGA, ATP = 0.0)
    # Competitive vs NADP+: saturating NADP+ removes the inhibition ...
    @test inhib(1.0, 1e-3) > 0.99
    # ... saturating PGA does not (ATP still binds E·PGA).
    @test inhib(5e-6, 1.0) < 0.5
end
