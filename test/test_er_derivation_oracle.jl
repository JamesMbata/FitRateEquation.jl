# =========================================================================================
#     EnzymeRates derivation layer: replay the 0.9.1 denominator / micro-constant oracle
# =========================================================================================
# fixtures/er091_denominator_oracle.toml (generated on EnzymeRates 0.9.1 by
# fixtures/gen_er091_denominator_oracle.jl) records, for every registered mechanism at three
# random points, which constants are independent / dependent, the gauged denominator
# coefficients and the full micro rate-constant map (independent AND dependent, FRE vocabulary). core/er_names.jl rebuilds both from
# EnzymeRates 0.11/0.12's independent-only law; every value must agree.
using FitRateEquation
using TOML
using Test

const _DORACLE = TOML.parsefile(joinpath(@__DIR__, "fixtures", "er091_denominator_oracle.toml"))

_rel(a, b) = abs(a - b) / max(abs(a), abs(b), eps())

@testset "EnzymeRates derivation layer replays the 0.9.1 oracle" begin
    @test _DORACLE["enzymerates_version"] == "0.9.1"
    for rec in _DORACLE["mechanisms"]
        enz, var = Symbol(rec["enzyme"]), Symbol(rec["variant"])
        m = only(filter(v -> v.name === var, FitRateEquation.consensus_variants(enz))).mech
        @testset "$(enz) $(var)" begin
            # WHICH constants are independent is part of the contract: FRE's fitted vector
            # (and so every free-parameter position) is 0.9.1's, not upstream's.
            @test string.(collect(FitRateEquation.er_fitted_params(m))) == rec["fitted_params"]
            @test sort(string.(collect(FitRateEquation.er_dependent_params(m)))) ==
                  rec["dependent_params"]
            for pt in rec["points"]
                logθ = Float64.(pt["logtheta"]); keq = pt["keq"]
                g = FitRateEquation.gauged_denominator_coeffs(m, logθ; keq = keq)
                got = Dict((isempty(k) ? "1" : FitRateEquation._monolabel(k)) => x for (k, x) in g)
                @test Set(keys(got)) == Set(keys(pt["gauged"]))
                @test maximum(_rel(got[k], pt["gauged"][k]) for k in keys(pt["gauged"])
                              if haskey(got, k); init = 0.0) <= 1e-10
                vals = FitRateEquation._micro_values(m, logθ; keq = keq)
                got_micro = Dict(string(s) => x for (s, x) in vals)
                @test Set(keys(got_micro)) == Set(keys(pt["micro"]))
                @test maximum(_rel(got_micro[k], pt["micro"][k]) for k in keys(pt["micro"])
                              if haskey(got_micro, k); init = 0.0) <= 1e-10
            end
        end
    end
end
