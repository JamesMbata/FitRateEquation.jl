using Test, FitRateEquation, EnzymeRates

# Rate fidelity is pinned elsewhere: test_enzymerates_names.jl replays the 0.5.0 rate values and
# test_er_derivation_oracle.jl replays the 0.9.1 gauged denominator coefficients and micro
# constants. This checks the denominator macro_collect gauges is well-formed: a free-enzyme
# (concentration-free) term exists, and every coefficient is positive (D is a sum of
# spanning-tree weights, so no cancellation can hide a sign or exponent bug).
@testset "PGD macro_collect denominator is well-formed" begin
    for m in (mech.mech for mech in FitRateEquation.consensus_variants(:PGD))
        free = free_params(m); logθ = -3 .+ 2 .* rand(length(free)); keq = 0.079
        bins = er_denominator_bins(m, build_params(m, logθ; keq=keq))
        @test haskey(bins, Pair{Symbol,Int}[])
        @test all(>(0), values(bins))
        vals = FitRateEquation._micro_values(m, logθ; keq=keq)
        @test all(isfinite, values(vals)) && all(>(0), values(vals))
    end
end

@testset "PGD macro_constants named (forward shape set)" begin
    v1 = FitRateEquation.consensus_variants(:PGD)[1].mech
    free = free_params(v1); logθ = -3 .+ 2 .* rand(length(free))
    mc = macro_constants(v1, logθ; keq=0.079, enzyme=:PGD)
    names = Set(getfield.(mc, :name))
    for n in (:Km_NADP, :Km_PGA)   # forward shape constants (deliverable)
        @test n in names
    end
    # V1 has no [PGA·NADPH] cross term, so it carries NO forward Ki_NADPH coord — the bare
    # [NADPH] term is now a clean reverse-Km lump (lump_NADPH^1), not Ki_NADPH. Forward
    # Ki_NADPH is a V3-only de-conflated ki-ratio coord (2026-06-10).
    @test :Ki_NADPH ∉ names
    @test Symbol("lump_NADPH^1") in names
    km = mc[findfirst(x -> x.name == :Km_PGA, mc)]
    @test km.value > 0 && km.role == :named
end
