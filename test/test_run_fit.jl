using FitRateEquation
using FitRateEquation: g6pd_config
using EnzymeRates
using Statistics
using Test


@testset "_fit_and_cv Cha macro-coord fit (both modes)" begin
    d = load_dataset(g6pd_config())
    variant = FitRateEquation.deploy_variant(:G6PD)        # :ssNADPH_atpE_atpEg6p_nadphEg6p
    mech = FitRateEquation._deploy_mech(:G6PD)
    coords_syms = FitRateEquation.ChaFit.cha_coords(:G6PD)
    # Mode 2: the Ki_ATP COORD is literature-pinned; the fit holds it at its lit value.
    r2 = FitRateEquation._fit_and_cv(variant, mech, d;
                                    mode=:mode2, n_restarts=2, maxiter=150, maxtime=5.0, seed=1)
    @test r2.mode === :mode2
    @test isfinite(r2.fit.loss) && isfinite(r2.cv.article.mean_cv) && isfinite(r2.cv.figure.mean_cv)
    # The fit result carries coords (Dict{Symbol,Float64}) + loss + restarts.
    @test r2.fit.coords isa AbstractDict
    @test Set(keys(r2.fit.coords)) == Set(coords_syms)
    @test !isempty(r2.pins)
    @test haskey(r2.pins, :Ki_ATP)               # hard Cha coord pin, log10 value
    @test !haskey(r2.pins, :Km_NADPH_rev)        # reverse anchor is opt-in (default off)
    for (k, v) in r2.pins
        @test isapprox(log10(r2.fit.coords[k]), v; atol=1e-6)
    end
    # Mode 1 (default anchor_reverse=false): nothing is pinned.
    r1 = FitRateEquation._fit_and_cv(variant, mech, d;
                                    mode=:mode1, n_restarts=2, maxiter=150, maxtime=5.0, seed=1)
    @test r1.mode === :mode1
    @test isempty(r1.pins)
    # Opt-in anchor: Mode 1 pins exactly the reverse channel.
    ra = FitRateEquation._fit_and_cv(variant, mech, d; mode=:mode1, n_restarts=1, maxiter=50,
                                     maxtime=5.0, seed=1, anchor_reverse=true)
    @test Set(keys(ra.pins)) == Set([:Km_NADPH_rev])
    @test isapprox(ra.fit.coords[:Km_NADPH_rev], 3.9e-6; rtol=1e-9)
    @test r1.fit.coords isa AbstractDict
    @test isfinite(r1.fit.loss) && isfinite(r1.cv.article.mean_cv) && isfinite(r1.cv.figure.mean_cv)
end

@testset "absolute mode: guards" begin
    # non-G6PD is rejected
    @test_throws ErrorException fit_consensus_equation(:pgd; scale=:absolute, smoke=true,
        nprocs=1, outdir=mktempdir())
    # G6PD absolute on a corpus WITHOUT [G6PD] (nM) errors naming the column
    err = try
        fit_consensus_equation(:g6pd; scale=:absolute, smoke=true, nprocs=1, outdir=mktempdir())
        nothing
    catch e; e end
    @test err isa ErrorException
    @test occursin("[G6PD] (nM)", sprint(showerror, err))
end

@testset "absolute mode: smoke fit on mini forward corpus runs" begin
    out = mktempdir()
    res = fit_consensus_equation(:g6pd; scale=:absolute, smoke=true, nprocs=1, outdir=out,
        data_csv=joinpath(@__DIR__, "fixtures", "g6pd_abs_mini.csv"),
        pins=Dict(:Kd_6PGLn=>log10(2.1e-4), :Km_NADPH_rev=>log10(3.9e-6)))
    @test !isempty(res)
    @test isfile(joinpath(out, "macro_constants.csv"))
end
