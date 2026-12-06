# =========================================================================================
#                    PGA-row filters (drop_pga_rows, drop_atp_and_pga_rows)
# =========================================================================================
# The G6PD corpus carries a `[PGA] (uM)` column (22 rows with PGA > 0, all Beutler 1986 Fig 2a).
# No G6PD law here has a PGA term, so those rows are forced misfits for every variant; the filters
# drop them. `read_corpus` exposes the column as a Molar `PGA` column WITHOUT making PGA a metabolite
# (the Dataset / rate-law coordinates are unchanged).
using FitRateEquation
using FitRateEquation: g6pd_config, pgd_config
using DataFrames
using CSV
using Test

@testset "drop_pga_rows / drop_atp_and_pga_rows" begin
    df = DataFrame(NADP  = [5e-6, 5e-6, 5e-6, 1e-5],
                   G6P   = [4e-5, 4e-5, 4e-5, 8e-5],
                   PGA   = [0.0, 7.88e-5, 0.0, 0.0],
                   ATP   = [0.0, 0.0, 2e-3, 0.0],
                   Rate  = [1.0, 0.8, 0.6, 1.2],
                   source = fill("A|1", 4),
                   Apparent_Keq = fill(13.7, 4))
    d1 = FitRateEquation.drop_pga_rows(df)
    @test d1 isa DataFrame                       # materialized, not a view (row_filter contract)
    @test d1.Rate == [1.0, 0.6, 1.2]             # PGA row gone, ATP row kept
    d2 = FitRateEquation.drop_atp_and_pga_rows(df)
    @test d2 isa DataFrame
    @test d2.Rate == [1.0, 1.2]                  # both gone

    # A corpus with no PGA column (or no ATP column) passes through untouched.
    nopga = select(df, Not(:PGA))
    @test FitRateEquation.drop_pga_rows(nopga) === nopga
    @test FitRateEquation.drop_atp_and_pga_rows(select(nopga, Not(:ATP))) isa DataFrame
    @test FitRateEquation.drop_atp_and_pga_rows(select(df, Not([:ATP, :PGA]))) ==
          select(df, Not([:ATP, :PGA]))
end

@testset "read_corpus exposes PGA for G6PD without making it a metabolite" begin
    cfg = g6pd_config()
    @test :PGA ∉ keys(cfg.metabolites)                       # Dataset coordinates unchanged
    df = read_corpus(cfg)
    @test :PGA in propertynames(df)
    @test nrow(df) == 830                                    # the ATP-free corpus (ccecf7c)
    @test count(>(0.0), df.PGA) == 22                        # Beutler 1986 Fig 2a carryover, in M
    @test maximum(df.PGA) ≈ 78.8e-6
    @test count(>(0.0), df.ATP) == 0                          # the 830-row corpus carries no ATP rows
    @test nrow(FitRateEquation.drop_pga_rows(df)) == 830 - 22
    @test nrow(FitRateEquation.drop_atp_and_pga_rows(df)) == 830 - 0 - 22   # no row has both
    # PGD already has PGA as a metabolite; the optional column must not be added a second time.
    @test count(==(:PGA), propertynames(read_corpus(pgd_config()))) == 1
end

@testset "G6PD :full_re uses the combined filter; the other variants are unchanged" begin
    @test FitRateEquation.variant_profile(:G6PD, :full_re) ==
          (row_filter=FitRateEquation.drop_atp_and_pga_rows, label="fullre")
    @test FitRateEquation.variant_profile(:G6PD, :no_atp).row_filter === FitRateEquation.drop_atp_rows
    @test FitRateEquation.variant_profile(:PGD, :full_re).row_filter === FitRateEquation.drop_atp_rows
    @test FitRateEquation.variant_profile(:G6PD, :no_g6p_both_deadends).row_filter === identity
end

@testset "fit_consensus_equation row_filter keyword overrides the variant filter" begin
    outdir = mktempdir()
    fit_consensus_equation(:g6pd; variants=[:no_g6p_both_deadends], smoke=true, nprocs=1,
                           outdir=outdir, row_filter=FitRateEquation.drop_pga_rows)
    fc = CSV.read(joinpath(outdir, "fit_corpus.csv"), DataFrame)
    @test nrow(fc) == 830 - 22                 # PGA rows dropped (the corpus has no ATP rows to keep)
    @test all(fc.PGA .<= 0.0)
    @test count(>(0.0), fc.ATP) == 0
end
