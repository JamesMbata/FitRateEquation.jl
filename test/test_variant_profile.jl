using Test, FitRateEquation
using FitRateEquation: variant_profile, drop_atp_rows

@testset "variant_profile" begin
    # The ATP-free G6PD law (pre-0.12.0 :no_atp) carries the ATP row filter; the outdir label is
    # the canonical law name for any law but the default.
    p = variant_profile(:G6PD, :ssNADPH_nadphEg6p)
    @test p.row_filter === drop_atp_rows
    @test p.label == "ssNADPH_nadphEg6p"

    # PGD fully-RE (pre-0.12.0 :full_re) fits with effectors off (no ATP coords), so it drops
    # ATP-bearing rows too.
    p = variant_profile(:PGD, :re)
    @test p.row_filter === drop_atp_rows
    @test p.label == "re"

    # PGD ATP-free (pre-0.12.0 :no_atp) is labelled but keeps every row: the ATP-free law is the
    # hypothesis "ATP has no effect", so ATP-bearing rows are the data that test it (unlike the
    # G6PD ATP-free law). The bundled PGD corpus carries ATP only in Cottreau 1975 Fig 15A.
    p = variant_profile(:PGD, :ssRu5P_nadphEpga)
    @test p.row_filter === identity
    @test p.label == "ssRu5P_nadphEpga"

    # The default law has no label (a run naming no variant keeps the plain folder), and the
    # other laws are unfiltered but labelled with their names.
    @test variant_profile(:G6PD, :ssNADPH_atpE_atpEg6p_nadphEg6p) == (row_filter=identity, label="")
    @test variant_profile(:PGD, :ssRu5P_atpE_atpEnadp_nadphEpga) == (row_filter=identity, label="")
    @test variant_profile(:G6PD, :default) == (row_filter=identity, label="")
    @test variant_profile(:G6PD, :ssNADPH_atpE_nadphEg6p) ==
          (row_filter=identity, label="ssNADPH_atpE_nadphEg6p")
end
