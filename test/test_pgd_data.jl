using FitRateEquation
using FitRateEquation: pgd_config
using Test

@testset "PGD data" begin
    d = load_dataset(pgd_config())
    @test nrows(d) > 100
    @test all(occursin("|", g) for g in d.group)
    # ATP is nonzero only in Cottreau 1975 Fig 15A (ATP-inhibition figure, synced 2026-11-30);
    # every other row is ATP-free.
    atp = [getfield(c, :ATP) for c in d.concs]
    @test any(>(0.0), atp)
    @test all(d.group[i] == "Cottreau1975|15A" for i in eachindex(atp) if atp[i] > 0.0)
end
