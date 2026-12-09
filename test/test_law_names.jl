# Rate-law naming: grammar, uniqueness, alias resolution, and proof that the rename changed
# names only (behavioural fingerprints frozen from the pre-rename code).
using Test, FitRateEquation, TOML, DataFrames
include(joinpath(@__DIR__, "fixtures", "law_fingerprint.jl"))
const FRE = FitRateEquation

const LAW_GRAMMAR = r"^(re|ss[A-Za-z0-9]+(_ss[A-Za-z0-9]+)*)(_[a-z0-9]+E[a-z0-9]*)*$"

@testset "law names" begin
    @testset "grammar and uniqueness" begin
        for enz in (:G6PD, :PGD)
            vs = FRE.consensus_variants(enz)
            names = [Symbol(v.name) for v in vs]
            @test allunique(names)
            for v in vs
                @test occursin(LAW_GRAMMAR, String(v.name))
                @test v.name === FRE.law_name(v.spec)        # the name IS the generated name
            end
        end
    end

    @testset "expected canonical names" begin
        g = Set(Symbol(v.name) for v in FRE.consensus_variants(:G6PD))
        p = Set(Symbol(v.name) for v in FRE.consensus_variants(:PGD))
        @test g == Set([:ssNADPH_atpE_atpEg6p_nadphEg6p, :re_atpE_atpEg6p_nadphEg6p,
                        :ssNADPH_nadphEg6p, :ssNADPH_atpE_atpEg6p, :ssNADPH_atpE_nadphEg6p,
                        :ssNADPH_atpE, :re])
        @test p == Set([:ssRu5P_atpE_atpEnadp_nadphEpga, :ssRu5P_nadphEpga, :re,
                        :re_atpE_atpEnadp, :ssRu5P_ssNADPH_atpE_atpEnadp,
                        :re_atpE_atpEnadp_nadphEpga, :ssRu5P_atpE_atpEpga_nadphEpga])
    end

    @testset "law_name edge cases" begin
        forms = Dict(:E => Symbol[], :E_G => [:G6P, :NADP])
        # bound ligands inside a token are sorted
        @test FRE.law_name(FRE.LawSpec([:NADPH], [([:E_G], :ATP)], forms)) === :ssNADPH_atpEg6pnadp
        # two forms spelling the same token is an error
        @test_throws ErrorException FRE.law_name(
            FRE.LawSpec(Symbol[], [([:E, :E], :ATP)], forms))
    end

    @testset "aliases" begin
        for enz in (:G6PD, :PGD)
            names = sort([Symbol(v.name) for v in FRE.consensus_variants(enz)])
            al = FRE._wiring(enz).aliases
            # One old name per law that existed before 0.12.0; laws added later have none.
            since_0120 = enz === :PGD ? [:ssRu5P_atpE_atpEpga_nadphEpga] : Symbol[]
            @test sort(collect(values(al))) == setdiff(names, since_0120)
            @test isempty(intersect(keys(al), names))         # an old name never shadows a new one
        end
        FRE._reset_alias_warnings!()
        @test_logs (:warn, r"deprecated.*ssNADPH_atpE`") FRE.canonical_variant(:G6PD, :no_g6p_both_deadends) === :ssNADPH_atpE
        @test_logs FRE.canonical_variant(:G6PD, :no_g6p_both_deadends)      # silent the second time
        @test FRE.canonical_variant(:G6PD, :ssNADPH_atpE) === :ssNADPH_atpE
        @test FRE.canonical_variant(:G6PD, :_deploy) === :_deploy
        for enz in (:G6PD, :PGD)
            @test FRE.canonical_variant(enz, :default) === FRE.deploy_variant(enz)
        end
        @test FRE.canonical_variant(:PGD, Symbol("+NADPH_deadend_rate_eq")) === :re_atpE_atpEnadp_nadphEpga
        @test_throws ErrorException FRE.canonical_variant(:G6PD, :not_a_law)
        # the same old name means different laws for different enzymes
        @test FRE.canonical_variant(:G6PD, :full_re) === :re === FRE.canonical_variant(:PGD, :full_re)
        @test FRE.canonical_variant(:G6PD, :no_atp) !== FRE.canonical_variant(:PGD, :no_atp)
        # an old name still resolves through the public entry points
        @test FRE.variant_profile(:G6PD, :no_atp).row_filter === FRE.drop_atp_rows
        @test FRE.describe_law(:PGD, :cha_base).old_names == [:cha_base]
        @test FRE.law_spellings(:G6PD, :ssNADPH_atpE) == [:ssNADPH_atpE, :no_g6p_both_deadends]
    end

    @testset "a results file written before 0.12.0 still reads (old name in the variant column)" begin
        coords = FRE.ChaFit.cha_coords(:G6PD, :ssNADPH_atpE)
        old = DataFrame(variant = fill("no_g6p_both_deadends", length(coords)),
                        mode = fill("mode1", length(coords)), name = String.(coords),
                        value = collect(1.0:length(coords)))
        got = FRE.read_coords(old, :G6PD, :ssNADPH_atpE, :mode1)
        @test collect(keys(got)) |> sort == sort(coords)
        # and by the old name itself
        @test FRE.read_coords(old, :G6PD, :no_g6p_both_deadends, :mode1) == got
        # a canonical-name file reads the same way
        new = transform(old, :variant => ByRow(_ -> "ssNADPH_atpE") => :variant)
        @test FRE.read_coords(new, :G6PD, :ssNADPH_atpE, :mode1) == got
    end

    @testset "README and AGENTS document every canonical law name and its old name" begin
        root = dirname(@__DIR__)
        readme = read(joinpath(root, "README.md"), String)
        agents = read(joinpath(root, "AGENTS.md"), String)
        for enz in (:G6PD, :PGD), v in FRE.consensus_variants(enz)
            @test occursin("`$(v.name)`", readme)
            @test occursin("`$(v.name)`", agents)
            for old in FRE.law_spellings(enz, Symbol(v.name))[2:end]
                @test occursin("`$old`", readme)
            end
        end
    end

    @testset "every registered law has an explicit row-filter entry" begin
        for enz in (:G6PD, :PGD), v in FRE.consensus_variants(enz)
            @test haskey(FRE._VARIANT_ROW_FILTERS, (enz, Symbol(v.name)))
        end
        @test length(FRE._VARIANT_ROW_FILTERS) ==
              sum(length(FRE.consensus_variants(e)) for e in (:G6PD, :PGD))
    end

    # 0.13.0 changed what four laws FIT, on purpose (test_cha_forms.jl): before it they silently
    # fit the default law, so their frozen coords/modes record that bug. Their mechanisms, rates
    # and row filters are unchanged. Expected coords/modes now:
    changed_0130 = Dict(
        "PGD.RE_rate_eq" => (
            coords = ["Kd_NADP", "Kd_PGA", "alpha", "Kd_NADPH", "Kd_Ru5P", "Kd_CO2", "Ki_ATP",
                      "Ki_ATP_EN"],
            modes = ["mode1"]),
        "PGD.+NADPH_deadend_rate_eq" => (
            coords = ["Kd_NADP", "Kd_PGA", "alpha", "Kd_NADPH", "Kd_Ru5P", "Kd_CO2", "Ki_ATP",
                      "Ki_ATP_EN", "Ki_NADPH"],
            modes = ["mode1", "mode2"]),
        "PGD.SS_NADPH_release_rate_eq" => (coords = "error: ErrorException",
                                           modes = "error: ErrorException"),
        "G6PD.RE_rate_eq" => (coords = "error: ErrorException", modes = "error: ErrorException"),
    )
    @testset "rename changed names only (fingerprints frozen before the rename)" begin
        fps = TOML.parsefile(joinpath(@__DIR__, "fixtures", "law_fingerprints.toml"))
        @test length(fps) == 13
        for (key, old) in fps
            enz_s, oldname_s = split(key, "."; limit = 2)
            enz = Symbol(enz_s)
            new = FRE._wiring(enz).aliases[Symbol(oldname_s)]
            idx = findfirst(v -> Symbol(v.name) === new, FRE.consensus_variants(enz))
            now = law_fingerprint(enz, new, idx)
            @testset "$key -> $new" begin
                @test now["fitted_params"] == old["fitted_params"]
                @test now["metabolites"]   == old["metabolites"]
                @test now["rates"]         ≈ old["rates"]  rtol = 1e-12
                exp = get(changed_0130, key, (coords = old["coords"], modes = old["modes"]))
                @test now["coords"]        == exp.coords
                @test now["filter"]        == old["filter"]
                @test now["modes"]         == exp.modes
            end
        end
    end
end
