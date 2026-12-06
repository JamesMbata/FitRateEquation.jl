#=
Generate test/fixtures/law_fingerprints.toml: one behavioural fingerprint per registered law,
keyed by the law's name AT GENERATION TIME. The committed file was generated from the code
before the rate-law rename (0.11.1 + main), so it is keyed by the OLD names; test_law_names.jl
maps each old name to its canonical name and checks the fingerprint is unchanged.

    julia --project test/fixtures/gen_law_fingerprints.jl test/fixtures/law_fingerprints.toml
=#
include(joinpath(@__DIR__, "law_fingerprint.jl"))
using TOML

out = Dict{String,Any}()
for enz in (:G6PD, :PGD)
    for (i, v) in enumerate(FitRateEquation.consensus_variants(enz))
        out["$(enz).$(v.name)"] = law_fingerprint(enz, Symbol(v.name), i)
    end
end
open(ARGS[1], "w") do io; TOML.print(io, out; sorted = true); end
println("wrote ", ARGS[1], " (", length(out), " laws)")
