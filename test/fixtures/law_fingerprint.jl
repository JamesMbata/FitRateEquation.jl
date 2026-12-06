# Behavioural fingerprint of one registered rate law, used to prove the law-name rename changed
# no mechanism, coordinate set, row filter or mode set. Included by gen_law_fingerprints.jl
# (which writes test/fixtures/law_fingerprints.toml from the PRE-rename code, keyed by the OLD
# names) and by test_law_names.jl (which recomputes it under the NEW names and compares).
#
# The fingerprint deliberately excludes the outdir label: folder naming changes by design.
using FitRateEquation, EnzymeRates, Random

const FP_KEQ = Dict(:G6PD => 13.7, :PGD => 0.079)

# `idx` is the law's position in the enzyme's registration order, which the rename does not
# change, so the seeded points are the same before and after.
function law_fingerprint(enz::Symbol, name::Symbol, idx::Int)
    FRE = FitRateEquation
    v = only(filter(x -> Symbol(x.name) === name, FRE.consensus_variants(enz)))
    m = v.mech
    fp = collect(FRE.er_fitted_params(m))
    mets = collect(EnzymeRates.metabolites(m))
    rng = Xoshiro(20261206 + idx)
    rates = Float64[]
    for _ in 1:3
        θ = [10.0^(-6 + 3rand(rng)) for _ in fp]
        p = NamedTuple{(fp..., :Keq, :E_total)}((θ..., FP_KEQ[enz], 1.0))
        for _ in 1:4
            c = [10.0^(-7 + 4rand(rng)) for _ in mets]
            concs = NamedTuple{Tuple(mets)}(Tuple(c))
            push!(rates, FRE.er_rate_equation(m, concs, p))
        end
    end
    guard(f) = try f() catch e; "error: " * string(typeof(e)) end
    Dict{String,Any}(
        "fitted_params" => string.(fp),
        "metabolites"   => string.(mets),
        "rates"         => rates,
        "coords"        => guard(() -> string.(FRE.ChaFit.cha_coords(enz, name))),
        "filter"        => string(nameof(FRE.variant_profile(enz, name).row_filter)),
        "modes"         => guard(() -> collect(string.(FRE.modes_for(enz, name)))),
    )
end
