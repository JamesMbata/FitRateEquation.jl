#=
Generate test/fixtures/er091_denominator_oracle.toml: what FRE's macro-collection layer
produced on EnzymeRates 0.9.1 for every registered mechanism, at fixed random points --
the fitted and dependent constant NAMES (which constants are independent), the gauged
denominator coefficients (`gauged_denominator_coeffs`, keyed by the concentration monomial) and
the full micro rate-constant map (`_micro_values`, fitted AND dependent constants, in FRE's
0.5.0 vocabulary).

test_er_derivation_oracle.jl replays it on the installed EnzymeRates, so the port off the
0.9.1-only `_raw_symbolic_rate_polys` / `_dependent_param_exprs` internals must reproduce
both to floating-point precision.

Must run under an env that resolves EnzymeRates 0.9.1 (FRE main before the 0.11/0.12 port):

    julia --project=<FRE@main-before-port> test/fixtures/gen_er091_denominator_oracle.jl <out.toml>
=#
using FitRateEquation, EnzymeRates, Random, TOML

pkgversion(EnzymeRates) == v"0.9.1" || error("oracle must be generated on EnzymeRates 0.9.1")
const KEQ = Dict(:G6PD => 13.7, :PGD => 0.079)
out = Dict{String,Any}("enzymerates_version" => "0.9.1", "mechanisms" => Any[])

for enz in (:G6PD, :PGD), v in FitRateEquation.consensus_variants(enz)
    m = v.mech
    nfree = length(FitRateEquation.free_params(m))
    dep, _ = FitRateEquation.er_dependent_param_exprs(m)
    rng = Xoshiro(hash((enz, v.name)) % UInt32)
    points = Any[]
    for _ in 1:3
        logθ = [-6 + 3rand(rng) for _ in 1:nfree]
        g = FitRateEquation.gauged_denominator_coeffs(m, logθ; keq = KEQ[enz])
        vals = FitRateEquation._micro_values(m, logθ; keq = KEQ[enz])
        push!(points, Dict(
            "logtheta" => logθ,
            "keq" => KEQ[enz],
            "gauged" => Dict((isempty(k) ? "1" : FitRateEquation._monolabel(k)) => x
                             for (k, x) in g),
            "micro" => Dict(string(s) => x for (s, x) in vals)))
    end
    push!(out["mechanisms"], Dict("enzyme" => string(enz), "variant" => string(v.name),
                                  "fitted_params" => string.(collect(FitRateEquation.er_fitted_params(m))),
                                  "dependent_params" => sort(string.(collect(keys(dep)))),
                                  "points" => points))
end

open(ARGS[1], "w") do io; TOML.print(io, out; sorted = true); end
println("wrote ", ARGS[1], " (", length(out["mechanisms"]), " mechanisms)")
