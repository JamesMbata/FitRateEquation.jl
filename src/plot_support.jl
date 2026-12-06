# ##########################################################################################
#      Non-Makie helpers for the consensus-macro Cha fit-vs-data plotter (Task 8 split)      #
# ##########################################################################################
#
# Ported from PPP_Experiments/fitting/consensus_macro/plot_consensus_fit.jl. These helpers
# are pure string/DataFrames/CSV/EnzymeRates logic -- none touch CairoMakie -- so they live
# in the main module and are reachable (as FitRateEquation.detect_enzyme, etc.) without
# loading the CairoMakie extension. The rendering loop itself (the only CairoMakie-dependent
# code, `plot_fit_on_data` + `FitRateEquation.plot_consensus_fit`) lives in
# ext/FitRateEquationMakieExt.jl and calls these helpers by qualified name.
# ##########################################################################################

# ------------------------------------------------------------------------------------------
#                                  ENZYME / CONFIG LOOKUP
# ------------------------------------------------------------------------------------------

function config_for(enzyme::Symbol)
    enzyme === :G6PD ? g6pd_config() :
    enzyme === :PGD  ? pgd_config()  :
    error("config_for: unknown enzyme $enzyme (expected :G6PD or :PGD)")
end

# Substrate dissociation constant → enzyme. Every fitted variant of an enzyme carries its
# substrate Kd as a cha_coord, while variant NAMES are not enzyme-unique (:no_atp exists for both).
const _SUBSTRATE_KD_TO_ENZYME = Dict("Kd_G6P" => :G6PD, "Kd_PGA" => :PGD)

"Detect the enzyme of a run dir from the substrate Kd in its macro_constants.csv; fall back to
the legacy `fitting/<ENZYME>/` path layout."
function detect_enzyme(results_dir::AbstractString)
    mc = joinpath(results_dir, "macro_constants.csv")
    if isfile(mc)
        for row in Iterators.drop(readlines(mc), 1)   # skip header; columns variant,mode,name,...
            f = split(row, ',')
            length(f) >= 3 && haskey(_SUBSTRATE_KD_TO_ENZYME, f[3]) &&
                return _SUBSTRATE_KD_TO_ENZYME[f[3]]
        end
    end
    # Fallback: legacy PPP_Experiments `fitting/<ENZYME>/` path layout.
    m = match(r"(?:^|/)fitting/([^/]+)/", normpath(abspath(results_dir)) * "/")
    m === nothing && error("detect_enzyme: cannot determine enzyme for $results_dir " *
        "(no Kd_G6P/Kd_PGA row in macro_constants.csv and no `fitting/<ENZYME>/` path segment)")
    enz = Symbol(m.captures[1])
    enz in (:G6PD, :PGD) ||
        error("detect_enzyme: unrecognized enzyme `$enz` under fitting/ in $results_dir")
    return enz
end

# ------------------------------------------------------------------------------------------
#                          READ FITTED cha_coords FROM macro_constants
# ------------------------------------------------------------------------------------------
# macro_constants.csv holds one row per (variant, mode, name): the classed cha_coords PLUS
# derived readoffs (Km_G6P / Km_PGA / kcatKm_*). Keep only the actual cha_coords for this
# (enzyme, variant); the derived readoffs are NOT law inputs.

function read_coords(mc::DataFrame, enzyme::Symbol, variant::Symbol, mode::Symbol)
    variant = canonical_variant(enzyme, variant)
    want = ChaFit.cha_coords(enzyme, variant)
    # A run directory written before 0.12.0 carries the law's old name in its `variant` column.
    spellings = String.(law_spellings(enzyme, variant))
    sub  = mc[(mc.variant .∈ Ref(spellings)) .& (mc.mode .== String(mode)), :]
    coords = Dict{Symbol,Float64}()
    for s in want
        rows = sub[sub.name .== String(s), :]
        nrow(rows) == 1 ||
            error("read_coords: expected exactly 1 row for coord $s in $variant/$mode, got $(nrow(rows))")
        coords[s] = Float64(rows.value[1])
    end
    return coords
end

# ------------------------------------------------------------------------------------------
#                        CHA ADAPTER OVER THE RENDERER'S 2-CALL INTERFACE
# ------------------------------------------------------------------------------------------
# plot_fit_on_data(mech, ...) touches the mechanism only through metabolites(mech) and
# rate_equation(mech, concs, params). ChaAdapter satisfies both from the fitted Cha law
# (ChaFit's default release rate, the one the law is fit and deployed at). It honors the
# renderer's PER-FIGURE keq: the renderer is
# called with Keq = :Apparent_Keq, so it passes each figure's apparent keq as params.Keq;
# rate_equation rebuilds the macro tuple's Haldane kr for that keq. The Cha FORWARD rate is
# keq-independent (kr enters only when products are present), so forward panels are
# unaffected; reverse panels use the figure's own apparent keq. `default_keq` is a fallback
# only for callers that pass no Keq (the renderer always does via the :Apparent_Keq path).

struct ChaAdapter
    enzyme::Symbol
    coords::Dict{Symbol,Float64}
    variant::Symbol
    metab_syms::Vector{Symbol}
    default_keq::Float64
end

EnzymeRates.metabolites(a::ChaAdapter) = Tuple(a.metab_syms)

# The fitted macro tuple for one figure's apparent keq.
_cha_adapter_tuple(a::ChaAdapter, keq::Real) =
    ChaFit.cha_macro_tuple(a.enzyme, a.coords; keq = keq, variant = a.variant)

function EnzymeRates.rate_equation(a::ChaAdapter, concs, params)
    ratefn = a.enzyme === :G6PD ? (a.variant === G6PD_LAWS.full_re ? ChaLaws.cha_rate_G6PD_fullRE :
                                                                      ChaLaws.cha_rate_G6PD) :
             a.enzyme === :PGD  ? (a.variant === PGD_LAWS.full_re ? ChaLaws.cha_rate_PGD_fullRE :
                                                                    ChaLaws.cha_rate_PGD) :
             error("ChaAdapter rate_equation: unknown enzyme $(a.enzyme)")
    keq = hasproperty(params, :Keq) ? Float64(params.Keq) : a.default_keq
    m   = _cha_adapter_tuple(a, keq)
    return ratefn(m; ChaFit._cha_row_kwargs(a.enzyme, concs)...)
end

# The adapter evaluates the Cha closed form (no upstream parameter names to translate).
er_rate_equation(a::ChaAdapter, concs, params::NamedTuple) = EnzymeRates.rate_equation(a, concs, params)

"Build a ChaAdapter for one (variant, mode). Curves are drawn at the fit-and-deploy release rate;
keq is supplied per figure by the renderer (:Apparent_Keq path). `default_keq` is only a
fallback for a caller that passes no Keq."
function build_cha_adapter(enzyme::Symbol, coords::AbstractDict, variant::Symbol,
                           default_keq::Real)
    metab_syms = metabolite_syms(config_for(enzyme))
    return ChaAdapter(enzyme, Dict{Symbol,Float64}(coords), canonical_variant(enzyme, variant), metab_syms,
                      Float64(default_keq))
end

# ------------------------------------------------------------------------------------------
#                       READ THE FITTED-CORPUS SNAPSHOT FROM THE RUN DIR
# ------------------------------------------------------------------------------------------
# The plotter reads the rows the run ACTUALLY fit, from <run_dir>/fit_corpus.csv, rather
# than re-deriving them from a config. It cannot re-derive them: a custom `data_csv` or a
# `row_filter` passed to `fit_consensus_equation` is invisible from outside the run, so reconstructing the
# config from the enzyme alone silently loaded the bundled default corpus instead (fixed in
# 0.2.0). The snapshot is already in Molar with the renderer's columns, so nothing is
# recomputed here.

function read_fit_corpus(run_dir::AbstractString)
    f = joinpath(run_dir, "fit_corpus.csv")
    isfile(f) || error("""
        Missing fit_corpus.csv in $run_dir — this run dir was written before v0.2.0, which
        did not record the corpus it fit. A custom `data_csv` or `row_filter` is not
        recoverable from outside the run, so plotting this dir would silently overlay the
        fitted law on the wrong data. Re-run the fit to produce a plottable run dir.""")
    df = CSV.read(f, DataFrame)
    # Validated HERE, not in the renderer: the render loop wraps each cell in try/catch and
    # downgrades a failure to @warn, so a snapshot missing Rate or Apparent_Keq yields an
    # empty plots/ dir with no stated cause. `source` is read before that loop, so it already
    # failed loudly — but with a raw DataFrames error, not one that names the fix.
    for c in (:Rate, :source, :Apparent_Keq)
        hasproperty(df, c) || error(
            "read_fit_corpus: $f has no `$c` column. A fit_corpus.csv snapshot must carry " *
            "Rate, source and Apparent_Keq for the renderer to draw a panel.")
    end
    hasproperty(df, :X_axis_label) || error(
        "read_fit_corpus: $f has no `X_axis_label` column, which the per-figure panel " *
        "renderer requires (it picks each panel's swept metabolite from it).")
    return df
end
