# =========================================================================================
#         Pipeline: fit the MACRO constants DIRECTLY via the Cha path (Phase B)
# =========================================================================================
#
# The Cha law is the PROMOTED law; the pure-RE variant is just its koffQ->infinity limit, so
# the pipeline runs ONLY the deploy variant per enzyme. Each cell is a (deploy_variant, mech,
# mode); fitting optimizes the NAMED forward shape constants (cha_coords) directly through
# `cha_rate_*` (ChaFit), classifies them in macro-coordinate space (ChaClassify), and deploys a
# closed-form micro representative (ChaDeploy). Mode 2 anchors the product side to literature
# via hard coord-pins (resolve_cha_pins). The pmap/CachingPool/per-cell-seed determinism
# scaffolding (`seed+ci`, order-preserving reduce) is preserved byte-identical in STRUCTURE;
# only the fit/loss/classify/deploy CALLS changed (coeff_* retired on this path; Task 16 deletes).

# The deploy variant per enzyme — the single PROMOTED Cha law the pipeline fits. The pure-RE
# variant is its release_rate->infinity limit, so it is NOT run separately.
deploy_variant(enzyme::Symbol) =
    enzyme === :G6PD ? G6PD_LAWS.SS_NADPH_release_rate_eq :
    enzyme === :PGD  ? PGD_LAWS.cha_base :
    error("deploy_variant: unknown enzyme $enzyme (expected :G6PD or :PGD)")

# The deploy mechanism: select it from consensus_variants(enzyme) by the deploy-variant name.
function _deploy_mech(enzyme::Symbol)
    v = deploy_variant(enzyme)
    for x in consensus_variants(enzyme)
        Symbol(x.name) === v && return x.mech
    end
    error("_deploy_mech: deploy variant $v not found in consensus_variants($enzyme)")
end

# Variants the run sweeps. G6PD/PGD each run only their single deploy variant.
run_variants(enzyme::Symbol) = [deploy_variant(enzyme)]

# G6PD reverse-channel anchor (`anchor_reverse`, Km_NADPH_rev -> 3.9 µM): OFF by default since
# 0.9.0 (2026-11-03) for every variant. Without it, the forward NADPH product inhibition must be
# identified by the data, which needs NADPH series at >= 2 G6P levels: at a single G6P the
# E·G6P·NADPH dead-end (Ki_NADPH) and the bare-[NADPH] release term (Km_NADPH_rev) collapse into
# one apparent Ki. So the NOT DEPLOYABLE banner is DATA-DRIVEN: it fires for an anchor-off G6PD
# fit whose forward-NADPH coord classified :unconstrained. That coord is Ki_NADPH where the
# variant has the dead-end, else Km_NADPH_rev (the dead-end-dropped ablations, where the release
# term carries all forward NADPH inhibition). In Mode 2 Ki_NADPH is literature-pinned, so the
# check passes there by construction.
_forward_nadph_coord(classed) =
    any(c -> c.name === :Ki_NADPH, classed) ? :Ki_NADPH : :Km_NADPH_rev

function _nadph_unidentified(enzyme::Symbol, anchor_reverse::Bool, classed)
    (enzyme === :G6PD && !anchor_reverse) || return false
    name = _forward_nadph_coord(classed)
    i = findfirst(c -> c.name === name, classed)
    i !== nothing && classed[i].class === :unconstrained
end

function _mech_for(enzyme::Symbol, variant::Symbol)
    variant = canonical_variant(enzyme, variant)
    for x in consensus_variants(enzyme)
        Symbol(x.name) === variant && return x.mech
    end
    error("_mech_for: variant $variant not found in consensus_variants($enzyme)")
end

# One (variant, mode) cell fit + CV under both CV_SCHEMES (article, figure), via the Cha path.
# Mode 2 hard-pins the literature coords (resolve_cha_pins); Mode 1 fits free over the
# always-anchored reverse coords only. Fit the macro coords, then CV with the same pins. (Used by tests; the pmap path
# threads the same pins per cell.)
function _fit_and_cv(variant::Symbol, mech, d::Dataset;
                     mode::Symbol=:mode2, n_restarts::Int=8, maxiter::Int=1_000_000,
                     maxtime::Real=20.0, seed::Int=1, enzyme::Symbol=_enzyme_of(mech),
                     anchor_reverse::Bool=false, scale::Symbol=:relative,
                     extra_pins::Dict{Symbol,Float64}=Dict{Symbol,Float64}())
    keq     = nothing
    pins    = ChaFit.resolve_cha_pins(enzyme, variant, mode; anchor_reverse=anchor_reverse,
                                      extra=extra_pins, scale=scale)
    fit = ChaFit.cha_fit_candidate(enzyme, mech, d; n_restarts=n_restarts, maxiter=maxiter,
                                   maxtime=maxtime, seed=seed, keq=keq, pins=pins,
                                   variant=variant, scale=scale)
    cv  = _cha_loocv(enzyme, mech, d; n_restarts=n_restarts, maxiter=maxiter, maxtime=maxtime,
                     seed=seed, keq=keq, pins=pins, variant=variant, scale=scale)
    (variant=variant, mode=mode, mech=mech, pins=pins, fit=fit, cv=cv)
end

# Cross-validation in Cha macro-coordinate space, under every scheme in CV_SCHEMES (cv.jl):
# each fold refits the cha_coords on the train rows (same pins, same seed), then scores the
# held-out rows with `cha_score_loss` at the train-fit coords. Returns a NamedTuple keyed by
# scheme (`cv.article`, `cv.figure`), each a `_cv_summary` (per_fold, mean_cv, se, n_folds).
# This serial driver is the reference the pmap path (`_build_tasks`/`_reduce_cells`) must
# reproduce bit-for-bit (test_parallel_equivalence.jl).
function _cha_loocv(enzyme::Symbol, mech, d::Dataset; n_restarts::Int,
                    maxiter::Int, maxtime::Real, seed::Int, keq::Union{Nothing,Real},
                    pins::Dict{Symbol,Float64}, variant::Symbol=:_deploy,
                    scale::Symbol=:relative)
    summaries = map(CV_SCHEMES) do scheme
        per = NamedTuple[]
        for fold in _cv_folds(d, scheme)
            dtr = _subset(d, fold.train); dte = _subset(d, fold.test)
            fit = ChaFit.cha_fit_candidate(enzyme, mech, dtr; n_restarts=n_restarts,
                                           maxiter=maxiter, maxtime=maxtime, seed=seed, keq=keq,
                                           pins=pins, variant=variant, scale=scale)
            push!(per, (held_out=fold.held_out, n_test=length(fold.test),
                        loss=ChaFit.cha_score_loss(enzyme, mech, dte, fit.coords; keq=keq,
                                                   variant=variant, scale=scale)))
        end
        _cv_summary(per)
    end
    NamedTuple{CV_SCHEMES}(summaries)
end

"Compare the macro constants that are `data_identified` in BOTH modes; flag any whose
 Mode-1 and Mode-2 point estimates differ by more than `tol_dex` decades (log10). A
 disagreement means a Mode-2 'pinned' constant was not actually flat (it coupled into the
 forward fit) — surfaced in report.md, never hidden."
function mode_agreement(classed_mode1, classed_mode2; tol_dex::Real=0.5)
    by1 = Dict(c.name => c for c in classed_mode1)
    out = NamedTuple[]
    for c2 in classed_mode2
        # The agreement check validates the FORWARD shape constants (named Michaelis/
        # inhibition constants). Anonymous denominator-monomial lumps are higher-order
        # products, not pinnable, and carry no information about whether a pin was flat —
        # exclude them so noisy lumps cannot fire a spurious distortion WARNING.
        startswith(String(c2.name), "lump_") && continue
        c1 = get(by1, c2.name, nothing)
        c1 === nothing && continue
        (c1.class === :data_identified && c2.class === :data_identified) || continue
        ddex = abs(log10(c2.value) - log10(c1.value))
        push!(out, (name=c2.name, mode1=c1.value, mode2=c2.value,
                    delta_dex=ddex, agree=(ddex <= tol_dex)))
    end
    out
end

# The (deploy_variant × per-enzyme-modes) cell list. The Cha law is the PROMOTED law, so the
# pipeline runs ONLY the deploy variant per enzyme (the pure-RE variant is its release-rate->inf
# limit). G6PD and PGD = 1 variant × 2 modes = 2 cells (`modes_for` drops Mode 2 for a variant
# where it adds no pin beyond Mode 1, e.g. PGD :full_re = 1 cell). Order is the canonical
# reduction order, so any code that groups task results by `ci` reproduces the serial cell
# sequence.
_cells(enzyme::Symbol=:G6PD; variants::Vector{Symbol}=run_variants(enzyme)) =
    [(v, _mech_for(enzyme, v), mode)
     for v in variants for mode in modes_for(enzyme, v)]

# ---------------------------------------------------------------------------------------
#   (Law names: since 0.12.0 laws are named for their mechanism; the G6PD "no_atp" law is
#   `ssNADPH_nadphEg6p`, PGD "no_atp" is `ssRu5P_nadphEpga`, and "full_re" is `re` for both. The
#   old names below are kept in these comments as the shorthand the history used.)
#   Row filter for the ATP-free fit: drop any row carrying ATP (ATP > 0). The :no_atp law
#   is ATP-blind, so ATP-inhibited rows would become forced-misfit residuals biasing the
#   core constants. Wired via `variant_profile` as the `row_filter` of the G6PD :no_atp variant
#   and of PGD :full_re (effectors off: no ATP coords; its question is the RE binding topology,
#   not ATP, so ATP rows would be forced misfits there; since 2026-11-30).
#   (PGD :no_atp deliberately keeps ATP rows: there the ATP-free law IS the hypothesis under test,
#   "ATP does not inhibit PGD", so ATP-bearing rows are the evidence for or against it. The
#   bundled PGD corpus carries ATP only in Cottreau 1975 Fig 15A (10 rows, since 2026-11-30).)
#
#   Row filters operate on the canonical corpus DataFrame (read_corpus's output), NOT on
#   the Dataset, so the rows that survive are exactly the rows snapshotted to
#   fit_corpus.csv. A corpus with no ATP column passes through unchanged.
# ---------------------------------------------------------------------------------------
function drop_atp_rows(df::DataFrame)
    hasproperty(df, :ATP) || return df
    filter(r -> r.ATP <= 0.0, df)
end

# ---------------------------------------------------------------------------------------
#   Row filter dropping every row with PGA > 0 (6-phosphogluconate present in the assay).
#   The G6PD corpus carries a `[PGA] (uM)` column (22 rows, all Beutler 1986 Fig 2a, a 78.8 uM
#   carryover as of 2026-11-30); no G6PD law here has a PGA term, and any PGA inhibition of
#   G6PD is unconfirmed, so those rows would be forced misfits. `read_corpus` exposes the
#   column as a Molar `PGA` column for G6PD without making PGA a metabolite (the Dataset and
#   rate-law coordinates are unchanged). A corpus with no PGA column passes through unchanged.
#   Not for PGD, where PGA is the substrate (and a metabolite column): it would drop every row.
#   Like `drop_atp_rows` this is not exported; use it as `FitRateEquation.drop_pga_rows`, e.g.
#   `fit_consensus_equation(:g6pd; variants=[:ssNADPH_atpE], row_filter=FitRateEquation.drop_pga_rows)`
#   for a fit that keeps the ATP rows (the law has an ATP term) but drops the PGA rows.
# ---------------------------------------------------------------------------------------
function drop_pga_rows(df::DataFrame)
    hasproperty(df, :PGA) || return df
    filter(r -> r.PGA <= 0.0, df)
end

# Both: ATP-bearing and PGA-bearing rows dropped, for a law with neither an ATP nor a PGA term
# (G6PD :full_re). A named function (not a closure) so `_combined_row_filter_check`'s identity
# comparison treats it as one filter.
drop_atp_and_pga_rows(df::DataFrame) = drop_pga_rows(drop_atp_rows(df))

# Per-(enzyme, variant) run profile: the row filter to apply to the corpus and the outdir
# label suffix. Centralizes what the ATP-free / full-RE variant runs used to hardcode. Selecting a
# variant now ALWAYS pulls its filter, closing the footgun where a bare variants=[:ssNADPH_nadphEg6p]
# call fit an ATP-blind law to ATP-bearing rows. Default: no filtering.
function variant_profile(enzyme::Symbol, variant::Symbol)
    variant = canonical_variant(enzyme, variant)
    # The outdir label is the canonical law name, except for the default law (a run that names no
    # variant, or names the default one, keeps the plain `<NAME>_<date>` folder).
    label = variant === deploy_variant(enzyme) ? "" : String(variant)
    (row_filter=get(_VARIANT_ROW_FILTERS, (enzyme, variant), identity), label=label)
end

# The row filter each registered law pulls, one explicit entry per law (a test fails if a
# registered law has none, so a new law cannot silently default to `identity`). G6PD :no_atp and
# PGD :full_re drop ATP rows (their law has no ATP term); G6PD :full_re has neither an ATP nor a PGA
# term, so it drops both (Beutler 1986 Fig 2a's PGA carryover, since 0.11.1); PGD :no_atp
# deliberately keeps ATP rows (there the ATP-free law IS the hypothesis under test).
const _VARIANT_ROW_FILTERS = Dict{Tuple{Symbol,Symbol},Function}(
    (:G6PD, G6PD_LAWS.RE_rate_eq)               => identity,
    (:G6PD, G6PD_LAWS.SS_NADPH_release_rate_eq) => identity,
    (:G6PD, G6PD_LAWS.no_atp)                   => drop_atp_rows,
    (:G6PD, G6PD_LAWS.no_g6p_nadph_deadend)     => identity,
    (:G6PD, G6PD_LAWS.no_g6p_atp_deadend)       => identity,
    (:G6PD, G6PD_LAWS.no_g6p_both_deadends)     => identity,
    (:G6PD, G6PD_LAWS.full_re)                  => drop_atp_and_pga_rows,
    (:PGD,  PGD_LAWS.RE_rate_eq)                => identity,
    (:PGD,  PGD_LAWS.SS_NADPH_release_rate_eq)  => identity,
    (:PGD,  PGD_LAWS.v3_nadph_deadend)          => identity,
    (:PGD,  PGD_LAWS.cha_base)                  => identity,
    (:PGD,  PGD_LAWS.full_re)                   => drop_atp_rows,
    (:PGD,  PGD_LAWS.no_atp)                    => identity,
    (:PGD,  PGD_LAWS.atp_nadp_pocket)           => identity,
)

# Flat list of independent fit-tasks across all cells: one `:main` per cell, then one
# `:fold` per CV fold of that cell — every scheme in CV_SCHEMES order, each in `_cv_folds`
# order (the order `_cha_loocv` walks). Each task is a small descriptor carrying only
# identity + row-index subsets + the resolved pins; the Dataset and mechanisms travel once via
# the CachingPool, not per task. Seed is a pure function of cell identity (`seed + ci`) —
# exactly the `_fit_and_cv` scheme, where the main fit and every fold of a cell share that one
# seed — so it is independent of worker count and dispatch order. `_cv_folds` drops degenerate
# folds (empty train/test), so no fit runs on empty data.
function _build_tasks(cells, d::Dataset; seed::Int=1, enzyme::Symbol=:G6PD, anchor_reverse::Bool=false,
                      scale::Symbol=:relative, extra_pins::Dict{Symbol,Float64}=Dict{Symbol,Float64}())
    folds = [(scheme=sc, fold=f) for sc in CV_SCHEMES for f in _cv_folds(d, sc)]
    allrows = collect(1:nrows(d))
    tasks = NamedTuple[]
    for (ci, (variant, mech, mode)) in enumerate(cells)
        pins = ChaFit.resolve_cha_pins(enzyme, variant, mode; anchor_reverse=anchor_reverse,
                                       extra=extra_pins, scale=scale)
        s = seed + ci
        push!(tasks, (ci=ci, variant=variant, mode=mode, kind=:main, scheme=:none,
                      held_out="", seed=s, train_idx=allrows, test_idx=Int[], pins=pins))
        for (; scheme, fold) in folds
            push!(tasks, (ci=ci, variant=variant, mode=mode, kind=:fold, scheme=scheme,
                          held_out=fold.held_out, seed=s, train_idx=fold.train,
                          test_idx=fold.test, pins=pins))
        end
    end
    tasks
end

# Worker-pure: run one fit-task and return only what the master needs to reduce. Selects
# the mechanism by variant from the captured `mechs` (EnzymeMechanism serializes fine, so
# it is shipped via the pool, not rebuilt). Fits the macro COORDINATES over the task's pins
# via ChaFit. `:main` returns the cell's coord-fit; `:fold` scores the held-out rows
# (an article or a figure, per `t.scheme`) with `cha_score_loss` at the train-fit coords —
# identical semantics to `_cha_loocv` (macro-coord space).
function _run_fit_task(t, d::Dataset, mechs; n_restarts::Int, maxiter::Int, maxtime::Real,
                       enzyme::Symbol=:G6PD, scale::Symbol=:relative)
    mech = mechs[t.variant]
    dtr  = _subset(d, t.train_idx)
    keq  = nothing
    fit  = ChaFit.cha_fit_candidate(enzyme, mech, dtr; n_restarts=n_restarts, maxiter=maxiter,
                                    maxtime=maxtime, seed=t.seed, keq=keq, pins=t.pins,
                                    variant=t.variant, scale=scale)
    if t.kind === :main
        (ci=t.ci, kind=:main, fit=fit)
    else
        (ci=t.ci, kind=:fold, scheme=t.scheme, held_out=t.held_out, n_test=length(t.test_idx),
         loss=ChaFit.cha_score_loss(enzyme, mech, _subset(d, t.test_idx), fit.coords;
                                    keq=keq, variant=t.variant, scale=scale))
    end
end

# Master-side reduction: group the order-preserved `raw` results by cell and scheme and rebuild
# each cell's `r.cv` through `_cv_summary` (so it reproduces `_cha_loocv` exactly), then run the
# cheap macro-coord identifiability + classification serially. Cells are emitted in `ci` order.
function _reduce_cells(raw, cells, d::Dataset, mechs; seed::Int=1, enzyme::Symbol=:G6PD,
                       anchor_reverse::Bool=false, scale::Symbol=:relative,
                       extra_pins::Dict{Symbol,Float64}=Dict{Symbol,Float64}())
    keq = median(d.keq)
    results = NamedTuple[]
    for (ci, (variant, mech, mode)) in enumerate(cells)
        pins = ChaFit.resolve_cha_pins(enzyme, variant, mode; anchor_reverse=anchor_reverse,
                                       extra=extra_pins, scale=scale)
        mres = raw[findfirst(x -> x.ci == ci && x.kind === :main, raw)]
        fit  = mres.fit
        cv = NamedTuple{CV_SCHEMES}(map(CV_SCHEMES) do scheme
            _cv_summary(NamedTuple[(held_out=x.held_out, n_test=x.n_test, loss=x.loss)
                                   for x in raw if x.ci == ci && x.kind === :fold &&
                                                   x.scheme === scheme])
        end)
        r = (variant=variant, mode=mode, mech=mech, pins=pins, fit=fit, cv=cv)
        idf = ChaClassify.cha_identifiable_functions(enzyme, mech, d, r.fit.coords;
                    keq=nothing, pins=pins, variant=variant,
                    scale=scale)
        # Residual variance σ̂² = in-sample loss / dof, for the calibrated macro-constant CIs.
        sigma2 = r.fit.loss / max(nrows(d) - idf.rank, 1)
        classed = ChaClassify.classify_cha(enzyme, mech, d, r.fit.coords, pins, idf;
                                            keq=keq, sigma2=sigma2, variant=variant, mode=mode,
                                            scale=scale)
        push!(results, (variant=variant, mode=mode, r=r, idf=idf, classed=classed))
    end
    results
end

"Internal config-object entry point behind the public `fit_consensus_equation(enzyme::Symbol; …)`
 method: takes a fully-resolved enzyme config object and runs the deploy variant × per-enzyme
 modes end-to-end, writing all artifacts. Not exported — the symbol method resolves the config,
 budget, row filter, and worker pool, then forwards here; tests that need explicit worker control
 or the raw cfg-default budget call it path-qualified as `FitRateEquation._fit_consensus`. The
 `n_cells × (1 + n_article_folds + n_figure_folds)` independent fits are dispatched via `pmap` over a
 `CachingPool` (a 1-process pool is the serial path); `pmap` order preservation + the
 identity-derived per-cell seed make the reduced output byte-identical at any worker count.
 `anchor_reverse` is a G6PD-only switch (default `false`): `true` pins `Km_NADPH_rev` to the
 3.9 µM literature value in every mode. With it off, any variant × mode whose forward-NADPH
 coord classifies `:unconstrained` is marked NOT DEPLOYABLE (`_nadph_unidentified`).
 No-op for PGD (no reverse anchor).
 `row_filter` is a `DataFrame -> DataFrame` function applied to `read_corpus`'s output before
 the `Dataset` is built, so the rows it keeps are exactly the rows fit and the rows written to
 `fit_corpus.csv` (`drop_atp_rows` is the bundled example)."
function _fit_consensus(cfg; outdir::AbstractString, n_restarts::Int=8, maxiter::Int=1_000_000,
                 maxtime::Real=20.0, seed::Int=1,
                 variants::Vector{Symbol}=run_variants(Symbol(cfg.name)),
                 row_filter=identity,
                 anchor_reverse::Bool=false,
                 scale::Symbol=:relative,
                 pins::Dict{Symbol,Float64}=Dict{Symbol,Float64}())
    enzyme = Symbol(cfg.name)
    variants = Symbol[canonical_variant(enzyme, v) for v in variants]
    # Load once, filter as a DataFrame, then build the Dataset from exactly those rows —
    # so `corpus` IS the fitted corpus and can be snapshotted verbatim to fit_corpus.csv.
    corpus = row_filter(read_corpus(cfg))
    d      = dataset_from_corpus(corpus, cfg)
    # Absolute scale needs a per-row enzyme concentration (the [G6PD] (nM) column) — a hard
    # error naming the column, not a silent unit-gauge fallback.
    if scale === :absolute
        (hasproperty(cfg, :enzyme_conc_col) && any(isfinite, d.Et)) ||
            error("absolute scale requires a \"$(hasproperty(cfg, :enzyme_conc_col) ? cfg.enzyme_conc_col : "[G6PD] (nM)")\" " *
                  "column with finite values; none found in $(cfg.data_csv).")
    end
    deploy_keq = cfg.deploy_keq
    mkpath(outdir)
    cells = _cells(enzyme; variants=variants)
    mechs = Dict(v => _mech_for(enzyme, v) for v in variants)

    tasks = _build_tasks(cells, d; seed=seed, enzyme=enzyme, anchor_reverse=anchor_reverse,
                         scale=scale, extra_pins=pins)
    pool  = CachingPool(workers())
    raw   = pmap(pool, tasks) do t           # captures d, mechs, enzyme (cached per worker)
        _run_fit_task(t, d, mechs; n_restarts=n_restarts, maxiter=maxiter, maxtime=maxtime,
                      enzyme=enzyme, scale=scale)
    end

    results = _reduce_cells(raw, cells, d, mechs; seed=seed, enzyme=enzyme,
                            anchor_reverse=anchor_reverse, scale=scale, extra_pins=pins)
    meta = (n_restarts=n_restarts, maxiter=maxiter, maxtime=maxtime, seed=seed,
            n_rows=nrows(d), anchor_reverse=anchor_reverse, variants=variants, scale=scale)
    write_outputs(outdir, d, results; meta=meta, name=String(cfg.name), enzyme=enzyme,
                 deploy_keq=deploy_keq, anchor_reverse=anchor_reverse,
                 corpus=corpus, data_csv=cfg.data_csv, scale=scale)
    results
end

"""
    fit_consensus_equation(enzyme::Symbol; variants, data_csv, smoke, outdir, nprocs,
                           anchor_reverse, n_restarts, maxiter, maxtime, seed, row_filter)

The single entry point. `enzyme` is `:g6pd` or `:pgd` (case-insensitive). Selects the
enzyme's deploy variant by default; pass `variants=[:ssNADPH_nadphEg6p]`, `[:re]`, `[:ssNADPH_atpE_nadphEg6p]`,
… (law names spell the mechanism; see `describe_law` and the README legend) to fit an alternative law
(its row filter + outdir label are applied automatically). `variants=[:default]` is the deploy law, and
the pre-0.12.0 names still resolve, with a deprecation warning. `smoke=true`
uses the fast plumbing budget. `data_csv` fits your own corpus (canonical columns required).
Writes the eight artifacts to `outdir` (default `results/<LABEL>_<date>[_smoke]/`) and returns the
results. `n_restarts`/`maxiter`/`maxtime` override the smoke→budget mapping when given.
`row_filter` (a `DataFrame -> DataFrame` function, e.g. `FitRateEquation.drop_pga_rows`) replaces
the variant-derived row filter when given; the rows it keeps are the rows fit and the rows written
to `fit_corpus.csv`. Default `nothing`: use the selected variants' bundled filter.
"""
function fit_consensus_equation(enzyme::Symbol; variants=nothing, data_csv=nothing,
        smoke::Bool=false, outdir=nothing, nprocs=nothing, anchor_reverse::Bool=false,
        n_restarts=nothing, maxiter=nothing, maxtime=nothing, seed::Int=1,
        scale::Symbol=:relative, pins::Dict{Symbol,Float64}=Dict{Symbol,Float64}(),
        row_filter=nothing)
    enz = _canonical_enzyme(enzyme)
    # Absolute scale is wired for G6PD only (PGD stays relative-only); no silent fallback.
    scale === :absolute && enz !== :G6PD &&
        error("absolute scale is not yet wired for $enz (G6PD only).")
    vars = variants === nothing ? run_variants(enz) :
           Symbol[canonical_variant(enz, Symbol(v)) for v in variants]
    ar   = anchor_reverse
    cfg  = _enzyme_config(enz, data_csv)
    # A caller-supplied `row_filter` REPLACES the variant-derived filter (it is not composed with it).
    rf   = row_filter === nothing ? _combined_row_filter(enz, vars) : row_filter
    label = length(vars) == 1 ? variant_profile(enz, vars[1]).label : ""
    b  = _budget(smoke)
    nr = n_restarts === nothing ? b.n_restarts : n_restarts
    mi = maxiter    === nothing ? b.maxiter    : maxiter
    mt = maxtime    === nothing ? b.maxtime    : maxtime
    od = outdir === nothing ? _default_outdir(_labeled(String(cfg.name), label), smoke) : outdir
    setup_workers(nprocs)
    @info "FitRateEquation run starting" enzyme=enz nworkers=nworkers() smoke outdir=od anchor_reverse=ar variants=vars
    _fit_consensus(cfg; outdir=od, n_restarts=nr, maxiter=mi, maxtime=mt, seed=seed,
                   variants=vars, row_filter=rf, anchor_reverse=ar, scale=scale, pins=pins)
end

# Short git SHA of the repo containing `dir`, or "unknown" off a checkout that has no
# `.git` (an installed package depot, `Pkg.test`'s sandbox, etc.). Stderr is piped to
# `devnull` so a missing-repo `git` failure never leaks "fatal: not a git repository"
# onto the caller's stderr/test output — the try/catch already handles the outcome, the
# subprocess just should not narrate the miss.
function _git_sha(dir)
    try
        return readchomp(pipeline(`git -C $dir rev-parse --short HEAD`; stderr=devnull))
    catch
        return "unknown"
    end
end

# `data_csv` is the only user-controlled string written into provenance.toml; a Windows path
# or one containing a quote would otherwise emit syntactically invalid TOML. The other quoted
# values (timestamp, versions, git SHA) are package-controlled.
_toml_escape(s::AbstractString) = replace(s, "\\" => "\\\\", "\"" => "\\\"")

# Self-certifying provenance: the package's own version + the EnzymeRates dependency SHA
# + the exact fit budget/seed + corpus size, so a run dir is interpretable (full vs smoke,
# which code) without inferring from dir name.
#
# The package's own identity is recorded via `pkgversion`, NOT a self-repo git SHA: once
# FitRateEquation is an installed/tested PACKAGE (not the standalone consensus_macro
# script this was ported from), `@__DIR__` under `Pkg.test`'s sandbox — and any installed
# depot — has no `.git` next to the source, so shelling out to `git` for our own version
# always failed (silently returning "unknown") while still leaking git's stderr. The
# package version is the correct, always-available identity for this field. EnzymeRates
# is a `[sources]`-pinned dependency that DOES live in a real git checkout in typical dev
# setups, so its SHA is still meaningful there; `_git_sha` is kept for it, with the same
# stderr suppression applied.
function _write_provenance(outdir, d, meta; deploy_keq::Union{Nothing,Real}=nothing,
                           data_csv::Union{Nothing,AbstractString}=nothing)
    open(joinpath(outdir, "provenance.toml"), "w") do io
        println(io, "# FitRateEquation run provenance (auto-written)")
        println(io, "timestamp       = \"$(Libc.strftime("%Y-%m-%dT%H:%M:%S%z", time()))\"")
        println(io, "julia_version   = \"$(VERSION)\"")
        println(io, "package_version = \"$(pkgversion(@__MODULE__))\"")
        println(io, "enzymerates_sha = \"$(_git_sha(pkgdir(EnzymeRates)))\"")
        println(io, "n_restarts      = $(meta.n_restarts)")
        println(io, "maxiter         = $(meta.maxiter)")
        println(io, "maxtime         = $(meta.maxtime)")
        println(io, "seed            = $(meta.seed)")
        println(io, "n_rows          = $(meta.n_rows)")
        deploy_keq === nothing || println(io, "deploy_keq      = $(deploy_keq)")
        # Where the corpus came from. Traceability only — fit_corpus.csv, not this path,
        # is what the plotter reads (a path is a pointer; the file it names can move or
        # change after the run, a snapshot cannot).
        data_csv === nothing ||
            println(io, "data_csv        = \"$(_toml_escape(abspath(data_csv)))\"")
        # Self-describing run: record the reverse-anchor state and the fitted variant(s), so a
        # run dir always says whether Km_NADPH_rev was pinned (anchor_reverse=true) or fit.
        hasproperty(meta, :anchor_reverse) &&
            println(io, "anchor_reverse  = $(meta.anchor_reverse)")
        hasproperty(meta, :variants) &&
            println(io, "variants        = $(collect(String.(meta.variants)))")
        # Records the fit scale so an absolute-mode run dir is self-describing (the plotter
        # reads this back to choose absolute predicted-vs-measured rendering).
        hasproperty(meta, :scale) &&
            println(io, "scale           = \"$(meta.scale)\"")
        println(io, "smoke           = $(meta.maxiter <= 150)")
    end
end

# The DERIVED apparent Michaelis constants to surface per enzyme (NOT cha_coords — they are
# alpha·Kd/C readoffs via ChaFit.cha_apparent_km). Reported alongside the classed coords so
# downstream readers still see Km_G6P (G6PD) / Km_PGA (PGD). Class is :derived (a readoff, not
# a fit/pinned coord). The apparent Km is read at ChaFit.CHA_DEPLOY_RELEASE_RATE, the rate the
# law is fit and deployed at (micro_parameters.jl), and each is paired with the specificity
# constant kcat/Km on the kf = 1 gauge (`kcatKm_*`, class :derived).
# G6PD :full_re also reports Km_NADP: with no fiber and no dead ends both substrate Km's are
# the plain alpha·Kd readoffs, as for PGD.
_apparent_kms(enzyme::Symbol, variant::Symbol=:_deploy) =
    (enzyme === :G6PD && canonical_variant(enzyme, variant) === G6PD_LAWS.full_re) ? (:Km_G6P, :Km_NADP) :
    enzyme === :G6PD ? (:Km_G6P,) :
    enzyme === :PGD  ? (:Km_PGA, :Km_NADP) :
    ()

function _apparent_km_rows(enzyme::Symbol, coords::AbstractDict, variant::Symbol)
    rows = NamedTuple[]
    for which in _apparent_kms(enzyme, variant)
        # :full_re is fiber-free (C = 1).
        km = ChaFit.cha_apparent_km(enzyme, coords, which; variant=variant)
        push!(rows, (name=which, value=km, class=:derived, ci=NaN))
        spec = ChaFit.cha_specificity(enzyme, coords, which)   # kcat/Km, kf = 1 gauge
        push!(rows, (name=Symbol("kcatKm_", String(which)[4:end]),
                     value=spec, class=:derived, ci=NaN))
    end
    rows
end

# `corpus` is typed `AbstractDataFrame` to match `dataset_from_corpus` (src/core/data.jl): the
# two are the same seam — `fit_consensus_equation` feeds both from one `row_filter(read_corpus(cfg))` value —
# so a view-returning `row_filter` must reach both or neither. Keyword annotations ASSERT, they
# do not `convert`, so narrowing this back to `DataFrame` would let a view pass the fit and then
# TypeError here, after the whole run.
# Report verdict for the absolute-mode turnover: the SA-derived ~178 s⁻¹ sits in a 150–250 s⁻¹
# literature band. This is a validation CHECK, never a clamp — a fit outside the band is stated.
_kcat_verdict(kcat::Real) = (150.0 <= kcat <= 250.0) ? "in-band (150–250 s⁻¹)" :
                                                       "OUT OF BAND (expected 150–250 s⁻¹)"

# One report.md CV line for a `_cv_summary`. A scheme with no non-degenerate fold (absolute
# mode's single-article corpus under leave-one-article-out) says so instead of printing NaN.
_cv_line(s) = s.n_folds == 0 ? "n/a (no fold with both train and test rows)" :
                               "$(s.mean_cv) ± $(s.se) ($(s.n_folds) folds)"

function write_outputs(outdir, d, results; meta=nothing, name::AbstractString="G6PD",
                       enzyme::Symbol=:G6PD, deploy_keq::Real=median(d.keq),
                       anchor_reverse::Bool=false,
                       corpus::Union{Nothing,AbstractDataFrame}=nothing,
                       data_csv::Union{Nothing,AbstractString}=nothing,
                       scale::Symbol=:relative)
    corpus === nothing && error("""
        write_outputs requires `corpus=` — without it no fit_corpus.csv is written, and the
        resulting run dir cannot be plotted: a custom `data_csv` or `row_filter` is not
        recoverable from outside the run, so the plotter would have to guess. Pass the exact
        (post-row_filter) corpus DataFrame that was fit.""")
    meta === nothing || _write_provenance(outdir, d, meta; deploy_keq=deploy_keq,
                                          data_csv=data_csv)
    # fit_corpus.csv — the EXACT rows fit (post-row_filter, Molar), so the plotter reads
    # the corpus back instead of re-deriving it from a config it cannot see. A run dir
    # written without it is not plottable; see plot_consensus_fit.
    CSV.write(joinpath(outdir, "fit_corpus.csv"), corpus)
    keq = deploy_keq
    # macro_constants.csv (keyed by variant × mode): the classed cha_coords PLUS the derived
    # apparent Michaelis constants (Km_G6P / Km_PGA), so downstream readers see the named
    # forward Km's even though they are readoffs, not fit coords.
    rows = NamedTuple[]
    for res in results
        for m in res.classed
            push!(rows, (variant=res.variant, mode=res.mode, name=m.name,
                         value=m.value, class=m.class, ci=m.ci))
        end
        for m in _apparent_km_rows(enzyme, res.r.fit.coords, res.variant)
            push!(rows, (variant=res.variant, mode=res.mode, name=m.name,
                         value=m.value, class=m.class, ci=m.ci))
        end
    end
    CSV.write(joinpath(outdir, "macro_constants.csv"), DataFrame(rows))
    # goodness_of_fit.csv — in-sample loss + BOTH CV schemes, article (the headline) first.
    CSV.write(joinpath(outdir, "goodness_of_fit.csv"),
        DataFrame([(variant=res.variant, mode=res.mode, in_sample=res.r.fit.loss,
                    cv_article_mean=res.r.cv.article.mean_cv, cv_article_se=res.r.cv.article.se,
                    cv_article_n_folds=res.r.cv.article.n_folds,
                    cv_figure_mean=res.r.cv.figure.mean_cv, cv_figure_se=res.r.cv.figure.se,
                    cv_figure_n_folds=res.r.cv.figure.n_folds) for res in results]))
    # cv_folds.csv — one row per (variant, mode, scheme, held-out fold): the per-fold losses
    # behind goodness_of_fit.csv, for paired per-fold comparisons (e.g. against EnzymeRates'
    # loocv_results.csv `cv_fold_<group>` columns; its group key is Article_Fig, ours Article|Fig).
    # Built column-wise so a run with no CV folds still writes the header.
    fold_rows = [(res.variant, res.mode, scheme, f)
                 for res in results for scheme in CV_SCHEMES for f in res.r.cv[scheme].per_fold]
    CSV.write(joinpath(outdir, "cv_folds.csv"),
        DataFrame(variant     = Symbol[x[1] for x in fold_rows],
                  mode        = Symbol[x[2] for x in fold_rows],
                  scheme      = Symbol[x[3] for x in fold_rows],
                  held_out    = String[x[4].held_out for x in fold_rows],
                  n_test_rows = Int[x[4].n_test for x in fold_rows],
                  loss        = Float64[x[4].loss for x in fold_rows]))
    # identifiable_functions.csv (eigen-spectrum per variant × mode; `index` = eigen rank)
    spec = NamedTuple[]
    for res in results, (k, λ) in enumerate(res.idf.eigvals)
        push!(spec, (variant=res.variant, mode=res.mode, index=k, eigval=λ,
                     stiff=(k <= res.idf.rank)))
    end
    CSV.write(joinpath(outdir, "identifiable_functions.csv"), DataFrame(spec))
    # micro_parameters.jl — the DEPLOY block. The fitted macro coords are mapped to a positive
    # micro-k representative by the CLOSED-FORM ChaDeploy.cha_deploy_micro (the inverse of the
    # Cha readoff — no LM/root-finding, so the de-conflation "blocker E" cannot recur). Emitted
    # for the deploy variant (the only variant the pipeline now runs), one `{variant}_{mode}_{sym}`
    # line per free param. Guarded so a deploy failure never aborts write_outputs.
    open(joinpath(outdir, "micro_parameters.jl"), "w") do io
        println(io, "# Consensus $(name) micro parameters (one point on a flat manifold;")
        println(io, "# only the macro constants labeled data_identified are determined).")
        println(io, "# DEPLOY block: closed-form ChaDeploy.cha_deploy_micro of the fitted Cha")
        println(io, "# macro coords (the promoted Cha law's micro representative). The pure-RE")
        println(io, "# variant is this law's release-rate->infinity limit (not emitted separately).")
        for res in results
            # Data-driven guardrail (_nadph_unidentified): an anchor-off fit whose forward-NADPH
            # coord came out :unconstrained has an undetermined NADPH product inhibition --
            # an identifiability failure, not a parsimony trade-off.
            if _nadph_unidentified(enzyme, anchor_reverse, res.classed)
                c = _forward_nadph_coord(res.classed)
                println(io, "# ##########################################################################")
                println(io, "# NOT DEPLOYABLE [$(res.variant) $(res.mode)] — $(c) is unconstrained")
                println(io, "# without the reverse anchor (anchor_reverse=false). Do NOT wire into the ODE.")
                println(io, "# ##########################################################################")
            end
            logθ = nothing
            try
                logθ = ChaDeploy.cha_deploy_micro(enzyme, res.r.mech, res.r.fit.coords; keq=keq,
                                                  variant=res.variant)
            catch err
                println(io, "# --- $(res.variant) [$(res.mode)] : deploy unavailable ($(err)) ---")
            end
            if logθ !== nothing
                free = free_params(res.r.mech)
                println(io, "# --- $(res.variant) [$(res.mode)] (deploy: cha_deploy_micro) ---")
                for (s, lv) in zip(free, logθ)
                    println(io, "$(res.variant)_$(res.mode)_$(s) = $(10.0^lv)")
                end
            end
        end
    end
    # report.md (variant × mode tables + Mode1<->Mode2 agreement + enzyme-specific blocks)
    open(joinpath(outdir, "report.md"), "w") do io
        println(io, "# Consensus macro-constant extraction ($(name))\n")
        for res in results
            println(io, "## $(res.variant) — $(res.mode)\n")
            # Data-driven: flagged only when this fit's forward-NADPH coord is unconstrained.
            if _nadph_unidentified(enzyme, anchor_reverse, res.classed)
                println(io, "> **⚠ NOT DEPLOYABLE (`anchor_reverse=false`).** `Km_NADPH_rev` was left ",
                            "unanchored and the forward NADPH-inhibition constant `",
                            _forward_nadph_coord(res.classed), "` came out unconstrained ",
                            "— an identifiability failure, not a parsimony trade-off (same parameter ",
                            "count, just an undetermined value). Separating the two NADPH terms needs ",
                            "NADPH series at ≥ 2 G6P levels; refit with `anchor_reverse=true` or add ",
                            "such data. This variant's `micro_parameters.jl` ",
                            "block is **not deployable**. Compare fit quality only.\n")
            end
            # Both CV schemes, the methodologically correct article holdout first (headline).
            println(io, "- CV, leave-one-article-out (headline): ", _cv_line(res.r.cv.article))
            println(io, "- CV, leave-one-figure-out (optimistic: sibling figures share a lab, ",
                        "enzyme prep and assay; for comparison with EnzymeRates): ",
                        _cv_line(res.r.cv.figure), "\n")
            println(io, "| macro | value | class | ci |\n|---|---|---|---|")
            for m in res.classed
                println(io, "| $(m.name) | $(m.value) | $(m.class) | $(m.ci) |")
            end
            for m in _apparent_km_rows(enzyme, res.r.fit.coords, res.variant)
                println(io, "| $(m.name) | $(m.value) | $(m.class) | $(m.ci) |")
            end
            # Absolute-mode turnover verdict: the fitted kcat against the 150–250 s⁻¹ band. A
            # report-time CHECK, never a clamp — an out-of-band fit is stated, not hidden.
            if scale === :absolute
                kj = findfirst(c -> c.name === :kcat, res.classed)
                kj === nothing || println(io, "\n**kcat** = ",
                    round(res.classed[kj].value; sigdigits=4), " s⁻¹ — ",
                    _kcat_verdict(res.classed[kj].value), " (`", res.classed[kj].class, "`)\n")
            end
            println(io)
        end
        # Forward-constant agreement across modes over the classed cha_coords (mode1 ↔ mode2;
        # pairwise over whatever modes ran, so a single-mode variant prints no pairs). Only both-modes
        # `:data_identified` coords are compared; pinned/derived rows never enter mode_agreement
        # (class ≠ :data_identified), so an intended data-vs-physiology contrast is NOT mislabeled
        # a flatness WARNING.
        modes = unique(r.mode for r in results)
        mode_pairs = [(modes[i], modes[j]) for i in 1:length(modes) for j in (i+1):length(modes)]
        isempty(mode_pairs) || println(io, "## Forward-constant agreement across modes\n")
        for (ma, mb) in mode_pairs
            println(io, "### $(ma) ↔ $(mb)\n")
            for variant in unique(r.variant for r in results)
                ia = findfirst(r -> r.variant==variant && r.mode==ma, results)
                ib = findfirst(r -> r.variant==variant && r.mode==mb, results)
                (ia === nothing || ib === nothing) && continue
                ag = mode_agreement(results[ia].classed, results[ib].classed)
                println(io, "#### $(variant)\n")
                println(io, "| macro | $(ma) | $(mb) | Δdex | agree |\n|---|---|---|---|---|")
                for a in ag
                    println(io, "| $(a.name) | $(a.mode1) | $(a.mode2) | $(round(a.delta_dex, digits=3)) | $(a.agree) |")
                end
                any(!a.agree for a in ag) &&
                    println(io, "\n**WARNING:** a forward constant moved beyond tolerance between $(ma) and $(mb) — a mode pin was not flat.")
                println(io)
            end
        end
        # Enzyme-specific resolved-decision blocks. The koffQ block profiles the promoted NADPH
        # release, which G6PD :full_re does not have, so a :full_re-only run skips it.
        if enzyme === :G6PD && !_g6pd_fullre_only(enzyme, results)
            _write_g6pd_koffq_block(io, results, d; anchor_reverse=anchor_reverse)
        end
        print(io, _report_note(enzyme, results))
    end
end

# G6PD koffQ block: the deploy convention plus the all-constants-refit profile (ChaKoffqReport).
# Guarded so a report-only refit failure never aborts write_outputs.
function _write_g6pd_koffq_block(io, results, d; anchor_reverse::Bool=false)
    println(io, "## G6PD koffQ hybrid (promoted NADPH-release rate)\n")
    idx = findfirst(r -> r.variant === deploy_variant(:G6PD), results)
    res = results[idx === nothing ? 1 : idx]
    try
        hr = ChaKoffqReport.koffq_hybrid_report(res.r.mech, d; variant=res.variant,
                                                anchor_reverse=anchor_reverse)
        println(io, "Variant `$(res.variant)`, deployed at koffQ = $(hr.deploy_value). Loss with every ",
                    "free constant refit at each koffQ, $(hr.n_reverse) PGLn-bearing rows up-weighted:\n")
        println(io, "| koffQ | loss, all constants refit | alpha | Kd_6PGLn (M) |\n|---|---|---|---|")
        for p in hr.profile
            println(io, "| $(p.koffQ) | $(p.loss) | $(p.alpha) | $(p.Kd_6PGLn) |")
        end
        println(io, "\n> $(hr.caveat)\n")
    catch err
        println(io, "> koffQ profile unavailable ($(err))\n")
    end
end

# True when every result is the G6PD :full_re variant (its report has no koffQ block and its
# own NADPH note). A mixed-variant run keeps the existing G6PD blocks.
_g6pd_fullre_only(enzyme::Symbol, results) =
    enzyme === :G6PD && !isempty(results) && all(r -> r.variant === G6PD_LAWS.full_re, results)

# Enzyme-specific closing note for report.md. PGD/G6PD: the forward-Ki de-conflation caveat.
# Both notes report the ACTUAL fitted Mode-1 cross-term Ki_NADPH and its class (fit directly,
# not hardcoded), and G6PD also states where it sits relative to the 9-24 µM literature band.
# Any other enzyme returns "" (no note).
function _report_note(enzyme::Symbol, results)
    _g6pd_fullre_only(enzyme, results) && return string(
        "> **NADPH product inhibition (G6PD `:re`):** this law has no dead ends, so NADPH\n",
        "> acts only as a competitive free-enzyme ligand, through the single constant `Kd_NADPH`\n",
        "> (forward inhibition and reverse release are the same constant). There is no separate\n",
        "> forward `Ki_NADPH` and no `Km_NADPH_rev`, so `anchor_reverse` and the NOT DEPLOYABLE\n",
        "> banner do not apply: read `Kd_NADPH`'s class in the table above. The law is\n",
        "> fiber-free (`C = 1`), so there is no koffQ block.\n")
    enzyme === :PGD && return string(
        "> **Forward `Ki_NADPH` de-conflation (PGD):** on the Cha law the forward product-\n",
        "> inhibition `Ki_NADPH` is read as the E·PGA dead-end cross term, decoupled from the\n",
        "> bare-[NADPH] reverse-release Km (`Km_NADPH_rev`). It is literature-pinned (Cottreau\n",
        "> 17 µM) in Mode 2; Mode 1 fits it from the data and lands ", _ki_nadph_desc(results),
        ".\n> These PGD values are fit with the Ru5P-release rate `koff` and `KdRu` held fixed, and\n",
        "> the loss depends on both, so they are not established.\n",
        "> FROZEN: do not add SS steps to chase this (see test_rec4_topology_freeze.jl).\n")
    enzyme === :G6PD && return string(
        "> **Forward `Ki_NADPH` de-conflation (G6PD):** the Cha law reads the forward product-\n",
        "> inhibition `Ki_NADPH` from the E·G6P·NADPH dead-end cross term, kept separate from the\n",
        "> bare-[NADPH] productive-release reverse channel (`Km_NADPH_rev`). `Km_NADPH_rev` is fit\n",
        "> from the data by default; it is anchored (3.9 µM) only with `anchor_reverse=true`.\n",
        "> Cross-term data-id lands Ki_NADPH ", _ki_nadph_desc(results),
        " in Mode 1", _g6pd_ki_band_phrase(results), "; Mode 2\n",
        "> pins it to the literature 15 µM.\n")
    return ""
end

# =========================================================================================
#                    Exported runners: run_g6pd / run_pgd
# =========================================================================================
#
# Thin wrappers around `fit_consensus_equation` that pick the budget (smoke vs full), the default outdir,
# and spin up workers via `setup_workers`. These are the library replacement for the old
# per-enzyme launcher scripts (run_g6pd.jl / run_pgd.jl).

function _budget(smoke::Bool)
    smoke ? (n_restarts=2, maxiter=150, maxtime=120.0) :
            (n_restarts=48, maxiter=1000, maxtime=300.0)
end

function _default_outdir(enzyme::AbstractString, smoke::Bool)
    joinpath(pwd(), "results", "$(enzyme)_" * Dates.format(Dates.today(), "yyyy-mm-dd") * (smoke ? "_smoke" : ""))
end

# Map a user enzyme symbol (:g6pd or :G6PD, any case) to the internal upper-case symbol.
function _canonical_enzyme(e::Symbol)
    u = Symbol(uppercase(String(e)))
    u in (:G6PD, :PGD) ||
        error("fit_consensus_equation: unknown enzyme :$e (expected :g6pd or :pgd)")
    u
end

# Build the (internal) config for an enzyme, optionally overriding the bundled corpus path.
function _enzyme_config(enz::Symbol, data_csv)
    if enz === :G6PD
        data_csv === nothing ? g6pd_config() : g6pd_config(; data_csv=data_csv)
    else
        data_csv === nothing ? pgd_config() : pgd_config(; data_csv=data_csv)
    end
end

# One run builds one Dataset, so it can apply only one row filter. Collect the distinct
# non-identity filters across the selected variants' profiles; >1 is a hard error.
function _combined_row_filter_check(filters)
    nonid = unique(f -> objectid(f), [f for f in filters if f !== identity])
    length(nonid) > 1 && error("fit_consensus_equation: selected variants declare conflicting " *
        "row filters; a single run can apply only one. Fit them in separate runs.")
    isempty(nonid) ? identity : nonid[1]
end

_combined_row_filter(enz::Symbol, variants) =
    _combined_row_filter_check([variant_profile(enz, v).row_filter for v in variants])

_labeled(name::AbstractString, label::AbstractString) =
    isempty(label) ? String(name) : string(name, "_", label)

"""
    run_g6pd(; outdir=nothing, smoke=false, nprocs=nothing, anchor_reverse=false)

Thin alias for `fit_consensus_equation(:g6pd; …)`: runs the deploy-variant × mode consensus
macro-constant extraction for G6PD and writes the eight artifacts to `outdir`
(default: `./results/G6PD_<date>[_smoke]`). `smoke=true` uses a tiny fit budget; `nprocs`
overrides the local worker-count default (a SLURM allocation always wins). Returns the results.

`anchor_reverse` (default `false`) controls the G6PD reverse-channel anchor. `true` pins
`Km_NADPH_rev` to 3.9 µM (Gordon 1995) to de-conflate the forward `Ki_NADPH` from the
reverse-release Km when the data cannot. With it off, a fit whose forward-NADPH constant comes
out unconstrained is tagged `NOT DEPLOYABLE`.
"""
run_g6pd(; outdir=nothing, smoke=false, nprocs=nothing, anchor_reverse=false) =
    fit_consensus_equation(:g6pd; outdir, smoke, nprocs, anchor_reverse)

"""
    run_pgd(; outdir=nothing, smoke=false, nprocs=nothing)

Thin alias for `fit_consensus_equation(:pgd; …)`. As `run_g6pd`, for PGD.
"""
run_pgd(; outdir=nothing, smoke=false, nprocs=nothing) =
    fit_consensus_equation(:pgd; outdir, smoke, nprocs)

# Format the actual Mode-1 G6PD cross-term Ki_NADPH (value + class + CI) for the report note.
function _mode1_ki_nadph(results)
    i1 = findfirst(r -> r.mode === :mode1, results)
    i1 === nothing && return nothing
    j = findfirst(x -> x.name === :Ki_NADPH, results[i1].classed)
    j === nothing ? nothing : results[i1].classed[j]
end

function _ki_nadph_desc(results)
    c = _mode1_ki_nadph(results)
    c === nothing && return "in the forward (tens-of-µM) band"
    c.class === :data_identified && isfinite(c.ci) ?
        string("~", round(c.value * 1e6; sigdigits = 3), " µM (`data_identified`, ±",
               round(c.ci * 1e6; sigdigits = 2), " µM)") :
        string("~", round(c.value * 1e6; sigdigits = 3), " µM (`", c.class, "`)")
end

# Where the Mode-1 value sits against the 9-24 µM kinetics-literature band (a statement, never
# a clamp). Empty when there is no Mode-1 Ki_NADPH to compare.
function _g6pd_ki_band_phrase(results)
    c = _mode1_ki_nadph(results)
    c === nothing && return ""
    v = c.value * 1e6
    rel = v > 24 ? "ABOVE" : v < 9 ? "BELOW" : "within"
    string(" (", rel, " the 9–24 µM literature band)")
end
