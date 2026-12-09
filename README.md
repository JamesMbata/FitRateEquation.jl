# FitRateEquation.jl

## 1. What this does

This package takes published enzyme-kinetics measurements (how fast an enzyme
converts its substrates into products, under different concentrations) and fits
them to a single, literature-consistent "consensus" rate equation for that
enzyme. It reports back the key numbers that describe the enzyme's behavior —
things like how tightly it binds each substrate, and how strongly related
molecules inhibit it — along with plots and a written report so you can see how
well the equation matches the data. It currently supports two enzymes, G6PD and
PGD, both central to red-blood-cell metabolism.

You do not need to know any biochemistry or write any fitting code yourself —
the package ships with the enzyme data already built in, and one function call
runs the whole pipeline.

## 2. Install Julia

FitRateEquation.jl is written in the [Julia](https://julialang.org/)
programming language, so you need Julia installed first (version 1.11 or
later).

Download and install it from **<https://julialang.org/downloads/>**, following
the instructions for your operating system.

Once installed, open a terminal and start the Julia console (the "REPL",
short for Read-Eval-Print Loop) by typing:

```sh
julia
```

You'll see a `julia>` prompt. From there, typing the character `]` switches
you into **package mode**, where the prompt changes to `pkg>` — this is
Julia's built-in tool for installing and managing packages (like `pip` for
Python or `npm` for JavaScript). Press Backspace at an empty `pkg>` prompt to
return to the normal `julia>` prompt.

You can also run the `Pkg.add(...)` commands below directly at the `julia>`
prompt (without switching to `]` mode) — that's what the commands in this
README use, since it's copy-pasteable either way.

## 3. Install the package

Run the following commands at the `julia>` prompt:

```julia
using Pkg
Pkg.add(url="https://github.com/JamesMbata/FitRateEquation.jl")
```

**What gets installed:** FitRateEquation.jl depends on another package,
EnzymeRates.jl (0.11.1 or later, up to 0.12.x), that does the low-level rate-equation
algebra. EnzymeRates.jl is published in Julia's central package registry, so
Julia finds and installs it automatically. FitRateEquation.jl itself is not in
the registry, which is why it is added by its "git URL" (the web address of
its code repository): `Pkg.add(url="...")` tells Julia "download and install
the package that lives at this address" instead of looking it up by name.

## 4. Quickstart

Once both packages are installed, run a fast "smoke test" fit for G6PD:

```julia
using FitRateEquation
run_g6pd(smoke=true)
```

`smoke=true` uses a tiny fitting budget so this finishes quickly (a couple of
minutes) — it's meant to confirm everything is wired up correctly, not to
produce publication-quality numbers. Drop `smoke=true` (or set it to `false`)
for the full, slower fit.

When it finishes, you'll find a new folder under `./results/` (something like
`results/G6PD_2026-07-16_smoke/`) containing **eight files** — the fitted
constants, goodness-of-fit statistics, and a human-readable report. See
[Understanding the outputs](#6-understanding-the-outputs) below for what each
one means.

## 5. Run on your own data

If you have your own enzyme-kinetics measurements, you can fit them the same
way, as long as your CSV file uses the right columns. For G6PD, the columns
FitRateEquation.jl expects are:

| Column | What it is | Units |
|---|---|---|
| `[NADP] (uM)` | NADP⁺ concentration in that measurement | µM |
| `[G6P] (uM)` | Glucose-6-phosphate concentration | µM |
| `[NADPH] (uM)` | NADPH concentration | µM |
| `[PGLn] (uM)` | 6-phosphogluconolactone concentration | µM |
| `[ATP] (uM)` | ATP concentration (a regulator of G6PD) | µM |
| `Rate_V` | the measured reaction rate for that row | your assay's rate units |
| `Article` | which paper/experiment the row came from | text label |
| `Fig` | which figure within that paper | text label |
| `Apparent_Keq` | the apparent equilibrium constant for that row's conditions | dimensionless |

`Article` and `Fig` are used to group rows from the same source figure
together (so the fit knows which points were measured under the same
calibration) — they don't need to mean anything beyond "this row came from
this figure of this paper."

Your CSV must use the **exact** column names in the table above — this is a
fixed, canonical schema. A file with differently named columns is rejected with
an error that prints the header it expected, so you can rename your columns to
match. Column *remapping* (pointing the fitter at differently named columns) is
not supported. Extra annotation columns you don't need are allowed and ignored.

Point FitRateEquation.jl at your CSV like this:

```julia
using FitRateEquation
fit_consensus_equation(:g6pd; data_csv="/path/to/my_corpus.csv")
```

Add `outdir="my_results"` to choose where the output folder is written.

### Which rate law you're fitting

Each enzyme has one **consensus rate law** — for G6PD the equation wired into the
downstream `PentosePhosphatePathway.jl` simulation; the PGD consensus law has not been
deployed there — plus a few alternative laws
you can fit for comparison. They all fit the same corpus and write the same eight
output files; they differ only in the structure of the rate equation (which
product-release steps are treated as steady-state, and which substrate/product
"dead-end" inhibitions are included).

There is one entry point for every fit: `fit_consensus_equation(:g6pd | :pgd)`.
By default it fits that enzyme's deployed consensus law; to fit an alternative law
instead, name it with the `variants` keyword. `run_g6pd()` / `run_pgd()`
are thin aliases for the deployed-law call, kept for discoverability.

**Reading a law name.** Since 0.12.0 every law is named for its mechanism, so the name tells
you what the law is: `<release>_<dead-end>_<dead-end>…`.

- The first part says which product-release steps are steady-state: `ssNADPH` (NADPH release),
  `ssRu5P` (Ru5P release), or `ssRu5P_ssNADPH` (both); `re` means every release is
  rapid-equilibrium. Catalysis is always the one steady-state step, so it is not spelled out.
- Each following part is a rapid-equilibrium dead-end complex: the ligand that binds, then a
  capital `E` (the enzyme), then whatever is already bound. `atpE` is ATP on free enzyme;
  `nadphEg6p` is NADPH on E·G6P; `atpEnadp` is ATP on E·NADP; `atpEpga` is ATP on E·PGA. No dead-end parts means no
  dead-ends. So `re` alone is the fully rapid-equilibrium law with no dead-ends, and
  `re_atpE_atpEg6p_nadphEg6p` is the same release regime *with* the three dead-ends.

The default law is also available as `:default`. The names used before 0.12.0 still work
(with a one-time deprecation warning) and are listed in the "Previously" column. In Julia,
`describe_law(:g6pd, :ssNADPH_atpE)` prints what a name means.

| Enzyme | Rate law | Previously | What it is |
|---|---|---|---|
| G6PD | **`ssNADPH_atpE_atpEg6p_nadphEg6p`** (the deployed consensus law; the default) | `SS_NADPH_release_rate_eq` | random-order Bi-Bi, steady-state NADPH release, ATP dead-ends on E and E·G6P, NADPH dead-end on E·G6P |
| G6PD | `ssNADPH_nadphEg6p` | `no_atp` | ATP-free: ATP dropped as a metabolite (ATP-bearing rows filtered out), for data measured without ATP |
| G6PD | `ssNADPH_atpE_nadphEg6p` | `no_g6p_atp_deadend` | ablation: drops the E·G6P·ATP dead-end |
| G6PD | `ssNADPH_atpE_atpEg6p` | `no_g6p_nadph_deadend` | ablation: drops the E·G6P·NADPH dead-end |
| G6PD | `ssNADPH_atpE` | `no_g6p_both_deadends` | ablation: drops both G6P dead-ends |
| G6PD | `re_atpE_atpEg6p_nadphEg6p` | `RE_rate_eq` | the same dead-ends with NADPH release rapid-equilibrium (a registered mechanism only: no Cha-form law carries dead-ends on the fully rapid-equilibrium G6PD base, so fitting it is refused; before 0.13.0 it silently fit the default law) |
| G6PD | `re` | `full_re` | fully rapid-equilibrium, no dead ends and no ATP term: textbook reversible random Bi-Bi with NADPH as a plain competitive product (evaluation only; ATP-bearing and PGA-bearing rows filtered out) |
| PGD | **`ssRu5P_atpE_atpEnadp_nadphEpga`** (consensus law, not deployed; PentosePhosphatePathway.jl still uses an older C2 law; the default) | `cha_base` | Topham Bi-Ter, steady-state Ru5P release, ATP dead-ends on E and E·NADP, NADPH dead-end on E·PGA |
| PGD | `re` | `full_re` | fully rapid-equilibrium (evaluation only) |
| PGD | `ssRu5P_nadphEpga` | `no_atp` | ATP-free: the consensus law with both ATP dead-ends removed (evaluation only; keeps every row) |
| PGD | `re_atpE_atpEnadp` | `RE_rate_eq` | fully rapid-equilibrium with the ATP dead-ends on E and E·NADP (evaluation only; keeps every row; fits its own law since 0.13.0, before which it fit the default law) |
| PGD | `ssRu5P_ssNADPH_atpE_atpEnadp` | `SS_NADPH_release_rate_eq` | ATP dead-ends only, Ru5P and NADPH release steady-state (a registered mechanism only: no Cha-form law has two steady-state releases, so fitting it is refused; before 0.13.0 it silently fit the default law) |
| PGD | `ssRu5P_atpE_atpEpga_nadphEpga` | (new in 0.13.0) | the consensus law with ATP competitive vs NADP⁺ instead of PGA: ATP dead-ends on E and E·PGA (evaluation only; keeps every row) |
| PGD | `re_atpE_atpEnadp_nadphEpga` | `+NADPH_deadend_rate_eq` | the same plus the E·PGA NADPH dead-end (evaluation only; keeps every row; fits its own law since 0.13.0, before which it fit the default law) |

To fit one, name it, for example `fit_consensus_equation(:g6pd; variants=[:ssNADPH_nadphEg6p])`
or `fit_consensus_equation(:pgd; variants=[:re])`.

`variants` takes a Julia list `[...]`; each name is a Symbol (a leading colon). Selecting a law
automatically applies its data filter (the ATP-free G6PD law and the fully rapid-equilibrium
PGD law `re`, whose laws have no ATP term, drop the ATP-bearing rows) and names its output
folder after it (the default law keeps the plain `G6PD_<date>` folder).
The ATP-free PGD law keeps every row: there the missing ATP term *is* the hypothesis
being tested ("ATP does not inhibit PGD"), so ATP-bearing rows are the evidence for it. The
bundled PGD corpus has ATP rows in one figure only (Cottreau 1975 Fig 15A, 10 rows with ATP
up to 2 mM), so the comparison rests on that figure; pass your own corpus with more ATP data
through `data_csv` for a stronger test.

Every call takes the same `smoke`, `nprocs`, and `outdir` keywords as in the
[Quickstart](#4-quickstart), and any of these fits can be launched from the
[command line](#8-command-line) with `--variant NAME`. The fully rapid-equilibrium law (`re`)
has its own write-up in [§10](#10-an-alternative-rate-law-fully-rapid-equilibrium-re), which covers both PGD and
G6PD; for the full
technical detail on every variant — what each dead-end means and why the ablations
exist — see [`AGENTS.md`](AGENTS.md).

## 6. Understanding the outputs

Every run writes eight files to its output folder:

- **`macro_constants.csv`** — the headline result: the fitted binding/inhibition
  constants (Km, Kd, Ki) for the enzyme, with each one labeled as
  data-derived, taken from the literature, or unconstrained by the data.
- **`fit_corpus.csv`** — the exact measurements this run was fitted to, saved
  alongside the result. If you pointed the fitter at your own data file, or had
  it skip some rows, this is what it actually used — and it's what the plots are
  drawn against.
- **`goodness_of_fit.csv`** — how well the fitted equation matches the data,
  including two cross-validation scores. The headline one holds out one paper's
  data at a time (`cv_article_*`). The second holds out one figure at a time
  (`cv_figure_*`); it is optimistic, because figures from the same paper share an
  enzyme prep and assay, and exists to compare with EnzymeRates.jl, which scores
  this way.
- **`cv_folds.csv`** — the per-fold losses behind both cross-validation scores,
  one row per held-out paper or figure, for comparing two fits fold by fold.
- **`identifiable_functions.csv`** — which combinations of constants the data
  can actually pin down versus which are underdetermined.
- **`micro_parameters.jl`** — the fitted result rewritten as a ready-to-use
  Julia parameter block, for anyone wiring this rate law into a larger
  simulation. These constants are the law that was fitted: they reproduce the
  in-sample loss in `goodness_of_fit.csv`. The product-release rate in the block
  (`koff_*` = 1000 on a scale where catalysis is 1) is a convention meaning "release
  is fast compared to catalysis", not a measurement. Results from versions before
  0.10.0 do not have this property: they were fitted at a release rate of 1 but
  written out at 1000, which doubles the apparent Km values, so refit before using them.
- **`report.md`** — a plain-language written summary of the fit, readable
  without opening any of the other files.
- **`provenance.toml`** — a record of exactly how the run was produced
  (package version, random seed, fitting budget), so the result can be
  reproduced later.

## 7. Plots

To see the fitted curve plotted against the actual data points, install
CairoMakie (a plotting package) and call `plot_consensus_fit`:

```julia
using Pkg
Pkg.add("CairoMakie")

using CairoMakie, FitRateEquation
plot_consensus_fit("results/G6PD_2026-07-16_smoke")
```

This writes one PNG image per source figure into a `plots/` subfolder inside
your results folder. Plotting only works after `CairoMakie` has been loaded
(`using CairoMakie`) — FitRateEquation.jl deliberately doesn't require it for
fitting, since it's a large dependency you only need if you want pictures.
Plotting currently works for G6PD and PGD results only.

The plots are drawn against the `fit_corpus.csv` saved inside the results folder,
so they always show the data the fit actually used. Results folders produced by
versions before 0.2.0 don't contain that file and can't be plotted — re-run the
fit if you have an old one.

## 8. Command line

If you'd rather run a fit from your terminal than from inside Julia,
FitRateEquation.jl ships a small command-line interface. It does the same thing
as the `run_*` functions above — it just takes its instructions as command-line
arguments instead.

The simplest way to reach it (works from any project where the package is
installed) is:

```sh
julia --project -e 'using FitRateEquation; FitRateEquation.cli_main(ARGS)' -- g6pd --smoke
```

Everything after the `--` is passed to the tool. The subcommands are:

| Subcommand | What it does |
|---|---|
| `g6pd` | Fit G6PD |
| `pgd` | Fit PGD |
| `plot <run_dir>` | Render the fitted law over the data for a finished run |
| `help` | Print usage |

And the flags:

| Flag | What it does |
|---|---|
| `--smoke` | Use the fast, low-budget fit (same as `smoke=true`) |
| `--nprocs N` | Use `N` worker processes for the fit |
| `--outdir DIR` | Write the run's eight output files into `DIR` |
| `--data CSV` | Fit your own CSV (canonical columns required) instead of the built-in corpus; valid with any enzyme subcommand |
| `--variant NAME` | Fit an alternative rate law instead of the deployed one, by its mechanism name (e.g. `ssNADPH_nadphEg6p`, `re`, `ssNADPH_atpE_nadphEg6p`) |

To fit the ATP-free G6PD law, pass `g6pd --variant ssNADPH_nadphEg6p`; the older
`g6pd-noatp` subcommand no longer exists. For example, at smoke budget:

```sh
julia --project -e 'using FitRateEquation; FitRateEquation.cli_main(ARGS)' -- g6pd --variant ssNADPH_nadphEg6p --smoke
```

For example, to fit PGD at full budget and put the results in a folder called
`pgd_run`:

```sh
julia --project -e 'using FitRateEquation; FitRateEquation.cli_main(ARGS)' -- pgd --outdir pgd_run
```

The package also includes a ready-made launcher script at
`bin/fitrateequation` that wraps the line above, so if you have the package
checked out you can run it directly:

```sh
julia --project bin/fitrateequation g6pd --smoke
```

## 9. Troubleshooting

**`Pkg.add(url=...)` for FitRateEquation.jl fails, or complains it can't find
EnzymeRates:** run `Pkg.Registry.update()` so your copy of the general registry
knows EnzymeRates 0.11.1, then retry. If your environment already holds an older
EnzymeRates installed by URL, remove it first (`Pkg.rm("EnzymeRates")`):
FitRateEquation.jl requires EnzymeRates 0.11 or 0.12.

**Julia complains about your Julia version, or something doesn't precompile:**
FitRateEquation.jl requires **Julia 1.11 or later**. Run `julia --version` in
your terminal to check, and download a newer release from
<https://julialang.org/downloads/> if needed.

## 10. An alternative rate law: fully rapid-equilibrium (`re`)

Alongside the default PGD fit, the package includes an alternative,
experimental rate equation for PGD called `re` (a "fully
rapid-equilibrium" form; named `:full_re` before 0.12.0). You run it by naming the law:

```julia
using FitRateEquation
fit_consensus_equation(:pgd; variants=[:re])   # add smoke=true for a fast plumbing check
```

It writes the same eight output files as `run_pgd()`, into a folder labeled
`PGD_re_...`. On the built-in data it generalizes to unseen papers
noticeably better than the default PGD law and better captures how the product
NADPH slows the enzyme down. It is an **evaluation variant only** — it is not
wired into the downstream simulation model. The full write-up of what it does
and how it compares is in
[`docs/pgd_fullre_evaluation.md`](docs/pgd_fullre_evaluation.md).

G6PD has the same kind of variant (added in 0.11.0):

```julia
fit_consensus_equation(:g6pd; variants=[:re])
```

It is the textbook reversible rate law for G6PD: the two substrates (NADP and G6P)
bind in either order, the chemical step is the only slow step, the products
leave in a fixed order (the lactone first, then NADPH), and there are no
inhibitor side-complexes and no ATP term. NADPH therefore slows the enzyme only
by competing with NADP for the free enzyme. Because the law has no ATP term, the
rows measured with ATP, and the rows measured with 6-phosphogluconate (PGA) present (the law has no PGA term either), are left out of the fit (from 0.11.1). It fits five constants (the
NADP, G6P, NADPH and lactone dissociation constants, and the interaction factor
`alpha` between the two substrate sites) and writes the same eight files into a
folder labeled `G6PD_re_...`. It is an evaluation variant: nothing in the
package deploys it.

## 11. Absolute-scale fitting (G6PD)

The default fit is **relative**: each source figure floats its own overall rate
scale (a per-figure mean is divided out), so the fit is driven by the *shape* of
each curve, not its absolute height. That is the right choice for a corpus pooled
from many papers with different enzyme amounts and assay calibrations — but it
also means structurally different rate laws can fit equally well, because the one
thing the corpus does not constrain is the absolute magnitude.

**Absolute-scale mode** (`scale=:absolute`, G6PD only) removes that per-figure
freedom. It uses an *uncentered* loss, so the relative magnitudes *between*
conditions become discriminating signal — which helps tell the candidate dead-end
laws apart — and it makes the enzyme turnover **`kcat`** a fitted quantity
(reported in s⁻¹). Use it on a **single-scale, forward-only** dataset (one
purification, no product/reverse rows), not on the mixed literature corpus.

**Required column.** Absolute mode needs each row's enzyme concentration, read
from a **`[G6PD] (nM)`** column (nanomolar; converted to Molar on import). It
enters the prediction as a linear prefactor (`rate = [G6PD] · kcat · f`). A run
without a finite `[G6PD] (nM)` column is rejected with an error naming the column.
Every other column is the same canonical schema as [§5](#5-run-on-your-own-data).

**Pinning the reverse constants (`pins`).** A forward-only dataset cannot
determine the reverse/degenerate constants, so you pin them explicitly with the
`pins` keyword — a `Dict` of coordinate ⇒ **log10** value. Pin them to the
data-determined values from a prior *relative* fit on the mixed corpus (which does
see the literature reverse rows). Each key is checked against the law's
coordinates, so a typo errors rather than silently doing nothing.

Run the fit as a manual **escalation ladder** at `mode1` (forward inhibition
constants left free, so the `pins` you pass are the only clamps and each rung is
honest):

```julia
using FitRateEquation

# Ladder — add one pin per rung; values are log10(M) from a prior relative fit.
# rung 1: nothing pinned
fit_consensus_equation(:g6pd; scale=:absolute, anchor_reverse=false,
    data_csv="my_single_scale_forward.csv")

# rung 2: + 6PGL binding (K_PGLn)
fit_consensus_equation(:g6pd; scale=:absolute, anchor_reverse=false,
    data_csv="my_single_scale_forward.csv",
    pins=Dict(:Kd_6PGLn => log10(2.1e-4)))

# rung 3: + reverse NADPH constant
fit_consensus_equation(:g6pd; scale=:absolute, anchor_reverse=false,
    data_csv="my_single_scale_forward.csv",
    pins=Dict(:Kd_6PGLn => log10(2.1e-4), :Km_NADPH_rev => log10(3.9e-6)))

# rung 4: + forward dead-end Ki_NADPH
fit_consensus_equation(:g6pd; scale=:absolute, anchor_reverse=false,
    data_csv="my_single_scale_forward.csv",
    pins=Dict(:Kd_6PGLn => log10(2.1e-4), :Km_NADPH_rev => log10(3.9e-6),
              :Ki_NADPH => log10(1.5e-5)))
```

(There is no separate `Ki_6PGLn` — 6-phosphogluconolactone release is
rapid-equilibrium, so its dissociation constant `Kd_6PGLn` *is* its
product-inhibition constant. `Km_NADPH_rev` is the reverse NADPH constant.)

**Reading the result.** `report.md` records `scale = absolute`, the fitted
`kcat`, and a verdict against the **150–250 s⁻¹** literature band (`in-band` vs
`OUT OF BAND`) — a check, never a clamp, so a fit outside the band is stated, not
hidden. `macro_constants.csv` carries a classified `kcat` row, and the plotter
draws absolute predicted-vs-measured rates. The `--scale absolute` flag runs the
same fit from the [command line](#8-command-line).

## 12. Going deeper

This README covers everyday use. For the full model details — the exact rate
equation being fit, what's held fixed versus what's fit from data, the
per-enzyme reaction mechanisms, and the reasoning behind them — see
[`AGENTS.md`](AGENTS.md).
