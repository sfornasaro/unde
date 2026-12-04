# unde <img src="man/figures/logo.png" align="right" height="139" alt="unde logo" />

R port of the source apportionment engine of the EPA **Environmental Source
Apportionment Toolkit** ([ESAT](https://github.com/quanted/esat)), the
open-source replacement of EPA PMF 5.0, extended with the PMF5 error estimation
methods. This is the computational core of a future offline Shiny application.

Status: **0.5.0** — base engine, error estimation (BS, DISP, BS-DISP, also on constrained
models), constrained runs, Fpeak, EPA PMF data-preparation options, diagnostics and plots. The Shiny application is
the separate package `undeapp`.

## Method changes at known dates

`LabChange_*.csv` (in `inst/extdata`) is a synthetic record with a simulated laboratory
change on 2015-11-20: MDLs of several elements rise 2-12 fold and the reported
uncertainties grow, while the concentrations do not change.

```r
ex  <- function(f) system.file("extdata", f, package = "unde")
d   <- sa_data(ex("LabChange_con.csv"), ex("LabChange_unc.csv"), index_col = "Date")  # as reported
h   <- sa_harmonize(d, ex("LabChange_mdl.csv"), breaks = "2015-11-20")              # one MDL, one r per species
h$harmonized
m   <- best_model(sa_batch(sa_replace_missing(h), factors = 7, models = 20, seed = 1))
sa_tsa(m, breaks = "2015-11-20")                         # steps of the factors at the known date
sa_trend_check(m, d, breaks = "2015-11-20")              # factor trends against the measured species
```

## Example

```r
library(unde)
d <- sa_data(system.file("extdata", "Dataset-Baltimore_con.txt", package = "unde"),
             system.file("extdata", "Dataset-Baltimore_unc.txt", package = "unde"),
             index_col = "Date")
d <- set_category(d, "Sodium Ion", "weak")
d <- set_category(d, "Selenium", "bad")

b <- sa_batch(d, factors = 6, models = 20, seed = 42, cores = 4)
m <- sa_polish(best_model(b))       # to the true minimum, normalized as EPA PMF

bs  <- sa_bootstrap(m, n = 100, cores = 4)               # block size: Politis-White
dsp <- sa_disp(m, cores = 4)                             # PMF5 DISP, dQmax 4/8/16/32
bsd <- sa_bsdisp(m, bootstrap = bs, features = c("Sulfate", "Iron"), cores = 4)
dsp$intervals                       # min/max of every profile element per dQmax

# constrained run (EPA PMF semantics)
cs <- rbind(constraint("pull_down", "F", "Factor 1", "Sulfate"),           # soft, 0.5 % dQ
            constraint("set_zero",  "F", "Factor 5", "Iron"),              # hard
            constraint("pull_up",   "F", "Factor 2", "Iron", dQ_pct = 0.3))
cm <- sa_constrain(m, cs, expressions = "[Factor 4|Zinc] - 0.5*[Factor 4|Iron] = 0")

# Fpeak rotations
fp <- sa_fpeak(m, fpeak = c(-5, -1, 1, 5))
fpeak_model(fp, 1)                  # an Fpeak run as a model for BS/DISP
```

## Functions

| Function | Origin |
|---|---|
| `sa_data()`, `set_category()`, `sa_matrices()` | ESAT `DataHandler` |
| `sa_initialize()`, `sa_run()` (`ls-nmf`, `ws-nmf`) | ESAT `SA` (Rust engine) |
| `sa_batch()`, `best_model()` | ESAT `BatchSA` |
| `q_true()`, `q_robust()`, `q_factor()` | ESAT `metrics` |
| `optimal_block_length()` | Politis-White / Patton, as `recombinator` used by ESAT |
| `sa_bootstrap()`, `map_factors()` | ESAT `Bootstrap` (with fixes, see below) |
| `sa_disp(method = "esat")` | ESAT `Displacement` |
| `sa_disp(method = "pmf5")` | new, Paatero et al. (2014) |
| `sa_bsdisp()` | new, Paatero et al. (2014) |
| `sa_run(method = "als-nnls")`, `sa_polish()`, `sa_normalize()` | new |
| `constraint()`, `parse_expression()`, `sa_constrain()` | new, EPA PMF 5.0 semantics (ESAT expression syntax accepted) |
| `sa_fpeak()`, `fpeak_model()` | new |
| `uncertainty_from_mdl()`, `sa_replace_missing()`, `set_total()`, `set_extra_uncertainty()` | EPA PMF 5.0 data options |
| `sa_diagnostics()`, `q_expected()`, `factor_contributions()`, `label_factors()`, `tidy_model()` | diagnostics and tables |
| `sa_explore_factors()`, `explore_model()` | new: fit, stability and genealogy indicators for a range of numbers of factors |
| `sa_cv_factors()` | new: twice cross-validation (Zeng, Xia & Zhang 2019) |
| `plot_explore()`, `plot_genealogy()`, `plot_cv()` | plots for the choice of the number of factors |
| `plot_profiles()`, `plot_contributions()`, `plot_factor_shares()`, `plot_fingerprint()`, `plot_gspace()`, `plot_residuals()`, `plot_obs_pred()`, `plot_q_runs()`, `plot_sn()`, `plot_species_ts()`, `plot_bootstrap()`, `plot_disp()`, `plot_compare_profiles()`, `plot_fpeak()` | ggplot2 plots |

## Validation against ESAT

Reference outputs are generated from the original ESAT code (Python and compiled
Rust) by `tools/make_fixtures.py` and `tools/make_fixtures_error.py`:

* species metrics, single LS-NMF/WS-NMF updates, losses: identical;
* 3000-iteration trajectory: Q identical to ESAT's float64 reference within 1e-14;
  differences from the float32 Rust engine are exactly float32 rounding;
* Politis-White block length: identical to `recombinator` (1e-10);
* factor mapping, bootstrap mapping table, Q(robust) percentiles and per-factor
  bootstrap statistics: identical;
* DISP (`method = "esat"`): displaced values, dQ, percentages, concentrations and
  number of search steps identical for all 96 searches of the test case.

New components are tested on properties: KKT conditions of LM and ALS solutions,
targets reached by DISP, intervals bracketing the base and growing with dQmax,
DISP intervals containing the true profiles of synthetic data.

## PMF5 DISP vs ESAT DISP

ESAT displaces a profile element keeping W and the rest of H **frozen**: its
intervals measure a one-dimensional sensitivity, not rotational ambiguity. In
PMF5 (Paatero et al. 2014) the element is held at the displaced value while the
**whole solution is re-fitted**, with every contribution column kept at mean 1.
`method = "pmf5"` implements the latter with a projected Levenberg-Marquardt
solver (W eliminated exactly by Schur complement, normalization as a Lagrange
constraint), following a continuous path from the base solution. Intervals are
reported for all elements (active and passive), swaps are detected on the
contributions, and a relative Q decrease above 1 % invalidates the run.
Timing on Baltimore (6 factors, 25 species): ~35 s per species on 2 cores.

## Plots

ggplot2, with a fixed-order categorical palette checked for colour-vision
deficiencies (8 slots; with more factors, small multiples are used). One y axis per
panel: the EPA PMF profile chart (log concentration and % of species on two axes) is
drawn as two aligned panels. Time series break at sampling gaps.

## Number of factors

`sa_explore_factors(data, factors = 3:8)` repeats, for each number of factors, the base
runs (the best one polished to its minimum), the bootstrap and DISP, and returns one row of
indicators per number of factors:

- fit: Q(robust)/Qexp and the decrease of Q(robust) from p-1 factors; IM and IS (Lee et al.
  1999: maximum over species of the mean and of the SD of the scaled residuals); % of scaled
  residuals beyond ±3; species failing the KS normality test; observed/predicted r²;
- structure left in the residuals (winsorized at ±4): cross-correlation between species
  (`resid_structure()`: largest eigenvalue of their correlation matrix over the
  Marchenko-Pastur edge expected for noise) and temporal autocorrelation
  (`resid_autocorr()`: lag-1/2 ACF and Ljung-Box test per species, computed only between
  samples truly one or two sampling intervals apart, so gaps are not bridged). A missing
  factor that is persistent in time leaves autocorrelated residuals; one that co-varies
  several species leaves cross-correlated residuals;
- stability of the base runs: % of runs at the same minimum, profile reproducibility across runs;
- bootstrap: lowest mapping %, factors below the threshold, unmapped %;
- DISP: % swaps at the smallest dQmax, largest decrease of Q;
- genealogy: the most similar parent factor in the p-1 solution (`plot_genealogy()`): a
  factor that splits in two is a sign of overfitting when the children are not
  interpretable, a solution that reorganizes is a sign of instability;
- optionally the twice cross-validation error (`cv = TRUE`, `sa_cv_factors()`): fit H on
  part of the samples, then for each held-out sample and species predict the value from the
  other species of the same sample (Zeng, Xia & Zhang 2019). It is an independent,
  predictive criterion and suggests the minimum and the one-standard-error choice.

Flags mark values beyond thresholds; they are warnings to examine, not an automatic choice.

`sa_factor_index(x, weights)` combines the indicators in a composite index I(p) in [0, 1].
Each criterion (`factor_index_criteria()`, editable) has a declared green and red threshold:
score 1 beyond green, 0 beyond red, linear in between, shown as a traffic light. Scores
are averaged within five families (fit, residuals, stability, structure, cross-validation)
and the families combined with user weights; missing criteria are left out and the weights
renormalized. The fit gain is the decrease of Q(robust) from p-1 divided by the decrease of
Qexp, so it is about 1 when the extra factor only fits noise; the same ratio from p to p+1
checks that one more factor would not explain real structure (explore one factor beyond the
plausible range: at the edges these two are unknown and scored 0.5). The residual criteria are
relative to the best p, since near-duplicate species keep some correlation at any p. The
robustness of the choice is the share of random weight draws (Dirichlet around the chosen
weights) won by each p; values of I within 0.03 of the best are marked equivalent.
`plot_factor_index(fi, "lights")` shows why a p is preferred (e.g. correlated residuals at
p-1, DISP swaps or splitting at p+1). The thresholds are a starting point, not a standard.

## Rolling PMF (time-dependent profiles)

`sa_rolling(data, reference)` runs PMF on a window moving along the series (Canonaco et al.
2021), with the number of factors of a reference solution. Default windows from the
sampling interval (`rolling_defaults()`: 14 days / step 1 for sub-daily data, 365 / 30 days
for daily data, 730 / 60 for sparser data). By default every factor is anchored to the
reference profile within +-a (a-value, default 0.2) on a scale that does not depend on the
contributions; without anchors factors are only matched afterwards. Windows where a
factor's profile r2 with the reference is below `min_r2` are rejected. Each sample gets the
mean and SD of its contributions over the windows; `plot_rolling()` shows profiles in time
(ratio to the reference) and contributions. On simulated daily data with a drifting
profile the anchored solution follows the drift within the a-value band; without anchors
the drift is visible but much noisier.

## Uncertainty of the contributions (PMF-EVLS)

`sa_evls(model, disp = ...)` re-solves every sample with the PMF profiles and their
uncertainties by effective variance least squares (Watson et al. 1984), giving each
contribution a standard error that includes measurement and profile uncertainty.
Method: Chen et al. (2025, ACS ES&T Air 2, 3045-3053); `evls_cmb()` is a port of the
R code of Dai and Hopke (2025, Zenodo doi:10.5281/zenodo.17767035), same results to 1e-13. Profile
uncertainties from DISP or BS-DISP (half-width at dQmax / sqrt(dQmax), or the half-width as
in Diémoz et al. 2026, AMT 19, 3625-3665) or from the bootstrap SD; on simulated data +-2 SE covered the true contributions in ~90% of cases with DISP and
~70% with the bootstrap, which misses most of the rotational ambiguity. The uncertainty of
mean contributions is given for independent samples (lower bound) and for fully correlated
profile errors (upper bound). `plot_evls()` draws time series with +-1 SE bands and means.

## Dispersion normalized PMF (DN-PMF)

`sa_dispersion_normalize(data, vc)` multiplies concentrations and uncertainties of each
sample by VC / mean(VC), with VC = mixing layer height x wind speed (Dai et al. 2020,
Environ. Sci. Technol. 54, 9917-9927), to reduce dilution effects. `sample_vc()` averages
hourly VC over each sampling period; `download_meteo()` gets hourly ERA5 boundary layer
height and wind from Open-Meteo (internet needed; CC BY 4.0). Models fitted on normalized
data keep the factors (`is_dn()`); `ambient_contributions()` converts the contributions back
to ambient units. `compare_models()` and `plot_compare_models()` compare two models (e.g.
conventional PMF and DN-PMF): matched factors, species apportionment, time series, diel and
seasonal cycles.

## Detection limits from the data

When MDLs are not available, `estimate_mdl()` estimates them from the concentrations
(the MDL is a property of the method: use the laboratory or network value when available).
Methods, in order of preference: censored values ("<x", or a fixed value substituted for the
values below the MDL); 3 sigma of the noise of consecutive differences at low
concentrations (data with intervals up to 3 h; tends to overestimate); recording
resolution (lower bound); 1st percentile of the positive values. `replace_censored()`
replaces "<x" values with half the limit.

## Comparison with EPA PMF 5.0

`read_pmf5()` reads the output files of a PMF5 analysis (`_base.xlsx`, `_diagnostics.xlsx`,
`_BaseErrorEstimationSummary.xlsx`, `_DISPres1-4.txt`); `pmf5_model()` turns the PMF5 base
solution into an unde model (to recompute Q and run the unde error estimation from the
same solution); `compare_pmf5()` and `plot_compare_pmf5()` compare Q, profiles,
contributions and BS/DISP intervals.

Two PMF5 behaviours found by comparing with real PMF5 output and reproduced as options:
- with an equation-based uncertainty file, PMF5 used sqrt((EF x)^2 + (0.5 MDL)^2) also for
  values below the MDL (the user guide says 5/6 MDL): `uncertainty_from_mdl(below_mdl = "equation")`;
- PMF5 lets normalized contributions go down to -0.2: models from `pmf5_model()` carry
  `g_lower = -0.2`, used by DISP. With it, unde DISP intervals match PMF5 (median width
  ratio 0.97-1.03 on the test dataset); DISP is much slower with this bound.

## Constrained runs

As in EPA PMF 5.0, every model is normalized (mean of each contribution column = 1).
Hard constraints ("set to zero", "set to base value", "define limits") are exact
bounds with no limit on Q. Soft constraints ("pull down/up maximally", "pull to
value", expressions) each have their own dQ limit, in % of the base Q(robust)
(default 0.5 %). Each soft constraint is calibrated alone (with the hard ones): its
strength is found by a monotone 1-D search so that it raises Q by its limit; all
constraints are then applied together and the total dQ and % dQ(robust) are reported.
Statuses: `dQ limit`, `reached` (pull to value / expression satisfied first),
`bound` (element pulled to 0), `jump` (the problem is not convex: Q jumps across the
limit as the solution changes basin; the strongest pull below the limit is kept).
Expressions are accepted in EPA PMF form (`"[Factor 2|Fe] - 60*[Factor 2|Mn] = 0"`) and
in ESAT form (`"(1*[factor:1|feature:6])-(0.5*[factor:1|feature:7])=0,250"`).

Error estimation of a constrained model keeps the constraints: bootstrap resamples are
fitted with the same hard bounds and soft pulls (calibrated strengths), starting from the
constrained profiles; DISP and BS-DISP re-fits keep them too, elements held by a hard
constraint are not displaced, elements with limits are displaced within them, and dQ is
measured on the constrained objective. Soft constraints on contributions (G) are not
applied to bootstrap resamples, which may repeat or omit their samples.

Speed: the soft constraints are calibrated independently (in parallel with `cores`), with
a fit tolerance proportional to the smallest dQ limit. On Baltimore (6 factors, 3 soft and
1 hard constraint) a constrained run takes about 40 s on one core.

Solver: projected Levenberg-Marquardt with bounds, exact normalization constraints
(Lagrange multipliers), auxiliary equations through the Woodbury identity, and a
projected-gradient stationarity test.

ESAT's `constrained.py` was not ported: it is a heuristic (per-iteration single-element
target searches with W/H frozen, then one multiplicative update) that deviates from
EPA PMF, and it has defects: "pull to value" moves away from the current value when
the limit is exceeded; "define limits" adds the current value again when the element
is within limits and increases it when above the maximum; search tolerance of 100
Q units; wrong index validation for contribution constraints; expressions solved as
`A x = B` with `B` the sum of current element values.

## Fpeak

Positive Fpeak sharpens the profiles and smears the contributions; negative the
reverse (EPA PMF 5.0 User Guide). Implemented as described for ME-2: profile rows
held normalized and a linear term on the contribution sums (`-phi * c * sum(G)`).
The rotation is summarized by `T = (G0'G0)^-1 G0'G`. The strength scale is specific to
unde (PMF2 and ME-2 strengths are not comparable with each other either): select
Fpeak values by their dQ (EPA PMF: dQ < 5 % of the base Q(robust) is acceptable).
On Baltimore, `kappa = 0.03` and Fpeak in [-5, 5] give dQ of the order of a few %.

## Issues found in ESAT during the port

1. **Memory order bug in the Rust engine**: V, U and weights are built with the
   column-major `nalgebra::from_vec` from numpy buffers. Correct with
   Fortran-ordered arrays (pandas via `DataHandler`), silently wrong with
   C-ordered numpy arrays (Q ≈ 7.5e9 instead of ≈ 3e4 on Baltimore).
2. **Robust mode is never applied in the fit**: Q(robust) is reported and used to
   pick the best model, but the update weights never change
   (`robust_fit = TRUE` here implements it).
3. **Convergence stops well above the minimum**: dQ < 0.1 over 100 iterations is
   met by multiplicative updates while Q is still tens of units above the
   minimum (Baltimore: 16,540 → 16,436 after `sa_polish`), which makes a DISP
   with dQmax = 4 meaningless.
4. **Bootstrap**: the last block can never be drawn (`high = M - 1` is
   exclusive); profile statistics use the factor index instead of the mapping;
   random initial W lets the first update permute the factors.
5. **DISP/BS-DISP**: swap table rows labelled in reverse order of dQmax;
   Q drops kept only when negative (sign inverted); in BS-DISP `profile_min` is
   taken from the profile column instead of the minimum.
6. **Missing values**: rows are kept unless both tables are missing, and the
   model then refuses to start.

## License

Apache License 2.0. Derived from ESAT (U.S. EPA), see `inst/NOTICE`.

## Time-series analysis of the contributions

`sa_tsa(model, type = "mass", total = "PM", gam = TRUE, bootstrap = bs)` analyses the
daily contributions of each factor on a logarithmic scale:

- decomposition by multiple seasonal STL (trend, annual and weekly cycles, remainder;
  missing days filled for the decomposition only);
- trend: Sen's slope of the deseasonalized monthly means in % per year, with a
  moving-block bootstrap interval and the Mann-Kendall test corrected for autocorrelation
  (Hamed and Rao 1998); the classic tests on daily values are reported for comparison;
- seasonality: strength of the annual and weekly components (Wang et al. 2006), max/min of
  the annual cycle, peak month, weekend effect, Kruskal-Wallis and Wilcoxon tests;
- optional GAM trend with AR(1) errors (mgcv), showing the periods of significant change;
- optional PMF uncertainty: the trend recomputed with the contributions refitted to the
  profiles of each bootstrap run.

Daily (or finer) data are decomposed by MSTL; with sparse sampling, such as one sample every
3 or 6 days in speciation networks, trend and annual cycle come from the monthly means and
the weekly cycle from the residuals. `type = "emission"` uses the dilution-free contributions of a dispersion-normalized model.
`plot_tsa()` draws the decomposition, the cycles, the GAM trend and a summary of the trends.
