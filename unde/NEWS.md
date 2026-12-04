# unde 0.15.0

- New `sa_harmonize()`: harmonized detection limits and uncertainties across known method
  changes (one MDL per species, the largest of the period medians, for censoring and in the
  uncertainty; one relative uncertainty per species). Before in the case-study scripts only.
- New `sa_trend_check()`: trends (and steps at known dates) of the factors against those of
  the measured species they carry, with the mean absolute difference.
- `sa_tsa()` accepts an `sa_data` (measured species); new `tsa_species()`.
- Startup message no longer refers to an article not yet published.

# unde 0.14.1

- Fixed: `sa_factor_index()` left out four criteria (Q decrease / expected decrease, the same
  for one more factor, residuals beyond +-3, largest residual SD): a comment in 0.14.0 had
  swallowed them, and they were shown as "not computed". Indexes computed with 0.14.0 should be
  recomputed (`sa_factor_index()` on the saved exploration, no new runs needed).
- Fixed: log-scale axes of `plot_profiles()` and `plot_pmf5_comparison()` labelled small
  concentrations as 0; labels now keep two significant digits. The lower end of the
  profile axis is now at most five decades below the largest value, so that elements left
  near zero by the multiplicative updates no longer compress the scale; the same in
  `plot_bootstrap()` and `plot_disp()`.

# unde 0.14.0

- `sa_tsa()`: new `breaks` argument, steps at known dates (a change of laboratory or method,
  an intervention, a closure). On the deseasonalized monthly means: a smooth trend (natural
  spline) plus a level change at each date, so that a curved trend is not taken for a step,
  with AR errors (maximum likelihood); a placebo p-value compares the step with those at every
  other month. In simulations with no step it is significant in 5-7% of the series at the 5%
  level, while a linear trend plus step took curvature for steps. The summary gains the step
  in % with its interval, model and placebo p-values, and the trend net of the steps.
- New `tsa_dn_check()`: for DN-PMF, reports the ventilation coefficient (VC) annual cycle and
  trend and how many factors peak within a month of the VC maximum. On a log scale the
  dilution-removed trend is the ambient trend plus the VC trend, and the dilution-removed
  annual cycle is the ambient cycle times the VC cycle: where the VC cycle is strong (max/min > 3)
  or more factors peak with the VC than expected by chance (binomial test), the seasonality
  reflects the VC rather than the emissions.
  `sa_tsa(type = "emission")` runs it, warns when the seasonality is flagged, returns it as
  `dn_check` and adds `peak_at_vc_peak` to the summary.
- `sa_tsa()`: a failed GAM fit no longer stops the analysis (warning, other results kept).
- Composite index: when the expected Q is not positive (too many factors for the data) the
  Q/Qexp criterion gets the worst score instead of a NaN warning.

# unde 0.13.0

- `download_meteo()`: new `model` argument, default "era5". The Open-Meteo default mixes ERA5 and,
  from 2017, the 9-km ECMWF IFS analysis, which creates a step in the boundary layer height and
  spurious DN-PMF trends.
- `sa_evls()`: default `disp_sigma = "half"`, the conversion whose intervals were closest to
  the nominal coverage in the synthetic benchmark.
- `sa_tsa()` also handles sparse sampling (one sample every 3 or 6 days): trend and annual
  cycle from monthly means, weekly cycle from the residuals.
- The package is renamed unde (formerly esatr). Licence unchanged: Apache-2.0.
- Composite index: the KS share is no longer a default criterion; thresholds checked on the
  synthetic benchmark and the EPA example datasets.

# unde 0.12.0

- `resid_structure()` and `resid_autocorr()`: cross-correlation (Marchenko-Pastur edge) and
  temporal autocorrelation (lag-1/2 ACF, Ljung-Box) of the scaled residuals; both added to
  the `sa_explore_factors()` table.
- `sa_factor_index()`, `factor_index_criteria()` and `plot_factor_index()`: composite index
  I(p) with declared thresholds, traffic lights, user family weights and robustness to the
  weights. Fit criteria look at both sides of p: the decrease of Q from p-1 and to p+1, each
  divided by the decrease of Qexp (about 1 when a factor only fits noise). The KS share is
  not a default criterion (uninformative on real data).
- `sa_tsa()`, `tsa_contributions()` and `plot_tsa()`: time-series analysis of the
  contributions (MSTL decomposition, Sen trend with block-bootstrap interval and corrected
  Mann-Kendall test, seasonal strength, weekend effect, optional GAM trend and PMF
  uncertainty from the bootstrap).

# unde 0.11.1

- PMF-EVLS (`sa_evls()`), DN-PMF, rolling PMF, MDL estimation from data, uncertainty from
  MDL and error fraction, comparison with EPA PMF 5.0 outputs, factor-number exploration
  with twice cross-validation.
