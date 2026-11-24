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
