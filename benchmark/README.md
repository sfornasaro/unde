# Synthetic benchmark for unde

Ground-truth synthetic datasets and metrics used to evaluate the methods in unde:
choice of the number of factors (composite index), base PMF, PMF-EVLS uncertainty,
dispersion-normalized PMF (DN-PMF) and rolling PMF. This folder is not part of the
package; it needs unde (installed from `../unde` by `Rscript setup.R`, which also installs
ggplot2, clue and the other packages used here).

```
Rscript run_benchmark.R quick      # checks the pipeline: 2 replicates, light settings
Rscript run_benchmark.R full 8     # paper settings: 20 replicates, 8 cores (Mac/Linux)
Rscript report.R full              # summary tables (summary_*.csv) and figures
```

Further experiments used in the article (results in `results/`):

```
Rscript run_evls.R 10 8            # coverage of EVLS intervals by way of deriving the SD (evls/evls_coverage.csv)
Rscript run_steps.R 100 8          # calibration of the step test (steps_summary.csv)
Rscript run_trendtests.R 200 8     # false positives and power of the trend tests (trendtests_summary.csv)
```

Each replicate is saved as soon as it ends (`results/<mode>/job_*.rds`), so an interrupted
run resumes where it stopped. On Windows the replicates run one at a time.

## Data (`R/generate.R`)

Five sources (traffic, biomass burning, secondary sulfate, crustal dust, marine/industrial),
18 species plus total mass (PM), real dates. Species cover 70% of the source mass.

| Element | Setting |
|---|---|
| Source activity | seasonal and weekly cycles, a 16-day biomass episode, source-specific lognormal AR(1) variability (log SD 0.35) |
| Dilution | ventilation coefficient VC = PBLH × wind; receptor contributions G = E / VC (or E / mean VC without dilution) |
| Profile drift | biomass Levoglucosan/OC seasonal (±25%); traffic EC −30% and Cu, Zn +22% over the series |
| Measurement | 8% relative error plus 0.5 MDL; 3% positive outliers; values below MDL replaced by MDL/2 |
| Uncertainty given to the model | from the observed data with MDL and error fraction 10% (`uncertainty_from_mdl`, PMF5 equation) |
| Observed VC | true VC with ±30% multiplicative error (log SD 0.3) |
| Hourly scenario | October–January, diurnal cycles of emissions and boundary layer |

Scenarios (`run_benchmark.R`): `base`, `dilution`, `drift`, `dilution+drift` (3 years, daily)
and `hourly drift` (4 months, hourly).

## Pipeline (`R/pipeline.R`)

1. `sa_explore_factors()` for 3–7 factors (bootstrap, DISP, twice cross-validation in
   `full`) and `sa_factor_index()`: is 5 selected, or within the equivalent set?
2. Base PMF with 5 factors: profiles and mass contributions against the truth.
3. `sa_evls()` with profile uncertainties from DISP: coverage of the true contributions by
   ±1 and ±2 SD.
4. DN-PMF with the true and the noisy VC: receptor contributions and dilution-free
   (emission-related) contributions, against conventional PMF.
5. `sa_rolling()` anchored (a = 0.2) and free, default windows (365/30 days daily,
   14/1 days hourly): each window profile against the true profile of that window, and
   against the static PMF profile.

## Metrics (`R/metrics.R`)

- Factors matched to sources by the Hungarian algorithm on profile cosine similarity.
- Profiles as mass fractions of the source (species / PM): cosine, SID and PD
  (Belis et al. 2015; CEN/TS 17458), with the JRC acceptance criteria SID < 1, PD < 0.4.
- Contributions in mass (W × H[, PM]): RMSE, MAE, bias and normalized RMSE (% of the
  true mean), r².
- Intervals: empirical coverage at ±1 and ±2 SD, median relative SD.

## Changes from the original script (`original_benchmark_per_app.R`)

Real dates; switches for dilution and drift; traffic trend drift; total mass variable;
uncertainties computed from the observed data and MDL rather than from the noise-free
matrix; noisy VC; source-specific variability (without it the activities followed the
seasonal cycle almost only, were collinear, |r| ≈ 0.9, and no method could separate
crustal dust from sulfate); optimal instead of greedy matching; mass contributions;
SID and PD; factorial scenarios with replicates; the pipeline with unde functions.
