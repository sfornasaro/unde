# Case study: U.S. Chemical Speciation Network (CSN)

Full unde pipeline on public PM2.5 speciation data: number of factors (composite index),
base PMF, bootstrap and DISP, PMF-EVLS, time-series analysis of the contributions
(corrected tests, GAM trend, PMF uncertainty), DN-PMF with ERA5 meteorology, and anchored
rolling PMF.

## Requirements

R packages: unde (>= 0.15.0), data.table, clue, mgcv, ggplot2, jsonlite.
Command-line tools: `unzip` and `awk` (present on macOS and Linux). Internet access.
About 2–3 GB of free disk space for the data.

```r
install.packages(c("data.table", "clue", "mgcv", "ggplot2", "jsonlite"))
```

## Step 1: choose the sites

```
Rscript run_csn.R sites 2010 2019
```

Downloads the CSN files of the period (FED, CIRA; about 0.5 GB per 5 years) and the
AirData site metadata, and writes `csn_sites.csv`: sites ranked by number of sample days,
with name, city, state and coordinates. A site sampled every 3 days for 10 years has
about 1200 days (coverage 100%).

## Step 2: run the pipeline

```
caffeinate -i Rscript run_csn.R run 240053001 170310076 --cores 6
```

(`caffeinate -i` keeps the Mac awake; omit it on Linux.) Options: `--years 2010 2019`,
`--factors 4 10`. Each site takes several hours: the exploration of the number of
factors (with DISP and cross-validation) is the slowest step. Every stage is saved as it
ends, so an interrupted run resumes.

## Outputs (`results/<site>/`)

| File | Content |
|---|---|
| `log.txt` | stages, times, choices (species, number of factors) |
| `species.csv` | species used, category (strong/weak/bad), S/N, % below MDL |
| `factor_index.csv`, `fig_factor_*.png` | composite index and traffic lights |
| `profiles.csv`, `fig_profiles.png` | profiles of the base model (labels from the dominant species) |
| `trends.csv`, `fig_trends.png` | trend of each factor: receptor PMF vs DN-PMF, corrected vs classic test |
| `fig_rolling.png` | anchored rolling PMF profiles |
| `*.rds` | all intermediate results (unde objects) |

`results/all_sites_trends.csv` gathers the trends of all sites, and the console shows how
often the significance of a trend changes between the classic and the corrected test,
and between receptor PMF and DN-PMF.

## Choices (in `csn_functions.R`, `default_config()`)

- Period 2010–2019: after the change of the CSN carbon method (IMPROVE_A, 2007–2009) and
  before COVID-19.
- One sampler (POC) per parameter; carbon fractions, alternative carbon methods and
  sampler channels excluded; species with valid values on at least 75% of the days.
- Uncertainty: reported uncertainty + MDL/3; below MDL: MDL/2 with uncertainty 5/6 MDL
  (Polissar et al. 1998); missing values: median with 4 × median (EPA PMF 5.0).
- S/N < 0.5: bad; 0.5–1 or more than 50% below MDL: weak; PM2.5 mass: total variable.
- Number of factors: the highest composite index (override with `factors_override`).
- DN-PMF: daily mean ventilation coefficient (ERA5 boundary layer height × 10 m wind,
  Open-Meteo) on the local date of each 24-h sample.

Data sources: FED, Federal Land Manager Environmental Database, CIRA, Colorado State
University (https://views.cira.colostate.edu/fed/); U.S. EPA Air Quality System;
meteorology by Open-Meteo.com (ERA5, Hersbach et al. 2020), CC BY 4.0.


## Two laboratory changes (2015-11-20 and 2018-10-01)

Ions were analysed by the DRI laboratory from November 2015 to September 2018; in October
2018 ions returned to RTI, carbon moved to Sunset analyzers and the XRF protocol changed
(Kaur et al. 2024; Zhang et al. 2025). `default_config()$breaks` now holds both dates: the
step test reports `step1_*` and `step2_*`, and the harmonization uses the three periods.

Quick check on the runs already done (no new PMF):

    Rscript check_steps_species.R results          # measured species, standard data
    Rscript check_steps_species.R results_final    # measured species, final data
    Rscript check_steps_factors.R results          # factors, standard runs
    Rscript check_steps_factors.R results_final final

## Kaur et al. (2024) corrections (option --kaur)

Concentration corrections from collocated IMPROVE sites (Kaur et al. 2024, Aerosol Sci.
Technol. 58:1318, Table S5), applied by concentration bin: sulfate, nitrate (up to 5 ug/m3)
and ammonium of the DRI period (2015-11-20 to 2018-09-30), EC of the Sunset period (from
2018-10-01). The uncertainty is scaled by the same slope. The bin factors are used, not the
linear-spline refinement of the main paper. Robustness runs:

    Rscript run_csn.R run 360810124 010730023 060658001 482011039 490353006 550270001 --cores 6 --results results_kaur --kaur
    Rscript run_csn.R run 360810124 010730023 060658001 482011039 490353006 550270001 --cores 6 --results results_kaur_harm --kaur --harmonize
    Rscript check_steps_factors.R results_kaur final
    Rscript check_steps_factors.R results_kaur_harm final

## S/N and collinearity by period

    Rscript tracer_sn_periods.R [results_standard] [results_final]

Computes, for each site, treatment and period separated by the laboratory changes
(before 20 Nov 2015; to 30 Sep 2018; from 1 Oct 2018), the S/N of each species as in
EPA PMF 5.0 and ESAT and its largest R² with another species used in the fit, writes
`paper_data/tracer_sn_periods.csv`, adds the columns `sn_p1-3` and `r2max_p1-3` to
`paper_data/Table_S5_species.csv` and prints the tracers whose S/N fell below 3 after the
change (criteria of Dinh et al., Atmos. Meas. Tech. 18, 6817-6833, 2025).
