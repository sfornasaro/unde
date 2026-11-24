# Case study: U.S. Chemical Speciation Network (CSN)

Full unde pipeline on public PM2.5 speciation data: number of factors (composite index),
base PMF, bootstrap and DISP, PMF-EVLS, time-series analysis of the contributions
(corrected tests, GAM trend, PMF uncertainty), DN-PMF with ERA5 meteorology, and anchored
rolling PMF.

## Requirements

R packages: unde (>= 0.13.0), data.table, clue, mgcv, ggplot2, jsonlite.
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
