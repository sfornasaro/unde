# undeapp <img src="man/figures/logo.png" align="right" height="139" alt="unde logo" />

Offline Shiny application for receptor-model source apportionment, built on the
[unde](../unde) engine, with the workflow of EPA PMF 5.0. Interface in English
(default) or Italian. License: Apache 2.0, like the engine `unde`.

## Install and start

Pre-compiled packages for Windows, macOS and Linux (no compiler needed) are built by
[R-universe](https://sfornasaro.r-universe.dev):

```r
install.packages("undeapp",
  repos = c("https://sfornasaro.r-universe.dev", "https://cloud.r-project.org"))

undeapp::run_app()            # English
undeapp::run_app(lang = "it") # Italian
```

From the source packages instead (unde contains C++: on Windows this needs Rtools, on
macOS the Xcode command-line tools):

```r
install.packages(c("Rcpp", "RcppArmadillo", "ggplot2", "patchwork", "scales", "rlang",
                   "shiny", "bslib", "DT", "plotly", "readxl", "writexl", "callr", "httpuv", "later"))
install.packages("unde_0.15.0.tar.gz", repos = NULL, type = "source")
install.packages("undeapp_0.14.0.tar.gz", repos = NULL, type = "source")
```

### Desktop icon

```r
undeapp::create_shortcut()              # or create_shortcut(lang = "it")
```

creates an icon with the unde logo that starts the application with a double click: on
macOS `unde.app` in `~/Applications` (with a link on the Desktop), on Linux an entry in
the application menu and on the Desktop, on Windows a shortcut on the Desktop and in the
Start menu. The application opens in the default browser; R stops a few seconds after
its last browser tab is closed, and a second double click while it is open brings back
the running application. `undeapp::remove_shortcut()` removes the icons. Running
`create_shortcut()` again replaces the icon (for instance to change the language).

The application opens in its own window: an app window without tabs or address bar if
Chrome, Edge, Chromium or Brave is installed, otherwise a new Firefox or Safari window
(`run_app(window = "tab")` or `create_shortcut(window = "tab")` open a tab of the default
browser instead).

The red **Quit** button (top right, on every tab) closes the application and its browser
tab after a confirmation.

No internet connection is needed once the packages are installed.

## Workflow (tabs)

| Tab | Content |
|---|---|
| Data | Concentrations and uncertainties (csv, txt, xlsx) or uncertainties from MDL and error fraction; example datasets (Baltimore, St. Louis, Baton Rouge); replacement of missing values; species categories (strong/weak/bad); total variable; extra modelling uncertainty; S/N and time series; uncertainties computed in the app from an editable MDL / error fraction table (filled by hand or from a PMF5 equation file), with the below-MDL rule of PMF 5.0 (default) or of its user guide; download of concentrations and uncertainties; dispersion normalization (DN-PMF) from a meteorological file or ERA5 data downloaded from Open-Meteo |
| Base runs | Factors, number of runs, algorithm (LS-NMF, WS-NMF, ALS-NNLS), convergence, robust fit, polishing to the minimum, parallel runs; run table and Q(robust) plot; choice of the base model |
| Number of factors | Exploration of a range of numbers of factors in a separate R process (the other tabs stay usable; progress and stop button): fit indicators (Q/Qexp, IM, IS, residuals, KS, r²), stability of the runs, bootstrap mapping, DISP swaps, factor genealogy and, optionally, twice cross-validation; flags; composite index with user weights and traffic lights; any solution can be used as base model |
| Rolling PMF | PMF on a moving window (default length and step from the sampling interval) with profiles anchored to a reference model (a-value) or free; runs in the background; time-dependent profiles, contributions with variability, rejected windows; result saved for comparison |
| Results | Profiles (concentration and % of species, with BS/DISP/BS-DISP error bars), contributions over time (to the total variable if set), apportionment of the total, fingerprints, G-space, scaled residuals, observed vs predicted, diagnostics (r², Q/Qexp, KS test), factor names; comparison of saved models (e.g. conventional PMF and DN-PMF): matched factors, species apportionment, time series, diel and seasonal cycles; time-series analysis of the contributions (trend with corrected tests, seasonal and weekly cycles, optional GAM and bootstrap uncertainty) |
| Error estimation | Bootstrap (optimal block length, mapping table), DISP (swaps, intervals for all elements), BS-DISP; uncertainty of every contribution by PMF-EVLS (Chen et al. 2025; effective variance least squares with the DISP, BS-DISP or bootstrap profile uncertainties) |
| Rotations and constraints | Fpeak runs (dQ curve, comparison, use as model); constrained runs (hard and dQ-limited soft constraints, expressions in EPA PMF or ESAT syntax); a constrained run used as current model keeps its constraints in BS, DISP and BS-DISP |
| Export and project | All tables to Excel; save/open the whole project (.rds) |

## Tests

`tests/testthat/test-server.R` runs the whole workflow through the server logic
(St. Louis dataset). The interface was also exercised end to end in headless Chrome
(data, base runs, results, bootstrap, Fpeak, constrained run, Excel export) in English
and Italian.
