# undeapp 0.14.0

- Pre-built binaries for Windows, macOS and Linux on R-universe:
  `install.packages("undeapp", repos = c("https://sfornasaro.r-universe.dev", "https://cloud.r-project.org"))`.

- `create_shortcut()` creates a desktop icon (unde logo) that starts the application with a
  double click: `unde.app` on macOS, a `.desktop` entry on Linux, a shortcut on Windows;
  `remove_shortcut()` removes it. On macOS 26 the applet made by `osacompile` takes its icon
  from an asset catalog, which would hide the unde logo: it is removed, so that the logo
  (`applet.icns`) is shown. On macOS `where = "dock"` also adds the application to the Dock
  (removed again by `remove_shortcut()`).
- `run_app(launcher = TRUE)`, used by the icon: R stops a few seconds after the last
  browser tab of the application is closed (a page reload does not stop it), and a
  second start while the application is running reopens it in the browser.
- The application opens in its own browser window (`run_app(window = "app")`, default):
  an app window without tabs or address bar with Chrome, Edge, Chromium or Brave, a new
  window with Firefox or Safari; `window = "tab"` keeps the previous behaviour (new tab of
  the default browser). Also an argument of `create_shortcut()`.
- README: installation of pre-compiled packages from R-universe.

# undeapp 0.13.0

- Data tab: option to harmonize MDLs and uncertainties at known dates (`unde::sa_harmonize()`):
  with the reported uncertainties as uncertainty file, a file with the MDL of each sample and
  the dates of the changes; new "Harmonization" panel with the MDLs by period, the harmonized
  MDL and the relative uncertainty of each species. The dates are carried to the time-series tab.
- Time-series tab: "Check against the measured species" (`unde::sa_trend_check()`): trends and
  steps of each factor against those of the species it carries, computed on the concentrations
  as reported, with the mean absolute difference.
- Requires unde 0.15.0.

# undeapp 0.12.1

- Fixed: the plot selector of the time-series tab and the plot itself shared the same id
  (`tsa_plot`); the selector is now `tsa_plot_type`.
- Requires unde 0.14.1 (readable log-scale axis labels in the profile plots).

# undeapp 0.12.0

- Fixed: the MDL / error fraction table kept the values of the first concentration file after
  another file was uploaded, and was still shown with an example or an uncertainty file. A new
  file now starts from an empty table, and the table is shown only when the uncertainties are
  computed from it.
- Fixed: a long table could run over the content below it in the same tab (for example the
  MDL estimates under the MDL table); tables now take their natural height and the tab scrolls.
- Clearer messages when MDL or error fraction are missing (how to fix it), and columns with no
  values at all (a species not measured at that site) are marked "no values: remove from the
  file" in the table and named in the error.
- Time series: optional known dates; the table shows the step at each date and the trend net
  of the steps.
- Time series, DN-PMF: a box above the table reports the ventilation check (VC annual cycle,
  VC trend added to every trend, factors peaking with the VC, marked * in the table) and warns
  when the dilution-removed seasonality mainly reflects the VC cycle.
- The GAM option is ticked only when mgcv is installed; a missing GAM no longer stops the plots.

# undeapp 0.11.0

- The package is renamed undeapp (formerly esatrapp) and is now distributed under the
  Apache License 2.0, like the engine. Project files saved by esatrapp still open.
- English is now the default interface language: `run_app()` starts in English,
  `run_app(lang = "it")` in Italian.

# undeapp 0.10.0

- "Numero di fattori": new "Indice composito" sub-tab with family weights, editable
  criteria thresholds, index and traffic-light plots, robustness of the choice and an
  .xlsx download; the suggested number of factors is the one with the highest index.
  Weights and thresholds are saved in the project.
- `run_app(project = )` opens a saved project at start.
- "Risultati": new "Analisi temporale" sub-tab (decomposition, trends, seasonality,
  optional GAM trend and PMF uncertainty, .xlsx download).
- The application is named unde (working title), with its icon in the header and as favicon.
- Quit: a single option, which ends the app's R session and closes the browser tab when
  the browser allows it.

# undeapp 0.9.1

- Uncertainty from an MDL/EF table, MDL estimation, DN-PMF with Open-Meteo download,
  model comparison, PMF-EVLS, rolling PMF, factor-number exploration.
