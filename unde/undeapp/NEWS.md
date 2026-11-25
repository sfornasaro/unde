# undeapp 0.12.0

- Fixed: the MDL / error fraction table kept the values of the first concentration file after
  another file was uploaded, and was still shown with an example or an uncertainty file. A new
  file now starts from an empty table, and the table is shown only when the uncertainties are
  computed from it.
- Fixed: a long table could run over the content below it in the same tab (for example the
  MDL estimates under the MDL table); tables now take their natural height and the tab scrolls.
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
