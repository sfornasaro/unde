<img src="logo/unde-logo.svg" alt="unde: open-source receptor modelling" width="420">

# unde

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25537077.svg)](https://doi.org/10.5281/zenodo.25537077)

Source apportionment by positive matrix factorization (PMF) in R, with an offline
application. The workflow follows EPA PMF 5.0 (base runs, diagnostics, bootstrap, DISP,
BS-DISP, Fpeak and constrained runs) and adds methods published after it: the choice of the
number of factors with cross-validation and a composite index, dispersion-normalized PMF,
PMF-EVLS uncertainty of the contributions, rolling PMF and time-series analysis of the
contributions.

> **How to cite.** If you use this software in a publication, please cite it as
> *Fornasaro, S. (2026). unde: an open-source workbench for source
> apportionment and time-series analysis (version 0.15.0). Zenodo. https://doi.org/10.5281/zenodo.25537078*
> (GitHub: "Cite this repository"; in R: `citation("unde")`). The article that describes
> the software is under review; this note will point to it on publication. Please also cite
> the original articles of the methods you use.

## Contents

| Folder | What it is |
|---|---|
| `unde/` | R package: the engine (R/C++), a port of the EPA ESAT toolkit with extensions |
| `undeapp/` | R package: the offline application |
| `logo/` | logo, icon and hex sticker (SVG/PNG) |

The scripts, synthetic benchmark and case study of the article are in the companion repository [unde-csn-paper](https://github.com/sfornasaro/unde-csn-paper).

Everything is distributed under the Apache License 2.0 (`LICENSE`); see `NOTICE` for the
code derived from ESAT (Apache-2.0) and the PMF-EVLS reference code (CC BY 4.0).

## Installation and first start

Three steps, done once. No programming and no compiler are needed: R-universe provides
pre-compiled packages for Windows, macOS and Linux.

1. **Install R** (version 4.1 or later) from <https://cloud.r-project.org>. RStudio is not
   needed.
2. **Open R** (on Windows "R" in the Start menu, on macOS the R application, on Linux `R` in
   a terminal) and paste these lines:

   ```r
   install.packages("undeapp",
     repos = c("https://sfornasaro.r-universe.dev", "https://cloud.r-project.org"))
   undeapp::create_shortcut()        # create_shortcut(lang = "it") for the Italian interface
   ```

3. **Double-click the unde icon** on the Desktop. The icon is also in `~/Applications` on
   macOS, in the application menu on Linux and in the Start menu on Windows.

The application opens in its own window (an app window if Chrome, Edge, Chromium or Brave
is installed, otherwise a new Firefox or Safari window). R stops by itself a few seconds
after the window is closed, and a second double click while the application is open brings
it back instead of starting another copy. It runs on the local computer and needs no
internet connection, except to download meteorological data for dispersion normalization
(Open-Meteo).

- **Update:** run the `install.packages(...)` line again; the icon stays.
- **Change the language** or the options of the icon: run `create_shortcut()` again, for
  example `undeapp::create_shortcut(lang = "it")`; it replaces the previous icon.
- **Remove the icon:** `undeapp::remove_shortcut()`.
- **Start from the R console** instead of the icon: `undeapp::run_app()` (English) or
  `undeapp::run_app(lang = "it")`.
- On Linux desktops that ask for it (GNOME), right-click the Desktop icon once and choose
  "Allow launching".

### From the source code

For development versions. On Windows this needs Rtools, on macOS the Xcode command line
tools (`xcode-select --install`), because the engine contains C++ code.

```r
install.packages("remotes")
remotes::install_github("sfornasaro/unde", subdir = "unde")
remotes::install_github("sfornasaro/unde", subdir = "undeapp")
```

## Acknowledgements

The engine started as a port of the U.S. EPA Environmental Source Apportionment Toolkit
(ESAT, https://github.com/quanted/esat, by Deron Smith and Michael Cyterski); see
`NOTICE`. The PMF-EVLS implementation follows the code of Dai and Hopke (2025),
https://doi.org/10.5281/zenodo.17767035.
