<img src="logo/unde-logo.svg" alt="unde: open-source receptor modelling" width="420">

# unde

Source apportionment by positive matrix factorization (PMF) in R, with an offline
application. The workflow follows EPA PMF 5.0 (base runs, diagnostics, bootstrap, DISP,
BS-DISP, Fpeak and constrained runs) and adds methods published after it: the choice of the
number of factors with cross-validation and a composite index, dispersion-normalized PMF,
PMF-EVLS uncertainty of the contributions, rolling PMF and time-series analysis of the
contributions.

> **How to cite.** If you use this software in a publication, please cite it as
> *Fornasaro, S.; Licen, S.; Barbieri, P. (2026). unde: an open-source workbench for source
> apportionment and time-series analysis (version 0.15.0). Zenodo. https://doi.org/ZENODO_DOI*
> (GitHub: "Cite this repository"; in R: `citation("unde")`). The article that describes
> the software is under review; this note will point to it on publication. Please also cite
> the original articles of the methods you use.

## Contents

| Folder | What it is |
|---|---|
| `unde/` | R package: the engine (R/C++), a port of the EPA ESAT toolkit with extensions |
| `undeapp/` | R package: the offline application |
| `benchmark/` | synthetic benchmark used in the article |
| `casestudies/` | scripts of the case studies in the article (EPA CSN data, downloaded by the scripts) |
| `logo/` | logo, icon and hex sticker (SVG/PNG) |

Everything is distributed under the Apache License 2.0 (`LICENSE`); see `NOTICE` for the
code derived from ESAT (Apache-2.0) and the PMF-EVLS reference code (CC BY 4.0).

## Installation

Requires R (>= 4.1). On Windows also Rtools, on macOS the Xcode command line tools
(`xcode-select --install`), because the engine contains C++ code.

```r
install.packages("remotes")
remotes::install_github("sfornasaro/unde", subdir = "unde")
remotes::install_github("sfornasaro/unde", subdir = "undeapp")
undeapp::run_app()          # English; run_app("it") for Italian
```

The application runs on the local computer and needs no internet connection, except to
download meteorological data for dispersion normalization (Open-Meteo).

## Acknowledgements

The engine started as a port of the U.S. EPA Environmental Source Apportionment Toolkit
(ESAT, https://github.com/quanted/esat, by Deron Smith and Michael Cyterski); see
`NOTICE`. The PMF-EVLS implementation follows the code of Dai and Hopke (2025),
https://doi.org/10.5281/zenodo.17767035.
