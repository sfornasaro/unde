# ==============================================================================
# Real case study: U.S. Chemical Speciation Network (CSN), PM2.5 speciation
# Download, preparation and the full unde pipeline for a set of sites.
#
# Usage (from this folder):
#   Rscript run_csn.R sites [first_year last_year]
#       downloads the data and writes csn_sites.csv: sites ranked by completeness
#   Rscript run_csn.R run SITE1 SITE2 ... [--cores 6] [--years 2010 2019] [--factors 4 10] [--use 8]
#       full pipeline for the chosen sites (AQS site codes as in csn_sites.csv); --use runs the
#       solution with that number of factors instead of the index choice (outputs *_p8.*)
#       --results DIR   results folder (default results)
#       --lab-weak      ammonium ion, chlorine, potassium ion, copper and manganese, which change
#                       stepwise at the 2015 laboratory change, enter as weak instead of strong;
#                       meteo.csv is copied from results/ when there, so the meteorology is the same
#       --harmonize     one MDL and one relative uncertainty per species for the whole period, so
#                       that the weights of the fit do not jump at the 2015 laboratory change
#       --kaur          concentration corrections of Kaur et al. (2024) for ions (DRI period) and
#                       EC (Sunset period), from collocated IMPROVE sites
#       --lab-bad       ammonium ion, chlorine and potassium ion, whose measured values change
#                       stepwise at the laboratory change, are excluded (bad)
#
# Data:
#   - CSN values, uncertainties and MDLs: FED pre-generated files (CIRA, Colorado State
#     University), https://views.cira.colostate.edu/fed/DataFiles (5-year zipped files,
#     about 0.5 GB each, downloaded once into data/).
#   - Site names, coordinates and parameter names: EPA AirData daily_SPEC_<year>.zip.
#   - Meteorology for DN-PMF: ERA5 boundary layer height and wind from Open-Meteo
#     (unde::download_meteo), daily mean ventilation coefficient on the local date.
# Every stage is saved as soon as it ends (results/<site>/*.rds): a rerun resumes.
# ==============================================================================
suppressPackageStartupMessages({ library(unde); library(data.table) })
here <- function(...) file.path(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1]))), ...)
if (is.na(here())) here <- function(...) file.path(getwd(), ...)
source(here("csn_functions.R"))

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("Usage: Rscript run_csn.R sites | run SITE1 SITE2 ... [--cores n] [--years y1 y2] [--factors f1 f2]")
opt <- function(name, n, default) { i <- match(name, args); if (is.na(i)) default else as.numeric(args[i + seq_len(n)]) }
mode <- args[1]
cfg <- default_config()
cfg$years <- opt("--years", 2, cfg$years)
cfg$cores <- opt("--cores", 1, cfg$cores)
fr <- opt("--factors", 2, range(cfg$factors)); cfg$factors <- fr[1]:fr[2]
cfg$use_factors <- opt("--use", 1, NULL)   # number of factors to use instead of the index choice
i_res <- match("--results", args); res_dir <- if (is.na(i_res)) "results" else args[i_res + 1]
if ("--harmonize" %in% args) cfg$harmonize <- TRUE
if ("--kaur" %in% args) cfg$kaur <- TRUE
if ("--lab-bad" %in% args) cfg$lab_bad <- c("Ammonium Ion", "Chlorine", "Potassium Ion")
if ("--lab-weak" %in% args)
  cfg$lab_weak <- c("Ammonium Ion", "Chlorine", "Potassium Ion", "Copper", "Manganese")
if (mode == "sites" && length(args) >= 3 && !grepl("^--", args[2])) cfg$years <- as.numeric(args[2:3])

dir.create(here("data"), showWarnings = FALSE)
dir.create(here(res_dir), showWarnings = FALSE)

if (mode == "sites") {
  st <- list_sites(cfg, here("data"))
  fwrite(st, here("csn_sites.csv"))
  print(head(st[, .(site, name, city, state, n_days, coverage_pct, n_params)], 30))
  cat("\nWritten csn_sites.csv. Choose the sites and run: Rscript run_csn.R run SITE1 SITE2 ...\n")
} else if (mode == "run") {
  rest <- args[-1]; first_opt <- which(grepl("^--", rest))[1]
  sites <- if (is.na(first_opt)) rest else rest[seq_len(first_opt - 1)]
  if (!length(sites)) stop("No sites given.")
  long <- read_csn(sites, cfg, here("data"))
  meta <- site_meta(cfg, here("data")); params <- attr(meta, "params")
  for (s in sites) {
    out <- here(res_dir, s); dir.create(out, showWarnings = FALSE)
    if (res_dir != "results" && file.exists(here("results", s, "meteo.csv")) && !file.exists(file.path(out, "meteo.csv")))
      file.copy(here("results", s, "meteo.csv"), file.path(out, "meteo.csv"))
    log_msg(out, "=== site ", s, " ===")
    tryCatch(run_site(s, long[site == norm_code(s)], meta[site == norm_code(s)], params, cfg, out),
             error = function(e) log_msg(out, "STOPPED: ", conditionMessage(e)))
  }
  summarise_sites(here(res_dir), sites)
  cat("Results in", here(res_dir), "\n")
} else stop("Unknown mode: ", mode)
