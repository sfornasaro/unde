# ==============================================================================
# Collect everything the article's tables and figures need into one folder (CSV only)
#
# Usage (from this folder, after the runs in results/, results_harmonized/, results_final/):
#   Rscript export_paper.R
# Writes paper_data/ ; zip it and send it.
# ==============================================================================
suppressPackageStartupMessages({ library(unde); library(data.table) })
here <- function(...) file.path(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1]))), ...)
if (is.na(here())) here <- function(...) file.path(getwd(), ...)

# number of factors chosen for the article (results_final), and the index choice of the
# standard run (results)
chosen <- c("360810124" = 6, "010730023" = 8, "060658001" = 6, "482011039" = 7, "490353006" = 6, "550270001" = 5)
names_site <- c("360810124" = "Queens", "010730023" = "Birmingham", "060658001" = "Rubidoux",
                "482011039" = "Houston", "490353006" = "Salt Lake City", "550270001" = "Horicon")
out <- here("paper_data"); dir.create(out, showWarnings = FALSE)
key <- c("Sulfate", "Total Nitrate", "Ammonium Ion", "OC", "EC", "Chlorine", "Potassium Ion", "Sodium Ion")

trends_file <- function(dir, s, p) {
  f <- here(dir, s, sprintf("trends_p%d.csv", p))
  if (!file.exists(f)) f <- here(dir, s, "trends.csv")
  f
}
load_model <- function(dir, s, p) {
  m <- readRDS(here(dir, s, sprintf("03_base_%d.rds", p)))
  if (!inherits(m, "sa_model") && !is.null(m$model)) m <- m$model
  m
}
contrib <- function(m, lab) {
  W <- m$W; H <- m$H
  C <- sweep(W, 2, rowSums(H), "*")                    # mass contribution of each factor, ug/m3
  dt <- data.table(date = rownames(W), C)
  setnames(dt, c("date", lab[match(colnames(W), names(lab))]))
  melt(dt, id.vars = "date", variable.name = "factor", value.name = "ugm3")
}

for (s in names(chosen)) {
  n <- names_site[s]; cat(n, "...\n")
  # final, chosen number of factors
  tr <- fread(trends_file("results_final", s, chosen[s]))
  if (nrow(tr) != chosen[s]) tr <- fread(here("results_final", s, "trends.csv"))
  m <- load_model("results_final", s, nrow(tr))
  lab <- setNames(tr$label, tr$factor)
  fwrite(cbind(site = n, contrib(m, lab)), file.path(out, sprintf("contrib_final_%s.csv", s)))
  fwrite(cbind(site = n, tr), file.path(out, sprintf("trends_final_%s.csv", s)))
  fwrite(data.table(species = colnames(m$H), t(m$H)), file.path(out, sprintf("profiles_final_%s.csv", s)))
  # standard run, index choice
  tr0 <- fread(here("results", s, "trends.csv"))
  m0 <- load_model("results", s, nrow(tr0))
  fwrite(cbind(site = n, contrib(m0, setNames(tr0$label, tr0$factor))), file.path(out, sprintf("contrib_standard_%s.csv", s)))
  fwrite(cbind(site = n, tr0), file.path(out, sprintf("trends_standard_%s.csv", s)))
  # measured main species (standard data preparation)
  prep <- readRDS(here("results", s, "01_data.rds"))
  X <- as.data.table(as.matrix(prep$data$conc)[, intersect(key, colnames(prep$data$conc)), drop = FALSE], keep.rownames = "date")
  fwrite(cbind(site = n, X), file.path(out, sprintf("species_%s.csv", s)))
  # meteorology summary (ventilation)
  if (file.exists(here("results", s, "meteo.csv"))) file.copy(here("results", s, "meteo.csv"), file.path(out, sprintf("meteo_%s.csv", s)), overwrite = TRUE)
}
# site-level tables already written by the checks
for (d in c("results", "results_harmonized", "results_final", "results_labweak")) {
  for (f in c("steps_species.csv", "shares.csv", "species_periods.csv", "uncertainty_step.csv", "compare_runs.csv", "mdl_check.csv", "mdl_steps.csv")) {
    src <- here(d, f)
    if (file.exists(src)) file.copy(src, file.path(out, paste0(d, "__", f)), overwrite = TRUE)
  }
}
fwrite(data.table(site = names(chosen), name = names_site[names(chosen)], factors = chosen), file.path(out, "chosen_factors.csv"))
cat("Written", length(list.files(out)), "files in", out, "\n")
