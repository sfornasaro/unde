# ==============================================================================
# Does the PMF move mass between factors at the laboratory change?
# For the main species, the share apportioned to each factor before and after the break date,
# the modelled against the measured concentration in the two periods, and the change of the
# relative uncertainty of every species at that date. If the share of sulfate in the sulfate
# factor drops while measured and modelled sulfate do not, the step of the factor comes from
# the PMF solution (the weights changed with the uncertainties), not from the measurements.
#
# Usage (from this folder, after run_csn.R):
#   Rscript check_shares.R [RESULTS_DIR] [SITE1 SITE2 ...]      (default: results, six sites)
# Writes <RESULTS_DIR>/shares.csv, <RESULTS_DIR>/species_periods.csv, <RESULTS_DIR>/uncertainty_step.csv
# ==============================================================================
suppressPackageStartupMessages({ library(unde); library(data.table) })
here <- function(...) file.path(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1]))), ...)
if (is.na(here())) here <- function(...) file.path(getwd(), ...)
source(here("csn_functions.R"))
cfg <- default_config()
brk <- as.Date(cfg$breaks[1])
args <- commandArgs(trailingOnly = TRUE)
rdir <- if (length(args) && !grepl("^[0-9]+$", args[1])) args[1] else "results"
sites <- args[grepl("^[0-9]+$", args)]
if (!length(sites)) sites <- c("360810124", "010730023", "060658001", "482011039", "490353006", "550270001")
names_site <- c("360810124" = "Queens", "010730023" = "Birmingham", "060658001" = "Rubidoux",
                "482011039" = "Houston", "490353006" = "Salt Lake City", "550270001" = "Horicon")
key <- c("Sulfate", "Total Nitrate", "Ammonium Ion", "OC", "EC")

sh <- list(); sp <- list(); un <- list()
for (s in sites) {
  tr <- tryCatch(fread(here(rdir, s, "trends.csv")), error = function(e) NULL)
  if (is.null(tr)) { cat("no trends.csv for", s, "in", rdir, "\n"); next }
  m <- readRDS(here(rdir, s, sprintf("03_base_%d.rds", nrow(tr))))
  if (!inherits(m, "sa_model") && !is.null(m$model)) m <- m$model
  prep <- readRDS(here(rdir, s, "01_data.rds"))
  W <- m$W; H <- m$H
  ids <- rownames(W); after <- as.Date(substr(ids, 1, 10)) >= brk
  X <- as.matrix(prep$data$conc)[ids, colnames(H), drop = FALSE]
  U <- if (!is.null(m$U)) m$U else as.matrix(prep$data$unc)[ids, colnames(H), drop = FALSE]
  lab <- tr$label[match(colnames(W), tr$factor)]; lab[is.na(lab)] <- colnames(W)[is.na(lab)]
  stp <- tr$step_pct[match(colnames(W), tr$factor)]; stpp <- tr$step_p[match(colnames(W), tr$factor)]

  for (j in intersect(key, colnames(H))) {
    C <- sweep(W, 2, H[, j], "*")                       # samples x factors, species j by factor
    b <- colMeans(C[!after, , drop = FALSE]); a <- colMeans(C[after, , drop = FALSE])
    sh[[paste(s, j)]] <- data.table(site = names_site[s], species = j, factor = lab,
                                    share_before = round(b / sum(b), 3), share_after = round(a / sum(a), 3),
                                    change = round(a / sum(a) - b / sum(b), 3),
                                    factor_step_pct = round(stp), factor_step_p = signif(stpp, 2))
    sp[[paste(s, j)]] <- data.table(site = names_site[s], species = j,
                                    measured_before = mean(X[!after, j], na.rm = TRUE), measured_after = mean(X[after, j], na.rm = TRUE),
                                    modelled_before = sum(b), modelled_after = sum(a))
  }
  ru <- U / pmax(abs(X), 1e-12)
  un[[s]] <- data.table(site = names_site[s], species = colnames(H),
                        rel_unc_before = apply(ru[!after, , drop = FALSE], 2, stats::median, na.rm = TRUE),
                        rel_unc_after = apply(ru[after, , drop = FALSE], 2, stats::median, na.rm = TRUE))
}
sh <- rbindlist(sh); sp <- rbindlist(sp); un <- rbindlist(un)
sp[, `:=`(measured_change_pct = round(100 * (measured_after / measured_before - 1)),
          modelled_change_pct = round(100 * (modelled_after / modelled_before - 1)))]
un[, ratio := round(rel_unc_after / rel_unc_before, 2)]
fwrite(sh, here(rdir, "shares.csv")); fwrite(sp, here(rdir, "species_periods.csv")); fwrite(un, here(rdir, "uncertainty_step.csv"))
options(width = 200)

cat("\n== Measured and modelled means, after vs before", format(brk), "(change in %; the periods differ in length,\n",
    "   so part of the change is the trend: what matters is whether measured and modelled agree) ==\n")
print(sp[, .(site, species, measured_change_pct, modelled_change_pct)], nrows = 200)

cat("\n== Share of each main species in its largest factor, before and after ==\n")
top <- sh[, .SD[which.max(share_before)], by = .(site, species)]
print(top[, .(site, species, factor, share_before, share_after, change, factor_step_pct, factor_step_p)], nrows = 200)

cat("\n== Largest moves of a main species between factors (|change of share| >= 0.10) ==\n")
print(sh[abs(change) >= 0.10][order(site, species, change)], nrows = 200)

cat("\n== Relative uncertainty used in the fit, after / before (median over samples) ==\n")
print(dcast(un, species ~ site, value.var = "ratio")[order(species)], nrows = 200)
cat("\nWritten", here(rdir, "shares.csv"), here(rdir, "species_periods.csv"), here(rdir, "uncertainty_step.csv"), "\n")
