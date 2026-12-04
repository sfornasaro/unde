# ==============================================================================
# Steps at both CSN changes (2015-11-20 and 2018-10-01) in the PMF factors already computed
# No new PMF run: the saved base models are reloaded and only the step test is repeated.
#
# Usage (from this folder):
#   Rscript check_steps_factors.R [RESULTS_DIR] [final]
#     final: use the numbers of factors chosen for the article (results_final);
#     otherwise the number of factors of trends.csv in each site folder.
# Writes <RESULTS_DIR>/steps_factors.csv
# ==============================================================================
suppressPackageStartupMessages({ library(unde); library(data.table) })
here <- function(...) file.path(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1]))), ...)
if (is.na(here())) here <- function(...) file.path(getwd(), ...)
source(here("csn_functions.R"))
cfg <- default_config()
args <- commandArgs(trailingOnly = TRUE)
rdir <- if (length(args)) args[1] else "results"
use_chosen <- "final" %in% args
chosen <- c("360810124" = 6, "010730023" = 8, "060658001" = 6, "482011039" = 7, "490353006" = 6, "550270001" = 5)
names_site <- c("360810124" = "Queens", "010730023" = "Birmingham", "060658001" = "Rubidoux",
                "482011039" = "Houston", "490353006" = "Salt Lake City", "550270001" = "Horicon")
key <- c("Sulfate", "Total Nitrate", "Ammonium Ion", "OC", "EC", "Potassium Ion", "Chlorine", "Sodium Ion")

res <- list()
for (s in names(chosen)) {
  p <- if (use_chosen) chosen[[s]] else {
    tf <- here(rdir, s, "trends.csv"); if (file.exists(tf)) nrow(fread(tf)) else NA
  }
  f <- here(rdir, s, sprintf("03_base_%d.rds", p))
  if (is.na(p) || !file.exists(f)) { cat("no model for", s, "in", rdir, "\n"); next }
  m <- readRDS(f); if (!inherits(m, "sa_model") && !is.null(m$model)) m <- m$model
  cat(names_site[s], ": ", p, " factors...\n", sep = "")
  r <- tryCatch(suppressWarnings(sa_tsa(m, "mass", breaks = cfg$breaks, n_boot = 200)),
                error = function(e) { cat("  failed:", conditionMessage(e), "\n"); NULL })
  if (is.null(r)) next
  sm <- as.data.table(r$summary)
  lab <- if (is.null(m$factor_labels)) auto_labels(m, NULL) else factor_labels(m)
  H <- sweep(m$H, 1, colMeans(m$W), "*"); share <- sweep(H, 2, pmax(colSums(H), 1e-12), "/")
  out <- sm[, .(site = s, site_name = names_site[s], factor, label = lab[match(factor, colnames(m$W))],
                trend = trend_pct_yr, mk_p,
                step1_pct, step1_p = step1_p_placebo,
                step2_pct = if ("step2_pct" %in% names(sm)) step2_pct else NA_real_,
                step2_p = if ("step2_p_placebo" %in% names(sm)) step2_p_placebo else NA_real_,
                trend_net = trend_net_pct_yr, trend_net_p)]
  for (k in intersect(key, colnames(share))) out[[paste0("share_", gsub(" ", "_", k))]] <- share[match(out$factor, rownames(share)), k]
  res[[s]] <- out
}
all <- rbindlist(res, fill = TRUE)
fwrite(all, here(rdir, "steps_factors.csv"))
cat("\nSignificant steps (placebo p < 0.05):  first change", sum(all$step1_p < 0.05, na.rm = TRUE),
    " second change", sum(all$step2_p < 0.05, na.rm = TRUE), " of", nrow(all), "factors\n")
print(all[step1_p < 0.05 | step2_p < 0.05, .(site_name, label, step1 = round(step1_pct), p1 = signif(step1_p, 2),
                                             step2 = round(step2_pct), p2 = signif(step2_p, 2), trend = round(trend, 1))])
cat("\nWritten", here(rdir, "steps_factors.csv"), "\n")
