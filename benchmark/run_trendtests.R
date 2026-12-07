# ==============================================================================
# False-positive rate and power of the trend tests in sa_tsa()
# Classic Mann-Kendall on daily values (independence assumed) against the corrected test on
# deseasonalized monthly means (Hamed & Rao). Series sampled every third day for ten years,
# lognormal with a seasonal cycle and AR(1) noise of increasing persistence; true trend 0 or
# -3%/yr.
#
# Usage: Rscript run_trendtests.R [replicates] [cores]       (default 200, 2)
# Writes results/trendtests_calibration.csv and results/trendtests_summary.csv
# ==============================================================================
suppressPackageStartupMessages(library(unde))
args <- commandArgs(trailingOnly = TRUE)
nrep <- if (length(args) >= 1) as.integer(args[1]) else 200
cores <- if (length(args) >= 2) as.integer(args[2]) else 2
dir.create("results", showWarnings = FALSE)
day <- seq(as.Date("2010-01-01"), as.Date("2019-12-31"), by = "3 days"); n <- length(day)
ty <- as.numeric(day - day[1]) / 365.25
grid <- expand.grid(ar = c(0, 0.3, 0.6, 0.8), trend = c(0, -0.03), rep = seq_len(nrep))
one <- function(i) {
  g <- grid[i, ]
  set.seed(as.integer(round(100000 * g$ar + 10000 * abs(g$trend) * 100 + g$rep)))
  e <- if (g$ar > 0) as.numeric(stats::arima.sim(list(ar = g$ar), n)) else stats::rnorm(n)
  e <- e * 0.35 * sqrt(1 - g$ar^2)                  # same marginal SD for every persistence
  # slow component too (persistent anomalies of weeks to months), as in real contributions
  slow <- as.numeric(stats::filter(stats::rnorm(n), rep(1 / 15, 15), circular = TRUE)) * 0.6 * (g$ar > 0)
  v <- exp(0.3 * cos(2 * pi * ty) + log(1 + g$trend) * ty + e + slow)
  x <- list(time = as.POSIXct(paste(day, "00:00"), tz = "UTC"), X = cbind(F1 = v), type = "mass")
  s <- tryCatch(suppressWarnings(sa_tsa(x, n_boot = 20)$summary), error = function(e) NULL)
  if (is.null(s)) return(NULL)
  data.frame(g, p_classic = s$classic_mk_p, p_corrected = s$mk_p, trend_est = s$trend_pct_yr)
}
res <- do.call(rbind, parallel::mclapply(seq_len(nrow(grid)), one, mc.cores = cores))
utils::write.csv(res, "results/trendtests_calibration.csv", row.names = FALSE)
sm <- do.call(rbind, lapply(split(res, list(res$ar, res$trend), drop = TRUE), function(d) data.frame(
  ar = d$ar[1], trend_true_pct = 100 * d$trend[1], n = nrow(d),
  significant_classic_pct = 100 * mean(d$p_classic < 0.05), significant_corrected_pct = 100 * mean(d$p_corrected < 0.05),
  median_trend_est = stats::median(d$trend_est))))
utils::write.csv(sm, "results/trendtests_summary.csv", row.names = FALSE)
print(sm, row.names = FALSE)
