# ==============================================================================
# Calibration of the step test at a known date (sa_tsa(..., breaks = ...))
# Synthetic series sampled every third day for ten years (as CSN), lognormal with a seasonal
# cycle, AR(1) noise, four shapes of the underlying trend and a step of 0, +20% or +40% at
# 2015-11-20. Reported: share of series with p < 0.05 (model and permutation p-values) and the
# estimated step.
#
# Usage: Rscript run_steps.R [replicates] [cores]       (default 100, 2)
# Writes results/steps_calibration.csv and results/steps_summary.csv
# ==============================================================================
suppressPackageStartupMessages(library(unde))
args <- commandArgs(trailingOnly = TRUE)
nrep <- if (length(args) >= 1) as.integer(args[1]) else 100
cores <- if (length(args) >= 2) as.integer(args[2]) else 2
dir.create("results", showWarnings = FALSE)

day <- seq(as.Date("2010-01-01"), as.Date("2019-12-31"), by = "3 days"); n <- length(day)
ty <- as.numeric(day - day[1]) / 365.25
shapes <- list(
  flat   = function(t) 0 * t,
  linear = function(t) -0.10 * t,                              # -10%/yr
  curved = function(t) -1.5 * stats::plogis((t - 4) / 1.2),    # fast decline that levels off
  late   = function(t) -1.2 * stats::plogis((t - 6.5) / 0.8)   # decline after the break
)
grid <- expand.grid(shape = names(shapes), step = c(0, 0.2, 0.4), rep = seq_len(nrep), stringsAsFactors = FALSE)

one <- function(i) {
  g <- grid[i, ]
  set.seed(1000 * match(g$shape, names(shapes)) + 100 * round(10 * g$step) + g$rep)
  e <- as.numeric(stats::arima.sim(list(ar = 0.6), n)) * 0.35
  st <- ifelse(day >= as.Date("2015-11-20"), log(1 + g$step), 0)
  v <- exp(0.3 * cos(2 * pi * ty) + shapes[[g$shape]](ty) + st + e)
  x <- list(time = as.POSIXct(paste(day, "00:00"), tz = "UTC"), X = cbind(F1 = v), type = "mass")
  s <- tryCatch(suppressWarnings(sa_tsa(x, breaks = "2015-11-20", n_boot = 20)$summary), error = function(e) NULL)
  if (is.null(s)) return(NULL)
  data.frame(g, est = s$step1_pct, lo = s$step1_lo, hi = s$step1_hi, p_model = s$step1_p, p_placebo = s$step1_p_placebo,
             trend = s$trend_pct_yr, trend_net = s$trend_net_pct_yr)
}
t0 <- Sys.time()
res <- do.call(rbind, parallel::mclapply(seq_len(nrow(grid)), one, mc.cores = cores))
utils::write.csv(res, "results/steps_calibration.csv", row.names = FALSE)
sm <- do.call(rbind, lapply(split(res, list(res$shape, res$step), drop = TRUE), function(d)
  data.frame(shape = d$shape[1], step_true_pct = 100 * d$step[1], n = nrow(d),
             rejected_model_pct = 100 * mean(d$p_model < 0.05), rejected_placebo_pct = 100 * mean(d$p_placebo < 0.05, na.rm = TRUE),
             median_est_pct = stats::median(d$est), ci_coverage_pct = 100 * mean(d$lo <= 100 * d$step & d$hi >= 100 * d$step))))
utils::write.csv(sm, "results/steps_summary.csv", row.names = FALSE)
print(sm, row.names = FALSE)
cat("time:", format(Sys.time() - t0), "\n")
