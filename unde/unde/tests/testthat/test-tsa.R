tsa_sim <- function(seed = 3, years = 6, trend = 1.03, weekend = 0.75, gaps = 0.15) {
  set.seed(seed)
  day <- seq(as.Date("2012-01-01"), by = "day", length.out = round(365.25 * years)); n <- length(day)
  ty <- as.numeric(day - day[1]) / 365.25; wd <- as.POSIXlt(day)$wday
  ar <- function() as.numeric(stats::filter(rnorm(n, 0, 0.3), 0.6, "recursive"))
  X <- cbind(A = exp(log(trend) * ty + 0.4 * cos(2 * pi * ty) + ifelse(wd %in% c(0, 6), log(weekend), 0) + ar()),
             B = exp(0.2 * cos(2 * pi * ty) + ar()))
  keep <- sort(sample(n, round((1 - gaps) * n)))
  list(time = as.POSIXct(day[keep]) + 43200, X = X[keep, ], type = "mass")
}

test_that("trend, seasonality and weekend effect are recovered", {
  r <- sa_tsa(tsa_sim(), n_boot = 300)
  s <- r$summary
  expect_equal(s$trend_pct_yr[1], 3, tolerance = 0.5 / 3)
  expect_true(s$trend_lo[1] < 3 && s$trend_hi[1] > 3)
  expect_lt(s$mk_p[1], 0.01)
  expect_gt(s$mk_p[2], 0.01)
  expect_equal(s$weekend_effect_pct[1], -25, tolerance = 0.2)
  expect_gt(s$strength_annual[1], s$strength_annual[2])
  expect_true(s$peak_month[1] %in% c(12, 1, 2))
  # the classic test on daily values gives much smaller p-values than the corrected one
  expect_lt(s$classic_mk_p[2], s$mk_p[2] * 10)
  d <- r$decomposition$A
  expect_equal(nrow(d), as.numeric(diff(range(d$date))) + 1)
  expect_equal(mean(d$filled), 0.15, tolerance = 0.05)
})

test_that("modified Mann-Kendall inflates the variance of autocorrelated series", {
  set.seed(1); y <- as.numeric(stats::filter(rnorm(300), 0.8, "recursive")); t <- seq_along(y)
  expect_gt(unde:::.mk(t, y, TRUE)["p"], unde:::.mk(t, y, FALSE)["p"])
  expect_equal(unde:::.sen(1:10, 2 * (1:10) + 1), 2)
})

test_that("GAM trend, plots and model input with bootstrap", {
  skip_if_not_installed("mgcv")
  r <- sa_tsa(tsa_sim(years = 4), gam = TRUE, n_boot = 100)
  g <- r$gam$A
  expect_true(all(c("level", "lo", "hi", "rate_pct_yr", "changing") %in% names(g)))
  expect_gt(mean(g$rate_pct_yr), 1)
  for (ty in c("decomposition", "trend", "cycles", "summary")) expect_s3_class(plot_tsa(r, "A", ty), "ggplot")
  expect_output(print(r), "Time-series analysis")
  # from a model: dates as identifiers, bootstrap propagation
  set.seed(2); cs <- tsa_sim(years = 2.5, gaps = 0); n <- nrow(cs$X)
  F <- rbind(c(5, 1, .3, 2, .1, .5), c(.3, .5, 4, .2, 2, .1)); V <- cs$X %*% F; U <- .1 * V + .02
  V <- pmax(V + matrix(rnorm(length(V)), n) * U, .01); colnames(V) <- colnames(U) <- paste0("S", 1:6)
  id <- format(cs$time, "%Y-%m-%d")
  d <- sa_data(data.frame(Date = id, V, check.names = FALSE), data.frame(Date = id, U, check.names = FALSE), index_col = "Date")
  m <- sa_polish(best_model(sa_batch(d, factors = 2, models = 2, seed = 1, max_iter = 3000)))
  bs <- sa_bootstrap(m, n = 8, seed = 1)
  r2 <- sa_tsa(m, "mass", bootstrap = bs, n_boot = 100)
  expect_true(all(c("pmf_lo", "pmf_hi", "combined_lo", "combined_hi") %in% names(r2$summary)))
  expect_true(all(r2$summary$combined_lo <= r2$summary$trend_lo + 1e-8))
  expect_error(sa_tsa(m, "emission"), "dispersion-normalized")
})

test_that("sparse sampling (one sample every 3 or 6 days) recovers trend, cycle and weekend effect", {
  cs <- tsa_sim(seed = 4, years = 8, trend = 0.96, gaps = 0)
  for (k in c(3, 6)) {
    keep <- seq(1, nrow(cs$X), by = k)
    r <- sa_tsa(list(time = cs$time[keep], X = cs$X[keep, ], type = "mass"), n_boot = 200)
    s <- r$summary
    expect_true(r$settings$sparse); expect_equal(s$interval_days[1], k)
    expect_true(s$trend_lo[1] < -4 && s$trend_hi[1] > -4)
    expect_lt(s$mk_p[1], 0.01); expect_gt(s$mk_p[2], 0.01)
    expect_equal(s$weekend_effect_pct[1], -25, tolerance = 0.3)
    expect_true(s$peak_month[1] %in% c(12, 1, 2))
    expect_true(is.na(s$pct_filled[1]))
  }
  expect_s3_class(plot_tsa(r, "A", "decomposition"), "ggplot")
  expect_error(sa_tsa(list(time = cs$time[seq(1, nrow(cs$X), 30)], X = cs$X[seq(1, nrow(cs$X), 30), ], type = "mass")), "too sparse")
})

test_that("the DN check flags a VC-dominated seasonality", {
  set.seed(3)
  day <- seq(as.Date("2015-01-01"), by = "day", length.out = 1100); n <- length(day)
  ty <- as.numeric(day - day[1]) / 365.25
  G <- cbind(exp(-0.4 * cos(2 * pi * ty) + rnorm(n, 0, .3)), exp(rnorm(n, 0, .3)))   # F1 winter peak
  Fm <- rbind(c(5, 1, .3, 2, .1, .5), c(.3, .5, 4, .2, 2, .1))
  vc <- 1500 * exp(1.1 * cos(2 * pi * (ty - 0.45)) + rnorm(n, 0, .2))               # VC max ~ June, max/min ~ 9
  X <- (G %*% Fm) / (vc / mean(vc)); U <- .1 * X + .02
  X <- pmax(X + matrix(rnorm(length(X)), n) * U, .01); colnames(X) <- colnames(U) <- paste0("S", 1:6)
  id <- format(day, "%Y-%m-%d")
  d <- sa_data(data.frame(Date = id, X), data.frame(Date = id, U), index_col = "Date")
  dn <- sa_dispersion_normalize(d, stats::setNames(vc, id))
  m <- best_model(sa_batch(dn, factors = 2, models = 2, seed = 1, max_iter = 2000))
  ck <- tsa_dn_check(m)
  expect_gt(ck$vc_amplitude, 3)
  expect_true(ck$vc_peak_month %in% 5:7)
  expect_true(ck$flag)
  expect_lt(abs(ck$vc_trend_pct_yr), 3)
  expect_warning(sa_tsa(m, type = "emission"), "VC cycle")
  r <- suppressWarnings(sa_tsa(m, type = "emission"))
  expect_true("peak_at_vc_peak" %in% names(r$summary))
  expect_true(is.list(r$dn_check))
  expect_null(sa_tsa(m, type = "mass")$dn_check)
  expect_error(tsa_dn_check(best_model(sa_batch(d, factors = 2, models = 1, seed = 1, max_iter = 500))), "not dispersion")
})

test_that("a step at a known date is estimated and separated from the trend", {
  set.seed(5)
  day <- seq(as.Date("2010-01-01"), as.Date("2019-12-31"), by = "3 days"); n <- length(day)
  ty <- as.numeric(day - day[1]) / 365.25
  e <- as.numeric(stats::arima.sim(list(ar = 0.5), n)) * 0.3
  stepf <- ifelse(day >= as.Date("2015-11-20"), log(1.5), 0)            # +50% step, no trend
  v <- exp(0.3 * cos(2 * pi * ty) + stepf + e)
  x <- list(time = as.POSIXct(paste(day, "00:00"), tz = "UTC"), X = cbind(F1 = v), type = "mass")
  r <- sa_tsa(x, breaks = "2015-11-20", n_boot = 200)
  s <- r$summary
  expect_true(all(c("step1_pct", "step1_lo", "step1_hi", "step1_p", "step1_p_placebo", "trend_net_pct_yr") %in% names(s)))
  expect_gt(s$step1_pct, 25); expect_lt(s$step1_pct, 80)
  expect_lt(s$step1_lo, 50); expect_gt(s$step1_hi, 50)
  expect_lt(s$step1_p, 0.01); expect_lt(s$step1_p_placebo, 0.05)
  expect_lt(abs(s$trend_net_pct_yr), 3)
  expect_gt(s$trend_pct_yr, 2)                    # the plain trend mistakes the step for a trend
  expect_output(print(r), "2015-11-20")
  r0 <- sa_tsa(x, breaks = "2019-06-01", n_boot = 50)       # fewer than 12 months after: NA
  expect_true(is.na(r0$summary$step1_pct))
  expect_error(sa_tsa(x, breaks = "not a date"))
})

test_that("a curved trend without a step is not taken for a step", {
  set.seed(6)
  day <- seq(as.Date("2010-01-01"), as.Date("2019-12-31"), by = "3 days"); n <- length(day)
  ty <- as.numeric(day - day[1]) / 365.25
  e <- as.numeric(stats::arima.sim(list(ar = 0.5), n)) * 0.3
  lev <- -1.5 * plogis((ty - 4) / 1.2)             # steep decline that levels off (like sulfate)
  x <- list(time = as.POSIXct(paste(day, "00:00"), tz = "UTC"), X = cbind(F1 = exp(0.3 * cos(2 * pi * ty) + lev + e)),
            type = "mass")
  s <- sa_tsa(x, breaks = "2015-11-20", n_boot = 50)$summary
  expect_gt(s$step1_p_placebo, 0.05)
  expect_lt(abs(s$step1_pct), 25)
  expect_lt(s$trend_net_pct_yr, 0)                 # still a decline
})
