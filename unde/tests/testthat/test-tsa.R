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
