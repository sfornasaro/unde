make_lab_change <- function() {
  set.seed(3)
  days <- seq(as.Date("2012-01-01"), as.Date("2019-12-31"), by = "3 days"); n <- length(days)
  g <- cbind(exp(-0.07 * as.numeric(days - days[1]) / 365.25) * rlnorm(n, 0, 0.4), rlnorm(n, 0, 0.5))
  F <- rbind(c(SO4 = 3, NO3 = 0.2, Fe = 0.002, Cu = 0.0005), c(SO4 = 0.3, NO3 = 1.5, Fe = 0.05, Cu = 0.004))
  X <- g %*% F * matrix(rlnorm(n * 4, 0, 0.08), n)
  mdl <- matrix(c(0.01, 0.01, 0.002, 0.0006), n, 4, byrow = TRUE, dimnames = list(NULL, colnames(F)))
  mdl[days >= as.Date("2016-01-01"), c("Fe", "Cu")] <- mdl[days >= as.Date("2016-01-01"), c("Fe", "Cu")] * 8
  id <- format(days)
  list(d = sa_data(data.frame(Date = id, X, check.names = FALSE),
                   data.frame(Date = id, 0.08 * X, check.names = FALSE), index_col = "Date"),
       mdl = data.frame(Date = id, mdl, check.names = FALSE), X = X, days = days)
}

test_that("sa_harmonize uses one MDL and one relative uncertainty per species", {
  s <- make_lab_change()
  h <- sa_harmonize(s$d, s$mdl, breaks = "2016-01-01")
  hm <- h$harmonized
  expect_equal(hm$mdl_harmonized, c(0.01, 0.01, 0.016, 0.0048))
  expect_equal(hm$rel_unc[1], 0.08, tolerance = 1e-9)
  # below the harmonized MDL: MDL*/2 with 5/6 MDL*, in both periods
  low <- s$X[, "Cu"] < 0.0048
  expect_true(any(low[s$days < as.Date("2016-01-01")]))
  expect_equal(unname(h$conc[low, "Cu"]), rep(0.0024, sum(low)))
  expect_equal(unname(h$unc[low, "Cu"]), rep(5 / 6 * 0.0048, sum(low)))
  # above: r x + MDL*/3
  hi <- !low
  r <- hm$rel_unc[4]   # too few values above 3 MDL*: default 0.1
  expect_equal(r, 0.1)
  expect_equal(unname(h$unc[hi, "Cu"]), unname(r * s$X[hi, "Cu"] + 0.0048 / 3), tolerance = 1e-9)
  expect_gt(hm$pct_below_after[4], hm$pct_below_before[4])
  expect_identical(h$metrics$Category, s$d$metrics$Category)
  expect_error(sa_harmonize(s$d, s$mdl, breaks = "not a date"))
})

test_that("a per-species MDL vector is accepted", {
  s <- make_lab_change()
  h <- sa_harmonize(s$d, c(SO4 = 0.01, NO3 = 0.01, Fe = 0.002, Cu = 0.0006), breaks = "2016-01-01")
  expect_equal(h$harmonized$mdl_harmonized, c(0.01, 0.01, 0.002, 0.0006))
})

test_that("sa_tsa analyses measured species and sa_trend_check pairs them with factors", {
  s <- make_lab_change()
  ts <- sa_tsa(s$d, factors = "SO4", n_boot = 50)
  expect_equal(ts$summary$factor, "SO4")
  expect_lt(ts$summary$trend_pct_yr, 0)
  m <- best_model(sa_batch(s$d, factors = 2, models = 3, seed = 1))
  tc <- sa_trend_check(m, s$d, species = c("SO4", "NO3"), breaks = "2016-01-01", n_boot = 50)
  expect_s3_class(tc, "sa_trend_check")
  expect_equal(nrow(tc), 2)
  expect_true(all(c("species_trend_pct_yr", "factor_trend_pct_yr", "difference",
                    "species_step1_pct", "factor_step1_pct") %in% names(tc)))
  expect_equal(tc$difference, tc$factor_trend_pct_yr - tc$species_trend_pct_yr)
  expect_true(is.finite(attr(tc, "mean_abs_diff")))
  expect_output(print(tc), "Mean absolute difference")
  expect_error(sa_trend_check(m, s$d, species = "Zn"))
})
