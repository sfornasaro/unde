ar_sim <- function(seed = 5, n = 500) {
  set.seed(seed); t <- as.POSIXct("2020-01-01", tz = "UTC") + 86400 * (0:(n - 1))
  ar <- function(phi) exp(as.numeric(stats::filter(rnorm(n, 0, .3), phi, "recursive")))
  G <- cbind(ar(.6), ar(.7), ar(.5), ar(.9))
  F <- rbind(c(5, 1, .3, 2, .1, .5, .05, 1, .2, .1), c(.5, 4, 1, .3, 2, .2, .1, .3, .1, .2),
             c(.2, .3, 3, .1, .2, 2, 1.5, .5, .1, .1), c(.1, .2, .1, .2, .1, .3, .2, .1, 3, 2))
  X <- G %*% F; U <- .1 * X + .02; X <- pmax(X + matrix(rnorm(length(X)), n) * U, .005)
  colnames(X) <- colnames(U) <- paste0("S", 1:10)
  id <- format(t, "%Y-%m-%d"); keep <- sort(sample(n, round(0.85 * n)))
  sa_data(data.frame(Date = id[keep], X[keep, ], check.names = FALSE),
          data.frame(Date = id[keep], U[keep, ], check.names = FALSE), index_col = "Date")
}

test_that("residual autocorrelation and cross-correlation point to a missing factor", {
  d <- ar_sim()
  m3 <- sa_polish(best_model(sa_batch(d, factors = 3, models = 2, seed = 1, max_iter = 5000)))
  m4 <- sa_polish(best_model(sa_batch(d, factors = 4, models = 2, seed = 1, max_iter = 5000)))
  a3 <- resid_autocorr(m3); a4 <- resid_autocorr(m4)
  expect_gt(a3$median_acf1, 0.15); expect_lt(abs(a4$median_acf1), 0.06)
  expect_gt(a3$pct_lb, 30); expect_lt(a4$pct_lb, 15)
  expect_true(all(c("acf1", "acf2", "LB", "LB_p", "n_pairs") %in% names(a4$species)))
  expect_lt(a4$species$n_pairs[1], nrow(m4$W))                 # gaps are not bridged
  expect_gt(resid_structure(m3)$ratio, resid_structure(m4)$ratio)
})

test_that("composite index: scores, lights, weights and robustness", {
  d <- ar_sim(n = 400)
  x <- sa_explore_factors(d, factors = 3:5, runs = 3, bs_n = 8, disp = FALSE, max_iter = 4000)
  expect_true(all(c("resid_struct", "resid_acf1", "pct_species_LB", "pct_species_KS") %in% names(x$table)))
  fi <- sa_factor_index(x, n_draws = 300)
  expect_s3_class(fi, "sa_factor_index")
  expect_equal(fi$best, 4L)
  expect_true(all(fi$index$I >= 0 & fi$index$I <= 1))
  expect_equal(sum(fi$index$pct_best), 100)
  s <- fi$scores
  expect_true(all(s$light[is.na(s$score)] == "n/a"))           # DISP and CV not computed
  # fit and residual criteria are always computed (regression test: unde 0.14.0 lost them)
  for (id in c("gain", "beyond3", "is")) expect_true(any(is.finite(s$score[s$id == id])), info = id)
  expect_true(all(s$light[s$id == "acf" & s$factors == 3] == "red"))
  expect_false("cv" %in% fi$families)
  # weights: only the fit family -> the index equals the fit score
  f1 <- sa_factor_index(x, weights = c(fit = 1, residuals = 0, stability = 0, structure = 0, cv = 0), n_draws = 0)
  expect_equal(f1$index$I, f1$index$fit)
  # custom thresholds
  cr <- factor_index_criteria(); cr$green[cr$id == "bs"] <- 100; cr$red[cr$id == "bs"] <- 99
  expect_true(any(sa_factor_index(x, criteria = cr, n_draws = 0)$scores$light[sa_factor_index(x, criteria = cr, n_draws = 0)$scores$id == "bs"] != "green") ||
              all(x$table$bs_min_mapped >= 100))
  for (ty in c("index", "lights")) expect_s3_class(plot_factor_index(fi, ty), "ggplot")
  expect_output(print(fi), "Highest index")
})
