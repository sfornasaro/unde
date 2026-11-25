roll_sim <- function(years = 4, seed = 11) {
  set.seed(seed); n <- 365 * years; t <- as.POSIXct("2015-01-01", tz = "UTC") + 86400 * (0:(n - 1))
  G <- matrix(exp(rnorm(3 * n, 0, 0.5)), n)
  F0 <- rbind(c(5, 1, 0.3, 2, 0.1, 0.5, 0.05, 1), c(0.5, 4, 1, 0.3, 2, 0.2, 0.1, 0.3), c(0.2, 0.3, 3, 0.1, 0.2, 2, 1.5, 0.5))
  drift <- seq(1, 1.5, length.out = n); X <- matrix(0, n, 8)
  for (i in 1:n) { F <- F0; F[2, 3] <- F0[2, 3] * drift[i]; X[i, ] <- G[i, ] %*% F }
  U <- 0.1 * X + 0.02; X <- pmax(X + matrix(rnorm(length(X)), n) * U, 0.005)
  colnames(X) <- colnames(U) <- paste0("S", 1:8); id <- format(t, "%Y-%m-%d")
  list(F0 = F0, t = t, data = sa_data(data.frame(Date = id, X, check.names = FALSE),
                                      data.frame(Date = id, U, check.names = FALSE), index_col = "Date"))
}

test_that("rolling defaults follow the sampling interval", {
  t0 <- as.POSIXct("2020-01-01", tz = "UTC")
  expect_equal(rolling_defaults(t0 + 3600 * 0:500)[c("window", "step")], list(window = 14, step = 1))
  expect_equal(rolling_defaults(t0 + 86400 * 0:500)[c("window", "step")], list(window = 365, step = 30))
  expect_equal(rolling_defaults(t0 + 3 * 86400 * 0:500)[c("window", "step")], list(window = 730, step = 60))
})

test_that("rolling PMF follows a drifting profile within the a-value band", {
  s <- roll_sim()
  ref <- sa_polish(best_model(sa_batch(s$data, factors = 3, models = 3, seed = 1, max_iter = 5000)))
  p2 <- unde:::.match_factors(ref$H, s$F0, colMeans(s$data$conc))$perm
  f2 <- which(p2 == 2)
  msg <- character(0)
  ro <- sa_rolling(s$data, ref, step = 60, runs = 2, progress = function(m, f) msg <<- c(msg, m))
  expect_s3_class(ro, "sa_rolling")
  expect_true(all(ro$windows$accepted))
  expect_true(length(msg) > 0)
  acc <- which(ro$windows$accepted)
  ratio <- ro$profiles[acc, f2, "S3"] / ro$Href[f2, "S3"]
  expect_true(all(ratio >= 0.8 - 1e-6 & ratio <= 1.2 + 1e-6))     # a-value band
  expect_gt(stats::cor(seq_along(ratio), ratio), 0.8)               # increasing in time
  expect_equal(sum(ro$n_windows > 0), nrow(s$data$conc))
  # anchored profiles keep the reference scale: sum_j H_kj / c_j as in the reference
  cj <- colMeans(sa_matrices(s$data)$V)
  expect_equal(as.numeric(ro$profiles[acc[1], , ] %*% (1 / cj)), as.numeric(ro$Href %*% (1 / cj)), tolerance = 1e-6)
  rf <- sa_rolling(s$data, ref, step = 120, anchor = NULL, runs = 2, cores = 2)
  expect_equal(rf$params$anchor, character(0))
  for (ty in c("profiles", "contributions")) expect_s3_class(plot_rolling(ro, ty, f2), "ggplot")
  expect_s3_class(compare_models(ref, ro$model, c("static", "rolling")), "sa_model_comparison")
  expect_output(print(ro), "sa_rolling")
  expect_error(sa_rolling(s$data, ref, window = 30, step = 30), "No window accepted|fewer")
})
