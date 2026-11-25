ex <- function(f) system.file("extdata", f, package = "unde")

d <- sa_data(ex("Dataset-StLouis-con.csv"), ex("Dataset-StLouis-unc.csv"))

test_that("sa_data detects index column, separators and categories", {
  expect_s3_class(d, "sa_data")
  expect_true(all(d$metrics$Category == "strong"))
  d2 <- set_category(d, rownames(d$metrics)[1:2], "bad")
  expect_equal(ncol(sa_matrices(d2)$V), ncol(d$conc) - 2)
  d3 <- set_category(d, rownames(d$metrics)[1], "weak")
  expect_equal(sa_matrices(d3)$U[, 1], d$unc[stats::complete.cases(d$conc, d$unc), 1] * 3,
               ignore_attr = TRUE)
  expect_error(set_category(d, "not-a-species", "bad"))
})

test_that("sa_data accepts data frames and drops incomplete rows with a warning", {
  cc <- data.frame(a = c(1, 2, NA, 4), b = c(2, 3, 4, 5))
  uu <- data.frame(a = c(.1, .2, .3, .4), b = c(.2, .3, .4, .5))
  x <- sa_data(cc, uu)
  expect_warning(m <- sa_matrices(x), "missing")
  expect_equal(nrow(m$V), 3)
})

test_that("single model run returns a consistent object", {
  m <- sa_run(d, factors = 4, seed = 1, max_iter = 2000)
  expect_s3_class(m, "sa_model")
  expect_equal(dim(m$W), c(nrow(m$V), 4))
  expect_equal(dim(m$H), c(4, ncol(m$V)))
  expect_true(all(m$W >= 0) && all(m$H >= 0))
  expect_equal(m$Qtrue, tail(m$q_list, 1))
  expect_equal(m$Qtrue, sum(residuals(m, scaled = TRUE)^2))
  expect_true(all(diff(m$q_list) <= 1e-6 * m$q_list[-1]))   # LS-NMF is monotone
})

test_that("seeds make runs reproducible; kmeans init works", {
  a <- sa_run(d, factors = 3, seed = 7, max_iter = 300)
  b <- sa_run(d, factors = 3, seed = 7, max_iter = 300)
  expect_identical(a$W, b$W)
  k <- sa_run(d, factors = 3, seed = 7, init_method = "kmeans", max_iter = 300)
  expect_true(is.finite(k$Qtrue))
})

test_that("robust fit lowers Q(robust) relative to the standard fit", {
  s <- sa_run(d, factors = 4, seed = 3, max_iter = 3000)
  r <- sa_run(d, factors = 4, seed = 3, max_iter = 3000, robust_fit = TRUE, robust_n = 200)
  expect_true(r$robust_fit)
  expect_lt(r$Qrobust, s$Qrobust)
})

test_that("ws-nmf runs and ls-nmf falls back to ws-nmf with negative data", {
  w <- sa_run(d, factors = 3, method = "ws-nmf", seed = 2, max_iter = 50)
  expect_equal(w$method, "ws-nmf")
  vu <- sa_matrices(d)
  vu$V[1, 1] <- -0.01
  expect_warning(f <- sa_run(vu$V, vu$U, factors = 3, max_iter = 20), "ws-nmf")
  expect_equal(f$method, "ws-nmf")
})

test_that("batch run selects the model with the lowest Q(robust)", {
  b <- sa_batch(d, factors = 4, models = 4, seed = 11, max_iter = 1500)
  s <- summary(b)
  expect_equal(nrow(s), 4)
  expect_equal(b$best, which.min(s$Q_robust))
  expect_identical(best_model(b), b$models[[b$best]])
  b2 <- sa_batch(d, factors = 4, models = 4, seed = 11, max_iter = 1500, best_robust = FALSE)
  expect_equal(b2$best, which.min(summary(b2)$Q_true))
})
