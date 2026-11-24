test_that("effective variance least squares: algorithm of Watson et al. (1984)", {
  set.seed(7); m <- 12; p <- 4; n <- 40
  A <- matrix(rexp(m * p), m, p) + 0.01; sA <- 0.15 * A + 0.005
  S <- matrix(rexp(n * p, 0.5), n, p); C <- S %*% t(A); sC <- 0.1 * C + 0.02
  C <- C + matrix(rnorm(length(C)), n) * sC
  r <- evls_cmb(C, sC, A, sA)
  expect_true(all(r$converged))
  # independent check of the fixed point: weighted LS with the effective variance of the solution
  for (i in c(1, 17, 40)) {
    w <- 1 / (sC[i, ]^2 + as.numeric(sA^2 %*% r$S[i, ]^2) + 1e-30)
    M <- t(A) %*% diag(w) %*% A
    expect_equal(r$S[i, ], as.numeric(solve(M, t(A) %*% (w * C[i, ]))), tolerance = 1e-4)
    expect_equal(r$S_sd[i, ], sqrt(diag(solve(M))), tolerance = 1e-3)
  }
  # without profile uncertainty: ordinary weighted least squares in one step
  r0 <- evls_cmb(C, sC, A, 0 * sA)
  w <- 1 / sC[3, ]^2
  expect_equal(r0$S[3, ], as.numeric(solve(t(A) %*% (A * w), t(A) %*% (C[3, ] * w))), tolerance = 1e-10)
  expect_error(evls_cmb(C, sC, A[-1, ], sA), "Dimensions")
})

test_that("PMF-EVLS: contribution uncertainties from bootstrap or DISP profiles", {
  syn <- make_synthetic(m = 150)
  d <- sa_data(as.data.frame(syn$V), as.data.frame(syn$U))
  m <- sa_polish(best_model(sa_batch(d, factors = 3, models = 3, seed = 1, max_iter = 5000)))
  bs <- sa_bootstrap(m, n = 10, seed = 1); ds <- sa_disp(m, dQmax = 4)
  eb <- sa_evls(m, "bs", bootstrap = bs)
  ed <- sa_evls(m, disp = ds, total = colnames(m$H)[1])
  expect_equal(ed$profile_sigma, "disp")
  expect_equal(dim(ed$S), dim(m$W))
  expect_true(all(ed$summary$r_pmf > 0.99))
  expect_equal(ed$summary$evls_mean, rep(1, 3), tolerance = 0.05)
  expect_true(all(ed$summary$sd_mean_correlated > ed$summary$sd_mean_independent))
  expect_true(all(ed$summary$median_rel_sd > eb$summary$median_rel_sd))   # DISP includes rotational ambiguity
  expect_equal(ed$total$S[, 1], ed$S[, 1] * (m$H * colMeans(m$W))[1, 1])
  expect_error(sa_evls(m, "bsdisp"), "BS-DISP results needed")
  for (ty in c("timeseries", "mean")) expect_s3_class(plot_evls(ed, ty, "total"), "ggplot")
  expect_output(print(ed), "PMF-EVLS")
})

test_that("PMF-EVLS: half-interval conversion of Diemoz et al. (2026) doubles the profile sigma at dQmax 4", {
  syn <- make_synthetic(m = 120)
  d <- sa_data(as.data.frame(syn$V), as.data.frame(syn$U))
  m <- sa_polish(best_model(sa_batch(d, factors = 3, models = 2, seed = 1, max_iter = 3000)))
  ds <- sa_disp(m, dQmax = 4, features = colnames(m$H)[1:3])
  a <- suppressWarnings(sa_evls(m, disp = ds, disp_sigma = "dq")); b <- suppressWarnings(sa_evls(m, disp = ds))
  ok <- is.finite(a$sigma_F) & is.finite(b$sigma_F)
  expect_equal(b$sigma_F[ok], 2 * a$sigma_F[ok])
  expect_match(b$sigma_note, "Diemoz")
  expect_true(all(b$summary$median_rel_sd >= a$summary$median_rel_sd))
})
