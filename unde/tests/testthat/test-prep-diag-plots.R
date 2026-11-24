# Data preparation options, diagnostics and plots.

test_that("equation-based uncertainty follows EPA PMF 5.0", {
  x <- matrix(c(0.5, 1, 4, 10), 2, 2, dimnames = list(NULL, c("a", "b")))
  u <- uncertainty_from_mdl(x, mdl = c(a = 1, b = 2), error_fraction = c(a = 0.1, b = 0.2))
  expect_equal(unname(u[1, "a"]), 5 / 6 * 1)                         # x <= MDL
  expect_equal(unname(u[2, "a"]), 5 / 6 * 1)                         # x == MDL
  expect_equal(unname(u[1, "b"]), sqrt((0.2 * 4)^2 + (0.5 * 2)^2))   # x > MDL
  expect_error(uncertainty_from_mdl(x, mdl = c(a = 1), error_fraction = 0.1), "missing")
})

test_that("missing values replaced by median, uncertainty 4 x median", {
  cc <- data.frame(a = c(1, NA, 3, 5), b = c(2, 3, 4, 5))
  uu <- data.frame(a = c(.1, .2, .3, .4), b = c(.2, NA, .4, .5))
  d <- sa_replace_missing(sa_data(cc, uu))
  expect_equal(d$conc[2, "a"], 3)
  expect_equal(d$unc[2, "a"], 12)
  expect_equal(d$unc[2, "b"], 4 * 3.5)
  expect_equal(nrow(sa_matrices(d)$V), 4)
})

test_that("total variable is weak; extra uncertainty is applied", {
  syn <- make_synthetic()
  d <- sa_data(as.data.frame(syn$V), as.data.frame(syn$U))
  d <- set_total(d, "S1")
  expect_equal(d$metrics["S1", "Category"], "weak")
  d <- set_total(d, NULL)
  expect_equal(d$metrics["S1", "Category"], "strong")
  d2 <- set_extra_uncertainty(d, 10)
  expect_equal(sa_matrices(d2)$U, sqrt(sa_matrices(d)$U^2 + (0.1 * sa_matrices(d)$V)^2))
})

test_that("dates are parsed in the common formats", {
  expect_s3_class(parse_sample_dates(c("6/22/2001 0:00", "6/22/2001 1:00")), "POSIXct")
  expect_s3_class(parse_sample_dates(c("2001-06-22", "2001-06-23")), "POSIXct")
  expect_null(parse_sample_dates(c("a", "b")))
})

syn <- make_synthetic()
m <- sa_polish(sa_run(syn$V, syn$U, factors = 3, seed = 4))

test_that("diagnostics, expected Q and contributions", {
  dg <- sa_diagnostics(m)
  expect_equal(nrow(dg), 10)
  expect_true(all(dg$r2 > 0.8))
  expect_equal(sum(dg$Q), m$Qtrue, tolerance = 1e-8)
  expect_equal(q_expected(m), 10 * 150 - 3 * (150 + 10))
  fc <- factor_contributions(m, total = "S1")
  expect_equal(rowSums(fc$series), unname(fitted(m)[, "S1"]), ignore_attr = TRUE)
  expect_equal(sum(fc$shares$percent), 100)
  ml <- label_factors(m, c("A", "B", "C"))
  expect_equal(factor_labels(ml), c("A", "B", "C"))
  expect_equal(rownames(ml$H), rownames(m$H))               # internal names kept
})

test_that("all plots build", {
  d <- sa_data(as.data.frame(syn$V), as.data.frame(syn$U))
  bs <- sa_bootstrap(m, n = 3, block_size = 10)
  ds <- sa_disp(m, dQmax = 4, features = 1)
  fp <- sa_fpeak(m, fpeak = c(-0.5, 0.5), polish = FALSE)
  plots <- list(plot_profiles(m), plot_profiles(m, errors = bs, type = "concentration"),
                plot_profiles(m, errors = ds, type = "concentration"),
                plot_contributions(m), plot_factor_shares(m), plot_fingerprint(m), plot_gspace(m, 1, 2),
                plot_residuals(m, species = c("S1", "S2")), plot_obs_pred(m, "S1"),
                plot_obs_pred(m, "S1", "time"), plot_sn(d), plot_species_ts(d, "S1"),
                plot_bootstrap(bs), plot_disp(ds), plot_fpeak(fp),
                plot_compare_profiles(m, fpeak_model(fp, 0.5)))
  for (p in plots) expect_no_error(ggplot2::ggplot_build(if (inherits(p, "patchwork")) p[[1]] else p))
  expect_error(unde_palette(9))
})

test_that("equation uncertainty below the MDL: 5/6 MDL or the same equation", {
  x <- data.frame(a = c(0.5, 2), b = c(3, 0.1))
  u1 <- uncertainty_from_mdl(x, c(a = 1, b = 1), 0.2)
  u2 <- uncertainty_from_mdl(x, c(a = 1, b = 1), 0.2, below_mdl = "equation")
  expect_equal(unname(u1[1, "a"]), 5 / 6)
  expect_equal(unname(u2[1, "a"]), sqrt(0.1^2 + 0.5^2))
  expect_equal(u1[2, "a"], u2[2, "a"])
})
