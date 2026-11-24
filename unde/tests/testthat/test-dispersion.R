dn_sim <- function(days = 60, seed = 3) {
  set.seed(seed)
  n <- 24 * days; t <- as.POSIXct("2022-01-01", tz = "UTC") + 3600 * (0:(n - 1)); h <- as.integer(format(t, "%H"))
  vc <- exp(log(800) + 1.2 * sin(2 * pi * (h - 9) / 24) + as.numeric(stats::filter(rnorm(n, 0, 0.15), 0.98, "recursive")))
  E <- cbind(1 + 1.5 * (h %in% 7:9) + 1.2 * (h %in% 17:20), 1 + 0.8 * (h %in% c(18:23, 0:6)), exp(rnorm(n, 0, 0.3)))
  E <- E * exp(matrix(rnorm(3 * n, 0, 0.35), n))
  G <- E / vc * 800
  F <- rbind(c(5, 1, 0.2, 2, 0.1, 0.5, 0.05), c(0.5, 4, 0.1, 0.3, 2, 0.2, 0.1), c(0.2, 0.3, 3, 0.1, 0.2, 2, 1.5))
  colnames(F) <- paste0("S", 1:7)
  X <- G %*% F; U <- 0.1 * X + 0.05; X <- pmax(X + matrix(rnorm(length(X)), nrow(X)) * U, 0.01)
  id <- format(t, "%Y-%m-%d %H:%M")
  list(t = t, vc = vc, E = E, G = G, id = id,
       data = sa_data(data.frame(Date = id, X, check.names = FALSE), data.frame(Date = id, U, check.names = FALSE),
                      index_col = "Date"))
}

test_that("ventilation coefficient of the samples", {
  t <- as.POSIXct("2022-01-01", tz = "UTC") + 3600 * (0:71); vc <- seq_along(t)
  expect_equal(sample_vc(t, t, vc)$vc, vc)
  d <- sample_vc(t[c(1, 25, 49)], t, vc)                      # daily samples: mean of 24 hours
  expect_equal(d$vc, c(mean(1:24), mean(25:48), mean(49:72)))
  expect_equal(d$n, c(24L, 24L, 24L))
  expect_true(is.na(sample_vc(t[1] - 86400 * 3, t, vc)$vc))  # no meteorological data
})

test_that("DN-PMF: normalized contributions follow the emissions, ambient ones the data", {
  s <- dn_sim()
  expect_error(sa_dispersion_normalize(s$data, c(s$vc[-1], NA)), "missing")
  dn <- sa_dispersion_normalize(s$data, stats::setNames(s$vc, s$id))
  expect_equal(unname(dn$conc[5, ] / s$data$conc[5, ]), rep(unname(s$vc[5] / mean(s$vc)), 7))
  expect_equal(dn$metrics$SN, s$data$metrics$SN)
  mc <- sa_polish(best_model(sa_batch(s$data, factors = 3, models = 3, seed = 1, max_iter = 5000)))
  md <- sa_polish(best_model(sa_batch(dn, factors = 3, models = 3, seed = 1, max_iter = 5000)))
  expect_false(is_dn(mc)); expect_true(is_dn(md))
  amb <- ambient_contributions(md)
  expect_equal(amb %*% md$H, md$W %*% md$H / md$dn, tolerance = 1e-10)
  r_conv <- apply(stats::cor(mc$W, s$E), 2, max)
  r_dn <- apply(stats::cor(ambient_contributions(md, "normalized"), s$E), 2, max)
  expect_true(all(r_dn > 0.9)); expect_true(all(r_dn > r_conv + 0.3))
  cmp <- compare_models(mc, md, c("PMF", "DN-PMF"))
  expect_true(all(cmp$factors$profile_r2 > 0.98)); expect_true(all(cmp$factors$contribution_r > 0.98))
  for (ty in c("species", "timeseries", "diel", "seasonal")) expect_s3_class(plot_compare_models(cmp, ty), "ggplot")
  expect_s3_class(plot_dispersion(dn), "ggplot")
  expect_s3_class(plot_contributions(md, scale = "normalized"), "ggplot")
  expect_equal(sum(factor_contributions(md)$shares$percent), 100)
})
