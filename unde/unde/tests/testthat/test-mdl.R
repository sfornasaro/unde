test_that("MDL estimation from the data", {
  set.seed(1)
  n <- 24 * 200; t <- as.POSIXct("2020-01-01", tz = "UTC") + 3600 * (0:(n - 1))
  sig <- 5 + 4 * sin(2 * pi * (0:(n - 1)) / 24) + as.numeric(stats::filter(rnorm(n, 0, 0.3), 0.97, "recursive"))
  x <- pmax(sig, 0) + rnorm(n)                       # noise sigma 1: MDL 3
  sub <- x; sub[sub < 2] <- 1                        # values below MDL 2 replaced with MDL/2
  cens <- as.character(round(x, 2)); cens[x < 2.5] <- "<2.5"
  d <- data.frame(noise = round(x, 1), clipped = pmax(x, 0), sub = sub, cens = cens, stringsAsFactors = FALSE)
  e <- estimate_mdl(d, time = t)
  expect_equal(e$method, c("noise", "noise", "censored", "censored"))
  expect_true(all(abs(e$MDL[1:2] - 3) < 0.6))
  expect_equal(e$MDL[3:4], c(2, 2.5))
  expect_equal(e$mdl_resolution[1], 0.1)
  # daily data: no noise estimate
  e2 <- estimate_mdl(d[seq(1, n, 24), 1, drop = FALSE], time = t[seq(1, n, 24)])
  expect_true(is.na(e2$mdl_noise))
  expect_match(e2$note_noise, "not applicable")
  r <- replace_censored(d, skip = "noise")
  expect_true(is.numeric(r$cens))
  expect_equal(r$cens[x < 2.5][1], 1.25)
  expect_equal(unname(attr(r, "n_censored")["cens"]), sum(x < 2.5))
})
