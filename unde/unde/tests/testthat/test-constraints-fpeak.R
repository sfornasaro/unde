# Constrained runs (EPA PMF semantics) and Fpeak.

syn <- make_synthetic()
m0 <- sa_run(syn$V, syn$U, factors = 3, seed = 4)
pm <- sa_polish(m0)

test_that("expression parser: EPA PMF and ESAT syntaxes give the same terms", {
  a <- parse_expression("[Factor 3|S4] - 0.6*[Factor 3|S3] = 0", pm)
  b <- parse_expression("(1*[factor:2|feature:3])-(0.6*[factor:2|feature:2])=0,250", pm)
  expect_equal(a$terms, b$terms)
  expect_equal(b$dQ, 250)
  expect_true(is.na(a$dQ))
  g <- parse_expression("2.5 * [Factor 1|#12] + [factor 2|S10] = 1", pm)
  expect_equal(g$terms$matrix, c("G", "F"))
  expect_equal(g$rhs, 1)
  expect_error(parse_expression("[Factor 9|S1] = 0", pm), "Unknown factor")
  expect_error(parse_expression("[Factor 1|nope] = 0", pm), "Unknown species")
})

test_that("hard constraints are exact; solution stays normalized", {
  cs <- rbind(constraint("set_zero", "F", 3, "S7"),
              constraint("set_base", "F", 1, "S1"),
              constraint("limits", "F", 2, "S3", min = 0.2, max = 0.4))
  x <- sa_constrain(m0, cs)
  b <- x$constrained$base
  expect_equal(unname(x$H[3, "S7"]), 0)
  expect_equal(unname(x$H[1, "S1"]), unname(b$H[1, "S1"]))
  expect_true(x$H[2, "S3"] >= 0.2 - 1e-12 && x$H[2, "S3"] <= 0.4 + 1e-12)
  expect_equal(unname(colMeans(x$W)), rep(1, 3), tolerance = 1e-8)
  expect_gte(x$constrained$dQ_true, -1e-6)
  expect_s3_class(x, "sa_model")
})

test_that("soft pulls respect their dQ limit; pull_to stops at the value", {
  cs <- rbind(constraint("pull_up", "F", 1, "S1", dQ_pct = 1),
              constraint("pull_to", "F", 2, "S1", value = 0.1, dQ_pct = 1))
  x <- sa_constrain(m0, cs)
  s <- x$constrained$soft
  up <- s[1, ]
  expect_gt(up$constrained, up$base)
  if (up$status == "dQ limit") expect_equal(up$dQ_alone, up$target_dQ, tolerance = 0.05)
  to <- sa_constrain(m0, constraint("pull_to", "F", 2, "S1", value = 0.1, dQ_pct = 1))$constrained$soft
  expect_true(to$status %in% c("reached", "dQ limit", "jump"))
  if (to$status == "reached") expect_equal(to$constrained, 0.1, tolerance = 1e-3)
  # stronger dQ limit pulls further
  x2 <- sa_constrain(m0, constraint("pull_up", "F", 1, "S1", dQ_pct = 3))
  x1 <- sa_constrain(m0, constraint("pull_up", "F", 1, "S1", dQ_pct = 1))
  expect_gt(x2$H[1, "S1"], x1$H[1, "S1"])
})

test_that("expressions are pulled towards their right-hand side", {
  e <- "[Factor 1|S2] - 1*[Factor 1|S1] = 0"
  x <- sa_constrain(m0, expressions = e, expr_dQ_pct = 2)
  b <- x$constrained$base
  r0 <- abs(b$H[1, "S2"] - b$H[1, "S1"]); r1 <- abs(x$H[1, "S2"] - x$H[1, "S1"])
  expect_lt(r1, r0)
})

test_that("constrained models feed the error estimation", {
  x <- sa_constrain(m0, constraint("set_zero", "F", 3, "S7"))
  b <- sa_bootstrap(x, n = 3, block_size = 10)
  expect_s3_class(b, "sa_bootstrap")
})

test_that("Fpeak: direction of the rotation and growth of dQ", {
  fp <- sa_fpeak(m0, fpeak = c(-2, -0.5, 0.5, 2))
  b <- fp$base
  cj <- colMeans(b$V)
  # total contribution with the profiles in the gauge of the base (F rows normalized)
  gsum <- function(W, H) sum(colSums(W) * rowSums(H / rep(cj, each = 3)) / rowSums(b$H / rep(cj, each = 3)))
  g0 <- gsum(b$W, b$H)
  g <- vapply(fp$runs, function(r) gsum(r$W, r$H), 1)
  expect_true(all(g[fp$summary$fpeak > 0] >= g0 - 1e-8))
  expect_true(all(g[fp$summary$fpeak < 0] <= g0 + 1e-8))
  s <- fp$summary
  expect_gte(s$dQ_robust[s$fpeak == 2], s$dQ_robust[s$fpeak == 0.5] - 1e-6)
  expect_gte(s$dQ_robust[s$fpeak == -2], s$dQ_robust[s$fpeak == -0.5] - 1e-6)
  fm <- fpeak_model(fp, 0.5)
  expect_s3_class(fm, "sa_model")
  expect_equal(unname(colMeans(fm$W)), rep(1, 3), tolerance = 1e-8)
  expect_error(sa_fpeak(m0, fpeak = 0))
})

test_that("error estimation of a constrained model keeps the constraints", {
  cs <- rbind(constraint("set_zero", "F", 3, "S7"),
              constraint("limits", "F", 2, "S3", min = 0.2, max = 0.4),
              constraint("pull_down", "F", 1, "S5", dQ_pct = 1))
  x <- sa_constrain(m0, cs)
  expect_false(is.null(x$constrained$spec))
  b <- sa_bootstrap(x, n = 4, block_size = 10, seed = 3)
  expect_true(all(vapply(b$runs, function(r) r$H[3, "S7"], 1) == 0))
  expect_true(all(vapply(b$runs, function(r) r$H[2, "S3"] >= 0.2 - 1e-9 && r$H[2, "S3"] <= 0.4 + 1e-9, TRUE)))
  d <- sa_disp(x, dQmax = 16, features = c("S3", "S5", "S7"))
  expect_true(all(d$raw$status[d$raw$factor == 3 & d$raw$species == 7] == "fixed"))
  iv <- d$intervals
  expect_equal(unlist(iv[iv$factor == 3 & iv$species == "S7", c("min", "max")]), c(min = 0, max = 0))
  s3 <- iv[iv$factor == 2 & iv$species == "S3", ]
  expect_true(s3$min >= 0.2 - 1e-9 && s3$max <= 0.4 + 1e-9)
  # the soft pull down stays active: upward room much smaller than without constraints
  du <- sa_disp(sa_polish(m0), dQmax = 16, features = "S5")
  up_c <- iv$max[iv$factor == 1 & iv$species == "S5"]
  up_u <- du$intervals$max[du$intervals$factor == 1 & du$intervals$species == "S5"]
  expect_lt(up_c, up_u)
  bd <- sa_bsdisp(x, bootstrap = b, features = "S5", dQmax = c(0.5, 4))
  expect_s3_class(bd, "sa_bsdisp")
})

test_that("constrained runs give the same result with parallel calibration", {
  cs <- rbind(constraint("pull_up", "F", 1, "S1", dQ_pct = 1), constraint("pull_down", "F", 2, "S3", dQ_pct = 1))
  a <- sa_constrain(m0, cs, cores = 1)
  b <- sa_constrain(m0, cs, cores = 2)
  expect_equal(a$H, b$H, tolerance = 1e-8)
})
