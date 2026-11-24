# Tests of the components that extend ESAT (LM, polish, ALS-NNLS, PMF5 DISP, BS-DISP).

syn <- make_synthetic()
m0 <- sa_run(syn$V, syn$U, factors = 3, seed = 4, max_iter = 20000)
pm <- sa_polish(m0)

kkt <- function(m) {
  We <- 1 / m$U^2
  R <- (m$W %*% m$H - m$V) * We
  gH <- t(m$W) %*% R; gW <- R %*% t(m$H)
  # gradient relative to the scale of its terms
  sH <- max(abs(t(m$W) %*% (m$V * We))); sW <- max(abs((m$V * We) %*% t(m$H)))
  c(H = max(abs(gH[m$H > 0])) / sH, W = max(abs(gW[m$W > 0])) / sW,
    Hneg = min(0, gH[m$H == 0]) / sH, Wneg = min(0, gW[m$W == 0]) / sW)
}

test_that("sa_polish lowers Q to a stationary point and normalizes contributions", {
  expect_lte(pm$Qtrue, m0$Qtrue + 1e-8)
  expect_equal(unname(colMeans(pm$W)), rep(1, 3), tolerance = 1e-10)
  expect_equal(fitted(pm), fitted(sa_normalize(pm)), tolerance = 1e-10)
  g <- kkt(pm)
  expect_lt(g[["H"]], 1e-3); expect_lt(g[["W"]], 1e-3)
  expect_gte(g[["Hneg"]], -1e-6); expect_gte(g[["Wneg"]], -1e-6)
})

test_that("ALS-NNLS is monotone and converges to a KKT point", {
  a <- sa_run(syn$V, syn$U, factors = 3, method = "als-nnls", seed = 4,
              converge_delta = 1e-4, converge_n = 20)
  expect_true(all(diff(a$q_list) <= 1e-9 * a$q_list[-1]))
  g <- kkt(a)
  expect_lt(g[["H"]], 1e-3)
  expect_gte(g[["Hneg"]], -1e-6)
})

test_that("LM with a held element keeps it and the normalization, and Q rises", {
  Hf <- matrix(NA_real_, 3, 10); Hf[1, 2] <- pm$H[1, 2] * 1.2
  z <- unde:::.lm_fit(unname(pm$V), unname(pm$U), unname(pm$W), unname(pm$H), Hf, norm_factor = 1)
  expect_equal(z$H[1, 2], Hf[1, 2])
  expect_equal(mean(z$W[, 1]), 1, tolerance = 1e-10)
  expect_gt(z$q, pm$Qtrue)
})

test_that("swap detector", {
  W <- unname(pm$W)
  expect_false(unde:::.g_swap(W, W))
  expect_true(unde:::.g_swap(W[, c(2, 1, 3)], W))
})

d <- sa_disp(pm, dQmax = c(4, 16))

test_that("PMF5 DISP: targets reached, intervals bracket the base, grow with dQmax", {
  expect_s3_class(d, "sa_disp")
  f <- d$raw[d$raw$status == "found", ]
  expect_true(all(f$dQ >= f$dQmax - 0.1 - 1e-9 & f$dQ <= f$dQmax + 1e-9))
  b <- d$raw[d$raw$status == "bound", ]
  expect_true(all(b$value == 0 & b$dQ <= b$dQmax))
  iv <- d$intervals
  expect_true(all(iv$min <= iv$base + 1e-12 & iv$max >= iv$base - 1e-12))
  i4 <- iv[iv$dQmax == 4, ]; i16 <- iv[iv$dQmax == 16, ]
  expect_true(all(i16$max >= i4$max - 1e-9 & i16$min <= i4$min + 1e-9))
  expect_gt(d$largest_dQ_decrease, -0.1)          # polished base: no Q drop
  expect_true(all(d$swap_table == 0))              # well separated synthetic sources
})

test_that("PMF5 DISP displacement is a true constrained minimum", {
  # re-solve one displaced point from the base solution (different start): same dQ
  r <- d$raw[d$raw$status == "found" & d$raw$dQmax == 4 & d$raw$direction == "up", ][1, ]
  Hf <- matrix(NA_real_, 3, 10); Hf[r$factor, r$species] <- r$value
  z <- unde:::.lm_fit(unname(pm$V), unname(pm$U), d$W0, d$H0, Hf, norm_factor = r$factor)
  expect_equal(z$q - d$Q0, r$dQ, tolerance = 0.05)
})

test_that("ESAT-style DISP intervals are narrower than PMF5 DISP (frozen W)", {
  e <- sa_disp(pm, method = "esat", dQmax = 4, features = 1:3)
  p <- d$intervals[d$intervals$dQmax == 4 & d$intervals$species %in% c("S1", "S2", "S3"), ]
  ee <- e$intervals
  key <- function(x) paste(x$factor, x$species)
  ee <- ee[match(key(p), key(ee)), ]
  expect_true(mean((ee$max - ee$min) <= (p$max - p$min) + 1e-9) > 0.9)
})

test_that("bootstrap maps all factors on well separated sources; BS-DISP runs", {
  b <- sa_bootstrap(pm, n = 6, block_size = 10, seed = 5)
  expect_equal(unname(diag(b$mapping_table[, 1:3])), rep(6, 3))
  for (f in 1:3) expect_true(all(b$stats[[f]]$n == 6))
  bd <- sa_bsdisp(pm, bootstrap = b, features = "S1", dQmax = c(0.5, 4))
  expect_s3_class(bd, "sa_bsdisp")
  iv <- bd$intervals[bd$intervals$species == "S1", ]
  expect_true(all(iv$n == 6))
  expect_true(all(iv$min <= iv$max))
  expect_equal(bd$fit_swaps, 0)
})

test_that("PMF5 DISP intervals contain the true profiles (synthetic data)", {
  # true profiles on the PMF scale (mean contribution = 1), matched to fitted factors
  Ht <- syn$H * colMeans(syn$W)
  ord <- apply(stats::cor(t(d$H0), t(Ht))^2, 1, which.max)
  iv <- d$intervals[d$intervals$dQmax == 16, ]
  truth <- Ht[cbind(ord[iv$factor], match(iv$species, colnames(syn$V)))]
  big <- truth > 0.5                                  # major species of each factor
  inside <- truth >= iv$min - 1e-9 & truth <= iv$max + 1e-9
  expect_gt(mean(inside[big]), 0.8)
})
