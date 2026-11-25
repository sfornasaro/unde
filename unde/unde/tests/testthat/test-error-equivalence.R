# Equivalence of the error-estimation port with the original ESAT code
# (fixtures from tools/make_fixtures_error.py).

fx <- function(f) test_path("fixtures", f)
rd <- function(f) unname(as.matrix(utils::read.csv(fx(f), header = FALSE)))
me <- jsonlite::read_json(fx("meta_error.json"))
V <- rd("baltimore_V.csv"); U <- rd("baltimore_U.csv")
colnames(V) <- colnames(U) <- paste0("F", seq_len(ncol(V)) - 1L)
Wb <- rd("err_base_W.csv"); Hb <- rd("err_base_H.csv")
k <- 6

base_model <- structure(list(
  W = Wb, H = `colnames<-`(Hb, colnames(V)), V = V, U = U,
  Qtrue = me$err_base_Qtrue, Qrobust = me$err_base_Qrobust, factors = k, method = "ls-nmf",
  seed = 42, robust_alpha = 4, robust_fit = FALSE,
  control = list(max_iter = 300L, converge_delta = 0.1, converge_n = 100L, robust_n = 200L)),
  class = "sa_model")

test_that("optimal block length equals recombinator (Politis-White) as used by ESAT", {
  ref <- rd("obl_b_star.csv")
  ob <- optimal_block_length(V, summarize = FALSE)
  expect_equal(ob$b_star_sb, ref[, 1], tolerance = 1e-10)
  expect_equal(ob$b_star_cb, ref[, 2], tolerance = 1e-10)
  expect_equal(optimal_block_length(V), me$obl_esat)
})

runs <- lapply(seq_along(me$bs_runs), function(i) {
  r <- me$bs_runs[[i]]
  list(W = rd(sprintf("bs_run%d_W.csv", i)), H = rd(sprintf("bs_run%d_H.csv", i)),
       Qrobust = r$Qrobust, index = unlist(r$index) + 1L,
       mapping = data.frame(factor = seq_len(k),
                            match = vapply(r$mapping, function(m) m$match + 1L, numeric(1)),
                            r2 = vapply(r$mapping, `[[`, numeric(1), "r2"),
                            mapped = vapply(r$mapping, `[[`, logical(1), "mapped")))
})

test_that("factor mapping equals ESAT map_contributions", {
  for (r in runs) {
    mp <- map_factors(r$H, Hb, threshold = 0.6)
    expect_equal(mp$match, r$mapping$match)
    expect_equal(mp$mapped, r$mapping$mapped)
    # ESAT zeroes values < 1e-8 in the stored H after the mapping was computed
    expect_equal(mp$r2, r$mapping$r2, tolerance = 1e-6)
  }
})

test_that("bootstrap block indices: consecutive blocks; ESAT never draws the last block", {
  set.seed(1)
  for (rep in 1:50) {
    idx <- unde:::.block_indices(630, 40, esat_compat = TRUE)
    expect_length(idx, 630)
    expect_true(all(idx <= 600))                      # last block (601..630) never drawn
  }
  set.seed(2)
  all_idx <- unlist(lapply(1:200, function(i) unde:::.block_indices(630, 40)))
  expect_true(any(all_idx > 600))                     # fixed version reaches the last block
  # ESAT's actual resamples are made of consecutive blocks starting at multiples of 40
  for (r in runs) {
    starts <- r$index[c(TRUE, diff(r$index) != 1)]
    expect_true(all((starts - 1) %% 40 == 0))
  }
})

test_that("bootstrap summary tables equal ESAT (assign = 'index')", {
  # ESAT computes the statistics on profiles rounded to 4 decimals, then zeroes < 1e-5
  r_runs <- lapply(runs, function(r) { H <- round(r$H, 4); H[H < 1e-5] <- 0; r$H <- H; r })
  bm <- base_model
  Hz <- Hb; Hz[Hz < 1e-5] <- 0
  bm$H <- `colnames<-`(Hz, colnames(V))
  res <- unde:::.bs_compile(bm, r_runs, assign = "index")
  expect_equal(unname(res$mapping_table), matrix(unlist(me$bs_mapping_table), k, byrow = TRUE))
  expect_equal(unname(unlist(res$q_summary[1, c("min", "p25", "median", "p75", "max")])),
               unlist(me$bs_q), tolerance = 1e-10)
  for (f in seq_len(k)) {
    s <- res$stats[[f]]; ref <- me$bs_stats[[f]]
    for (col in c("mean", "sd", "p05", "p25", "median", "p75", "p95"))
      expect_equal(s[[col]], unlist(ref[[col]]), tolerance = 1e-10, info = paste(f, col))
    expect_equal(s$within_IQR, unlist(ref$within), info = paste(f, "within IQR"))
  }
})

test_that("DISP (method = 'esat') search equals ESAT Displacement", {
  d <- sa_disp(base_model, method = "esat", features = c(1, 21))
  ref <- do.call(rbind, lapply(me$disp_rows, as.data.frame))
  key <- function(x) paste(x$direction, x$factor, x$species, x$dQmax)
  r <- d$raw[match(key(ref), key(d$raw)), ]
  expect_equal(nrow(ref), 2 * k * 2 * 4)
  expect_false(anyNA(r$value))
  expect_equal(r$evals, ref$steps)
  expect_equal(r$value, ref$value, tolerance = 1e-10)
  expect_equal(r$dQ, ref$dQ, tolerance = 1e-8)
  expect_equal(r$percent, ref$percent, tolerance = 1e-10)
  expect_equal(r$conc, ref$conc, tolerance = 1e-10)
})
