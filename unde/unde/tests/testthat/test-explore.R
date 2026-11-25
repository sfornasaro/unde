test_that("twice cross-validation picks the true number of factors", {
  syn <- make_synthetic(m = 150)
  cv <- sa_cv_factors(syn$V, syn$U, factors = 2:4, folds = 4, starts = 1, seed = 1, max_iter = 3000)
  expect_equal(unname(cv$suggested["cv", "min"]), 3)
  expect_true(cv$summary$cv[cv$summary$factors == 2] > 10 * cv$summary$cv[cv$summary$factors == 3])
  expect_s3_class(plot_cv(cv), "ggplot")
})

test_that("factor exploration computes fit, stability and genealogy indicators", {
  syn <- make_synthetic(m = 150)
  d <- sa_data(as.data.frame(syn$V), as.data.frame(syn$U))
  msgs <- character(0)
  x <- sa_explore_factors(d, factors = 2:4, runs = 3, bs_n = 5, disp = TRUE, disp_species = colnames(syn$V)[1:2],
                          seed = 1, max_iter = 3000, progress = function(m, f) msgs <<- c(msgs, m))
  t <- x$table
  expect_equal(t$factors, 2:4)
  expect_true(t$Q_robust_Qexp[1] > 2 && t$Q_robust_Qexp[2] < 1)       # 2 factors underfit
  expect_true(all(c("IM", "IS", "bs_min_mapped", "disp_swaps", "min_parent_r2", "flags") %in% names(t)))
  expect_true(is.na(t$min_parent_r2[1]))
  expect_equal(nrow(x$solutions[["3"]]$genealogy), 3L)
  expect_length(msgs, 9L)
  expect_equal(explore_model(x, 3)$factors, 3L)
  expect_s3_class(plot_explore(x), "ggplot")
  expect_s3_class(plot_genealogy(x), "ggplot")
  expect_output(print(x), "sa_explore")
})
