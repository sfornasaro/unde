# End-to-end test of the server logic on the St. Louis example dataset.
test_that("full workflow runs through the server", {
  options(undeapp.lang = "it")
  shiny::testServer(undeapp::app_server, {
    session$setInputs(src = "example", example = "StLouis", replace_missing = TRUE, unc_mode = "file",
                      index_col = "", err_bars = "none", c_matrix = "F")
    session$setInputs(load = 1)
    expect_equal(dim(rv$data$conc), c(418L, 13L))
    session$setInputs(weak = character(0), bad = "Se", total = "Mass", extra_unc = 5, apply_cat = 1)
    expect_equal(rv$data$metrics["Mass", "Category"], "weak")
    expect_equal(rv$data$metrics["Se", "Category"], "bad")
    session$setInputs(factors = 4, n_runs = 2, method = "ls-nmf", seed = 1, cores = 1, max_iter = 2000,
                      conv_delta = 0.1, conv_n = 100, robust_fit = FALSE, polish = TRUE)
    session$setInputs(run_base = 1)
    expect_s3_class(rv$model, "sa_model")
    expect_equal(ncol(rv$model$H), 12L)                      # Se excluded
    session$setInputs(g1 = "Factor 1", g2 = "Factor 2", res_species = "SO4", op_species = "SO4")
    for (o in c("profiles_plot", "contrib_plot", "shares_plot", "finger_plot", "gspace_plot",
                "res_plot", "op_scatter", "diag_table")) expect_no_error(output[[o]])
    session$setInputs(bs_n = 3, bs_block = 0, bs_r2 = 0.6, bs_seed = 1, bs_cores = 1, run_bs = 1)
    expect_s3_class(rv$bs, "sa_bootstrap")
    session$setInputs(disp_species = "SO4", disp_dq = "4", disp_cores = 1, run_disp = 1)
    expect_s3_class(rv$disp, "sa_disp")
    session$setInputs(err_bars = "disp", err_level = "4")
    expect_no_error(output$profiles_plot)
    session$setInputs(fp_values = "-0.5, 0.5", fp_kappa = 0.03, run_fp = 1)
    expect_equal(nrow(rv$fpeak$summary), 2L)
    session$setInputs(c_type = "set_zero", c_factor = "Factor 2", c_element = "Pb", c_value = 0,
                      c_min = 0, c_max = 1, c_dq = 0.5, c_add = 1)
    session$setInputs(c_expr = "", c_expr_dq = 0.5, run_con = 1)
    expect_equal(unname(rv$constrained$H["Factor 2", "Pb"]), 0)
    session$setInputs(lab_1 = "A", lab_2 = "B", lab_3 = "C", lab_4 = "D", apply_labels = 1)
    expect_equal(unde::factor_labels(rv$model), c("A", "B", "C", "D"))
    tabs <- undeapp:::model_tables(rv)
    expect_true(all(c("profiles_conc", "contributions_total", "bs_stats", "disp_intervals",
                      "fpeak_runs", "constraints") %in% names(tabs)))
    # constrained model as current model: previous error estimates are cleared and a new
    # bootstrap keeps the constraint
    session$setInputs(con_use = 1)
    expect_s3_class(rv$model, "sa_constrained")
    expect_null(rv$disp)
    session$setInputs(run_bs = 2)
    expect_true(all(vapply(rv$bs$runs, function(r) r$H["Factor 2", "Pb"], 1) == 0))
    session$setInputs(quit = 1)                              # confirmation dialog only
  })
})

test_that("both interface languages build", {
  for (l in c("it", "en")) {
    options(undeapp.lang = l)
    expect_s3_class(undeapp::app_ui(), "shiny.tag.list")
  }
  options(undeapp.lang = "it")
  expect_equal(undeapp:::tr("tab_data"), "Dati")
})

test_that("uncertainties computed in the app from the MDL / error fraction table", {
  options(undeapp.lang = "it")
  cf <- system.file("extdata", "Dataset-Baltimore_con.txt", package = "unde")
  mf <- system.file("extdata", "Dataset-Baltimore_unc_eqn.txt", package = "unde")
  shiny::testServer(undeapp::app_server, {
    session$setInputs(src = "files", unc_mode = "calc", index_col = "", replace_missing = TRUE,
                      below_mdl = "equation", conc_file = list(datapath = cf, name = basename(cf)))
    session$flushReact()
    expect_equal(nrow(rv$mdl), 26L)
    expect_true(all(is.na(rv$mdl$MDL)))
    # incomplete table: loading is blocked
    session$setInputs(load = 1)
    expect_null(rv$data)
    # error fraction for all, then MDL edited by hand for one species
    session$setInputs(ef_all = 15, ef_all_apply = 1)
    expect_true(all(rv$mdl$EF_pct == 15))
    session$setInputs(mdl_table_cell_edit = list(row = 1, col = 1, value = "0,05"))
    expect_equal(rv$mdl$MDL[1], 0.05)
    session$setInputs(load = 2)
    expect_null(rv$data)
    # table filled from the PMF5 equation file (MDL row, error fraction % row)
    session$setInputs(mdl_file = list(datapath = mf, name = basename(mf)))
    expect_false(anyNA(rv$mdl$MDL))
    session$setInputs(load = 3)
    expect_equal(dim(rv$data$conc), c(630L, 26L))   # 27 empty rows dropped
    x <- rv$data$conc[, "Sulfate"]
    expect_equal(unname(rv$data$unc[, "Sulfate"]), unname(sqrt((0.1 * x)^2 + (0.5 * 0.112)^2)))
    # PMF 5.0 user guide rule below the MDL
    session$setInputs(below_mdl = "five_sixths", load = 4)
    expect_equal(unname(rv$data$unc[, "Sulfate"]),
                 unname(ifelse(x <= 0.112, 5 / 6 * 0.112, sqrt((0.1 * x)^2 + (0.5 * 0.112)^2))))
    expect_no_error(output$mdl_table)
    # the same file under a new upload keeps nothing from the previous one
    tmp <- tempfile(fileext = ".txt"); file.copy(cf, tmp)
    session$setInputs(conc_file = list(datapath = tmp, name = "other.txt"))
    session$flushReact()
    expect_true(all(is.na(rv$mdl$MDL))); expect_true(all(is.na(rv$mdl$EF_pct)))
    # with an example or an uncertainty file the table is not shown
    session$setInputs(src = "example")
    expect_error(output$mdl_table)
    session$setInputs(src = "files", unc_mode = "file")
    expect_error(output$mdl_table)
    session$setInputs(unc_mode = "calc")
    expect_no_error(output$mdl_table)
  })
})

test_that("number-of-factors exploration runs in the background and sets the base model", {
  options(undeapp.lang = "en")
  shiny::testServer(undeapp::app_server, {
    session$setInputs(src = "example", example = "StLouis", replace_missing = TRUE, unc_mode = "file",
                      index_col = "", load = 1, polish = TRUE)
    session$setInputs(nf_range = c(2, 3), nf_runs = 2, nf_method = "ls-nmf", nf_seed = 1, nf_max_iter = 1000,
                      nf_bs = TRUE, nf_bs_n = 5, nf_disp = FALSE, nf_dQmax = 4, nf_cv = TRUE,
                      nf_folds = 3, nf_starts = 1, nf_threshold = 80, nf_cores = 1)
    session$setInputs(nf_run = 1)
    expect_equal(nf$status, "running")
    t0 <- Sys.time()
    while (is.null(rv$explore) && difftime(Sys.time(), t0, units = "secs") < 240) {
      Sys.sleep(1); session$elapse(1000)
    }
    expect_s3_class(rv$explore, "sa_explore")
    expect_equal(rv$explore$table$factors, 2:3)
    expect_true(all(c("cv", "bs_min_mapped", "flags") %in% names(rv$explore$table)))
    for (o in c("nf_table", "nf_plot", "nf_gen_plot", "nf_cv_plot", "nf_progress")) expect_no_error(output[[o]])
    session$setInputs(nf_pick = "3", nf_use = 1)
    expect_equal(rv$model$factors, 3L)
    expect_s3_class(rv$bs, "sa_bootstrap")
    expect_true(all(c("factor_number", "factor_genealogy") %in% names(undeapp:::model_tables(rv))))
    # a second job can be stopped
    session$setInputs(nf_run = 2)
    expect_equal(nf$status, "running")
    session$setInputs(nf_cancel = 1)
    expect_equal(nf$status, "cancelled")
  })
})

test_that("MDL estimated from the data fills only empty cells; '<x' values are replaced", {
  options(undeapp.lang = "it")
  set.seed(2)
  n <- 24 * 120
  tt <- format(as.POSIXct("2021-01-01", tz = "UTC") + 3600 * (0:(n - 1)), "%Y-%m-%d %H:%M")
  base <- 5 + 4 * sin(2 * pi * (0:(n - 1)) / 24)
  a <- round(pmax(base + rnorm(n), 0), 1)
  b <- round(2 * base + rnorm(n, 0, 2), 2); bc <- as.character(b); bc[b < 3] <- "<3"
  cc <- round(base * 0.5 + rnorm(n, 0, 0.5), 2)
  f <- tempfile(fileext = ".csv")
  utils::write.csv(data.frame(Date = tt, A = a, B = bc, C = cc), f, row.names = FALSE)
  shiny::testServer(undeapp::app_server, {
    session$setInputs(src = "files", unc_mode = "calc", index_col = "", replace_missing = TRUE,
                      below_mdl = "equation", conc_file = list(datapath = f, name = "conc.csv"))
    session$flushReact()
    session$setInputs(mdl_table_cell_edit = list(row = 3, col = 1, value = "0.7"))   # C entered by hand
    session$setInputs(mdl_estimate = 1)
    expect_equal(rv$mdl$source, c("est:noise", "est:censored", "manual"))
    expect_equal(rv$mdl$MDL[2], 3)
    expect_equal(rv$mdl$MDL[3], 0.7)
    expect_true(abs(rv$mdl$MDL[1] - 3) < 0.8)
    expect_no_error(output$mdl_table); expect_no_error(output$mdl_est_table)
    session$setInputs(ef_all = 10, ef_all_apply = 1, load = 1)
    expect_equal(dim(rv$data$conc), c(n, 3L))
    expect_equal(unname(rv$data$conc[b < 3, "B"][1]), 1.5)
  })
})

test_that("bootstrap start: base solution (default) or random values", {
  options(undeapp.lang = "en")
  shiny::testServer(undeapp::app_server, {
    session$setInputs(src = "example", example = "StLouis", replace_missing = TRUE, unc_mode = "file",
                      index_col = "", load = 1)
    session$setInputs(factors = 3, n_runs = 2, method = "ls-nmf", seed = 1, cores = 1, max_iter = 3000,
                      conv_delta = 0.1, conv_n = 100, robust_fit = FALSE, polish = TRUE, run_base = 1)
    for (iw in c("fit", "random")) {
      session$setInputs(bs_n = 4, bs_block = 0, bs_r2 = 0.6, bs_seed = 1, bs_cores = 1, bs_init = iw,
                        run_bs = if (iw == "fit") 1 else 2)
      expect_s3_class(rv$bs, "sa_bootstrap")
      expect_equal(rv$bs$params$init_W %||% iw, iw)
    }
  })
})

test_that("DN-PMF from a meteorological file, saved models and comparison", {
  options(undeapp.lang = "it")
  set.seed(4)
  n <- 24 * 40; t <- as.POSIXct("2022-01-01", tz = "UTC") + 3600 * (0:(n - 1)); h <- as.integer(format(t, "%H"))
  mlh <- 300 + 900 * pmax(sin(2 * pi * (h - 6) / 24), 0) * exp(rnorm(n, 0, 0.2)); ws <- 1 + 3 * runif(n)
  E <- cbind(1 + 1.5 * (h %in% 7:9), 1 + 0.8 * (h %in% c(18:23, 0:6)), exp(rnorm(n, 0, 0.3))) * exp(matrix(rnorm(3 * n, 0, 0.3), n))
  G <- E / (mlh * ws) * 1500
  F <- rbind(c(5, 1, 0.2, 2, 0.1), c(0.5, 4, 0.1, 0.3, 2), c(0.2, 0.3, 3, 0.1, 0.2)); colnames(F) <- paste0("S", 1:5)
  X <- G %*% F; X <- round(pmax(X * exp(rnorm(length(X), 0, 0.1)), 0.01), 3)
  id <- format(t, "%Y-%m-%d %H:%M")
  fc <- tempfile(fileext = ".csv"); fm <- tempfile(fileext = ".csv")
  utils::write.csv(data.frame(Date = id, X), fc, row.names = FALSE)
  met <- data.frame(time = id, blh = round(mlh, 1), wind_speed = round(ws, 2))
  utils::write.csv(met[-(1:5), ], fm, row.names = FALSE)                     # first 5 hours missing
  shiny::testServer(undeapp::app_server, {
    session$setInputs(src = "files", unc_mode = "calc", index_col = "", replace_missing = TRUE, below_mdl = "equation",
                      dn = FALSE, dn_src = "file", conc_file = list(datapath = fc, name = "conc.csv"))
    session$flushReact()
    session$setInputs(mdl_estimate = 1, ef_all = 10, ef_all_apply = 1, load = 1)
    expect_null(rv$data$dn)
    run <- function(k) session$setInputs(factors = 3, n_runs = 2, method = "ls-nmf", seed = 1, cores = 1, max_iter = 3000,
                                         conv_delta = 0.1, conv_n = 100, robust_fit = FALSE, polish = TRUE, run_base = k)
    run(1)
    session$setInputs(save_name = "PMF", save_model = 1)
    # DN-PMF: meteorological data missing for 5 samples -> blocked
    session$setInputs(dn = TRUE, met_file = list(datapath = fm, name = "meteo.csv"))
    expect_equal(length(rv$met$vc), n - 5)
    session$setInputs(load = 2)
    expect_null(rv$data$dn)
    utils::write.csv(met, fm, row.names = FALSE)
    session$setInputs(met_file = list(datapath = fm, name = "meteo.csv"), load = 3)
    expect_equal(length(rv$data$dn), n)
    expect_equal(unname(rv$data$dn_vc), mlh * ws, tolerance = 0.01)
    for (o in c("dn_summary", "dn_plot")) expect_no_error(output[[o]])
    run(2)
    expect_true(unde::is_dn(rv$model))
    session$setInputs(contrib_scale = "normalized"); expect_no_error(output$contrib_plot)
    session$setInputs(save_name = "DN-PMF", save_model = 2)
    expect_equal(names(rv$saved), c("PMF", "DN-PMF"))
    session$setInputs(cmp_a = "PMF", cmp_b = "DN-PMF", cmp_type = "diel", cmp_scale = "normalized")
    expect_true(all(cmp()$factors$profile_r2 > 0.9))
    expect_no_error(output$cmp_table); expect_no_error(output$cmp_plot)
  })
})

test_that("PMF-EVLS contribution uncertainties in the error estimation tab", {
  options(undeapp.lang = "it")
  shiny::testServer(undeapp::app_server, {
    session$setInputs(src = "example", example = "StLouis", replace_missing = TRUE, unc_mode = "file",
                      index_col = "", load = 1)
    session$setInputs(factors = 3, n_runs = 2, method = "ls-nmf", seed = 1, cores = 1, max_iter = 3000,
                      conv_delta = 0.1, conv_n = 100, robust_fit = FALSE, polish = TRUE, run_base = 1)
    session$setInputs(evls_src = "disp", evls_dq = "4", evls_conv = "half", evls_species = character(0), total = "", run_evls = 1)
    expect_null(rv$evls)                                   # no DISP yet: error shown, nothing computed
    sp <- colnames(rv$model$H)
    session$setInputs(disp_species = sp[1:2], disp_dq = "4", disp_cores = 1, run_disp = 1)
    session$setInputs(run_evls = 2)
    expect_s3_class(rv$evls, "sa_evls")
    expect_equal(rv$evls$profile_sigma, "disp")
    expect_equal(dim(rv$evls$S), dim(rv$model$W))
    session$setInputs(bs_n = 5, bs_block = 0, bs_r2 = 0.6, bs_seed = 1, bs_cores = 1, bs_init = "fit", run_bs = 1)
    session$setInputs(evls_src = "bs", run_evls = 3)
    expect_equal(rv$evls$profile_sigma, "bs")
    session$setInputs(evls_plot_type = "timeseries", evls_units = "normalized")
    for (o in c("evls_print", "evls_table", "evls_plot")) expect_no_error(output[[o]])
  })
})

test_that("rolling PMF runs in the background from the current model", {
  options(undeapp.lang = "it")
  set.seed(11); n <- 365 * 3; t <- as.POSIXct("2015-01-01", tz = "UTC") + 86400 * (0:(n - 1))
  G <- matrix(exp(rnorm(3 * n, 0, 0.5)), n)
  F0 <- rbind(c(5, 1, 0.3, 2, 0.1, 0.5), c(0.5, 4, 1, 0.3, 2, 0.2), c(0.2, 0.3, 3, 0.1, 0.2, 2))
  X <- G %*% F0; U <- 0.1 * X + 0.02; X <- pmax(X + matrix(rnorm(length(X)), n) * U, 0.005)
  colnames(X) <- colnames(U) <- paste0("S", 1:6); id <- format(t, "%Y-%m-%d")
  fc <- tempfile(fileext = ".csv"); fu <- tempfile(fileext = ".csv")
  utils::write.csv(data.frame(Date = id, X), fc, row.names = FALSE); utils::write.csv(data.frame(Date = id, U), fu, row.names = FALSE)
  shiny::testServer(undeapp::app_server, {
    session$setInputs(src = "files", unc_mode = "file", index_col = "", replace_missing = TRUE, dn = FALSE,
                      conc_file = list(datapath = fc, name = "c.csv"), unc_file = list(datapath = fu, name = "u.csv"))
    session$setInputs(load = 1)
    session$setInputs(factors = 3, n_runs = 2, method = "ls-nmf", seed = 1, cores = 1, max_iter = 3000,
                      conv_delta = 0.1, conv_n = 100, robust_fit = FALSE, polish = TRUE, run_base = 1)
    session$flushReact()
    expect_equal(roll_def()$window, 365)
    session$setInputs(roll_ref = ".current", roll_mode = "anchor", roll_anchor_f = c("1", "2"), roll_a = 0.2,
                      roll_window = 365, roll_step = 90, roll_runs = 2, roll_min_r2 = 0.6, roll_cores = 1, roll_run = 1)
    expect_equal(roll$status, "running")
    t0 <- Sys.time()
    while (is.null(rv$rolling) && difftime(Sys.time(), t0, units = "secs") < 240) { Sys.sleep(1); session$elapse(1000) }
    expect_s3_class(rv$rolling, "sa_rolling")
    expect_equal(rv$rolling$params$anchor, c("Factor 1", "Factor 2"))
    session$setInputs(roll_factor = "1")
    for (o in c("roll_print", "roll_prof_plot", "roll_contrib_plot", "roll_table")) expect_no_error(output[[o]])
    session$setInputs(roll_save = 1)
    expect_true(any(grepl("rolling", names(rv$saved))))
  })
})

test_that("composite index panel: weights, editable thresholds, reset", {
  options(undeapp.lang = "it")
  set.seed(5); n <- 300; t <- as.POSIXct("2020-01-01", tz = "UTC") + 86400 * (0:(n - 1))
  ar <- function(phi) exp(as.numeric(stats::filter(rnorm(n, 0, .3), phi, "recursive")))
  G <- cbind(ar(.6), ar(.7), ar(.9)); F <- rbind(c(5, 1, .3, 2, .1, .5), c(.5, 4, 1, .3, 2, .2), c(.1, .2, .1, .2, 3, 2))
  X <- G %*% F; U <- .1 * X + .02; X <- pmax(X + matrix(rnorm(length(X)), n) * U, .005); colnames(X) <- colnames(U) <- paste0("S", 1:6)
  id <- format(t, "%Y-%m-%d")
  d <- unde::sa_data(data.frame(Date = id, X, check.names = FALSE), data.frame(Date = id, U, check.names = FALSE), index_col = "Date")
  ex <- unde::sa_explore_factors(d, factors = 2:4, runs = 2, bs_n = 5, disp = FALSE, max_iter = 3000)
  shiny::testServer(undeapp::app_server, {
    rv$explore <- ex
    session$setInputs(fi_w_fit = 1, fi_w_residuals = 1, fi_w_stability = 1, fi_w_structure = 1, fi_w_cv = 1)
    expect_equal(fi()$best, 3L)
    for (o in c("fi_summary", "fi_plot", "fi_lights", "fi_criteria")) expect_no_error(output[[o]])
    session$setInputs(fi_w_fit = 3, fi_w_residuals = 0)
    expect_equal(unname(fi()$weights[c("fit", "residuals")]), c(3, 0))
    # edit the green threshold of the first criterion (0-based column 3)
    session$setInputs(fi_criteria_cell_edit = list(row = 1, col = 3, value = "0,2"))
    expect_equal(rv$fi_criteria$green[1], 0.2)
    expect_equal(unname(rv$fi_weights[c("fit", "residuals")]), c(3, 0))
    f <- output$dl_fi; expect_true(file.exists(f))
    expect_setequal(readxl::excel_sheets(f), c("index", "scores", "criteria", "weights", "indicators"))
    session$setInputs(fi_reset = 1)
    expect_null(rv$fi_criteria)
  })
})

test_that("time-series analysis panel", {
  options(undeapp.lang = "it")
  set.seed(2); day <- seq(as.Date("2016-01-01"), by = "day", length.out = 900); n <- length(day)
  ty <- as.numeric(day - day[1]) / 365.25
  G <- cbind(exp(0.03 * ty + 0.4 * cos(2 * pi * ty) + rnorm(n, 0, .3)), exp(rnorm(n, 0, .3)))
  F <- rbind(c(5, 1, .3, 2, .1, .5), c(.3, .5, 4, .2, 2, .1)); X <- G %*% F; U <- .1 * X + .02
  X <- pmax(X + matrix(rnorm(length(X)), n) * U, .01); colnames(X) <- colnames(U) <- paste0("S", 1:6)
  id <- format(day, "%Y-%m-%d")
  d <- unde::sa_data(data.frame(Date = id, X, check.names = FALSE), data.frame(Date = id, U, check.names = FALSE), index_col = "Date")
  m <- unde::sa_polish(unde::best_model(unde::sa_batch(d, factors = 2, models = 2, seed = 1, max_iter = 3000)))
  gam_ok <- requireNamespace("mgcv", quietly = TRUE)            # GAM needs mgcv (a recommended package)
  expect_no_error(unde::sa_tsa(m, type = "mass", gam = gam_ok))   # engine call alone: shows the message if it fails
  shiny::testServer(undeapp::app_server, {
    rv$data <- d; rv$model <- m
    session$setInputs(total = "", tsa_type = "mass", tsa_gam = gam_ok, tsa_bs = TRUE, tsa_plot_type = "decomposition")
    session$setInputs(run_tsa = 1)
    expect_null(rv$tsa)                                     # no bootstrap yet: stopped with a message
    session$setInputs(tsa_bs = FALSE, run_tsa = 2)
    expect_s3_class(rv$tsa, "sa_tsa")
    session$setInputs(tsa_factor = rv$tsa$summary$factor[1])
    expect_equal(ncol(tsa_table()), 11)
    for (p in c("decomposition", "cycles", if (gam_ok) "trend")) { session$setInputs(tsa_plot_type = p); expect_no_error(output$tsa_plot) }
    expect_no_error(output$tsa_summary_plot)
    f <- output$dl_tsa; expect_true("summary" %in% readxl::excel_sheets(f))
    rv$bs <- unde::sa_bootstrap(m, n = 5, seed = 1)
    session$setInputs(tsa_bs = TRUE, run_tsa = 3)
    expect_true("combined_lo" %in% names(rv$tsa$summary)); expect_equal(ncol(tsa_table()), 12)
  })
})

test_that("time-series analysis of a DN-PMF model shows the ventilation check", {
  set.seed(3)
  day <- seq(as.Date("2015-01-01"), by = "day", length.out = 1100); n <- length(day)
  ty <- as.numeric(day - day[1]) / 365.25
  G <- cbind(exp(-0.4 * cos(2 * pi * ty) + rnorm(n, 0, .3)), exp(rnorm(n, 0, .3)))
  Fm <- rbind(c(5, 1, .3, 2, .1, .5), c(.3, .5, 4, .2, 2, .1))
  vc <- 1500 * exp(1.1 * cos(2 * pi * (ty - 0.45)) + rnorm(n, 0, .2))
  X <- (G %*% Fm) / (vc / mean(vc)); U <- .1 * X + .02
  X <- pmax(X + matrix(rnorm(length(X)), n) * U, .01); colnames(X) <- colnames(U) <- paste0("S", 1:6)
  id <- format(day, "%Y-%m-%d")
  d <- unde::sa_data(data.frame(Date = id, X), data.frame(Date = id, U), index_col = "Date")
  dn <- unde::sa_dispersion_normalize(d, stats::setNames(vc, id))
  m <- unde::best_model(unde::sa_batch(dn, factors = 2, models = 2, seed = 1, max_iter = 2000))
  shiny::testServer(undeapp::app_server, {
    rv$data <- dn; rv$model <- m
    suppressWarnings(session$setInputs(total = "", tsa_type = "emission", tsa_gam = FALSE, tsa_bs = FALSE, run_tsa = 1))
    expect_true(is.list(rv$tsa$dn_check))
    expect_match(as.character(output$tsa_note$html), "DN-PMF")
    expect_equal(any(grepl("^[0-9]+\\*$", unlist(tsa_table()))), any(rv$tsa$summary$peak_at_vc_peak))
  })
})

test_that("steps at known dates appear in the time-series table", {
  set.seed(2)
  day <- seq(as.Date("2012-01-01"), by = "day", length.out = 1500); n <- length(day)
  ty <- as.numeric(day - day[1]) / 365.25
  G <- cbind(exp(0.4 * cos(2 * pi * ty) + ifelse(day >= as.Date("2014-01-01"), 0.5, 0) + rnorm(n, 0, .3)), exp(rnorm(n, 0, .3)))
  Fm <- rbind(c(5, 1, .3, 2, .1, .5), c(.3, .5, 4, .2, 2, .1)); X <- G %*% Fm; U <- .1 * X + .02
  X <- pmax(X + matrix(rnorm(length(X)), n) * U, .01); colnames(X) <- colnames(U) <- paste0("S", 1:6)
  id <- format(day, "%Y-%m-%d")
  d <- unde::sa_data(data.frame(Date = id, X), data.frame(Date = id, U), index_col = "Date")
  m <- unde::best_model(unde::sa_batch(d, factors = 2, models = 1, seed = 1, max_iter = 2000))
  shiny::testServer(undeapp::app_server, {
    rv$data <- d; rv$model <- m
    session$setInputs(total = "", tsa_type = "mass", tsa_gam = FALSE, tsa_bs = FALSE, tsa_breaks = "2014-13-01", run_tsa = 1)
    expect_null(rv$tsa)                                   # invalid date: error, nothing computed
    session$setInputs(tsa_breaks = "2014-01-01", run_tsa = 2)
    expect_false(is.null(rv$tsa$summary$step1_pct))
    expect_true(any(grepl("2014-01-01", names(tsa_table()))))
  })
})

test_that("an empty concentration column is reported as such", {
  options(undeapp.lang = "en")
  f <- tempfile(fileext = ".csv")
  d <- data.frame(date = format(seq(as.Date("2020-01-01"), by = "day", length.out = 30)),
                  A = rlnorm(30), B = NA_real_, C = rlnorm(30))
  utils::write.csv(d, f, row.names = FALSE)
  shiny::testServer(undeapp::app_server, {
    session$setInputs(src = "files", unc_mode = "calc", index_col = "", replace_missing = TRUE,
                      below_mdl = "equation", conc_file = list(datapath = f, name = "c.csv"))
    session$flushReact()
    expect_equal(undeapp:::empty_species(conc_df(), rv$mdl$species), "B")
    expect_no_error(output$mdl_table)
    msg <- tryCatch(undeapp:::mdl_table_uncertainty(d, rv$mdl, "date"), error = conditionMessage)
    expect_match(msg, "no values.*B")
  })
})

test_that("harmonization at known dates and the check against measured species", {
  options(undeapp.lang = "en")
  set.seed(3)
  days <- seq(as.Date("2012-01-01"), as.Date("2019-12-31"), by = "3 days"); n <- length(days)
  g <- cbind(exp(-0.07 * as.numeric(days - days[1]) / 365.25) * rlnorm(n, 0, 0.4), rlnorm(n, 0, 0.5))
  F <- rbind(c(SO4 = 3, NO3 = 0.2, Fe = 0.002, Cu = 0.0005), c(SO4 = 0.3, NO3 = 1.5, Fe = 0.05, Cu = 0.004))
  X <- g %*% F * matrix(rlnorm(n * 4, 0, 0.08), n)
  mdl <- matrix(c(0.01, 0.01, 0.002, 0.0006), n, 4, byrow = TRUE, dimnames = list(NULL, colnames(F)))
  mdl[days >= as.Date("2016-01-01"), c("Fe", "Cu")] <- mdl[days >= as.Date("2016-01-01"), c("Fe", "Cu")] * 8
  dir <- tempfile(); dir.create(dir)
  wr <- function(m, f) { p <- file.path(dir, f); utils::write.csv(data.frame(Date = format(days), m, check.names = FALSE), p, row.names = FALSE); p }
  fc <- wr(X, "conc.csv"); fu <- wr(0.08 * X, "unc.csv"); fm <- wr(mdl, "mdl.csv")
  shiny::testServer(undeapp::app_server, {
    session$setInputs(src = "files", index_col = "Date", unc_mode = "file", replace_missing = FALSE, dn = FALSE,
                      conc_file = list(datapath = fc, name = "conc.csv"), unc_file = list(datapath = fu, name = "unc.csv"),
                      harm = TRUE, harm_mdl_file = list(datapath = fm, name = "mdl.csv"), harm_breaks = "2016-01-01",
                      tsa_breaks = "")
    session$setInputs(load = 1)
    expect_equal(rv$data$harmonized$mdl_harmonized, c(0.01, 0.01, 0.016, 0.0048))
    expect_s3_class(rv$data_meas, "sa_data")
    expect_no_error(output$harm_table)
    session$setInputs(factors = 2, n_runs = 2, method = "ls-nmf", seed = 1, cores = 1, max_iter = 2000,
                      conv_delta = 0.1, conv_n = 100, robust_fit = FALSE, polish = TRUE, total = "")
    session$setInputs(run_base = 1)
    session$setInputs(tsa_type = "mass", tsa_breaks = "2016-01-01", tc_species = c("SO4", "NO3"), tc_share = 50)
    session$setInputs(run_tc = 1)
    expect_s3_class(rv$tc, "sa_trend_check")
    expect_equal(nrow(rv$tc), 2)
    expect_no_error(output$tc_table)
    session$setInputs(harm_breaks = "")
    session$setInputs(load = 2)                                 # no dates: error shown, data kept
    expect_equal(rv$data$harmonized$mdl_harmonized, c(0.01, 0.01, 0.016, 0.0048))
  })
})
