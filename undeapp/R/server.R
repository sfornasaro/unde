#' Application server
#' @param input,output,session Shiny arguments.
app_server <- function(input, output, session) {
  if (isTRUE(getOption("undeapp.launcher"))) launcher_session(session)
  rv <- reactiveValues(data = NULL, batch = NULL, model = NULL, bs = NULL, disp = NULL,
                       bsdisp = NULL, fpeak = NULL, constrained = NULL, constraints = NULL,
                       explore = NULL, mdl = NULL, met = NULL, saved = list(), evls = NULL, rolling = NULL,
                       fi_criteria = NULL, fi_weights = NULL, tsa = NULL,
                       data_meas = NULL, tc = NULL)

  guard <- function(expr) {
    tryCatch(expr, error = function(e) {
      message("unde: ", conditionMessage(e))          # also in the R console and in test logs
      showNotification(paste(tr("error"), conditionMessage(e), sep = ": "), type = "error", duration = 12)
      NULL
    })
  }
  with_progress <- function(expr) withProgress(message = tr("running"), value = 0.3, expr)
  parse_dates <- function(txt) {
    br <- trimws(strsplit(txt %||% "", "[,; ]+")[[1]]); br <- br[nzchar(br)]
    if (!length(br)) return(NULL)
    bd <- suppressWarnings(as.Date(br, optional = TRUE))
    if (anyNA(bd)) stop(sprintf(tr("tsa_breaks_bad"), paste(br[is.na(bd)], collapse = ", ")), call. = FALSE)
    bd
  }
  categories <- reactive({
    req(rv$data); stats::setNames(rv$data$metrics$Category, rownames(rv$data$metrics))
  })
  invalidate_results <- function() {
    rv$bs <- NULL; rv$disp <- NULL; rv$bsdisp <- NULL; rv$fpeak <- NULL; rv$constrained <- NULL; rv$evls <- NULL
    rv$tsa <- NULL
  }

  output$status <- renderText({
    d <- rv$data; m <- rv$model
    paste0(
      if (is.null(d)) tr("no_data") else sprintf("%s: %d x %d", tr("data_loaded"), nrow(d$conc), ncol(d$conc)),
      "  |  ", tr("current_model"), ": ",
      if (is.null(m)) "-" else sprintf("%d %s, %s, Q(robust) = %.1f%s", m$factors, tr("n_factors"),
                                       m$method, m$Qrobust,
                                       if (inherits(m, "sa_constrained")) " [constrained]"
                                       else if (!is.null(m$fpeak)) sprintf(" [Fpeak %g]", m$fpeak) else ""))
  })

  # ================================================================ data
  observeEvent(input$load, guard({
    meas <- NULL                               # measured data, kept when the data are harmonized
    if (input$src == "example") {
      f <- example_files(input$example)
      d <- unde::sa_data(f[1], f[2])
    } else {
      req(input$conc_file)
      cdf <- read_any(input$conc_file$datapath, input$conc_file$name)
      idx <- if (nzchar(input$index_col)) input$index_col else guess_index(cdf)
      cdf <- unde::replace_censored(cdf, fraction = 0.5, skip = idx)
      nc <- attr(cdf, "n_censored")
      if (length(nc)) showNotification(sprintf(tr("censored_replaced"),
                                               paste(names(nc), nc, sep = " ", collapse = ", ")), type = "warning", duration = 10)
      udf <- if (input$unc_mode == "file") {
        req(input$unc_file); read_any(input$unc_file$datapath, input$unc_file$name)
      } else {
        tab <- rv$mdl
        if (is.null(tab)) stop(tr("conc_first"), call. = FALSE)
        tryCatch(mdl_table_uncertainty(cdf, tab, idx, below_mdl = input$below_mdl %||% "equation"),
                 error = function(e) { bslib::nav_select("data_tabs", "mdl"); stop(e) })
      }
      d <- unde::sa_data(cdf, udf, index_col = idx)
      if (input$unc_mode == "file" && isTRUE(input$harm)) {
        bd <- parse_dates(input$harm_breaks)
        if (is.null(bd)) stop(tr("harm_need_dates"), call. = FALSE)
        if (is.null(input$harm_mdl_file)) stop(tr("harm_need_mdl"), call. = FALSE)
        mdf <- read_any(input$harm_mdl_file$datapath, input$harm_mdl_file$name)
        meas <- d
        d <- unde::sa_harmonize(d, mdf, breaks = bd, index_col = idx)
      }
    }
    if (isTRUE(input$replace_missing)) d <- unde::sa_replace_missing(d)
    if (isTRUE(input$dn)) d <- dn_normalize(d, rv$met)
    rv$data <- d; rv$batch <- NULL; rv$model <- NULL; invalidate_results()
    rv$data_meas <- meas
    sp <- rownames(d$metrics)
    updateSelectizeInput(session, "weak", choices = sp, selected = character(0))
    updateSelectizeInput(session, "bad", choices = sp, selected = character(0))
    updateSelectInput(session, "total", choices = c(stats::setNames("", tr("none")), sp))
    updateSelectizeInput(session, "ts_species", choices = sp, selected = sp[1:min(3, length(sp))])
    updateSelectizeInput(session, "tc_species", choices = sp, selected = character(0))
    if (!is.null(d$harmonized) && !nzchar(input$tsa_breaks %||% ""))
      updateTextInput(session, "tsa_breaks", value = paste(format(d$breaks), collapse = ", "))
    bslib::nav_select("data_tabs", if (!is.null(d$dn)) "dn" else if (!is.null(d$harmonized)) "harm" else "metrics")
    showNotification(tr("data_loaded"), type = "message")
  }))

  # ---- time-series analysis of the contributions
  observeEvent(rv$model, rv$tsa <- NULL)
  observeEvent(input$run_tsa, guard({
    req(rv$model)
    if (isTRUE(input$tsa_bs) && is.null(rv$bs)) stop(tr("tsa_need_bs"))
    tot <- if (nzchar(input$total %||% "")) input$total else NULL
    bd <- parse_dates(input$tsa_breaks)
    rv$tsa <- with_progress(unde::sa_tsa(rv$model, type = input$tsa_type, total = tot, gam = isTRUE(input$tsa_gam),
                                          bootstrap = if (isTRUE(input$tsa_bs)) rv$bs, breaks = bd))
    updateSelectInput(session, "tsa_factor", choices = rv$tsa$summary$factor)
  }))
  output$tsa_note <- renderUI({
    out <- list()
    if (isTRUE(input$tsa_bs) && is.null(rv$bs)) out <- c(out, list(tags$p(class = "small text-warning", tr("tsa_need_bs"))))
    ck <- rv$tsa$dn_check
    if (!is.null(ck)) {
      mon <- strsplit(tr("tsa_months"), ",")[[1]]
      txt <- sprintf(tr("tsa_dn_info"), ck$vc_amplitude, mon[ck$vc_peak_month], ck$vc_trend_pct_yr)
      if (is.finite(ck$share_at_vc_peak))
        txt <- paste(txt, sprintf(tr("tsa_dn_share"), sum(ck$peak_at_vc_peak), length(ck$peak_at_vc_peak)))
      txt <- paste(txt, tr(if (ck$flag) "tsa_dn_flag" else "tsa_dn_ok"))
      out <- c(out, list(tags$div(class = paste("small p-2 mb-2 border rounded", if (ck$flag) "border-warning bg-warning-subtle" else "bg-light"),
                                  if (ck$flag) tags$strong("\u26a0 "), txt)))
    }
    tagList(out)
  })
  tsa_table <- reactive({
    s <- req(rv$tsa)$summary
    f1 <- function(v) sprintf("%+.2f", v)
    ci <- function(a, b) ifelse(is.na(a), "", sprintf("[%+.2f, %+.2f]", a, b))
    dir <- c(increasing = tr("tsa_increasing"), decreasing = tr("tsa_decreasing"), `not significant` = tr("tsa_notsig"))
    tab <- data.frame(s$factor, f1(s$trend_pct_yr), ci(s$trend_lo, s$trend_hi),
                      if ("combined_lo" %in% names(s)) ci(s$combined_lo, s$combined_hi) else "",
                      signif(s$mk_p, 2), unname(dir[s$direction]), round(s$strength_annual), round(s$strength_weekly),
                      round(s$annual_ratio, 1),
                      if ("peak_at_vc_peak" %in% names(s)) paste0(s$peak_month, ifelse(s$peak_at_vc_peak, "*", "")) else s$peak_month,
                      sprintf("%+.0f", s$weekend_effect_pct),
                      sprintf("%+.2f | %.1e | %.1e | %.1e", s$classic_sen_pct_yr, s$classic_mk_p,
                              s$kruskal_month_p, s$wilcoxon_weekend_p), stringsAsFactors = FALSE)
    names(tab) <- c(tr("factor"), tr("tsa_c_trend"), tr("tsa_c_ci"), tr("tsa_c_ci_pmf"), tr("tsa_c_mk"), tr("tsa_c_dir"),
                    tr("tsa_c_sa"), tr("tsa_c_sw"), tr("tsa_c_amp"), tr("tsa_c_peak"), tr("tsa_c_we"), tr("tsa_c_classic"))
    if (!"combined_lo" %in% names(s)) tab[[4]] <- NULL
    br <- rv$tsa$settings$breaks
    for (k in seq_along(br)) {
      tab[[sprintf(tr("tsa_c_step"), format(br[k]))]] <-
        ifelse(is.na(s[[paste0("step", k, "_pct")]]), "",
               sprintf("%+.0f%% [%+.0f, %+.0f] p=%.2g", s[[paste0("step", k, "_pct")]], s[[paste0("step", k, "_lo")]],
                       s[[paste0("step", k, "_hi")]], s[[paste0("step", k, "_p_placebo")]]))
    }
    if (length(br)) tab[[tr("tsa_c_net")]] <- ifelse(is.na(s$trend_net_pct_yr), "",
                                                      sprintf("%+.2f p=%.2g", s$trend_net_pct_yr, s$trend_net_p))
    tab
  })
  output$tsa_table <- DT::renderDT(DT::datatable(tsa_table(), rownames = FALSE, selection = "none",
                                                 options = list(dom = "t", ordering = FALSE, scrollX = TRUE)))
  # ---- check of factor trends against the measured species
  observeEvent(rv$model, rv$tc <- NULL)
  observeEvent(input$run_tc, guard({
    req(rv$model, rv$data)
    tot <- if (nzchar(input$total %||% "")) input$total else NULL
    sp <- input$tc_species; if (!length(sp)) sp <- NULL
    meas <- rv$data_meas %||% rv$data
    rv$tc <- with_progress(unde::sa_trend_check(rv$model, meas, species = sp, min_share = (input$tc_share %||% 50) / 100,
                                                breaks = parse_dates(input$tsa_breaks),
                                                type = if (input$tsa_type == "emission") "mass" else input$tsa_type,
                                                total = tot, n_boot = 200))
  }))
  output$tc_note <- renderUI({
    x <- req(rv$tc)
    tags$p(class = "small", sprintf(tr("tc_mad"), attr(x, "mean_abs_diff")))
  })
  output$tc_table <- DT::renderDT({
    x <- as.data.frame(unclass(req(rv$tc)))
    f1 <- function(v) ifelse(is.na(v), "", sprintf("%+.1f", v))
    tab <- data.frame(x$species, x$factor, x$share_pct, f1(x$species_trend_pct_yr), f1(x$factor_trend_pct_yr),
                      f1(x$difference), stringsAsFactors = FALSE)
    names(tab) <- c(tr("tc_c_species"), tr("tc_c_factor"), tr("tc_c_share"), tr("tc_c_sp_trend"),
                    tr("tc_c_f_trend"), tr("tc_c_diff"))
    br <- attr(rv$tc, "breaks")
    for (k in seq_along(br))
      tab[[sprintf(tr("tc_c_step"), format(br[k]))]] <-
        sprintf("%s / %s", f1(x[[paste0("species_step", k, "_pct")]]), f1(x[[paste0("factor_step", k, "_pct")]]))
    DT::datatable(tab, rownames = FALSE, selection = "none", options = list(dom = "t", ordering = FALSE, scrollX = TRUE))
  })

  # ---- harmonization summary
  output$harm_note <- renderUI({
    h <- rv$data$harmonized
    if (is.null(h)) return(tags$p(class = "small text-secondary", tr("harm_none")))
    tags$p(class = "small", sprintf(tr("harm_done"), paste(format(rv$data$breaks), collapse = ", ")))
  })
  output$harm_table <- DT::renderDT({
    h <- req(rv$data$harmonized)
    num <- vapply(h, is.numeric, TRUE)
    h[num] <- lapply(h[num], function(v) signif(v, 3))
    names(h)[names(h) == "species"] <- tr("species")
    names(h)[names(h) == "mdl_harmonized"] <- tr("harm_c_mdl")
    names(h)[names(h) == "rel_unc"] <- tr("harm_c_rel")
    names(h)[names(h) == "pct_below_before"] <- tr("harm_c_below_before")
    names(h)[names(h) == "pct_below_after"] <- tr("harm_c_below_after")
    DT::datatable(h, rownames = FALSE, selection = "none", options = list(dom = "t", pageLength = 100, scrollX = TRUE))
  })

  output$tsa_summary_plot <- renderPlot(unde::plot_tsa(req(rv$tsa), type = "summary"), res = 96)
  output$tsa_plot <- renderPlot({
    x <- req(rv$tsa); f <- req(input$tsa_factor)
    validate(need(input$tsa_plot_type != "trend" || !is.null(x$gam[[f]]), tr("tsa_no_gam")))
    unde::plot_tsa(x, f, input$tsa_plot_type)
  }, res = 96)
  output$dl_tsa <- downloadHandler(
    filename = function() paste0("unde-time-series-", format(Sys.time(), "%Y%m%d-%H%M"), ".xlsx"),
    content = function(file) {
      x <- req(rv$tsa)
      sh <- list(summary = x$summary)
      for (f in names(x$decomposition)) sh[[substr(paste0("dec_", f), 1, 31)]] <- x$decomposition[[f]]
      if (!is.null(x$gam)) for (f in names(x$gam)) sh[[substr(paste0("gam_", f), 1, 31)]] <- x$gam[[f]]
      writexl::write_xlsx(sh, file)
    })

  # ---- PMF-EVLS: uncertainty of the contributions
  observeEvent(rv$model, {
    sp <- colnames(rv$model$H)
    updateSelectizeInput(session, "evls_species", choices = sp, selected = character(0))
  })
  observeEvent(input$run_evls, guard({
    req(rv$model)
    cats <- categories()
    tot <- if (nzchar(input$total %||% "")) input$total else NULL
    sp <- if (length(input$evls_species)) input$evls_species
          else setdiff(colnames(rv$model$H), c(tot, names(cats)[cats == "bad"]))
    rv$evls <- with_progress(unde::sa_evls(rv$model, profile_sigma = input$evls_src, bootstrap = rv$bs,
                                            disp = rv$disp, bsdisp = rv$bsdisp, dQmax = as.numeric(input$evls_dq),
                                            disp_sigma = input$evls_conv %||% "half",
                                            species = sp, total = tot))
  }))
  output$evls_print <- renderPrint({
    e <- req(rv$evls)
    cat(e$sigma_note, "\n", sprintf("%d/%d; chi2/dof %.2f", sum(e$converged), length(e$converged),
                                    stats::median(e$chi2 / max(e$dof, 1))), "\n")
  })
  output$evls_table <- DT::renderDT({
    s <- req(rv$evls)$summary; num <- vapply(s, is.numeric, TRUE); s[num] <- lapply(s[num], signif, 3)
    DT::datatable(s, rownames = FALSE, selection = "none", options = list(dom = "t", scrollX = TRUE))
  })
  output$evls_plot <- renderPlot({
    unde::plot_evls(req(rv$evls), input$evls_plot_type, input$evls_units)
  }, res = 96)
  output$dl_evls <- downloadHandler(
    filename = function() "pmf_evls.xlsx",
    content = function(file) {
      e <- req(rv$evls)
      sh <- list(summary = e$summary,
                 contributions = data.frame(sample = rownames(e$S), e$S, check.names = FALSE),
                 standard_errors = data.frame(sample = rownames(e$S_sd), e$S_sd, check.names = FALSE))
      if (!is.null(e$total)) {
        sh$contributions_total <- data.frame(sample = rownames(e$S), e$total$S, check.names = FALSE)
        sh$standard_errors_total <- data.frame(sample = rownames(e$S), e$total$S_sd, check.names = FALSE)
      }
      writexl::write_xlsx(sh, file)
    })

  # ---- meteorological data for the dispersion normalization (DN-PMF)
  observeEvent(input$met_file, guard({
    rv$met <- read_met(read_any(input$met_file$datapath, input$met_file$name), input$met_file$name)
  }))
  observeEvent(input$dn_download, guard({
    cdf <- conc_df()
    idx <- if (nzchar(input$index_col %||% "")) input$index_col else guess_index(cdf)
    tt <- sample_times(cdf[[idx]])
    if (is.null(tt)) stop(tr("sample_dates_needed"), call. = FALSE)
    req(is.finite(input$dn_lat), is.finite(input$dn_lon))
    m <- with_progress(unde::download_meteo(input$dn_lat, input$dn_lon, as.Date(min(tt)) - 1, as.Date(max(tt)) + 1,
                                             timezone = input$dn_tz %||% "auto"))
    rv$met <- list(time = m$time, vc = m$vc, mlh = m$mlh, ws = m$ws, source = attr(m, "source"))
  }))
  output$met_status <- renderUI({
    m <- rv$met; req(m)
    tags$p(class = "small mt-2", sprintf(tr("met_loaded"), length(m$vc), format(min(m$time)), format(max(m$time)), m$source))
  })
  output$dl_met <- downloadHandler(
    filename = function() "meteo_ventilation.csv",
    content = function(file) {
      m <- rv$met; req(m)
      utils::write.csv(data.frame(time = format(m$time, "%Y-%m-%d %H:%M"), mlh = m$mlh %||% NA, ws = m$ws %||% NA, vc = m$vc),
                       file, row.names = FALSE)
    })
  output$dn_summary <- renderUI({
    d <- rv$data; req(d)
    if (is.null(d$dn)) return(tags$p(tr("dn_none")))
    q <- signif(stats::quantile(d$dn, c(0, 0.5, 1)), 3)
    tags$p(sprintf(tr("dn_info"), q[1], q[3], q[2], signif(mean(d$dn_vc), 4)))
  })
  output$dn_plot <- renderPlot({
    d <- rv$data; req(d, d$dn)
    unde::plot_dispersion(d)
  }, res = 96)
  output$model_is_dn <- reactive(!is.null(rv$model) && unde::is_dn(rv$model))
  outputOptions(output, "model_is_dn", suspendWhenHidden = FALSE)

  # ---- saved models and comparison
  observeEvent(rv$model, {
    m <- rv$model; req(m)
    updateTextInput(session, "save_name",
                    value = sprintf("%s %d %s", if (unde::is_dn(m)) "DN-PMF" else "PMF", m$factors, tr("n_factors_short")))
  })
  observeEvent(input$save_model, guard({
    req(rv$model)
    nm <- trimws(input$save_name); if (!nzchar(nm)) nm <- sprintf("model %d", length(rv$saved) + 1L)
    sv <- rv$saved; sv[[nm]] <- rv$model; rv$saved <- sv
    showNotification(sprintf(tr("saved_ok"), nm), type = "message")
  }))
  observe({
    ch <- c(names(rv$saved), if (!is.null(rv$model)) stats::setNames(".current", tr("current_model")))
    a0 <- isolate(input$cmp_a); b0 <- isolate(input$cmp_b)
    sel_a <- if (isTRUE(a0 %in% ch)) a0 else ch[1]
    sel_b <- if (isTRUE(b0 %in% ch)) b0 else ch[min(2, length(ch))]
    updateSelectInput(session, "cmp_a", choices = ch, selected = sel_a)
    updateSelectInput(session, "cmp_b", choices = ch, selected = sel_b)
  })
  output$saved_list <- renderUI({
    req(length(rv$saved))
    tags$p(class = "small", tags$b(tr("saved_models"), ": "), paste(names(rv$saved), collapse = " \u2022 "))
  })
  get_model <- function(key) if (identical(key, ".current")) rv$model else rv$saved[[key]]
  cmp <- reactive({
    req(input$cmp_a, input$cmp_b)
    a <- get_model(input$cmp_a); b <- get_model(input$cmp_b); req(a, b)
    lab <- c(if (input$cmp_a == ".current") tr("current_model") else input$cmp_a,
             if (input$cmp_b == ".current") tr("current_model") else input$cmp_b)
    if (lab[1] == lab[2]) lab <- paste(lab, c("(A)", "(B)"))
    unde::compare_models(a, b, lab)
  })
  output$cmp_table <- DT::renderDT({
    f <- cmp()$factors; num <- vapply(f, is.numeric, TRUE); f[num] <- lapply(f[num], round, 3)
    DT::datatable(f, rownames = FALSE, selection = "none", options = list(dom = "t", ordering = FALSE))
  })
  output$cmp_plot <- renderPlot({
    unde::plot_compare_models(cmp(), input$cmp_type, scale_b = input$cmp_scale)
  }, res = 96)

  # ---- MDL / error fraction table (uncertainty computed from the data)
  conc_df <- reactive({
    req(input$conc_file)
    read_any(input$conc_file$datapath, input$conc_file$name)
  })
  mdl_key <- reactiveVal(NULL)          # the file the MDL table belongs to
  observe({
    cdf <- conc_df()
    idx <- if (nzchar(input$index_col %||% "")) input$index_col else guess_index(cdf)
    sp <- conc_species(cdf, idx)
    # values are kept only for the same file (a change of the identifier column); a new file
    # starts from an empty table
    key <- paste(input$conc_file$name, input$conc_file$datapath)
    old <- if (identical(isolate(mdl_key()), key)) isolate(rv$mdl) else NULL
    mdl_key(key)
    tab <- data.frame(species = sp, MDL = NA_real_, EF_pct = NA_real_, source = NA_character_,
                      stringsAsFactors = FALSE)
    if (!is.null(old)) { i <- match(sp, old$species); tab$MDL <- old$MDL[i]; tab$EF_pct <- old$EF_pct[i]
      tab$source <- old$source[i] }
    rv$mdl <- tab
    mdl_est(NULL)
  })
  observeEvent(input$mdl_file, guard({
    if (is.null(rv$mdl)) stop(tr("conc_first"), call. = FALSE)
    v <- read_mdl_values(read_any(input$mdl_file$datapath, input$mdl_file$name))
    tab <- rv$mdl; i <- match(tab$species, v$species)
    hit <- !is.na(i)
    tab$MDL[hit] <- v$MDL[i[hit]]
    tab$source[hit & !is.na(tab$MDL)] <- "file"
    ef <- v$EF_pct[i[hit]]; tab$EF_pct[hit][!is.na(ef)] <- ef[!is.na(ef)]
    rv$mdl <- tab
    showNotification(sprintf(tr("mdl_from_file"), sum(hit), nrow(tab)), type = if (all(hit)) "message" else "warning")
  }))
  mdl_est <- reactiveVal(NULL)
  observeEvent(input$mdl_estimate, guard({
    if (is.null(rv$mdl)) stop(tr("conc_first"), call. = FALSE)
    cdf <- conc_df()
    idx <- if (nzchar(input$index_col %||% "")) input$index_col else guess_index(cdf)
    time <- if (!is.null(idx)) {
      v <- cdf[[idx]]
      if (inherits(v, "POSIXct")) v else if (inherits(v, "Date")) as.POSIXct(v) else unde::parse_sample_dates(as.character(v))
    }
    est <- unde::estimate_mdl(cdf[setdiff(names(cdf), idx)], time = time)
    mdl_est(est)
    tab <- rv$mdl
    empty <- is.na(tab$MDL) | tab$MDL <= 0
    i <- match(tab$species, est$species)
    fill <- empty & !is.na(i) & !is.na(est$MDL[i])
    tab$MDL[fill] <- signif(est$MDL[i[fill]], 4)
    tab$source[fill] <- paste0("est:", est$method[i[fill]])
    rv$mdl <- tab
    showNotification(sprintf(tr("mdl_estimated"), sum(fill)), type = "message")
  }))
  output$mdl_est_box <- renderUI({
    req(mdl_used(), mdl_est())
    tagList(tags$h6(class = "mt-4", tr("mdl_est_title")),
            tags$p(class = "small text-secondary", tr("mdl_est_help")),
            DT::DTOutput("mdl_est_table", fill = FALSE))
  })
  output$mdl_est_table <- DT::renderDT({
    e <- req(mdl_est())
    lab <- function(m) ifelse(is.na(m), "", vapply(paste0("est_", m), function(k) if (k == "est_NA") "" else tr(k), ""))
    out <- data.frame(e$species, signif(e$MDL, 4), lab(e$method),
                      signif(e$mdl_censored, 4), signif(e$mdl_noise, 4), signif(e$mdl_resolution, 4),
                      signif(e$mdl_percentile, 4), detail_text(ifelse(is.na(e$mdl_noise) & !is.na(e$note_noise), e$note_noise, e$detail)),
                      stringsAsFactors = FALSE)
    names(out) <- c(tr("species"), "MDL", tr("method_used"), tr("est_censored"), tr("est_noise"),
                    tr("est_resolution"), tr("est_percentile"), tr("detail"))
    DT::datatable(out, rownames = FALSE, selection = "none", options = list(dom = "t", pageLength = 1000, ordering = FALSE))
  })
  observeEvent(input$ef_all_apply, {
    req(rv$mdl, is.finite(input$ef_all))
    tab <- rv$mdl; tab$EF_pct <- input$ef_all; rv$mdl <- tab
  })
  observeEvent(input$unc_mode, {
    if (identical(input$unc_mode, "calc")) bslib::nav_select("data_tabs", "mdl")
  })
  observeEvent(input$mdl_table_cell_edit, {
    e <- input$mdl_table_cell_edit
    tab <- rv$mdl; col <- e$col + 1L     # rownames hidden: 0-based column index
    if (col %in% 2:3) {
      tab[e$row, col] <- suppressWarnings(as.numeric(gsub(",", ".", e$value)))
      if (col == 2L) tab$source[e$row] <- "manual"
      rv$mdl <- tab
    }
  })
  mdl_used <- reactive(identical(input$src, "files") && identical(input$unc_mode, "calc"))
  output$mdl_table <- DT::renderDT({
    validate(need(mdl_used(), tr("mdl_not_used")))
    req(rv$mdl)
    tab <- rv$mdl
    miss_mdl <- is.na(tab$MDL) | tab$MDL <= 0
    miss_ef <- is.na(tab$EF_pct) | tab$EF_pct < 0
    est <- !is.na(tab$source) & startsWith(tab$source, "est:")
    src <- ifelse(is.na(tab$source), "",
                  ifelse(est, paste0(tr("src_est"), ": ", vapply(sub("est:", "est_", tab$source),
                                                                 function(k) if (k %in% names(.dict)) tr(k) else k, "")),
                         ifelse(tab$source == "manual", tr("src_manual"), ifelse(tab$source == "file", tr("src_file"), tab$source))))
    tab$status <- ifelse(miss_mdl & miss_ef, tr("miss_both"), ifelse(miss_mdl, tr("miss_mdl"),
                         ifelse(miss_ef, tr("miss_ef"), ifelse(est, tr("ok_estimated"), "OK"))))
    cdf <- tryCatch(conc_df(), error = function(e) NULL)
    if (!is.null(cdf)) {
      tab$status[tab$species %in% empty_species(cdf, tab$species)] <- tr("no_values")
    }
    tab$source <- src
    tab <- tab[c("species", "MDL", "EF_pct", "status", "source")]
    names(tab) <- c(tr("species"), "MDL", "EF (%)", tr("status"), tr("mdl_source"))
    DT::formatStyle(
      DT::datatable(tab, rownames = FALSE, selection = "none",
                    editable = list(target = "cell", disable = list(columns = c(0, 3, 4))),
                    options = list(dom = "t", pageLength = 1000, ordering = FALSE),
                    # a cell edit is sent when the input loses focus: Enter and Tab confirm it
                    callback = DT::JS("table.on('keydown', 'td input', function(e) {",
                                      "  if (e.key === 'Enter' || e.key === 'Tab') $(this).trigger('blur'); });")),
      4, color = DT::JS("value === 'OK' ? '#1a7f4b' : (value.indexOf('OK') === 0 ? '#b35c00' : '#c0392b')"),
      fontWeight = "bold")
  })
  output$dl_unc <- downloadHandler(
    filename = function() "concentrations_uncertainties.xlsx",
    content = function(file) {
      req(rv$data)
      d <- rv$data
      sheets <- list(concentrations = data.frame(sample = rownames(d$conc), d$conc, check.names = FALSE),
                     uncertainties = data.frame(sample = rownames(d$unc), d$unc, check.names = FALSE))
      if (!is.null(rv$mdl) && identical(input$unc_mode, "calc")) {
        m <- rv$mdl; names(m)[3] <- "EF (%)"; sheets$MDL_EF <- m
      }
      writexl::write_xlsx(sheets, file)
    })

  observeEvent(input$apply_cat, guard({
    req(rv$data)
    d <- rv$data
    d$metrics$Category <- "strong"
    d$total <- NULL
    if (length(input$weak)) d <- unde::set_category(d, input$weak, "weak")
    if (length(input$bad)) d <- unde::set_category(d, input$bad, "bad")
    if (nzchar(input$total %||% "")) d <- unde::set_total(d, input$total)
    d <- unde::set_extra_uncertainty(d, input$extra_unc)
    rv$data <- d
    showNotification(tr("done"), type = "message")
  }))

  output$metrics <- DT::renderDT({
    req(rv$data)
    m <- rv$data$metrics
    m[-1] <- lapply(m[-1], signif, 4)
    DT::datatable(cbind(Species = rownames(m), m), rownames = FALSE,
                  options = list(pageLength = 50, dom = "ft"))
  })
  output$sn_plot <- renderPlot({ req(rv$data); unde::plot_sn(rv$data) }, res = 96)
  output$ts_plot <- plotly::renderPlotly({
    req(rv$data, input$ts_species)
    plotly::ggplotly(unde::plot_species_ts(rv$data, input$ts_species))
  })

  # ================================================================ base runs
  observeEvent(input$run_base, guard({
    req(rv$data)
    with_progress({
      b <- unde::sa_batch(rv$data, factors = input$factors, models = input$n_runs, method = input$method,
                           seed = input$seed, cores = input$cores, max_iter = input$max_iter,
                           converge_delta = input$conv_delta, converge_n = input$conv_n,
                           robust_fit = input$robust_fit)
    })
    rv$batch <- b
    set_model(unde::best_model(b))
  }))

  set_model <- function(m) {
    if (isTRUE(input$polish)) m <- with_progress(unde::sa_polish(m))
    else m <- unde::sa_normalize(m)
    rv$model <- m
    invalidate_results()
    refresh_model_inputs(m)
  }
  refresh_model_inputs <- function(m) {
    fn <- stats::setNames(rownames(m$H), unde::factor_labels(m))
    sp <- colnames(m$H)
    updateSelectInput(session, "g1", choices = fn, selected = fn[1])
    updateSelectInput(session, "g2", choices = fn, selected = fn[min(2, length(fn))])
    updateSelectizeInput(session, "res_species", choices = sp, selected = sp[1:min(9, length(sp))])
    updateSelectInput(session, "op_species", choices = sp)
    updateSelectizeInput(session, "disp_species", choices = sp, selected = character(0))
    updateSelectizeInput(session, "bsd_species", choices = sp, selected = character(0))
    updateSelectInput(session, "c_factor", choices = fn)
  }

  output$runs_table <- DT::renderDT({
    req(rv$batch)
    s <- summary(rv$batch)
    s[c("Q_true", "Q_robust")] <- lapply(s[c("Q_true", "Q_robust")], round, 2)
    s$MSE_true <- signif(s$MSE_true, 4)
    DT::datatable(s, rownames = FALSE, selection = list(mode = "single", selected = rv$batch$best),
                  options = list(pageLength = 10, dom = "tp"))
  })
  observeEvent(input$use_run, guard({
    req(rv$batch, input$runs_table_rows_selected)
    set_model(rv$batch$models[[input$runs_table_rows_selected]])
  }))
  output$q_plot <- renderPlot({ req(rv$batch); unde::plot_q_runs(rv$batch) }, res = 96)

  # ================================================================ rolling PMF
  roll <- reactiveValues(job = NULL, pfile = NULL, msg = NULL, frac = 0, t0 = NULL, status = "idle")
  observe({
    ch <- c(if (!is.null(rv$model)) stats::setNames(".current", tr("current_model")), names(rv$saved))
    sel <- if (isTRUE(isolate(input$roll_ref) %in% ch)) isolate(input$roll_ref) else ch[1]
    updateSelectInput(session, "roll_ref", choices = ch, selected = sel)
  })
  roll_ref_model <- reactive({
    key <- input$roll_ref
    if (is.null(key) || !nzchar(key)) return(NULL)
    if (identical(key, ".current")) rv$model else rv$saved[[key]]
  })
  observeEvent(roll_ref_model(), {
    m <- roll_ref_model(); req(m)
    fl <- unde:::.flab(m)
    updateCheckboxGroupInput(session, "roll_anchor_f", choices = stats::setNames(seq_along(fl), fl), selected = seq_along(fl))
    updateSelectInput(session, "roll_factor", choices = stats::setNames(seq_along(fl), fl))
  })
  roll_def <- reactive({
    req(rv$data)
    t <- unde::parse_sample_dates(rownames(rv$data$conc)); req(t)
    unde::rolling_defaults(t)
  })
  observeEvent(roll_def(), {
    d <- roll_def()
    updateNumericInput(session, "roll_window", value = d$window)
    updateNumericInput(session, "roll_step", value = d$step)
  })
  output$roll_defaults <- renderUI({
    d <- roll_def()
    tags$p(class = "small text-secondary", sprintf(tr("roll_def"), format(signif(d$interval_h, 3)), d$window, d$step,
                                                    as.integer(d$samples_per_window)))
  })
  observeEvent(input$roll_run, guard({
    req(rv$data)
    ref <- roll_ref_model()
    if (is.null(ref)) stop(tr("roll_need_ref"), call. = FALSE)
    if (!is.null(roll$job) && roll$job$is_alive()) { showNotification(tr("nf_busy"), type = "warning"); return() }
    args <- list(window = input$roll_window, step = input$roll_step,
                 anchor = if (input$roll_mode == "anchor") as.integer(input$roll_anchor_f) else NULL,
                 a_value = input$roll_a, runs = input$roll_runs, min_r2 = input$roll_min_r2, seed = 42,
                 cores = input$roll_cores)
    pfile <- tempfile("unde-rolling-", fileext = ".txt")
    roll$job <- start_rolling(rv$data, ref, args, pfile)
    roll$pfile <- pfile; roll$msg <- NULL; roll$frac <- 0; roll$t0 <- Sys.time(); roll$status <- "running"
  }))
  observe({
    req(roll$status == "running", roll$job)
    invalidateLater(1000)
    pr <- read_progress(roll$pfile)
    if (!is.null(pr)) { roll$frac <- pr$frac; roll$msg <- pr$msg }
    if (!roll$job$is_alive()) {
      res <- tryCatch(roll$job$get_result(), error = function(e) e)
      if (inherits(res, "error")) {
        roll$status <- "idle"
        msg <- conditionMessage(res); if (!is.null(res$parent)) msg <- conditionMessage(res$parent)
        showNotification(paste(tr("error"), msg, sep = ": "), type = "error", duration = 15)
      } else { rv$rolling <- res; roll$status <- "finished"; showNotification(tr("done"), type = "message") }
      roll$job <- NULL
    }
  })
  observeEvent(input$roll_cancel, {
    if (!is.null(roll$job)) { stop_job(roll$job); roll$job <- NULL; roll$status <- "cancelled" }
  })
  session$onSessionEnded(function() { j <- isolate(roll$job); if (!is.null(j)) stop_job(j) })
  output$roll_progress <- renderUI({
    if (roll$status == "running") {
      el <- as.numeric(difftime(Sys.time(), roll$t0, units = "secs"))
      tagList(tags$div(class = "progress mb-2", style = "height: 1.2rem;",
                       tags$div(class = "progress-bar", role = "progressbar", style = sprintf("width: %.0f%%;", 100 * roll$frac),
                                sprintf("%.0f%%", 100 * roll$frac))),
              tags$div(sprintf("%s: %s (%s %s)", tr("nf_running"), roll$msg %||% "...", tr("nf_elapsed"), fmt_secs(el))))
    } else if (roll$status == "cancelled") tags$div(tr("nf_cancelled"))
    else if (is.null(rv$rolling)) tags$div(tr("nf_idle"))
  })
  output$roll_print <- renderPrint({ req(rv$rolling); print(rv$rolling) })
  output$roll_prof_plot <- renderPlot({ req(rv$rolling, input$roll_factor)
    unde::plot_rolling(rv$rolling, "profiles", as.integer(input$roll_factor)) }, res = 96)
  output$roll_contrib_plot <- renderPlot({ req(rv$rolling); unde::plot_rolling(rv$rolling, "contributions") }, res = 96)
  output$roll_table <- DT::renderDT({
    w <- req(rv$rolling)$windows
    w$start <- format(w$start, "%Y-%m-%d"); w$end <- format(w$end, "%Y-%m-%d")
    num <- vapply(w, is.numeric, TRUE); w[num] <- lapply(w[num], signif, 3)
    DT::datatable(w, rownames = FALSE, selection = "none", options = list(pageLength = 25, scrollX = TRUE))
  })
  observeEvent(input$roll_save, guard({
    r <- req(rv$rolling)
    nm <- sprintf("rolling PMF %d %s", r$model$factors, tr("n_factors_short"))
    sv <- rv$saved; sv[[nm]] <- r$model; rv$saved <- sv
    showNotification(sprintf(tr("saved_ok"), nm), type = "message")
  }))
  output$dl_roll <- downloadHandler(
    filename = function() "rolling_pmf.xlsx",
    content = function(file) {
      r <- req(rv$rolling)
      prof <- do.call(rbind, lapply(which(r$windows$accepted), function(w)
        data.frame(window = w, start = format(r$windows$start[w], "%Y-%m-%d"), factor = rep(dimnames(r$profiles)[[2]], dim(r$profiles)[3]),
                   species = rep(dimnames(r$profiles)[[3]], each = dim(r$profiles)[2]), value = as.vector(r$profiles[w, , ]))))
      w <- r$windows; w$start <- format(w$start, "%Y-%m-%d"); w$end <- format(w$end, "%Y-%m-%d")
      writexl::write_xlsx(list(windows = w, profiles = prof,
                               contributions = data.frame(sample = rownames(r$contributions), r$contributions, check.names = FALSE),
                               contributions_sd = data.frame(sample = rownames(r$contributions_sd), r$contributions_sd, check.names = FALSE)),
                          file)
    })

  # ================================================================ number of factors
  nf <- reactiveValues(job = NULL, pfile = NULL, msg = NULL, frac = 0, t0 = NULL, status = "idle")
  observeEvent(input$nf_run, guard({
    req(rv$data)
    if (!is.null(nf$job) && nf$job$is_alive()) { showNotification(tr("nf_busy"), type = "warning"); return() }
    args <- list(factors = seq(input$nf_range[1], input$nf_range[2]), runs = input$nf_runs,
                 method = input$nf_method, seed = input$nf_seed, max_iter = input$nf_max_iter,
                 bs_n = if (isTRUE(input$nf_bs)) input$nf_bs_n else 0L, disp = isTRUE(input$nf_disp),
                 disp_dQmax = input$nf_dQmax, cv = isTRUE(input$nf_cv),
                 cv_args = list(folds = input$nf_folds, starts = input$nf_starts),
                 bs_threshold = input$nf_threshold, cores = input$nf_cores)
    pfile <- tempfile("unde-explore-", fileext = ".txt")
    nf$job <- start_explore(rv$data, args, pfile)
    nf$pfile <- pfile; nf$msg <- NULL; nf$frac <- 0; nf$t0 <- Sys.time(); nf$status <- "running"
  }))
  observe({
    req(nf$status == "running", nf$job)
    invalidateLater(1000)
    pr <- read_progress(nf$pfile)
    if (!is.null(pr)) { nf$frac <- pr$frac; nf$msg <- pr$msg }
    if (!nf$job$is_alive()) {
      res <- tryCatch(nf$job$get_result(), error = function(e) e)
      if (inherits(res, "error")) {
        nf$status <- "idle"
        showNotification(paste(tr("error"), conditionMessage(res), sep = ": "), type = "error", duration = 15)
      } else {
        rv$explore <- res; nf$status <- "finished"
        showNotification(tr("nf_finished"), type = "message")
      }
      nf$job <- NULL
    }
  })
  observeEvent(input$nf_cancel, {
    if (!is.null(nf$job)) { stop_job(nf$job); nf$job <- NULL; nf$status <- "cancelled" }
  })
  session$onSessionEnded(function() { j <- isolate(nf$job); if (!is.null(j)) stop_job(j) })
  observeEvent(rv$explore, {
    ex <- rv$explore
    best <- tryCatch(unde::sa_factor_index(ex, n_draws = 0)$best, error = function(e) ex$factors[1])
    updateSelectInput(session, "nf_pick", choices = ex$factors, selected = best)
  })
  output$nf_progress <- renderUI({
    if (nf$status == "running") {
      el <- as.numeric(difftime(Sys.time(), nf$t0, units = "secs"))
      tagList(
        tags$div(class = "progress mb-2", style = "height: 1.2rem;",
                 tags$div(class = "progress-bar", role = "progressbar",
                          style = sprintf("width: %.0f%%;", 100 * nf$frac), sprintf("%.0f%%", 100 * nf$frac))),
        tags$div(sprintf("%s: %s (%s %s)", tr("nf_running"), nf$msg %||% "...", tr("nf_elapsed"), fmt_secs(el))))
    } else if (nf$status == "cancelled") tags$div(tr("nf_cancelled"))
    else if (!is.null(rv$explore))
      tags$div(sprintf("%s (%s)", tr("nf_finished"), fmt_secs(rv$explore$runtime)))
    else tags$div(tr("nf_idle"))
  })
  output$nf_table <- DT::renderDT({
    req(rv$explore)
    t <- explore_table(rv$explore)
    DT::formatStyle(DT::datatable(t, rownames = FALSE, selection = "none",
                                  options = list(dom = "t", pageLength = 50, scrollX = TRUE)),
                    "flags", color = "#c0392b", fontWeight = "bold")
  })
  output$nf_plot <- renderPlot({ req(rv$explore); unde::plot_explore(rv$explore) }, res = 96)
  output$nf_gen_plot <- renderPlot({ req(rv$explore); unde::plot_genealogy(rv$explore) }, res = 96)
  output$nf_cv_plot <- renderPlot({ req(rv$explore, rv$explore$cv); unde::plot_cv(rv$explore) }, res = 96)
  # ---- composite index
  fi_crit <- reactive(rv$fi_criteria %||% unde::factor_index_criteria())
  fi <- reactive({
    req(rv$explore)
    w <- c(fit = input$fi_w_fit %||% 1, residuals = input$fi_w_residuals %||% 1, stability = input$fi_w_stability %||% 1,
           structure = input$fi_w_structure %||% 1, cv = input$fi_w_cv %||% 1)
    unde::sa_factor_index(rv$explore, weights = w, criteria = fi_crit(), n_draws = 1000)
  })
  output$fi_summary <- renderUI({
    f <- fi(); i <- f$index
    tagList(tags$p(tags$b(sprintf(tr("fi_best"), f$best, round(i$pct_best[i$factors == f$best])))),
            if (length(f$equivalent) > 1) tags$p(sprintf(tr("fi_equiv"), paste(f$equivalent, collapse = ", "))))
  })
  observe({
    w <- c(fit = input$fi_w_fit, residuals = input$fi_w_residuals, stability = input$fi_w_stability,
           structure = input$fi_w_structure, cv = input$fi_w_cv)
    if (length(w) == 5) rv$fi_weights <- w
  })
  output$dl_fi <- downloadHandler(
    filename = function() paste0("unde-factor-index-", format(Sys.time(), "%Y%m%d-%H%M"), ".xlsx"),
    content = function(file) {
      f <- fi(); tab <- rv$explore$table
      keep <- vapply(tab, function(v) is.atomic(v) && !is.list(v), TRUE)
      writexl::write_xlsx(list(index = f$index, scores = f$scores, criteria = f$criteria,
                               weights = data.frame(family = names(f$weights), weight = unname(f$weights)),
                               indicators = tab[keep]), file)
    })
  output$fi_plot <- renderPlot(unde::plot_factor_index(fi(), "index"), res = 96)
  output$fi_lights <- renderPlot(unde::plot_factor_index(fi(), "lights"), res = 96)
  output$fi_criteria <- DT::renderDT({
    cr <- fi_crit()
    lab <- vapply(seq_len(nrow(cr)), function(i) {
      k <- paste0("fic_", cr$id[i]); if (k %in% names(.dict)) tr(k) else cr$label[i] }, "")
    tab <- data.frame(tr_family(cr$family), lab,
                      ifelse(cr$direction == "lower", tr("fi_lower"), tr("fi_higher")),
                      signif(cr$green, 3), signif(cr$red, 3), stringsAsFactors = FALSE)
    names(tab) <- c(tr("fi_family"), tr("fi_criterion"), tr("fi_direction"), tr("fi_green"), tr("fi_red"))
    DT::datatable(tab, rownames = FALSE, selection = "none",
                  editable = list(target = "cell", disable = list(columns = 0:2)),
                  options = list(dom = "t", pageLength = 50, ordering = FALSE),
                  callback = DT::JS("table.on('keydown', 'td input', function(e) {",
                                    "  if (e.key === 'Enter' || e.key === 'Tab') $(this).trigger('blur'); });"))
  })
  observeEvent(input$fi_criteria_cell_edit, {
    e <- input$fi_criteria_cell_edit
    cr <- fi_crit(); v <- suppressWarnings(as.numeric(gsub(",", ".", e$value)))
    if (is.finite(v) && e$col %in% 3:4) {
      cr[e$row, if (e$col == 3) "green" else "red"] <- v
      rv$fi_criteria <- cr
    }
  })
  observeEvent(input$fi_reset, {
    rv$fi_criteria <- NULL
    for (f in c("fit", "residuals", "stability", "structure", "cv")) updateSliderInput(session, paste0("fi_w_", f), value = 1)
  })
  observeEvent(input$nf_use, guard({
    req(rv$explore, input$nf_pick)
    s <- rv$explore$solutions[[as.character(input$nf_pick)]]
    rv$batch <- s$batch
    rv$model <- s$model
    invalidate_results()
    if (!is.null(s$bootstrap)) rv$bs <- s$bootstrap
    refresh_model_inputs(s$model)
    updateNumericInput(session, "factors", value = s$model$factors)
    showNotification(tr("done"), type = "message")
  }))

  # ================================================================ results
  output$profiles_plot <- renderPlot({
    req(rv$model)
    err <- switch(input$err_bars %||% "none", bs = rv$bs, disp = rv$disp, bsdisp = rv$bsdisp, NULL)
    lev <- suppressWarnings(as.numeric(input$err_level))
    unde::plot_profiles(rv$model, errors = err, dQmax = if (length(lev) && !is.na(lev)) lev else NULL)
  }, res = 96)
  observe({
    req(input$err_bars)
    lev <- switch(input$err_bars, disp = rv$disp$dQmax, bsdisp = rv$bsdisp$dQmax, NULL)
    updateSelectInput(session, "err_level", choices = lev %||% character(0))
  })
  output$contrib_plot <- plotly::renderPlotly({
    req(rv$model)
    tot <- rv$data$total
    if (!is.null(tot) && !tot %in% colnames(rv$model$H)) tot <- NULL
    plotly::ggplotly(unde::plot_contributions(rv$model, total = tot, scale = input$contrib_scale %||% "ambient"))
  })
  shares_total <- reactive({
    t <- rv$data$total; if (!is.null(t) && t %in% colnames(rv$model$H)) t else NULL
  })
  output$shares_plot <- renderPlot({ req(rv$model); unde::plot_factor_shares(rv$model, shares_total()) }, res = 96)
  output$shares_table <- DT::renderDT({
    req(rv$model)
    s <- unde::factor_contributions(rv$model, shares_total())$shares
    s$factor <- unde::factor_labels(rv$model)
    s[-1] <- lapply(s[-1], signif, 4)
    DT::datatable(s, rownames = FALSE, options = list(dom = "t"))
  })
  output$finger_plot <- renderPlot({ req(rv$model); unde::plot_fingerprint(rv$model) }, res = 96)
  output$gspace_plot <- plotly::renderPlotly({
    req(rv$model, input$g1, input$g2)
    plotly::ggplotly(unde::plot_gspace(rv$model, input$g1, input$g2))
  })
  output$res_plot <- renderPlot({
    req(rv$model, input$res_species); unde::plot_residuals(rv$model, input$res_species)
  }, res = 96)
  output$op_scatter <- renderPlot({ req(rv$model, input$op_species); unde::plot_obs_pred(rv$model, input$op_species) }, res = 96)
  output$op_time <- plotly::renderPlotly({
    req(rv$model, input$op_species); plotly::ggplotly(unde::plot_obs_pred(rv$model, input$op_species, "time"))
  })
  output$diag_table <- DT::renderDT({
    req(rv$model)
    d <- unde::sa_diagnostics(rv$model)
    d[-1] <- lapply(d[-1], signif, 4)
    qe <- unde::q_expected(rv$model, categories())
    DT::datatable(d, rownames = FALSE, caption = sprintf("Q(true) = %.1f, Q(robust) = %.1f, %s = %d, Q(robust)/Qexp = %.2f",
                                                         rv$model$Qtrue, rv$model$Qrobust, tr("q_exp"), qe, rv$model$Qrobust / qe),
                  options = list(pageLength = 50, dom = "ft"))
  })
  output$labels_ui <- renderUI({
    req(rv$model)
    lab <- unde::factor_labels(rv$model)
    lapply(seq_along(lab), function(i) textInput(paste0("lab_", i), rownames(rv$model$H)[i], lab[i]))
  })
  observeEvent(input$apply_labels, guard({
    req(rv$model)
    lab <- vapply(seq_len(rv$model$factors), function(i) input[[paste0("lab_", i)]] %||% "", "")
    lab[!nzchar(lab)] <- rownames(rv$model$H)[!nzchar(lab)]
    rv$model <- unde::label_factors(rv$model, lab)
    for (nm in c("bs", "disp", "bsdisp")) if (!is.null(rv[[nm]])) {
      x <- rv[[nm]]; x$base <- unde::label_factors(x$base, lab); rv[[nm]] <- x }
    refresh_model_inputs(rv$model)
  }))

  # ================================================================ error estimation
  observeEvent(input$run_bs, guard({
    req(rv$model)
    rv$bs <- with_progress(unde::sa_bootstrap(rv$model, n = input$bs_n,
      block_size = if (input$bs_block > 0) input$bs_block else NULL,
      threshold = input$bs_r2, seed = input$bs_seed, init_W = input$bs_init %||% "fit", cores = input$bs_cores))
    rv$bs$base <- rv$model
  }))
  output$bs_mapping <- renderTable({ req(rv$bs); rv$bs$mapping_table }, rownames = TRUE, digits = 0)
  output$bs_q <- renderPrint({ req(rv$bs); cat("Q(robust):\n"); print(round(rv$bs$q_summary, 1), row.names = FALSE)
    cat("Block size:", rv$bs$params$block_size, "\n") })
  output$bs_plot <- renderPlot({ req(rv$bs); unde::plot_bootstrap(rv$bs) }, res = 96)

  observeEvent(input$run_disp, guard({
    req(rv$model)
    rv$disp <- with_progress(unde::sa_disp(rv$model, dQmax = as.numeric(input$disp_dq),
      features = if (length(input$disp_species)) input$disp_species else NULL, cores = input$disp_cores))
    rv$disp$base <- rv$model
    updateSelectInput(session, "disp_level", choices = rv$disp$dQmax)
  }))
  output$disp_summary <- renderPrint({ req(rv$disp); print(rv$disp) })
  output$disp_plot <- renderPlot({
    req(rv$disp, input$disp_level); unde::plot_disp(rv$disp, as.numeric(input$disp_level))
  }, res = 96)
  output$disp_table <- DT::renderDT({
    req(rv$disp, input$disp_level)
    iv <- rv$disp$intervals; iv <- iv[iv$dQmax == as.numeric(input$disp_level), ]
    num <- vapply(iv, is.numeric, TRUE); iv[num] <- lapply(iv[num], signif, 4)
    DT::datatable(iv, rownames = FALSE, options = list(pageLength = 25))
  })

  observeEvent(input$run_bsd, guard({
    req(rv$model)
    if (is.null(rv$bs)) stop(tr("need_bs"))
    if (!length(input$bsd_species)) stop(tr("bsdisp_species"))
    rv$bsdisp <- with_progress(unde::sa_bsdisp(rv$model, bootstrap = rv$bs, dQmax = as.numeric(input$bsd_dq),
                                                features = input$bsd_species, cores = input$bsd_cores))
    rv$bsdisp$base <- rv$model
    updateSelectInput(session, "bsd_level", choices = rv$bsdisp$dQmax)
  }))
  output$bsd_summary <- renderPrint({ req(rv$bsdisp); print(rv$bsdisp) })
  output$bsd_plot <- renderPlot({
    req(rv$bsdisp, input$bsd_level)
    x <- rv$bsdisp
    x$intervals <- x$intervals[x$intervals$species %in% x$features, ]
    unde::plot_disp(x, as.numeric(input$bsd_level))
  }, res = 96)

  # ================================================================ Fpeak
  observeEvent(input$run_fp, guard({
    req(rv$model)
    v <- as.numeric(trimws(strsplit(input$fp_values, ",")[[1]]))
    v <- v[!is.na(v) & v != 0]
    if (!length(v)) stop("Fpeak values")
    rv$fpeak <- with_progress(unde::sa_fpeak(rv$model, fpeak = v, kappa = input$fp_kappa, polish = FALSE))
    updateSelectInput(session, "fp_pick", choices = v)
  }))
  output$fp_table <- renderTable({ req(rv$fpeak); rv$fpeak$summary }, digits = 3)
  output$fp_plot <- renderPlot({ req(rv$fpeak); unde::plot_fpeak(rv$fpeak) }, res = 96)
  output$fp_compare <- renderPlot({
    req(rv$fpeak, input$fp_pick)
    fm <- unde::fpeak_model(rv$fpeak, as.numeric(input$fp_pick))
    fm$factor_labels <- rv$model$factor_labels
    unde::plot_compare_profiles(rv$model, fm, c("Base", paste("Fpeak", input$fp_pick)))
  }, res = 96)
  observeEvent(input$fp_use, guard({
    req(rv$fpeak, input$fp_pick)
    fm <- unde::fpeak_model(rv$fpeak, as.numeric(input$fp_pick))
    fm$factor_labels <- rv$model$factor_labels
    rv$model <- fm
    rv$bs <- NULL; rv$disp <- NULL; rv$bsdisp <- NULL
  }))

  # ================================================================ constraints
  observe({
    req(rv$model, input$c_matrix)
    ch <- if (input$c_matrix == "F") colnames(rv$model$H) else rownames(rv$model$W) %||% seq_len(nrow(rv$model$W))
    updateSelectizeInput(session, "c_element", choices = ch, server = TRUE)
  })
  observeEvent(input$c_add, guard({
    req(input$c_factor, input$c_element)
    r <- unde::constraint(input$c_type, input$c_matrix, input$c_factor, input$c_element,
                           value = if (input$c_type == "pull_to") input$c_value else NA,
                           min = if (input$c_type == "limits") input$c_min else NA,
                           max = if (input$c_type == "limits") input$c_max else NA,
                           dQ_pct = input$c_dq %||% 0.5)
    rv$constraints <- rbind(rv$constraints, r)
  }))
  observeEvent(input$c_clear, { rv$constraints <- NULL })
  output$c_list <- renderTable({ req(rv$constraints); rv$constraints[, c("type", "matrix", "factor", "element", "value", "min", "max", "dQ_pct")] })
  observeEvent(input$run_con, guard({
    req(rv$model)
    ex <- trimws(strsplit(input$c_expr, "\n")[[1]]); ex <- ex[nzchar(ex)]
    if (is.null(rv$constraints) && !length(ex)) stop(tr("constraints"))
    cm <- with_progress(unde::sa_constrain(rv$model, rv$constraints, expressions = ex,
                                            expr_dQ_pct = input$c_expr_dq, polish = FALSE,
                                            cores = input$cores %||% 1L))
    cm$factor_labels <- rv$model$factor_labels
    rv$constrained <- cm
  }))
  output$con_summary <- renderPrint({ req(rv$constrained); print(rv$constrained) })
  output$con_compare <- renderPlot({
    req(rv$constrained)
    unde::plot_compare_profiles(rv$constrained$constrained$base, rv$constrained, c("Base", "Constrained"))
  }, res = 96)
  observeEvent(input$con_use, guard({
    req(rv$constrained)
    rv$model <- rv$constrained
    rv$bs <- NULL; rv$disp <- NULL; rv$bsdisp <- NULL
  }))

  # ================================================================ quit
  observeEvent(input$quit, {
    showModal(modalDialog(
      title = tr("quit_title"), tr("quit_text"), easyClose = TRUE,
      footer = tagList(
        modalButton(tr("cancel")),
        actionButton("quit_app", tr("quit_app"), class = "btn-danger"))))
  })
  # closes the browser tab (when the browser allows it) and ends the app's R session
  observeEvent(input$quit_app, {
    removeModal()
    session$sendCustomMessage("unde-closed", tr("closed"))
    session$onFlushed(function() stopApp("quit"), once = TRUE)
  })

  # ================================================================ export / project
  output$dl_xlsx <- downloadHandler(
    filename = function() paste0("unde-results-", format(Sys.time(), "%Y%m%d-%H%M"), ".xlsx"),
    content = function(file) writexl::write_xlsx(model_tables(rv), file))
  output$dl_project <- downloadHandler(
    filename = function() paste0("unde-project-", format(Sys.time(), "%Y%m%d-%H%M"), ".rds"),
    content = function(file) saveRDS(c(list(undeapp_project = 1L), reactiveValuesToList(rv)), file))
  observeEvent(input$load_project, guard(open_project(input$load_project$datapath)))
  start_project <- getOption("undeapp.project")
  if (!is.null(start_project)) session$onFlushed(function() isolate(guard(open_project(start_project))), once = TRUE)
  open_project <- function(path) {
    p <- readRDS(path)
    if (is.null(p$undeapp_project) && is.null(p$esatrapp_project)) stop("Not an unde project file")
    for (nm in setdiff(names(p), c("undeapp_project", "esatrapp_project"))) rv[[nm]] <- p[[nm]]
    if (!is.null(rv$data)) {
      sp <- rownames(rv$data$metrics); m <- rv$data$metrics
      updateSelectizeInput(session, "weak", choices = sp, selected = sp[m$Category == "weak" & sp != (rv$data$total %||% "")])
      updateSelectizeInput(session, "bad", choices = sp, selected = sp[m$Category == "bad"])
      updateSelectInput(session, "total", choices = c(stats::setNames("", tr("none")), sp), selected = rv$data$total %||% "")
      updateSelectizeInput(session, "ts_species", choices = sp, selected = sp[1:min(3, length(sp))])
      updateSelectizeInput(session, "tc_species", choices = sp, selected = character(0))
      if (!is.null(rv$data$breaks)) updateTextInput(session, "tsa_breaks", value = paste(format(rv$data$breaks), collapse = ", "))
    }
    if (!is.null(rv$model)) refresh_model_inputs(rv$model)
    if (!is.null(rv$disp)) updateSelectInput(session, "disp_level", choices = rv$disp$dQmax)
    if (!is.null(rv$bsdisp)) updateSelectInput(session, "bsd_level", choices = rv$bsdisp$dQmax)
    if (!is.null(rv$fpeak)) updateSelectInput(session, "fp_pick", choices = rv$fpeak$summary$fpeak)
    if (!is.null(p$fi_weights)) for (f in names(p$fi_weights))
      updateSliderInput(session, paste0("fi_w_", f), value = p$fi_weights[[f]])
    showNotification(tr("project_loaded"), type = "message")
  }
}
