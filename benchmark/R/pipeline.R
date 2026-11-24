# ==============================================================================
# Pipeline con le funzioni di unde per una replica di uno scenario
# ==============================================================================

# Verità per un modello statico: profilo medio di ogni sorgente pesato per il suo contributo
true_mean_profiles <- function(b, rows = seq_along(b$time)) {
  k <- length(b$sources)
  P <- t(sapply(seq_len(k), function(s) {
    w <- b$G_true[rows, s]
    colSums(matrix(b$F_dyn_true[rows, s, ], length(rows)) * w) / sum(w)
  }))
  dimnames(P) <- list(b$sources, b$species)
  P                                                    # frazioni della massa (PM) della sorgente
}

fit_base <- function(d, factors, cfg, seed) {
  bt <- unde::sa_batch(d, factors = factors, models = cfg$runs, seed = seed, max_iter = cfg$max_iter)
  unde::sa_polish(unde::best_model(bt))
}

`%||%` <- function(a, b) if (is.null(a) || (length(a) == 1 && is.na(a))) b else a

tag <- function(df, ...) { a <- list(...); for (n in names(a)) df[[n]] <- a[[n]]; df }

# esegue una fase; un errore viene registrato (e la replica prosegue con le fasi successive)
stage <- function(name, expr, env = parent.frame()) {
  tryCatch(expr, error = function(e) {
    env$res$error <- rbind(env$res$error, data.frame(scenario = env$id$scenario, seed = env$id$seed,
                                                     stage = name, message = conditionMessage(e)))
    NULL
  })
}

# Una replica: restituisce una lista di data.frame (righe da accumulare)
run_replicate <- function(scenario, seed, cfg) {
  t0 <- Sys.time()
  b <- do.call(generate_pmf_benchmark, c(scenario$gen, list(seed = seed)))
  d <- bench_sa_data(b)
  P_true <- true_mean_profiles(b)
  k <- length(b$sources)
  id <- list(scenario = scenario$name, seed = seed)
  res <- list()

  # 1. scelta del numero di fattori: esplorazione + indice composito
  if (isTRUE(cfg$explore)) {
    x <- unde::sa_explore_factors(d, factors = cfg$factors, runs = cfg$runs_explore, bs_n = cfg$bs_n,
                                   disp = cfg$disp_explore, cv = cfg$cv, seed = seed, max_iter = cfg$max_iter)
    fi <- unde::sa_factor_index(x, n_draws = 1000, seed = seed)
    res$selection <- tag(data.frame(selected = fi$best, equivalent = paste(fi$equivalent, collapse = ","),
                                    true_in_equivalent = k %in% fi$equivalent,
                                    pct_draws_true = fi$index$pct_best[fi$index$factors == k],
                                    I_true = fi$index$I[fi$index$factors == k],
                                    cv_one_se = if (!is.null(x$cv)) x$cv$suggested["cv", "one_se"] else NA),
                         scenario = id$scenario, seed = seed)
    res$index <- tag(fi$index, scenario = id$scenario, seed = seed)
    # tabella degli indicatori: l'indice si può ricalcolare con altri pesi o soglie
    res$explore_table <- x$table
    res$scores <- tag(fi$scores, scenario = id$scenario, seed = seed)
    sol <- x$solutions[[as.character(k)]]
    model <- sol$model; disp <- sol$disp
  } else {
    model <- fit_base(d, k, cfg, seed); disp <- NULL
  }

  # 2. modello base a k fattori: profili e contributi in massa
  a <- aligned_solution(model, P_true)
  res$profiles <- tag(a$profiles, method = "PMF", scenario = id$scenario, seed = seed)
  res$contrib <- tag(contribution_metrics(a$G, b$G_true), method = "PMF", truth = "ambient",
                     scenario = id$scenario, seed = seed)

  # 3. PMF-EVLS: incertezza dei contributi (sigma dei profili da DISP)
  if (isTRUE(cfg$evls)) stage("EVLS", {
    if (is.null(disp)) disp <- unde::sa_disp(model, dQmax = 4)
    ev <- unde::sa_evls(model, profile_sigma = "disp", disp = disp, total = "PM")
    ord <- a$match$est_for_true
    S <- ev$total$S[, ord, drop = FALSE]; Ssd <- ev$total$S_sd[, ord, drop = FALSE]
    colnames(S) <- colnames(Ssd) <- b$sources
    res$evls <- tag(interval_metrics(S, Ssd, b$G_true), method = "EVLS (DISP)", scenario = id$scenario, seed = seed)
    res$contrib <- rbind(res$contrib, tag(contribution_metrics(S, b$G_true), method = "EVLS", truth = "ambient",
                                          scenario = id$scenario, seed = seed))
  })

  # 4. DN-PMF con VC vero e VC osservato (errore moltiplicativo)
  if (isTRUE(cfg$dn)) {
    # PMF convenzionale contro le "emissioni" (G alla diluizione media): non può recuperarle
    res$contrib <- rbind(res$contrib, tag(contribution_metrics(a$G, b$G_static_true), method = "PMF",
                                          truth = "emission", scenario = id$scenario, seed = seed))
    for (v in c("vc_true", "vc_obs")) stage(paste("DN", v), {
      dn <- unde::sa_dispersion_normalize(d, b[[v]])
      mdn <- fit_base(dn, k, cfg, seed)
      lab <- if (v == "vc_true") "DN-PMF (VC true)" else sprintf("DN-PMF (VC error %d%%)", round(100 * b$settings$vc_noise))
      amb <- aligned_solution(mdn, P_true, scale = "ambient")
      nor <- aligned_solution(mdn, P_true, scale = "normalized")
      res$profiles <- rbind(res$profiles, tag(amb$profiles, method = lab, scenario = id$scenario, seed = seed))
      res$contrib <- rbind(res$contrib,
                           tag(contribution_metrics(amb$G, b$G_true), method = lab, truth = "ambient",
                               scenario = id$scenario, seed = seed),
                           tag(contribution_metrics(nor$G, b$G_static_true), method = lab, truth = "emission",
                               scenario = id$scenario, seed = seed))
    })
  }

  # 5. rolling PMF (ancorato e libero) contro i profili veri di ogni finestra
  if (isTRUE(cfg$rolling)) {
    ref <- model
    for (mode in c("anchored", "free")) stage(paste("rolling", mode), {
      ro <- unde::sa_rolling(d, ref, window = cfg$window, step = cfg$step,
                              anchor = if (mode == "anchored") seq_len(k) else NULL,
                              a_value = cfg$a_value, runs = cfg$rolling_runs, seed = seed)
      res$rolling <- rbind(res$rolling, rolling_metrics(ro, b, a, mode, id))
      # contributi in massa: W medi delle finestre * PM del profilo di riferimento
      W <- ro$contributions[, a$match$est_for_true, drop = FALSE]
      G <- sweep(W, 2, ref$H[a$match$est_for_true, "PM"], "*"); colnames(G) <- b$sources
      res$contrib <- rbind(res$contrib, tag(contribution_metrics(G, b$G_true),
                                            method = paste0("Rolling (", mode, ")"), truth = "ambient",
                                            scenario = id$scenario, seed = seed))
    })
  }
  res$time <- data.frame(scenario = id$scenario, seed = seed,
                         minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")))
  res
}

# Profili di ogni finestra contro la verità della finestra; confronto con il profilo statico
rolling_metrics <- function(ro, b, a, mode, id) {
  ord <- a$match$est_for_true
  t <- b$time
  do.call(rbind, lapply(seq_len(nrow(ro$windows)), function(w) {
    if (all(is.na(ro$profiles[w, , ]))) return(NULL)
    rows <- which(t >= ro$windows$start[w] & t < ro$windows$end[w])
    if (length(rows) < 2) return(NULL)
    Pt <- true_mean_profiles(b, rows)
    Pw <- relative_profiles(matrix(ro$profiles[w, , ], dim(ro$profiles)[2],
                                   dimnames = list(NULL, dimnames(ro$profiles)[[3]])))
    rw <- profile_metrics(Pw, Pt, ord)
    rs <- profile_metrics(a$P, Pt, ord)
    # rapporti diagnostici delle specie che derivano (SID e PD pesano tutte le specie e
    # sono dominati dal rumore delle specie in traccia)
    kr <- function(P, s) {
      if (is.na(s)) return(NA_real_)
      switch(rownames(Pt)[match(s, seq_len(nrow(Pt)))] %||% "",
             BiomassBurning = P[s, "Levoglucosan"] / P[s, "OC"],
             Traffic = P[s, "EC"] / (P[s, "Cu"] + P[s, "Zn"]), NA_real_)
    }
    ratio_true <- vapply(seq_len(nrow(Pt)), function(s) kr(Pt, s), 1)
    ratio_win <- vapply(seq_len(nrow(Pt)), function(s) if (is.na(ord[s])) NA_real_ else
      kr(Pw[ord, , drop = FALSE], s), 1)
    ratio_static <- vapply(seq_len(nrow(Pt)), function(s) if (is.na(ord[s])) NA_real_ else
      kr(a$P[ord, , drop = FALSE], s), 1)
    data.frame(scenario = id$scenario, seed = id$seed, mode = mode, window = w,
               center = ro$windows$start[w] + (ro$windows$end[w] - ro$windows$start[w]) / 2,
               source = rw$source, cosine = rw$cosine, SID = rw$SID, PD = rw$PD,
               SID_static = rs$SID, PD_static = rs$PD, cosine_static = rs$cosine,
               ratio_true = ratio_true, ratio = ratio_win, ratio_static = ratio_static)
  }))
}
