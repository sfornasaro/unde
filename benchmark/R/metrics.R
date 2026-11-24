# ==============================================================================
# Metriche per il confronto con la verità
# ==============================================================================
#
# Profili: confrontati come frazioni di massa della sorgente (specie / PM), escluso il PM.
#   - cosine: similarità del coseno (script originale);
#   - SID: standardized identity distance, PD: Pearson distance = 1 - r^2 (Belis et al. 2015,
#     DeltaSA; CEN/TS 17458:2020). Criteri di accettabilità JRC: SID < 1, PD < 0.4.
# Contributi: confrontati in massa (µg/m3): W * H[, PM] per il modello, G per la verità.
# Abbinamento fattori-sorgenti: assegnazione ottima (algoritmo ungherese, clue::solve_LSAP)
#   sulla similarità del coseno, invece dell'assegnazione greedy dello script originale.

cosine_sim <- function(u, v) {
  den <- sqrt(sum(u^2)) * sqrt(sum(v^2))
  if (den == 0) NA_real_ else sum(u * v) / den
}

sid <- function(x, y) {
  ok <- (x + y) > 0
  sqrt(2) / sum(ok) * sum(abs(x[ok] - y[ok]) / (x[ok] + y[ok]))
}

pd <- function(x, y) 1 - stats::cor(x, y)^2

# Profili relativi (righe = fattori) dalle H del modello
relative_profiles <- function(H, total = "PM") {
  sp <- setdiff(colnames(H), total)
  if (total %in% colnames(H)) {
    P <- H[, sp, drop = FALSE] / pmax(H[, total], 1e-12)
  } else {
    P <- H[, sp, drop = FALSE] / rowSums(H[, sp, drop = FALSE])
  }
  P
}

# Abbinamento ottimo: per ogni sorgente vera il fattore stimato (NA se k_est < k_true)
match_factors <- function(P_est, P_true) {
  S <- outer(seq_len(nrow(P_est)), seq_len(nrow(P_true)),
             Vectorize(function(a, b) cosine_sim(P_est[a, ], P_true[b, ])))
  S[is.na(S)] <- 0
  if (nrow(S) <= ncol(S)) {
    a <- as.integer(clue::solve_LSAP(S, maximum = TRUE))        # fattore -> sorgente
    est_for_true <- rep(NA_integer_, ncol(S)); est_for_true[a] <- seq_len(nrow(S))
  } else {
    est_for_true <- as.integer(clue::solve_LSAP(t(S), maximum = TRUE))  # sorgente -> fattore
  }
  list(est_for_true = est_for_true, cosine = S)
}

# Metriche dei profili per sorgente
profile_metrics <- function(P_est, P_true, est_for_true) {
  do.call(rbind, lapply(seq_len(nrow(P_true)), function(s) {
    e <- est_for_true[s]
    if (is.na(e)) return(data.frame(source = rownames(P_true)[s], cosine = NA, SID = NA, PD = NA))
    data.frame(source = rownames(P_true)[s], cosine = cosine_sim(P_est[e, ], P_true[s, ]),
               SID = sid(P_est[e, ], P_true[s, ]), PD = pd(P_est[e, ], P_true[s, ]))
  }))
}

# Metriche dei contributi in massa per sorgente (G_est e G_true: campioni x sorgenti, già allineati)
contribution_metrics <- function(G_est, G_true) {
  do.call(rbind, lapply(seq_len(ncol(G_true)), function(s) {
    e <- G_est[, s]; g <- G_true[, s]; ok <- is.finite(e) & is.finite(g)
    if (!any(ok)) return(data.frame(source = colnames(G_true)[s], rmse = NA, mae = NA, bias_pct = NA,
                                    nrmse_pct = NA, r2 = NA, mean_true = mean(g), mean_est = NA))
    e <- e[ok]; g <- g[ok]
    data.frame(source = colnames(G_true)[s], rmse = sqrt(mean((e - g)^2)), mae = mean(abs(e - g)),
               bias_pct = 100 * (mean(e) - mean(g)) / mean(g),
               nrmse_pct = 100 * sqrt(mean((e - g)^2)) / mean(g),
               r2 = stats::cor(e, g)^2, mean_true = mean(g), mean_est = mean(e))
  }))
}

# Copertura degli intervalli (EVLS): G_true dentro S ± z * SD
interval_metrics <- function(S, S_sd, G_true, z = c(1, 2)) {
  do.call(rbind, lapply(seq_len(ncol(G_true)), function(s) {
    ok <- is.finite(S[, s]) & is.finite(S_sd[, s])
    r <- data.frame(source = colnames(G_true)[s],
                    median_rel_sd = stats::median(S_sd[ok, s] / pmax(abs(S[ok, s]), 1e-9)))
    for (zz in z) r[[paste0("coverage_", zz, "sd")]] <- 100 * mean(abs(S[ok, s] - G_true[ok, s]) <= zz * S_sd[ok, s])
    r
  }))
}

# Contributi in massa e profili relativi di un modello unde, allineati alle sorgenti vere
aligned_solution <- function(model, P_true, total = "PM", scale = c("ambient", "normalized")) {
  scale <- match.arg(scale)
  H <- model$H
  if (is.null(colnames(H))) colnames(H) <- colnames(model$V)
  P <- relative_profiles(H, total)
  mt <- match_factors(P, P_true)
  W <- if (scale == "ambient" && !is.null(model$dn)) unde::ambient_contributions(model) else model$W
  G <- sapply(mt$est_for_true, function(e) if (is.na(e)) rep(NA_real_, nrow(W)) else W[, e] * H[e, total])
  colnames(G) <- rownames(P_true)
  list(P = P, G = G, match = mt, profiles = profile_metrics(P, P_true, mt$est_for_true))
}
