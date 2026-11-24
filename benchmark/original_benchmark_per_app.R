# ==============================================================================
# Benchmark Sintetico & Metriche per PMF / PMF-EVLS / Rolling PMF / DN-PMF
# ==============================================================================

suppressPackageStartupMessages({
  library(stats)
})

set.seed(20261121)

# ------------------------------------------------------------------------------
# 1. Generazione del dataset sintetico ground-truth
# ------------------------------------------------------------------------------
generate_pmf_benchmark <- function(
    n_obs = 1000,
    seed = 20261121
) {
  set.seed(seed)
  t <- seq_len(n_obs)
  day_of_year <- ((t - 1) %% 365) + 1
  season_wave <- cos(2 * pi * day_of_year / 365) # +1 in inverno, -1 in estate
  is_weekend <- ((t - 1) %% 7) %in% c(5, 6)
  
  species <- c(
    "EC", "OC", "Fe", "Cu", "Zn",
    "K_plus", "Cl_minus", "SO4_2minus", "NH4_plus",
    "Ca_2plus", "Mg_2plus", "Al", "Si", "Ti",
    "Na_plus", "Ni", "V", "Levoglucosan"
  )
  sources <- c("Traffic", "BiomassBurning", "SecondarySulfate", "CrustalDust", "MarineIndustrial")
  
  m <- length(species)
  k_true <- length(sources)
  
  # Profili sorgente base F_true (matrice k_true x m, righe normalizzate a somma 1)
  F_base <- matrix(0.01, nrow = k_true, ncol = m, dimnames = list(sources, species))
  
  # 1. Traffic
  F_base["Traffic", c("EC", "OC", "Fe", "Cu", "Zn")] <- c(0.32, 0.28, 0.14, 0.06, 0.08)
  # 2. BiomassBurning
  F_base["BiomassBurning", c("OC", "EC", "K_plus", "Cl_minus", "Levoglucosan")] <- c(0.36, 0.12, 0.14, 0.06, 0.22)
  # 3. SecondarySulfate
  F_base["SecondarySulfate", c("SO4_2minus", "NH4_plus", "OC")] <- c(0.55, 0.25, 0.12)
  # 4. CrustalDust
  F_base["CrustalDust", c("Ca_2plus", "Mg_2plus", "Al", "Si", "Ti", "Fe")] <- c(0.16, 0.06, 0.20, 0.34, 0.04, 0.10)
  # 5. MarineIndustrial
  F_base["MarineIndustrial", c("Na_plus", "Cl_minus", "Ni", "V", "SO4_2minus")] <- c(0.38, 0.30, 0.05, 0.05, 0.10)
  
  F_base <- sweep(F_base, 1, rowSums(F_base), "/")
  
  # --- Scenario A: Emissioni reali E_true (n_obs x k_true) ---
  # Traffico piu' alto nei giorni feriali; combustione biomassa piu' intensa in inverno
  e_traffic <- 6.0 * ifelse(is_weekend, 0.65, 1.05) * (1 + 0.12 * sin(2 * pi * t / 30)) + abs(rnorm(n_obs, 0, 0.8))
  e_biomass <- 1.5 + 7.5 * pmax(season_wave, 0)^1.5 + abs(rnorm(n_obs, 0, 0.7))
  # Episodio acuto di combustione (es. incendio/riscaldamento intenso) tra t = 420 e 435
  e_biomass[420:435] <- e_biomass[420:435] + 12.0
  
  e_sulfate <- 4.5 + 1.8 * (-season_wave) + abs(rnorm(n_obs, 0, 0.6))
  e_dust    <- 3.0 + 2.2 * (-season_wave) * ifelse(is_weekend, 0.8, 1.0) + abs(rnorm(n_obs, 0, 0.6))
  e_marine  <- 2.5 + 1.2 * season_wave + abs(rnorm(n_obs, 0, 0.5))
  
  E_true <- cbind(e_traffic, e_biomass, e_sulfate, e_dust, e_marine)
  colnames(E_true) <- sources
  
  # --- Variabile dispersiva: Ventilation Coefficient VC_t = PBLH_t * u_t ---
  # Piu' basso in inverno (stagnazione atmosferica), piu' alto in estate
  pblh <- pmax(200, 950 - 450 * season_wave + rnorm(n_obs, 0, 140))
  wind <- pmax(0.8, 3.2 - 0.9 * season_wave + rnorm(n_obs, 0, 0.7))
  vc_true <- (pblh * wind) / 1000 # scala normalizzata comoda numericamente
  
  # --- Scenario B: Contributi al recettore G_true ---
  # Con effetto dispersivo (come avviene nelle osservazioni al recettore)
  G_dispersed_true <- sweep(E_true, 1, vc_true, "/")
  # Versione stazionaria di riferimento (senza effetto VC per confronto statico)
  G_static_true <- E_true / mean(vc_true)
  
  # --- Scenario C: Profili dinamici F_dyn_true (n_obs x k_true x m) per Rolling PMF ---
  # Facciamo variare gradualmente il rapporto OC / Levoglucosan nella combustione di biomassa
  F_dyn_true <- array(
    rep(F_base, each = n_obs),
    dim = c(n_obs, k_true, m),
    dimnames = list(NULL, sources, species)
  )
  shift_factor <- 0.25 * season_wave # variazione stagionale controllata
  for (i in seq_len(n_obs)) {
    f_bb <- F_dyn_true[i, "BiomassBurning", ]
    f_bb["Levoglucosan"] <- max(0.05, f_bb["Levoglucosan"] * (1 + shift_factor[i]))
    f_bb["OC"] <- max(0.10, f_bb["OC"] * (1 - 0.5 * shift_factor[i]))
    F_dyn_true[i, "BiomassBurning", ] <- f_bb / sum(f_bb)
  }
  
  # --- Costruzione matrice osservata X_obs e incertezze sigma_ij ---
  X_clean <- matrix(0, nrow = n_obs, ncol = m, dimnames = list(NULL, species))
  for (i in seq_len(n_obs)) {
    X_clean[i, ] <- as.numeric(G_dispersed_true[i, ] %*% F_dyn_true[i, , ])
  }
  
  mdl <- apply(X_clean, 2, function(col) quantile(col, probs = 0.05, names = FALSE))
  rel_unc <- 0.08
  sigma <- sqrt((rel_unc * X_clean)^2 + (0.5 * matrix(mdl, nrow = n_obs, ncol = m, byrow = TRUE))^2)
  
  # Rumore eteroschedastico + ~3% di outlier moderati
  noise <- matrix(rnorm(n_obs * m, mean = 0, sd = sigma), nrow = n_obs, ncol = m)
  X_obs <- X_clean + noise
  
  outlier_idx <- sample(seq_len(n_obs * m), size = round(0.03 * n_obs * m))
  X_obs[outlier_idx] <- X_obs[outlier_idx] + abs(rnorm(length(outlier_idx), mean = 4, sd = 2)) * sigma[outlier_idx]
  
  # Censura valori sotto MDL (metà MDL, convenzione EPA)
  for (j in seq_len(m)) {
    below <- X_obs[, j] < mdl[j]
    X_obs[below, j] <- 0.5 * mdl[j]
  }
  
  list(
    t = t,
    species = species,
    sources = sources,
    X_obs = X_obs,
    sigma = sigma,
    mdl = mdl,
    vc_true = vc_true,
    E_true = E_true,
    G_dispersed_true = G_dispersed_true,
    G_static_true = G_static_true,
    F_base_true = F_base,
    F_dyn_true = F_dyn_true
  )
}

# ------------------------------------------------------------------------------
# 2. Funzioni di metrica per il confronto nel paper
# ------------------------------------------------------------------------------
cosine_sim <- function(u, v) {
  denom <- sqrt(sum(u^2)) * sqrt(sum(v^2))
  if (denom == 0) return(NA_real_)
  sum(u * v) / denom
}

# Allinea i fattori stimati a quelli veri tramite massima cosine similarity sui profili
match_factors <- function(F_est, F_true) {
  k_est <- nrow(F_est)
  k_true <- nrow(F_true)
  sim_mat <- matrix(0, nrow = k_est, ncol = k_true)
  for (a in seq_len(k_est)) {
    for (b in seq_len(k_true)) {
      sim_mat[a, b] <- cosine_sim(F_est[a, ], F_true[b, ])
    }
  }
  # Assegnazione greedy/ottima per righe (adatta a k piccolo, es. 3-10)
  assigned_cols <- integer(k_est)
  used_cols <- integer(0)
  for (a in seq_len(k_est)) {
    candidates <- setdiff(seq_len(k_true), used_cols)
    if (length(candidates) == 0) {
      assigned_cols[a] <- which.max(sim_mat[a, ])
    } else {
      best_b <- candidates[which.max(sim_mat[a, candidates])]
      assigned_cols[a] <- best_b
      used_cols <- c(used_cols, best_b)
    }
  }
  list(order = assigned_cols, cosine_sim = sim_mat)
}

evaluate_contributions <- function(G_est, G_true) {
  err <- G_est - G_true
  rmse <- sqrt(mean(err^2))
  mae <- mean(abs(err))
  bias_pct <- 100 * mean(err) / mean(abs(G_true))
  r2_per_source <- sapply(seq_len(ncol(G_true)), function(k) {
    cor(G_est[, k], G_true[, k])^2
  })
  list(
    rmse = rmse,
    mae = mae,
    bias_pct = bias_pct,
    r2_mean = mean(r2_per_source),
    r2_by_source = setNames(r2_per_source, colnames(G_true))
  )
}

evaluate_evls_intervals <- function(G_true, G_lower, G_upper, nominal_cov = 0.95) {
  covered <- (G_true >= G_lower) & (G_true <= G_upper)
  emp_cov <- mean(covered)
  mean_width <- mean(G_upper - G_lower)
  list(
    empirical_coverage = emp_cov,
    coverage_gap = emp_cov - nominal_cov,
    mean_interval_width = mean_width,
    coverage_by_source = setNames(colMeans(covered), colnames(G_true))
  )
}

evaluate_rolling_profiles <- function(F_dyn_est, F_dyn_true) {
  # F_dyn_est e F_dyn_true: array (n_obs x k x m)
  n_obs <- dim(F_dyn_true)[1]
  k <- dim(F_dyn_true)[2]
  cos_mat <- matrix(NA_real_, nrow = n_obs, ncol = k)
  for (i in seq_len(n_obs)) {
    for (s in seq_len(k)) {
      cos_mat[i, s] <- cosine_sim(F_dyn_est[i, s, ], F_dyn_true[i, s, ])
    }
  }
  list(
    mean_cosine_by_source = setNames(colMeans(cos_mat, na.rm = TRUE), dimnames(F_dyn_true)[[2]]),
    overall_mean_cosine = mean(cos_mat, na.rm = TRUE)
  )
}

# ------------------------------------------------------------------------------
# 3. Esecuzione benchmark (con hook per la tua app R)
# ------------------------------------------------------------------------------
bench <- generate_pmf_benchmark(n_obs = 1000)

# TODO 1: Sostituisci questo blocco con la chiamata alla tua funzione PMF / DN-PMF / Rolling / EVLS
# Esempio di firma attesa dai tuoi moduli:
#   res_std     <- run_your_pmf(bench$X_obs, bench$sigma, n_factors = 5, mode = "standard")
#   res_dn_evls <- run_your_pmf(bench$X_obs, bench$sigma, n_factors = 5, mode = "dn_pmf_evls", vc = bench$vc_true)
#   res_rolling <- run_your_pmf(bench$X_obs, bench$sigma, n_factors = 5, mode = "rolling", win_size = 90, step = 15)

cat("Dataset sintetico generato:", nrow(bench$X_obs), "osservazioni x", ncol(bench$X_obs), "specie.\n")
cat("Media VC_true:", round(mean(bench$vc_true), 3), "| Range VC_true:", round(range(bench$vc_true), 3), "\n")

# Esempio rapido di verifica delle metriche su G_dispersed_true vs E_true / vc_true:
metrics_vc_check <- evaluate_contributions(
  G_est = sweep(bench$E_true, 1, bench$vc_true, "/"),
  G_true = bench$G_dispersed_true
)
print(metrics_vc_check)