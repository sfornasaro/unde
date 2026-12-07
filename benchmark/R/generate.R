# ==============================================================================
# Generation of the synthetic ground-truth dataset
# (from the original script benchmark_per_app.R, extended for the benchmark of the article)
# ==============================================================================
#
# Differences from the original script:
#  - real dates (daily or hourly): seasonality and days of the week from the calendar;
#  - switches for the factorial scenarios: dilution (G = E / VC) and profile drift;
#  - profile drift: seasonal for biomass burning (as in the original) and a multi-year
#    trend for traffic (EC decreasing, Cu/Zn from wear increasing);
#  - total mass variable (PM) with a fraction not explained by the measured species,
#    so that contributions are compared in mass;
#  - "observed" uncertainties computed from the observed data with MDL and error fraction
#    (unde::uncertainty_from_mdl), as a user would, and not from the truth X_clean;
#    censored values get the below-MDL uncertainty;
#  - observed VC with a multiplicative error (default +/-30%) for DN-PMF;
#  - hourly scenario with daily cycles of emissions and boundary layer;
#  - own variability of each source (lognormal, autocorrelated): without it the activities
#    follow almost only the seasonal cycle, are collinear (|r| ~ 0.9) and no method can
#    separate them; real day-to-day variability has CV ~ 0.3-0.6.

season_wave_of <- function(time) {
  doy <- as.numeric(format(time, "%j"))
  cos(2 * pi * (doy - 15) / 365.25)          # +1 in mid-January, -1 in mid-July
}

benchmark_species <- c("EC", "OC", "Fe", "Cu", "Zn", "K_plus", "Cl_minus", "SO4_2minus", "NH4_plus",
                       "Ca_2plus", "Mg_2plus", "Al", "Si", "Ti", "Na_plus", "Ni", "V", "Levoglucosan")
benchmark_sources <- c("Traffic", "BiomassBurning", "SecondarySulfate", "CrustalDust", "MarineIndustrial")

benchmark_profiles <- function(species = benchmark_species, sources = benchmark_sources) {
  F <- matrix(0.01, length(sources), length(species), dimnames = list(sources, species))
  F["Traffic", c("EC", "OC", "Fe", "Cu", "Zn")] <- c(0.32, 0.28, 0.14, 0.06, 0.08)
  F["BiomassBurning", c("OC", "EC", "K_plus", "Cl_minus", "Levoglucosan")] <- c(0.36, 0.12, 0.14, 0.06, 0.22)
  F["SecondarySulfate", c("SO4_2minus", "NH4_plus", "OC")] <- c(0.55, 0.25, 0.12)
  F["CrustalDust", c("Ca_2plus", "Mg_2plus", "Al", "Si", "Ti", "Fe")] <- c(0.16, 0.06, 0.20, 0.34, 0.04, 0.10)
  F["MarineIndustrial", c("Na_plus", "Cl_minus", "Ni", "V", "SO4_2minus")] <- c(0.38, 0.30, 0.05, 0.05, 0.10)
  sweep(F, 1, rowSums(F), "/")
}

#' @param start,end Start and end dates.
#' @param resolution "daily" or "hourly".
#' @param dilution TRUE: contributions at the receptor G = E / VC (variable dilution);
#'   FALSE: G = E / mean(VC) (no effect of dispersion).
#' @param drift TRUE: profiles that change over time (seasonal biomass burning, trending traffic).
#' @param drift_bb Amplitude of the seasonal change of levoglucosan/OC in biomass burning.
#' @param drift_traffic Relative change of EC (decreasing) and Cu/Zn (increasing) in traffic
#'   from the start to the end of the series.
#' @param pm_unexplained Fraction of the mass of each source not covered by the measured species.
#' @param ef Error fraction used to compute the "observed" uncertainties.
#' @param rel_unc True relative measurement error (noise).
#' @param vc_noise Standard deviation (log) of the error of the observed VC.
#' @param outlier_frac Fraction of values with positive outliers.
#' @param e_var Standard deviation (log) of the own variability of each source.
#' @param e_phi Daily autocorrelation of this variability (AR(1)).
generate_pmf_benchmark <- function(start = as.Date("2019-01-01"), end = as.Date("2021-12-31"),
                                   resolution = c("daily", "hourly"), dilution = TRUE, drift = TRUE,
                                   drift_bb = 0.25, drift_traffic = 0.3, pm_unexplained = 0.3,
                                   ef = 0.10, rel_unc = 0.08, vc_noise = 0.3, outlier_frac = 0.03,
                                   e_var = 0.35, e_phi = 0.5, seed = 20261121) {
  resolution <- match.arg(resolution)
  set.seed(seed)
  time <- if (resolution == "daily") {
    as.POSIXct(seq(as.Date(start), as.Date(end), by = "day")) + 12 * 3600
  } else {
    seq(as.POSIXct(paste(start, "00:00"), tz = "UTC"), as.POSIXct(paste(end, "23:00"), tz = "UTC"), by = "hour")
  }
  attr(time, "tzone") <- "UTC"
  n <- length(time)
  sw <- season_wave_of(time)
  wday <- as.POSIXlt(time)$wday
  weekend <- wday %in% c(0, 6)
  hour <- as.POSIXlt(time)$hour
  hourly <- resolution == "hourly"
  # diurnal profiles (1 for daily data)
  diel <- function(peaks, widths, base) {
    if (!hourly) return(rep(1, n))
    v <- base + Reduce(`+`, Map(function(p, w) exp(-0.5 * ((hour - p) / w)^2), peaks, widths))
    v / mean(v)
  }
  species <- benchmark_species; sources <- benchmark_sources
  m <- length(species); k <- length(sources)
  F_base <- benchmark_profiles()

  # --- Emissions E_true (n x k), as in the original script, with real dates
  rnoise <- function(sd) abs(rnorm(n, 0, sd))
  e_traffic <- 6.0 * ifelse(weekend, 0.65, 1.05) * (1 + 0.12 * sin(2 * pi * seq_len(n) / (30 * if (hourly) 24 else 1))) *
    diel(c(8, 18.5), c(1.3, 1.6), 0.3) + rnoise(0.8)
  e_biomass <- (1.5 + 7.5 * pmax(sw, 0)^1.5) * diel(c(20), c(2.5), 0.4) + rnoise(0.7)
  # acute episode (16 days) at about 40% of the series
  ep <- time >= time[round(0.4 * n)] & time < time[round(0.4 * n)] + 16 * 86400
  e_biomass[ep] <- e_biomass[ep] + 12.0
  e_sulfate <- 4.5 + 1.8 * (-sw) + rnoise(0.6)
  e_dust <- (3.0 + 2.2 * (-sw)) * ifelse(weekend, 0.8, 1.0) * diel(c(13), c(3.5), 0.5) + rnoise(0.6)
  e_marine <- (2.5 + 1.2 * sw) * diel(c(15), c(3), 0.6) + rnoise(0.5)
  E_true <- pmax(cbind(e_traffic, e_biomass, e_sulfate, e_dust, e_marine), 0.05)
  # own variability (AR(1) on the log; for hourly data the persistence is about one day)
  phi <- if (hourly) e_phi^(1 / 24) else e_phi
  ar1 <- function() {
    z <- as.numeric(stats::filter(rnorm(n, 0, sqrt(1 - phi^2)), phi, "recursive"))
    exp(e_var * z - e_var^2 / 2)
  }
  E_true <- E_true * sapply(seq_len(k), function(i) ar1())
  colnames(E_true) <- sources

  # --- Ventilation coefficient VC = PBLH * wind speed (scale /1000)
  pblh <- pmax(if (hourly) 80 else 200, (950 - 450 * sw) * diel(c(14), c(3.5), 0.25) + rnorm(n, 0, 140))
  wind <- pmax(0.8, (3.2 - 0.9 * sw) * diel(c(15), c(4), 0.6) + rnorm(n, 0, 0.7))
  vc_true <- pblh * wind / 1000
  vc_obs <- vc_true * exp(rnorm(n, 0, vc_noise))
  G_static_true <- E_true / mean(vc_true)          # "emissions" at mean dilution
  G_true <- if (dilution) sweep(E_true, 1, vc_true, "/") else G_static_true

  # --- Dynamic profiles F_dyn_true (n x k x m), mass fractions of the source
  F_dyn <- array(rep(F_base, each = n), c(n, k, m), dimnames = list(NULL, sources, species))
  if (drift) {
    shift <- drift_bb * sw
    tr <- (seq_len(n) - 1) / (n - 1)               # from 0 to 1 along the series
    for (i in seq_len(n)) {
      f <- F_dyn[i, "BiomassBurning", ]
      f["Levoglucosan"] <- max(0.05, f["Levoglucosan"] * (1 + shift[i]))
      f["OC"] <- max(0.10, f["OC"] * (1 - 0.5 * shift[i]))
      F_dyn[i, "BiomassBurning", ] <- f / sum(f)
      f <- F_dyn[i, "Traffic", ]
      f["EC"] <- f["EC"] * (1 - drift_traffic * tr[i])
      f[c("Cu", "Zn")] <- f[c("Cu", "Zn")] * (1 + 0.75 * drift_traffic * tr[i])
      F_dyn[i, "Traffic", ] <- f / sum(f)
    }
  }
  F_dyn <- F_dyn * (1 - pm_unexplained)              # the measured species cover 70% of the mass

  # --- Clean matrix, noise, outliers, censoring
  X_clean <- matrix(0, n, m, dimnames = list(NULL, species))
  for (j in seq_len(m)) X_clean[, j] <- rowSums(G_true * F_dyn[, , j])
  pm_clean <- rowSums(G_true)                        # total mass = sum of the contributions
  mdl <- apply(X_clean, 2, quantile, probs = 0.05, names = FALSE)
  sigma <- sqrt((rel_unc * X_clean)^2 + (0.5 * matrix(mdl, n, m, byrow = TRUE))^2)
  X_obs <- X_clean + matrix(rnorm(n * m, 0, sigma), n, m)
  out <- sample(n * m, round(outlier_frac * n * m))
  X_obs[out] <- X_obs[out] + abs(rnorm(length(out), 4, 2)) * sigma[out]
  censored <- X_obs < matrix(mdl, n, m, byrow = TRUE)
  X_obs[censored] <- (0.5 * matrix(mdl, n, m, byrow = TRUE))[censored]
  pm_obs <- pmax(pm_clean * (1 + rnorm(n, 0, 0.05)), 0.1)

  # --- "Observed" uncertainties: from the observed data, MDL and error fraction (as a user would)
  conc <- cbind(X_obs, PM = pm_obs)
  mdl_all <- c(mdl, PM = 0.5)
  unc <- unde::uncertainty_from_mdl(conc, mdl_all, c(setNames(rep(ef, m), species), PM = 0.05),
                                     below_mdl = "equation")
  fmt <- if (hourly) "%Y-%m-%d %H:%M" else "%Y-%m-%d"
  list(time = time, date = format(time, fmt), resolution = resolution,
       settings = list(dilution = dilution, drift = drift, e_var = e_var, e_phi = e_phi, drift_bb = drift_bb, drift_traffic = drift_traffic,
                       pm_unexplained = pm_unexplained, ef = ef, rel_unc = rel_unc, vc_noise = vc_noise, seed = seed),
       species = species, sources = sources, conc = conc, unc = unc, censored = censored, mdl = mdl_all,
       sigma_true = sigma, X_clean = X_clean, vc_true = vc_true, vc_obs = vc_obs,
       E_true = E_true, G_true = G_true, G_static_true = G_static_true,
       F_base_true = F_base * (1 - pm_unexplained), F_dyn_true = F_dyn)
}

# unde::sa_data object from the benchmark (PM as total variable)
bench_sa_data <- function(b, conc = b$conc, unc = b$unc) {
  d <- unde::sa_data(data.frame(Date = b$date, conc, check.names = FALSE),
                      data.frame(Date = b$date, unc, check.names = FALSE), index_col = "Date")
  unde::set_total(d, "PM")
}
