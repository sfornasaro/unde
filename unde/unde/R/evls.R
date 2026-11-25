# Uncertainty of the source contributions by effective variance least squares (PMF-EVLS;
# Chen et al. 2025, ACS ES&T Air 2, 3045-3053). The solver is a port of the R code of
# Dai and Hopke (2025), EVLS_CMB_core.R (cmb_evls_single / cmb_evls_batch), Zenodo
# https://doi.org/10.5281/zenodo.17767035; same algorithm, results and defaults.

#' Effective variance least squares (chemical mass balance)
#'
#' For every sample, solves C = A s by weighted least squares, with weights from the
#' effective variance sigma_C^2 + sum_k s_k^2 sigma_A[, k]^2 (Watson et al. 1984), iterated
#' until the relative change of s is below \code{tol}. The standard errors are the square
#' roots of the diagonal of (A' W A)^-1. As in the reference implementation, contributions
#' are not constrained to be non-negative.
#' @param C Matrix of concentrations (samples x species).
#' @param sigma_C Matrix of their uncertainties.
#' @param A Profiles (species x sources).
#' @param sigma_A Uncertainties of the profiles (species x sources).
#' @param max_iter,tol Iterations and convergence tolerance (relative change of s).
#' @return A list: \code{S} (contributions, samples x sources), \code{S_sd} (standard
#'   errors), \code{iterations}, \code{converged}, \code{chi2} (weighted sum of squared
#'   residuals at the solution, per sample), \code{dof}.
#' @references Watson J.G., Cooper J.A., Huntzicker J.J. (1984) The effective variance
#'   weighting for least squares calculations applied to the mass balance receptor model.
#'   Atmos. Environ. 18, 1347-1355.
#'   Chen J., Dai Q., Zhang X., Tian Y., Feng Y., Hopke P.K. (2025) PMF source contribution
#'   uncertainty estimation via effective variance least squares. ACS ES&T Air 2, 3045-3053.
#'   Dai Q., Hopke P.K. (2025) EVLS-CMB R code. Zenodo, doi:10.5281/zenodo.17767035.
#' @export
evls_cmb <- function(C, sigma_C, A, sigma_A, max_iter = 50L, tol = 1e-5) {
  C <- as.matrix(C); sigma_C <- as.matrix(sigma_C); A <- as.matrix(A); sigma_A <- as.matrix(sigma_A)
  n <- nrow(C); m <- ncol(C); p <- ncol(A)
  if (nrow(A) != m || any(dim(sigma_A) != dim(A)) || any(dim(sigma_C) != dim(C)))
    stop("Dimensions do not match: C and sigma_C samples x species, A and sigma_A species x sources.")
  eps <- 1e-30
  S <- S_sd <- matrix(NA_real_, n, p, dimnames = list(rownames(C), colnames(A)))
  it_n <- integer(n); conv <- logical(n); chi2 <- numeric(n)
  sA2 <- sigma_A^2
  for (i in seq_len(n)) {
    c_i <- C[i, ]; sc2 <- sigma_C[i, ]^2
    w <- 1 / (sc2 + eps)
    ATA <- crossprod(A, A * w); s <- as.numeric(solve(ATA, crossprod(A, c_i * w)))
    ok <- FALSE; it <- 0L
    for (it in seq_len(max_iter)) {
      w <- 1 / (sc2 + as.numeric(sA2 %*% s^2) + eps)
      ATA <- crossprod(A, A * w)
      s_new <- as.numeric(solve(ATA, crossprod(A, c_i * w)))
      rel <- sqrt(sum((s_new - s)^2)) / (sqrt(sum(s^2)) + 1e-12)
      s <- s_new
      if (rel < tol) { ok <- TRUE; break }
    }
    S[i, ] <- s
    S_sd[i, ] <- sqrt(diag(solve(ATA)))
    it_n[i] <- it; conv[i] <- ok
    chi2[i] <- sum(w * (c_i - as.numeric(A %*% s))^2)
  }
  list(S = S, S_sd = S_sd, iterations = it_n, converged = conv, chi2 = chi2, dof = m - p)
}

# uncertainty of the profile elements (factors x species) from the error estimates
.profile_sigma <- function(model, source, bootstrap = NULL, disp = NULL, bsdisp = NULL, dQmax = 4,
                           disp_sigma = "half") {
  k <- model$factors; sp <- colnames(model$H)
  sig <- matrix(NA_real_, k, length(sp), dimnames = list(rownames(model$H), sp))
  if (source == "bs") {
    if (is.null(bootstrap)) stop("Bootstrap results needed.")
    for (f in seq_len(k)) {
      st <- bootstrap$stats[[f]]
      sig[f, ] <- st$sd[match(sp, st$species)]
    }
    note <- "SD of the mapped bootstrap profiles"
  } else {
    iv <- if (source == "disp") disp$intervals else bsdisp$intervals
    if (is.null(iv)) stop(if (source == "disp") "DISP results needed." else "BS-DISP results needed.")
    lv <- if (dQmax %in% iv$dQmax) dQmax else min(iv$dQmax)
    x <- iv[iv$dQmax == lv, ]
    # "dq": dQ = dQmax at the interval ends, so half-width / sqrt(dQmax) is one standard
    # deviation (dQ = 4 corresponds to 2 sigma); "half": half-width as standard
    # uncertainty (Diemoz et al. 2026)
    div <- if (disp_sigma == "dq") sqrt(lv) else 1
    for (r in seq_len(nrow(x))) sig[x$factor[r], match(x$species[r], sp)] <- (x$max[r] - x$min[r]) / 2 / div
    note <- sprintf("%s interval at dQmax = %g: %s", if (source == "disp") "DISP" else "BS-DISP", lv,
                    if (disp_sigma == "dq") "half-width / sqrt(dQmax)" else "half-width (Diemoz et al. 2026)")
  }
  attr(sig, "note") <- note
  sig
}

#' Uncertainty of the PMF source contributions (PMF-EVLS)
#'
#' PMF-EVLS (Chen et al. 2025). Combines the factor profiles of a PMF solution and their uncertainties (from
#' bootstrap, DISP or BS-DISP) with the measurements and their uncertainties: each sample
#' is re-solved by effective variance least squares (\code{\link{evls_cmb}}), which gives
#' every contribution a standard error that includes both measurement and profile
#' uncertainty.
#'
#' Contributions are on the scale of the model's normalized contributions (mean of each
#' factor = 1); with \code{total} they are also given in units of the total variable.
#' Per-sample standard errors are not independent across samples (the profile errors are
#' common to all samples): the uncertainty of the mean contribution is reported both
#' assuming independent samples (lower bound) and fully correlated profile errors (upper
#' bound).
#' @param model An \code{sa_model}.
#' @param profile_sigma Source of the profile uncertainties: \code{"disp"} (default) or
#'   \code{"bsdisp"} (half-width of the interval at \code{dQmax} divided by sqrt(dQmax):
#'   dQ = 4 corresponds to two standard deviations), or \code{"bs"} (SD of the mapped
#'   bootstrap profiles). On simulated data the bootstrap SD misses most of the rotational
#'   uncertainty: +-2 standard errors covered the true contributions in about 70\% of the
#'   cases with \code{"bs"}, about 90\% with \code{"disp"}.
#' @param bootstrap,disp,bsdisp Error estimation results of the same model.
#' @param dQmax DISP or BS-DISP level used.
#' @param disp_sigma Conversion of DISP / BS-DISP intervals to standard uncertainties:
#'   \code{"half"} (default) half-width, as in Diemoz et al. (2026); \code{"dq"} half-width /
#'   sqrt(dQmax), since dQ = 4 corresponds to two standard deviations. In the synthetic
#'   benchmark (4 scenarios x 10 replicates, 5 sources) +-1 and +-2 standard errors covered
#'   the true contributions in 62-72\% and 92-97\% of the cases with DISP and \code{"half"}
#'   (nominal 68\% and 95\%), 53-58\% and 85-89\% with \code{"dq"}, 52-58\% and 84-88\% with
#'   bootstrap profile uncertainties: the errors are slightly biased and heavier-tailed than
#'   normal, so the narrower conversion under-covers. BS-DISP with \code{"half"} over-covers
#'   (70-87\% and 96-99\%).
#' @param species Species used (default: all species of the model except the total
#'   variable and bad species).
#' @param total Optional total variable: contributions also in its units.
#' @param max_iter,tol Passed to \code{\link{evls_cmb}}.
#' @return An object of class \code{sa_evls}.
#' @references Chen J. et al. (2025) ACS ES&T Air 2, 3045-3053. Diemoz H. et al. (2026) From
#'   real-time to long-term source apportionment of PM10 using high-time-resolution
#'   measurements of aerosol physical properties. Atmos. Meas. Tech. 19, 3625-3665.
#' @export
sa_evls <- function(model, profile_sigma = c("disp", "bsdisp", "bs"), bootstrap = NULL, disp = NULL,
                    bsdisp = NULL, dQmax = 4, disp_sigma = c("half", "dq"), species = NULL, total = NULL,
                    max_iter = 50L, tol = 1e-5) {
  disp_sigma <- match.arg(disp_sigma)
  profile_sigma <- match.arg(profile_sigma)
  sc <- colMeans(model$W); sc[sc <= 0] <- 1
  H <- model$H * sc                                   # normalized solution (mean G = 1)
  sig <- .profile_sigma(model, profile_sigma, bootstrap, disp, bsdisp, dQmax, disp_sigma)
  sp <- species %||% setdiff(colnames(H), total)
  sig_sp <- sig[, sp, drop = FALSE]
  if (anyNA(sig_sp)) {
    miss <- sp[colSums(is.na(sig_sp)) > 0]
    warning("Profile uncertainty missing for ", paste(miss, collapse = ", "), ": set to 0.")
    sig_sp[is.na(sig_sp)] <- 0
  }
  V <- model$V[, sp, drop = FALSE]; U <- model$U[, sp, drop = FALSE]
  if (is_dn(model)) {                                  # ambient data and profiles
    f <- model$dn[rownames(model$W)]
    V <- V / f; U <- U / f
  }
  r <- evls_cmb(V, U, t(H[, sp, drop = FALSE]), t(sig_sp), max_iter, tol)
  colnames(r$S) <- colnames(r$S_sd) <- .flab(model)
  G <- ambient_contributions(model) / rep(sc, each = nrow(model$W))
  n <- nrow(r$S)
  summ <- data.frame(factor = .flab(model),
                     pmf_mean = colMeans(G), evls_mean = colMeans(r$S),
                     sd_mean_independent = sqrt(colSums(r$S_sd^2)) / n,
                     sd_mean_correlated = colMeans(r$S_sd),
                     median_rel_sd = apply(abs(r$S_sd / r$S), 2, stats::median, na.rm = TRUE),
                     pct_negative = 100 * colMeans(r$S < 0),
                     r_pmf = vapply(seq_len(ncol(G)), function(k) stats::cor(G[, k], r$S[, k]), 1),
                     stringsAsFactors = FALSE)
  tot <- NULL
  if (!is.null(total)) {
    ht <- H[, total]
    tot <- list(S = sweep(r$S, 2, ht, "*"), S_sd = sweep(r$S_sd, 2, ht, "*"))
    summ$total_mean <- colMeans(tot$S)
    summ$total_sd_independent <- summ$sd_mean_independent * ht
    summ$total_sd_correlated <- summ$sd_mean_correlated * ht
  }
  structure(list(S = r$S, S_sd = r$S_sd, G = G, total = tot, total_name = total, summary = summ,
                 species = sp, profile_sigma = profile_sigma, sigma_note = attr(sig, "note"), sigma_F = sig,
                 converged = r$converged, iterations = r$iterations, chi2 = r$chi2, dof = r$dof,
                 model = model), class = "sa_evls")
}

#' @export
print.sa_evls <- function(x, ...) {
  cat("<sa_evls> PMF-EVLS contribution uncertainties |", nrow(x$S), "samples |", length(x$species), "species\n")
  cat("Profile uncertainty:", x$sigma_note, "\n")
  cat(sprintf("Converged: %d of %d samples; median chi2/dof %.2f\n\n", sum(x$converged), length(x$converged),
              stats::median(x$chi2 / max(x$dof, 1))))
  s <- x$summary; num <- vapply(s, is.numeric, TRUE); s[num] <- lapply(s[num], signif, 3)
  print(s, row.names = FALSE)
  invisible(x)
}

#' Plot PMF-EVLS contributions and uncertainties
#' @param x An \code{sa_evls}.
#' @param type \code{"timeseries"} (contributions with a +-1 standard error band) or
#'   \code{"mean"} (mean contribution of each factor with the two uncertainty bounds).
#' @param units \code{"normalized"} or \code{"total"} (units of the total variable).
#' @export
plot_evls <- function(x, type = c("timeseries", "mean"), units = c("normalized", "total")) {
  type <- match.arg(type); units <- match.arg(units)
  if (units == "total" && is.null(x$total)) units <- "normalized"
  S <- if (units == "total") x$total$S else x$S
  SD <- if (units == "total") x$total$S_sd else x$S_sd
  ylab <- if (units == "total") paste("Contribution to", x$total_name) else "Normalized contribution (mean = 1)"
  fl <- colnames(S)
  if (type == "mean") {
    s <- x$summary
    f <- if (units == "total") s$total_mean / s$evls_mean else rep(1, nrow(s))
    d <- data.frame(factor = factor(fl, levels = fl), m = s$evls_mean * f,
                    lo_i = (s$evls_mean - 2 * s$sd_mean_independent) * f, hi_i = (s$evls_mean + 2 * s$sd_mean_independent) * f,
                    lo_c = (s$evls_mean - 2 * s$sd_mean_correlated) * f, hi_c = (s$evls_mean + 2 * s$sd_mean_correlated) * f)
    return(ggplot2::ggplot(d, ggplot2::aes(.data$factor, .data$m)) +
      ggplot2::geom_col(fill = .pal[1], width = 0.6) +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lo_c, ymax = .data$hi_c), width = 0.3, colour = .ink[["secondary"]]) +
      ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lo_i, ymax = .data$hi_i), width = 0.12, linewidth = 1,
                             colour = .ink[["primary"]]) +
      ggplot2::labs(x = NULL, y = paste("Mean", tolower(ylab)), title = "Mean contributions (PMF-EVLS)",
                    subtitle = "Error bars: +-2 SE, thick = independent samples, thin = correlated profile errors") +
      theme_unde())
  }
  t <- parse_sample_dates(rownames(S))
  xx <- if (is.null(t)) seq_len(nrow(S)) else t
  d <- data.frame(x = rep(xx, ncol(S)), factor = factor(rep(fl, each = nrow(S)), levels = fl),
                  s = as.vector(S), lo = as.vector(S - SD), hi = as.vector(S + SD))
  ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$s)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), fill = .pal[1], alpha = 0.25) +
    ggplot2::geom_line(colour = .pal[1], linewidth = 0.35) +
    ggplot2::geom_hline(yintercept = 0, colour = .ink[["muted"]], linewidth = 0.3) +
    ggplot2::facet_wrap(~factor, ncol = 1, scales = "free_y") +
    ggplot2::labs(x = NULL, y = ylab, title = "Contributions with uncertainty (PMF-EVLS)",
                  subtitle = "Band: +-1 standard error") +
    theme_unde()
}
