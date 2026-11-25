# Rolling (moving window) PMF with time-dependent profiles.

#' Default window length and step for rolling PMF
#'
#' From the median sampling interval: sub-daily data (interval up to 3 h) 14-day windows
#' moved by 1 day, as in the rolling PMF literature (Canonaco et al. 2021); daily data
#' 365-day windows moved by 30 days; sparser data (every few days) 730-day windows moved
#' by 60 days. Daily or sparser data need long windows to have enough samples per window.
#' @param time Sample times (POSIXct).
#' @return A list: \code{window} and \code{step} (days), \code{interval_h} (median
#'   sampling interval, hours), \code{samples_per_window}.
#' @export
rolling_defaults <- function(time) {
  dt <- stats::median(diff(sort(as.numeric(time)))) / 3600
  w <- if (dt <= 3) c(14, 1) else if (dt <= 30) c(365, 30) else c(730, 60)
  list(window = w[1], step = w[2], interval_h = dt, samples_per_window = round(w[1] * 24 / dt))
}

# profile scale used for anchoring and for making windows comparable:
# s_k = sum_j H_kj / c_j (c_j: mean concentration of species j in the whole dataset)
.prof_scale <- function(H, cj) as.numeric(H %*% (1 / cj))

.fit_window <- function(V, U, Href, cj, anchor, a_value, runs, seed, max_iter, tol, method, nonneg_w) {
  m <- nrow(V); k <- nrow(Href); n <- ncol(V)
  sref <- .prof_scale(Href, cj)
  spec <- .default_spec(m, k, n, nonneg_w)
  anch <- seq_len(k) %in% anchor
  if (any(anch)) {
    lo <- Href * (1 - a_value); hi <- Href * (1 + a_value)
    spec$lo_H[anch, ] <- lo[anch, ]; spec$hi_H[anch, ] <- hi[anch, ]
  }
  # normalization: anchored factors on the profile (scale of the reference), the others
  # on the contributions (mean 1); rescaled to the reference profile scale afterwards
  ncW <- matrix(0, m * k, k); ncH <- matrix(0, k * n, k); tgt <- rep(1, k)
  for (f in seq_len(k)) {
    if (anch[f]) { a <- matrix(0, k, n); a[f, ] <- 1 / cj; ncH[, f] <- as.vector(a); tgt[f] <- sref[f] }
    else { a <- matrix(0, m, k); a[, f] <- 1 / m; ncW[, f] <- as.vector(a) }
  }
  set.seed(seed)
  starts <- lapply(seq_len(runs), function(r) {
    H0 <- if (r == 1) Href else Href * matrix(stats::runif(k * n, 1 - a_value, 1 + a_value), k, n)
    if (!any(anch) && r > 1) H0 <- matrix(stats::runif(k * n), k, n) * rowMeans(Href)
    H0[anch, ] <- pmin(pmax(H0[anch, ], spec$lo_H[anch, ]), spec$hi_H[anch, ])
    W0 <- matrix(stats::runif(m * k, 0.5, 1.5), m, k)
    # contributions for the starting profiles (profiles held)
    W0 <- .nmf_fit_cpp(V, U, W0, H0, "ls-nmf", 300L, 1e-6, 50L, 4, TRUE, 0L, FALSE, 0L, FALSE,
                       matrix(NA_real_, 0, 0))$W
    # exact feasibility of the normalization (W compensates, the fit does not change)
    for (f in seq_len(k)) {
      cur <- if (anch[f]) sum(H0[f, ] / cj) else mean(W0[, f])
      if (cur > 0) { s <- tgt[f] / cur
        if (anch[f]) { H0[f, ] <- H0[f, ] * s; W0[, f] <- W0[, f] / s } else { W0[, f] <- W0[, f] * s; H0[f, ] <- H0[f, ] / s } }
    }
    list(W = pmax(W0, spec$lo_W), H = H0)
  })
  fits <- lapply(starts, function(s) {
    .lm_general_cpp(V, U, s$W, s$H, spec$lo_W, spec$hi_W, spec$lo_H, spec$hi_H,
                    matrix(0, m * k, 0), matrix(0, k * n, 0), numeric(0), numeric(0),
                    matrix(0, 0, 0), matrix(0, 0, 0), ncW, ncH, tgt, as.integer(max_iter), tol, 1e-6)
  })
  q <- vapply(fits, `[[`, 1, "Q")
  best <- fits[[which.min(q)]]
  W <- best$W; H <- best$H
  # free factors: same profile scale as the reference
  s <- .prof_scale(H, cj); s[s <= 0] <- 1
  sc <- sref / s
  H <- H * sc; W <- sweep(W, 2, sc, "/")
  list(W = W, H = H, Q = min(q), q_runs = q, converged = best$converged)
}

#' Rolling (moving window) PMF
#'
#' PMF over a window that moves along the time series, so that factor profiles can change
#' in time (Parworth et al. 2015; Canonaco et al. 2021). Every window is solved with the
#' same number of factors as a reference solution (normally PMF on the whole period). By
#' default the profiles of the anchored factors are kept within +-\code{a_value} of the
#' reference profile ("a-value" approach, as in SoFi Pro), on a scale that does not depend
#' on the contributions; without anchors the factors of each window are only matched to the
#' reference afterwards. Each factor of a window is matched to the reference by profile
#' similarity (r2 of the profiles scaled by the species means); windows where a factor is
#' less similar than \code{min_r2} are rejected. Each sample receives the mean (and SD) of its
#' contributions over the accepted windows that contain it.
#' @param data An \code{sa_data} (sample identifiers must be dates).
#' @param reference Reference \code{sa_model} (same species).
#' @param window,step Window length and step, days (default from
#'   \code{\link{rolling_defaults}}).
#' @param anchor Factors anchored to the reference (indices or names); \code{NULL} for
#'   none. Default: all.
#' @param a_value Allowed relative deviation of the anchored profiles.
#' @param runs Starts per window (the first from the reference profiles).
#' @param min_r2 Minimum profile r2 between each window factor and its reference factor.
#' @param min_samples Minimum number of samples in a window (default max(50, 5 x species)).
#' @param seed Random seed.
#' @param max_iter,tol Solver iterations and tolerance.
#' @param cores Parallel workers.
#' @param progress Optional function(message, fraction).
#' @return An object of class \code{sa_rolling}.
#' @references Canonaco F. et al. (2021) A new method for long-term source apportionment
#'   with time-dependent factor profiles and uncertainty assessment using SoFi Pro.
#'   Atmos. Meas. Tech. 14, 923-943. Via M. et al. (2022) Rolling vs. seasonal PMF.
#'   Atmos. Meas. Tech. 15, 5479-5495.
#' @export
sa_rolling <- function(data, reference, window = NULL, step = NULL, anchor = seq_len(reference$factors),
                       a_value = 0.2, runs = 3L, min_r2 = 0.6, min_samples = NULL, seed = 42,
                       max_iter = 500L, tol = 1e-4, cores = 1L, progress = NULL) {
  vu <- if (inherits(data, "sa_data")) sa_matrices(data) else data
  V <- vu$V; U <- vu$U
  sp <- colnames(reference$H)
  if (!all(sp %in% colnames(V))) stop("The reference model has species not in the data.")
  V <- V[, sp, drop = FALSE]; U <- U[, sp, drop = FALSE]
  t <- parse_sample_dates(rownames(V))
  if (is.null(t)) stop("Sample identifiers must be dates for rolling PMF.")
  o <- order(t); V <- V[o, , drop = FALSE]; U <- U[o, , drop = FALSE]; t <- t[o]
  def <- rolling_defaults(t)
  window <- window %||% def$window; step <- step %||% def$step
  k <- reference$factors; n <- ncol(V)
  if (is.character(anchor)) anchor <- match(anchor, .flab(reference))
  anchor <- anchor[!is.na(anchor)]
  min_samples <- min_samples %||% max(50L, 5L * n)
  cj <- pmax(colMeans(V), 1e-12)
  s0 <- colMeans(reference$W); s0[s0 <= 0] <- 1
  Href <- reference$H * s0                          # normalized reference (mean G = 1)
  starts <- seq(as.numeric(min(t)), as.numeric(max(t)) - window * 86400 + step * 86400, by = step * 86400)
  if (!length(starts)) starts <- as.numeric(min(t))
  win <- lapply(starts, function(s) which(as.numeric(t) >= s & as.numeric(t) < s + window * 86400))
  nw <- length(win)
  args <- list(cj = cj, anchor = anchor, a_value = a_value, runs = runs, max_iter = max_iter, tol = tol,
               nonneg_w = TRUE, Href = unname(Href))
  one <- function(w) {
    idx <- win[[w]]
    if (length(idx) < min_samples) return(list(skip = TRUE, n = length(idx)))
    r <- .fit_window(unname(V[idx, , drop = FALSE]), unname(U[idx, , drop = FALSE]), args$Href, args$cj,
                     args$anchor, args$a_value, args$runs, seed + w, args$max_iter, args$tol, "ls-nmf",
                     args$nonneg_w)
    mt <- .match_factors(args$Href, r$H, args$cj)
    r$W <- r$W[, mt$perm, drop = FALSE]; r$H <- r$H[mt$perm, , drop = FALSE]
    r$r2 <- mt$r2; r$idx <- idx; r$n <- length(idx); r$skip <- FALSE
    r
  }
  # windows in blocks (in parallel when cores > 1), progress reported after each block
  res <- vector("list", nw)
  bs <- if (is.null(progress)) nw else max(cores, 1L) * if (cores > 1) 2L else 1L
  for (b0 in seq(1L, nw, by = bs)) {
    ids <- b0:min(nw, b0 + bs - 1L)
    res[ids] <- if (cores > 1) .par_apply(ids, one, cores) else lapply(ids, one)
    if (!is.null(progress)) progress(sprintf("window %d of %d", max(ids), nw), max(ids) / nw)
  }
  fl <- .flab(reference)
  tab <- do.call(rbind, lapply(seq_len(nw), function(w) {
    r <- res[[w]]
    st <- as.POSIXct(starts[w], origin = "1970-01-01", tz = "UTC")
    base <- data.frame(window = w, start = st, end = st + window * 86400, n = r$n)
    if (r$skip) return(cbind(base, Q = NA, Q_Qexp = NA, min_r2 = NA, accepted = FALSE,
                             reason = sprintf("fewer than %d samples", min_samples)))
    qe <- r$n * n - k * (r$n + n)
    ok <- all(r$r2 >= min_r2)
    cbind(base, Q = r$Q, Q_Qexp = r$Q / max(qe, 1), min_r2 = min(r$r2), accepted = ok,
          reason = if (ok) "" else sprintf("%s r2 < %g", paste(fl[r$r2 < min_r2], collapse = ", "), min_r2))
  }))
  for (f in seq_len(k)) tab[[paste0("r2_", fl[f])]] <- vapply(res, function(r) if (r$skip) NA_real_ else r$r2[f], 1)
  acc <- which(tab$accepted)
  if (!length(acc)) stop("No window accepted: lower min_r2, enlarge the windows or check the reference.")
  # per-sample mean and SD of the contributions over the accepted windows
  m <- nrow(V)
  S1 <- S2 <- matrix(0, m, k); cnt <- numeric(m)
  for (w in acc) {
    r <- res[[w]]
    S1[r$idx, ] <- S1[r$idx, ] + r$W; S2[r$idx, ] <- S2[r$idx, ] + r$W^2; cnt[r$idx] <- cnt[r$idx] + 1
  }
  covered <- cnt > 0
  Wm <- S1 / pmax(cnt, 1); Wsd <- sqrt(pmax(S2 / pmax(cnt, 1) - Wm^2, 0))
  Wm[!covered, ] <- NA; Wsd[!covered, ] <- NA
  dimnames(Wm) <- dimnames(Wsd) <- list(rownames(V), fl)
  prof <- array(NA_real_, c(nw, k, n), dimnames = list(NULL, fl, sp))
  for (w in acc) prof[w, , ] <- res[[w]]$H
  Hmean <- apply(prof[acc, , , drop = FALSE], c(2, 3), mean)
  # model-like summary for plotting and comparison: mean contributions and mean profiles
  keep <- which(covered)
  mod <- .new_sa_model(list(W = unname(Wm[keep, , drop = FALSE]), H = unname(Hmean), converged = TRUE, converge_i = 0L,
                            q_list = numeric(0)), V[keep, , drop = FALSE], U[keep, , drop = FALSE], k,
                       "rolling", as.integer(seed), "pmf5", 4, FALSE, reference$control %||% list(), 0)
  rownames(mod$H) <- fl
  mod$labels <- reference$labels
  mod$source <- "rolling PMF"
  structure(list(windows = tab, profiles = prof, contributions = Wm, contributions_sd = Wsd, n_windows = cnt,
                 reference = reference, Href = Href, model = mod, time = t,
                 params = list(window = window, step = step, anchor = unname(fl[anchor]), a_value = a_value, runs = runs,
                               min_r2 = min_r2, min_samples = min_samples)),
            class = "sa_rolling")
}

#' @export
print.sa_rolling <- function(x, ...) {
  p <- x$params
  cat(sprintf("<sa_rolling> window %g d, step %g d | %d windows, %d accepted | anchored: %s%s\n",
              p$window, p$step, nrow(x$windows), sum(x$windows$accepted),
              if (length(p$anchor)) paste(p$anchor, collapse = ", ") else "none",
              if (length(p$anchor)) sprintf(" (a = %g)", p$a_value) else ""))
  cat(sprintf("Samples covered: %d of %d; median windows per sample %g\n", sum(x$n_windows > 0), length(x$n_windows),
              stats::median(x$n_windows[x$n_windows > 0])))
  rej <- x$windows[!x$windows$accepted, ]
  if (nrow(rej)) { cat("Rejected windows:\n"); print(utils::head(rej[c("window", "start", "n", "reason")], 10), row.names = FALSE) }
  invisible(x)
}

#' Time-dependent profiles of a rolling PMF
#'
#' Ratio of each window's profile to the reference profile, by species (one panel per
#' species; 1 = reference), for one factor; or the mean contributions of each factor with a
#' band of +-1 SD over the windows.
#' @param x An \code{sa_rolling}.
#' @param type \code{"profiles"} or \code{"contributions"}.
#' @param factor Factor (index or label) for \code{"profiles"}.
#' @export
plot_rolling <- function(x, type = c("profiles", "contributions"), factor = 1) {
  type <- match.arg(type)
  fl <- dimnames(x$profiles)[[2]]
  if (type == "contributions") {
    W <- x$contributions; S <- x$contributions_sd
    d <- data.frame(t = rep(x$time, ncol(W)), factor = base::factor(rep(fl, each = nrow(W)), levels = fl),
                    m = as.vector(W), lo = as.vector(W - S), hi = as.vector(W + S))
    d <- d[!is.na(d$m), ]
    return(ggplot2::ggplot(d, ggplot2::aes(.data$t, .data$m)) +
      ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), fill = .pal[1], alpha = 0.25) +
      ggplot2::geom_line(colour = .pal[1], linewidth = 0.35) +
      ggplot2::facet_wrap(~factor, ncol = 1, scales = "free_y") +
      ggplot2::labs(x = NULL, y = "Contribution (reference scale)", title = "Rolling PMF contributions",
                    subtitle = "Mean over the windows containing each sample; band: +-1 SD") +
      theme_unde())
  }
  f <- if (is.character(factor)) match(factor, fl) else factor
  acc <- x$windows$accepted
  mid <- x$windows$start + (x$windows$end - x$windows$start) / 2
  P <- x$profiles[, f, ]
  ref <- x$Href[f, ]
  R <- sweep(P, 2, ifelse(ref > 0, ref, NA), "/")
  d <- data.frame(t = rep(mid, ncol(R)), species = base::factor(rep(colnames(R), each = nrow(R)), levels = colnames(R)),
                  ratio = as.vector(R), acc = rep(acc, ncol(R)))
  d <- d[d$acc & is.finite(d$ratio), ]
  band <- if (fl[f] %in% x$params$anchor && nrow(d))
    data.frame(lo = 1 - x$params$a_value, hi = 1 + x$params$a_value, x0 = min(d$t), x1 = max(d$t)) else NULL
  g <- ggplot2::ggplot(d, ggplot2::aes(.data$t, .data$ratio))
  if (!is.null(band)) g <- g + ggplot2::geom_rect(data = band, inherit.aes = FALSE,
                                                  ggplot2::aes(xmin = .data$x0, xmax = .data$x1, ymin = .data$lo, ymax = .data$hi),
                                                  fill = .pal[1], alpha = 0.08)
  g + ggplot2::geom_hline(yintercept = 1, linetype = "dashed", colour = .ink[["muted"]], linewidth = 0.4) +
    ggplot2::geom_line(colour = .pal[1], linewidth = 0.6) + ggplot2::geom_point(colour = .pal[1], size = 0.9) +
    ggplot2::facet_wrap(~species, scales = "free_y") +
    ggplot2::labs(x = NULL, y = "Profile / reference profile",
                  title = sprintf("Time-dependent profile: %s", fl[f]),
                  subtitle = paste0("Window centres; dashed: reference",
                                    if (!is.null(band)) sprintf("; shaded: allowed range (a = %g)", x$params$a_value) else "")) +
    theme_unde()
}
