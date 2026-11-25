# Displacement (DISP) error estimation.
#
# method = "pmf5": DISP as described by Paatero et al. (2014, AMT 7, 781-797) and used
#   in EPA PMF 5.0: each profile element h_fj is displaced up and down and held fixed
#   while the rest of the solution (W and the other elements of H) is re-fitted, until
#   the minimum Q rises by dQmax. Intervals therefore include the compensation of the
#   other factors (rotational ambiguity).
# method = "esat": port of esat/error/displacement.py. The element is displaced with W
#   and the rest of H frozen (one-dimensional sensitivity); a full unconstrained model is
#   then re-trained from the displaced H only to detect factor swaps.

.EPS_DISP <- 1e-12

.any_swap <- function(H_new, H_base) {
  # port of esat.utils.compare_all_factors
  k <- nrow(H_new)
  for (i in seq_len(k)) {
    ri <- .r2(H_new[i, ], H_base[i, ])
    for (j in seq_len(nrow(H_base))) if (.r2(H_new[i, ], H_base[j, ]) > ri) return(TRUE)
  }
  FALSE
}

#' Displacement (DISP) error estimation
#'
#' @param model Base \code{sa_model}.
#' @param method \code{"pmf5"} (default) or \code{"esat"}; see Details.
#' @param dQmax Q increases explored. Default \code{c(4, 8, 16, 32)} as PMF5/ESAT.
#' @param features Species (names or indices) to displace; \code{NULL} = all.
#' @param threshold_dQ A displacement is accepted when the Q increase is within
#'   \code{[dQmax - threshold_dQ, dQmax]}.
#' @param max_eval (\code{pmf5}) maximum constrained fits per target.
#' @param fit_control (\code{pmf5}) control of the Levenberg-Marquardt re-fits: list of
#'   \code{max_iter} and \code{tol_abs} (stop when Q decreases by less than this in two
#'   consecutive steps). The base solution is first polished to its minimum with the
#'   same solver and normalized as in EPA PMF (mean of every contribution column = 1).
#' @param cores Parallel workers (over factor x species pairs).
#' @details
#' \strong{pmf5} (Paatero et al. 2014): all modelling is done with the mean of every
#' contribution column fixed at 1. For each active element \eqn{f_{kj}} (factor \eqn{k},
#' species \eqn{j}) the value is moved up (unbounded) and down (to 0 at most) and held
#' fixed while all other elements of G and F are re-fitted (projected Levenberg-Marquardt);
#' the displacement giving \eqn{Q^*(f_{kj} = d) - Q_0 = dQ_{max}} is found by a safeguarded
#' secant search on \eqn{\sqrt{dQ}}, warm-starting each fit from the nearest solution.
#' If 0 is reached with \eqn{dQ \le dQ_{max}}, the minimum is 0. Intervals are reported
#' for \emph{all} elements, active and passive: the extremes over all displaced solutions
#' at each dQmax. Swaps are detected on the contributions (uncentered correlation of the
#' columns of G). A negative dQ means the base was not the minimum: a relative decrease
#' above 1\% invalidates the DISP results (Paatero et al. 2014). The base model is polished
#' first; \code{polish_drop} reports how much Q decreased in doing so.
#'
#' \strong{esat}: exact port of ESAT \code{Displacement}, kept for comparison. Note
#' that ESAT's intervals are not rotational-uncertainty intervals in the PMF5 sense.
#' @return An object of class \code{sa_disp}.
#' @references Paatero, P., Eberly, S., Brown, S. G., Norris, G. A. (2014). Methods for
#'   estimating uncertainty in factor analytic solutions. Atmos. Meas. Tech., 7, 781-797.
#' @export
sa_disp <- function(model, method = c("pmf5", "esat"), dQmax = c(4, 8, 16, 32),
                    features = NULL, threshold_dQ = 0.1, max_eval = 40L,
                    fit_control = list(max_iter = 500L, tol_abs = 1e-4),
                    cores = 1L) {
  stopifnot(inherits(model, "sa_model"))
  method <- match.arg(method)
  # evaluate all arguments here: lazy promises must not reach the worker processes
  dQmax <- force(dQmax); features <- force(features); threshold_dQ <- force(threshold_dQ)
  max_eval <- force(max_eval); fit_control <- force(fit_control); cores <- force(cores)
  if (method == "esat" && inherits(model, "sa_constrained"))
    warning("method = 'esat' does not keep the constraints; use method = 'pmf5'.")
  sp <- colnames(model$H)
  feat <- if (is.null(features)) seq_along(sp) else if (is.character(features)) match(features, sp) else features
  if (anyNA(feat)) stop("Unknown species in 'features'.")
  t0 <- Sys.time()
  res <- if (method == "esat") .disp_esat(model, sort(dQmax, decreasing = TRUE), feat, threshold_dQ, cores)
         else .disp_pmf5(model, sort(dQmax), feat, threshold_dQ, max_eval, fit_control, cores)
  res$method <- method
  res$dQmax <- sort(dQmax)
  res$features <- sp[feat]
  res$runtime <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  class(res) <- "sa_disp"
  res
}

.par_apply <- function(X, FUN, cores) {
  if (cores > 1L && length(X) > 1L) {
    cl <- parallel::makePSOCKcluster(min(cores, length(X)))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterEvalQ(cl, library(unde))
    parallel::parLapply(cl, X, FUN)
  } else lapply(X, FUN)
}

# ---------------------------------------------------------------- PMF5-style DISP

.lm_fit <- function(V, U, W, H, H_fixed = matrix(0, 0, 0), norm_factor = 0L, nonneg_w = TRUE,
                    ctl = list(max_iter = 500L, tol_abs = 1e-4)) {
  .lm_fit_cpp(V, U, W, H, H_fixed, as.integer(norm_factor) - 1L, nonneg_w,
              as.integer(ctl$max_iter), ctl$tol_abs, 1e-12)
}

# swap test on contributions (Paatero et al. 2014): uncentered correlation between the
# columns of the base and displaced G; a swap when a base factor is best matched by a
# different factor.
.g_swap <- function(W_new, W_base) {
  nb <- sqrt(colSums(W_base^2)); nn <- sqrt(colSums(W_new^2))
  C <- crossprod(W_base, W_new) / outer(nb, pmax(nn, 1e-300))
  any(apply(C, 1, which.max) != seq_len(ncol(C)))
}

.disp_pmf5 <- function(model, dQmax, feat, tol, max_eval, fctl, cores) {
  V <- unname(model$V); U <- unname(model$U)
  nonneg_w <- model$method != "ws-nmf"
  # base solution: polished to the minimum and normalized (mean of each G column = 1)
  # Every re-fit uses the general projected LM (.spec_solve); an unconstrained model is
  # the special case with bounds only (non-negativity).
  spec <- if (.has_spec(model)) model$constrained$spec else NULL
  if (is.null(spec)) {
    spec <- .default_spec(nrow(V), model$factors, ncol(V), nonneg_w, g_lower = model$g_lower %||% 0)
    base <- .spec_solve(V, U, unname(model$W), unname(model$H), spec,
                        max_iter = fctl$max_iter, tol = fctl$tol_abs)
    polish_drop <- model$Qtrue - base$q
  } else {
    # constrained model: hard and soft constraints are kept in every re-fit and dQ is
    # measured on the constrained objective (Q + soft terms), minimized by the model
    base <- .spec_solve(V, U, unname(model$W), unname(model$H), spec,
                        max_iter = fctl$max_iter, tol = fctl$tol_abs)
    polish_drop <- (model$constrained$objective %||% base$q) - base$q
  }
  W0 <- base$W; H0 <- base$H; Q0 <- base$q
  pairs <- expand.grid(f = seq_len(model$factors), j = feat)
  one <- function(p) .disp_pmf5_element(V, U, W0, H0, Q0, nonneg_w, p[["f"]], p[["j"]],
                                         dQmax, tol, max_eval, fctl, spec)
  out <- .par_apply(split(pairs, seq_len(nrow(pairs))), function(p) one(unlist(p)), cores)
  raw <- do.call(rbind, lapply(out, `[[`, "rows"))
  # interval for every element (active and passive) = extremes over all displaced solutions
  k <- nrow(H0); n <- ncol(H0)
  ext <- lapply(dQmax, function(Tq) {
    sols <- unlist(lapply(out, function(o) o$sols[[as.character(Tq)]]), recursive = FALSE)
    Hs <- c(list(H0), lapply(sols, `[[`, "H"))
    Ps <- lapply(Hs, function(H) H / rep(colSums(H), each = k))
    Cs <- c(list(H0 * colSums(W0)), lapply(sols, function(s) s$H * colSums(s$W)))
    list(min = Reduce(pmin, Hs), max = Reduce(pmax, Hs),
         pmin = Reduce(pmin, Ps), pmax = Reduce(pmax, Ps),
         cmin = Reduce(pmin, Cs), cmax = Reduce(pmax, Cs))
  })
  names(ext) <- as.character(dQmax)
  min_dQ <- min(vapply(out, `[[`, numeric(1), "min_dQ"))
  res <- .disp_tables(model, raw, W0, H0, Q0, ext, feat)
  res$polish_drop <- polish_drop
  res$largest_dQ_decrease <- min(0, min_dQ)
  res$relative_dQ_decrease <- min(0, min_dQ) / Q0
  res
}

.disp_pmf5_element <- function(V, U, W0, H0, Q0, nonneg_w, f, j, dQmax, tol, max_eval, fctl,
                               spec = NULL) {
  h0 <- H0[f, j]
  rows <- list()
  sols <- stats::setNames(vector("list", length(dQmax)), as.character(dQmax))
  min_dQ <- 0
  lo_e <- if (is.null(spec)) 0 else spec$lo_H[f, j]
  hi_e <- if (is.null(spec)) Inf else spec$hi_H[f, j]
  if (lo_e >= hi_e) {
    # element held by a hard constraint: not displaced
    for (dir in c("up", "down")) for (Tq in dQmax) {
      sols[[as.character(Tq)]][[length(sols[[as.character(Tq)]]) + 1L]] <- list(W = W0, H = H0)
      rows[[length(rows) + 1L]] <- data.frame(
        factor = f, species = j, direction = dir, dQmax = Tq, value = h0, dQ = 0,
        percent = H0[f, j] / sum(H0[, j]), conc = sum(W0[, f]) * H0[f, j],
        swap = FALSE, status = "fixed", evals = 0L)
    }
    return(list(rows = do.call(rbind, rows), sols = sols, min_dQ = 0))
  }
  for (dir in c("up", "down")) {
    ev <- list(list(v = h0, dQ = 0, W = W0, H = H0))
    evaluate <- function(v) {
      near <- ev[[which.min(vapply(ev, function(e) abs(e$v - v), numeric(1)))]]
      Hf <- matrix(NA_real_, nrow(H0), ncol(H0)); Hf[f, j] <- v
      fit <- .spec_solve(V, U, near$W, near$H, spec, fix = c(f, j, v),
                         max_iter = fctl$max_iter, tol = fctl$tol_abs)
      e <- list(v = v, dQ = fit$q - Q0, W = fit$W, H = fit$H)
      min_dQ <<- min(min_dQ, e$dQ)
      ev[[length(ev) + 1L]] <<- e
      e
    }
    sgn <- if (dir == "up") 1 else -1
    d_max <- if (dir == "down") h0 - lo_e else hi_e - h0   # bounded by 0 or by the limits
    step0 <- max(0.05 * abs(h0), 1e-3 * max(H0[, j]), 1e-12)
    for (Tq in dQmax) {
      n_eval <- 0L; found <- NULL; status <- "found"
      while (is.null(found)) {
        d <- vapply(ev, function(e) sgn * (e$v - h0), numeric(1))
        q <- vapply(ev, `[[`, numeric(1), "dQ")
        lo_c <- which(q < Tq - tol); lo_i <- lo_c[which.max(d[lo_c])]
        hi_c <- which(q > Tq); hi_i <- if (length(hi_c)) hi_c[which.min(d[hi_c])] else integer(0)
        dl <- d[lo_i]; sl <- sqrt(max(q[lo_i], 0)); st <- sqrt(Tq - tol / 2)
        if (length(hi_i)) {
          dh <- d[hi_i]; sh <- sqrt(q[hi_i])
          dn <- if (sh > sl) dl + (st - sl) * (dh - dl) / (sh - sl) else (dl + dh) / 2
          dn <- min(max(dn, dl + 0.05 * (dh - dl)), dh - 0.05 * (dh - dl))
        } else {
          # continuation: sqrt(dQ) ~ linear in the displacement; growth limited to x3
          dn <- if (sl > 0.05) dl * st / sl * 1.02 else if (dl > 0) 3 * dl else step0
          dn <- min(dn, max(3 * dl, step0))
        }
        if (dn >= d_max) {
          if (any(d >= d_max)) {                        # bound already evaluated, below target
            found <- ev[[which(d >= d_max)[1]]]; status <- "bound"; break
          }
          dn <- d_max
        }
        e <- evaluate(h0 + sgn * dn)
        n_eval <- n_eval + 1L
        if (e$dQ >= Tq - tol && e$dQ <= Tq) found <- e
        else if (dn >= d_max && e$dQ < Tq) { found <- e; status <- "bound" }
        else if (n_eval >= max_eval) {
          qq <- vapply(ev, `[[`, numeric(1), "dQ")
          cand <- which(qq <= Tq)
          found <- ev[[cand[which.max(vapply(ev[cand], function(x) sgn * (x$v - h0), numeric(1)))]]]
          status <- "max_eval"
        }
      }
      sols[[as.character(Tq)]][[length(sols[[as.character(Tq)]]) + 1L]] <- list(W = found$W, H = found$H)
      Hn <- found$H
      rows[[length(rows) + 1L]] <- data.frame(
        factor = f, species = j, direction = dir, dQmax = Tq, value = found$v, dQ = found$dQ,
        percent = Hn[f, j] / sum(Hn[, j]), conc = sum(found$W[, f]) * Hn[f, j],
        swap = .g_swap(found$W, W0), status = status, evals = length(ev) - 1L)
    }
  }
  list(rows = do.call(rbind, rows), sols = sols, min_dQ = min_dQ)
}

.disp_tables <- function(model, raw, W0, H0, Q0, ext, feat) {
  sp <- colnames(model$H); k <- nrow(H0)
  raw$species_name <- sp[raw$species]
  base_pct <- H0 / rep(colSums(H0), each = k)
  base_conc <- H0 * colSums(W0)
  iv <- do.call(rbind, lapply(names(ext), function(Tq) {
    e <- ext[[Tq]]
    g <- expand.grid(factor = seq_len(k), j = seq_along(sp))
    data.frame(factor = g$factor, species = sp[g$j], dQmax = as.numeric(Tq),
               active = g$j %in% feat,
               base = H0[cbind(g$factor, g$j)], min = e$min[cbind(g$factor, g$j)],
               max = e$max[cbind(g$factor, g$j)],
               base_percent = base_pct[cbind(g$factor, g$j)],
               min_percent = e$pmin[cbind(g$factor, g$j)], max_percent = e$pmax[cbind(g$factor, g$j)],
               base_conc = base_conc[cbind(g$factor, g$j)],
               min_conc = e$cmin[cbind(g$factor, g$j)], max_conc = e$cmax[cbind(g$factor, g$j)])
  }))
  dqs <- sort(unique(raw$dQmax))
  swap_tab <- matrix(vapply(dqs, function(d) vapply(seq_len(k), function(f)
    100 * mean(raw$swap[raw$dQmax == d & raw$factor == f]), numeric(1)), numeric(k)),
    nrow = length(dqs), byrow = TRUE,
    dimnames = list(paste0("dQmax=", dqs), paste0("Factor ", seq_len(k))))
  list(base = model, raw = raw, intervals = iv, swap_table = swap_tab, W0 = W0, H0 = H0, Q0 = Q0)
}

# ---------------------------------------------------------------- ESAT port

.disp_esat <- function(model, dQmax, feat, thr, cores) {
  V <- unname(model$V); U <- unname(model$U)
  H <- unname(model$H) + .EPS_DISP; W <- unname(model$W)
  base_Q <- model$Qtrue
  ctrl <- model$control
  qf <- function(Hn) .q_true_cpp(V, U, W, Hn)
  retrain <- function(Hn) unde::sa_run(V, U, factors = model$factors, method = model$method,
                                        seed = model$seed, H = Hn, max_iter = ctrl$max_iter,
                                        converge_delta = ctrl$converge_delta, converge_n = ctrl$converge_n)
  record <- function(f, j, dir, Tq, dQ, Hn, steps) {
    rt <- retrain(Hn)
    data.frame(factor = f, species = j, direction = dir, dQmax = Tq, value = Hn[f, j], dQ = dQ,
               percent = Hn[f, j] / sum(Hn[, j]), conc = sum(W[, f]) * Hn[f, j],
               swap = .any_swap(rt$H, H), status = "found", evals = steps,
               Q_drop = base_Q - rt$Qtrue)
  }
  one <- function(f, j) {
    rows <- list()
    # increase
    hm <- 2; Hn <- H; it <- 0
    repeat {
      Hn[f, j] <- H[f, j] * hm
      dQ <- qf(Hn) - base_Q
      if (dQ < dQmax[1]) hm <- hm * 2 else break
      it <- it + 1
      if (it >= 100) break
    }
    for (Tq in dQmax) {
      lm <- 1; mod <- (hm + lm) / 2; s <- 0
      repeat {
        Hn <- H; Hn[f, j] <- H[f, j] * mod
        dQ <- qf(Hn) - base_Q
        done <- FALSE
        if (dQ > Tq) { hm <- mod; mod <- (mod + lm) / 2 }
        else if (dQ < Tq - thr) { lm <- mod; mod <- (hm + mod) / 2 }
        else done <- TRUE
        s <- s + 1
        if (s >= 100) done <- TRUE
        if (done) break
      }
      rows[[length(rows) + 1L]] <- record(f, j, "up", Tq, dQ, Hn, s)
    }
    # decrease
    for (Tq in dQmax) {
      hmod <- 1; lmod <- 0; mod <- 0.5; pmod <- 0; s <- 0
      repeat {
        Hn <- H; Hn[f, j] <- H[f, j] * mod
        dQ <- abs(base_Q - qf(Hn))
        done <- FALSE
        if (dQ > Tq) { lmod <- mod; mod <- (mod + hmod) / 2 }
        else if (dQ < Tq - thr) { hmod <- mod; mod <- (lmod + mod) / 2 }
        else done <- TRUE
        if (abs(pmod - mod) <= 1e-8) done <- TRUE
        s <- s + 1; pmod <- mod
        if (s >= 50) done <- TRUE
        if (done) break
      }
      rows[[length(rows) + 1L]] <- record(f, j, "down", Tq, dQ, Hn, s)
    }
    do.call(rbind, rows)
  }
  pairs <- expand.grid(f = seq_len(model$factors), j = feat)
  out <- .par_apply(split(pairs, seq_len(nrow(pairs))), function(p) one(p$f, p$j), cores)
  raw <- do.call(rbind, out)
  res <- .disp_finish_esat(model, raw, W, H, base_Q)
  res
}

# ---------------------------------------------------------------- results

.disp_finish_esat <- function(model, raw, W0, H0, Q0) {
  sp <- colnames(model$H)
  k <- model$factors
  raw$species_name <- sp[raw$species]
  raw$factor_name <- paste0("Factor ", raw$factor)
  base_pct <- H0 / rep(colSums(H0), each = k)
  # intervals: one row per factor x species x dQmax
  key <- unique(raw[, c("factor", "species", "dQmax")])
  iv <- do.call(rbind, lapply(seq_len(nrow(key)), function(r) {
    s <- raw[raw$factor == key$factor[r] & raw$species == key$species[r] & raw$dQmax == key$dQmax[r], ]
    up <- s[s$direction == "up", ]; dn <- s[s$direction == "down", ]
    f <- key$factor[r]; j <- key$species[r]
    data.frame(factor = f, species = sp[j], dQmax = key$dQmax[r],
               base = H0[f, j], min = dn$value, max = up$value,
               base_percent = base_pct[f, j], min_percent = dn$percent, max_percent = up$percent,
               base_conc = sum(W0[, f]) * H0[f, j], min_conc = dn$conc, max_conc = up$conc,
               swap = up$swap || dn$swap)
  }))
  # swap table: % of displacements of each factor's elements producing a swap
  dqs <- sort(unique(raw$dQmax))
  swap_tab <- t(vapply(dqs, function(d) vapply(seq_len(k), function(f) {
    s <- raw[raw$dQmax == d & raw$factor == f, ]
    100 * mean(s$swap)
  }, numeric(1)), numeric(k)))
  if (k == 1) swap_tab <- t(swap_tab)
  dimnames(swap_tab) <- list(paste0("dQmax=", dqs), paste0("Factor ", seq_len(k)))
  min_dQ <- min(raw$dQ)
  # ESAT keeps a Q drop only when negative (base_Q - retrained Q < 0)
  qd <- raw$Q_drop
  list(base = model, raw = raw, intervals = iv, swap_table = swap_tab, W0 = W0, H0 = H0,
       Q0 = Q0, largest_dQ_decrease = min(0, qd), polish_drop = NA_real_)
}

#' @export
print.sa_disp <- function(x, ...) {
  cat("<sa_disp> method:", x$method, "|", length(x$features), "species x", x$base$factors, "factors",
      sprintf("(%.1f s)\n", x$runtime))
  cat(sprintf("Reference Q: %.3f   Largest dQ decrease: %.3f\n", x$Q0, x$largest_dQ_decrease))
  if (isTRUE(x$polish_drop > 0.1))
    cat(sprintf("Note: the base model was not at the minimum; polishing lowered Q by %.2f.\n", x$polish_drop))
  if (isTRUE(x$relative_dQ_decrease < -0.01))
    cat("WARNING: relative Q decrease > 1%: DISP results are not valid (Paatero et al. 2014).\n")
  cat("\n")
  cat("% of displacements with factor swaps:\n")
  print(round(x$swap_table, 1))
  invisible(x)
}
