# Bootstrap-enhanced displacement (BS-DISP).

.bs_model <- function(model, run) {
  V <- model$V[run$index, , drop = FALSE]; U <- model$U[run$index, , drop = FALSE]
  bm <- structure(list(W = run$W, H = run$H, V = V, U = U, Qtrue = .q_true_cpp(V, U, run$W, run$H),
                       Qrobust = run$Qrobust, factors = model$factors, method = model$method,
                       seed = model$seed, robust_alpha = model$robust_alpha, robust_fit = model$robust_fit,
                       control = model$control), class = "sa_model")
  if (.has_spec(model)) {
    # constrained model: the resample keeps the constraints in its DISP re-fits
    bm$constrained <- list(spec = .spec_rows(model$constrained$spec, run$index),
                           fit_tol = model$constrained$fit_tol)
    class(bm) <- c("sa_constrained", "sa_model")
  }
  bm
}

#' Bootstrap-enhanced displacement (BS-DISP)
#'
#' For each bootstrap resample, the bootstrap solution is displaced (DISP) on the
#' active species with small dQmax values, and the intervals are combined across
#' resamples (Paatero et al. 2014). Bootstrap factors are aligned to base factors by
#' the bootstrap mapping (highest profile \eqn{r^2}); for each base factor the
#' best-correlated mapped bootstrap factor is used.
#'
#' @param model Base \code{sa_model}.
#' @param bootstrap An \code{sa_bootstrap} of the same model, or \code{NULL} to run one
#'   (further arguments in \code{bs_args}).
#' @param dQmax Default \code{c(0.5, 1, 2, 4)} as in EPA PMF.
#' @param features Active species (names or indices); PMF5 recommends a small subset.
#' @param combine \code{"percentile"}: 5th percentile of the minima and 95th percentile
#'   of the maxima across resamples (Paatero et al. 2014); \code{"envelope"}: overall
#'   minimum and maximum (ESAT).
#' @param drop_tol A resample "has a Q drop" when its DISP finds Q lower than its
#'   bootstrap solution by more than this.
#' @param reject_rel Resamples whose relative Q decrease exceeds this are rejected.
#' @param bs_args List of arguments for \code{\link{sa_bootstrap}} when \code{bootstrap} is \code{NULL}.
#' @param cores Parallel workers (over resamples).
#' @param ... Further arguments passed to \code{\link{sa_disp}} (method "pmf5").
#' @return An object of class \code{sa_bsdisp}.
#' @export
sa_bsdisp <- function(model, bootstrap = NULL, dQmax = c(0.5, 1, 2, 4), features = NULL,
                      combine = c("percentile", "envelope"), drop_tol = 0.1, reject_rel = 0.01,
                      bs_args = list(), cores = 1L, ...) {
  stopifnot(inherits(model, "sa_model"))
  combine <- match.arg(combine)
  # evaluate all arguments here: lazy promises must not reach the worker processes
  dQmax <- force(dQmax); features <- force(features); drop_tol <- force(drop_tol)
  reject_rel <- force(reject_rel); bs_args <- force(bs_args); cores <- force(cores)
  t0 <- Sys.time()
  if (is.null(bootstrap)) bootstrap <- do.call(sa_bootstrap, c(list(model = model, cores = cores), bs_args))
  runs <- bootstrap$runs
  dots <- list(...)
  one <- function(run) {
    bm <- .bs_model(model, run)
    d <- do.call(unde::sa_disp, c(list(model = bm, method = "pmf5", dQmax = dQmax,
                                        features = features, cores = 1L), dots))
    list(intervals = d$intervals, swap = any(d$raw$swap), drop = d$largest_dQ_decrease,
         rel_drop = d$relative_dQ_decrease, H0 = d$H0)
  }
  disp <- .par_apply(runs, one, cores)
  k <- model$factors; sp <- colnames(model$H)
  # align bootstrap factors to base factors
  align <- lapply(runs, function(r) {
    mp <- r$mapping
    vapply(seq_len(k), function(f) {
      c_ <- which(mp$mapped & mp$match == f)
      if (length(c_)) c_[which.max(mp$r2[c_])] else NA_integer_
    }, integer(1))
  })
  rel <- vapply(disp, `[[`, numeric(1), "rel_drop")
  keep <- rel >= -reject_rel
  base_n <- model
  s <- colMeans(base_n$W); s[s <= 0] <- 1
  Hb <- base_n$H * s
  iv <- do.call(rbind, lapply(dQmax, function(Tq) {
    do.call(rbind, lapply(seq_len(k), function(f) do.call(rbind, lapply(seq_along(sp), function(j) {
      mins <- maxs <- numeric(0)
      for (r in which(keep)) {
        bf <- align[[r]][f]
        if (is.na(bf)) next
        x <- disp[[r]]$intervals
        x <- x[x$dQmax == Tq & x$factor == bf & x$species == sp[j], ]
        mins <- c(mins, x$min); maxs <- c(maxs, x$max)
      }
      lo <- if (!length(mins)) NA_real_ else if (combine == "percentile") unname(stats::quantile(mins, 0.05)) else min(mins)
      hi <- if (!length(maxs)) NA_real_ else if (combine == "percentile") unname(stats::quantile(maxs, 0.95)) else max(maxs)
      data.frame(factor = f, species = sp[j], dQmax = Tq, base = Hb[f, j], min = lo, max = hi,
                 n = length(mins))
    }))))
  }))
  fit_swaps <- sum(diag(bootstrap$mapping_table[, seq_len(k), drop = FALSE]) < length(runs))
  structure(list(base = model, bootstrap = bootstrap, intervals = iv, dQmax = dQmax,
                 features = if (is.null(features)) sp else features, combine = combine,
                 n_runs = length(runs), n_rejected = sum(!keep),
                 n_drops = sum(vapply(disp, `[[`, numeric(1), "drop") < -drop_tol),
                 disp_swaps = sum(vapply(disp, `[[`, logical(1), "swap")),
                 fit_swaps = fit_swaps, largest_dQ_decrease = min(vapply(disp, `[[`, numeric(1), "drop")),
                 runtime = as.numeric(difftime(Sys.time(), t0, units = "secs"))),
            class = "sa_bsdisp")
}

#' @export
print.sa_bsdisp <- function(x, ...) {
  cat("<sa_bsdisp>", x$n_runs, "resamples |", length(x$features), "active species | dQmax",
      paste(x$dQmax, collapse = ", "), "|", x$combine, sprintf("(%.1f s)\n", x$runtime))
  cat(sprintf("Largest dQ decrease: %.3f | resamples with Q drop: %d | rejected: %d\n",
              x$largest_dQ_decrease, x$n_drops, x$n_rejected))
  cat(sprintf("Factors not always mapped in BS (fit swaps): %d | resamples with DISP swaps: %d\n",
              x$fit_swaps, x$disp_swaps))
  invisible(x)
}
