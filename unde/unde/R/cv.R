# Twice (double) cross-validation for the number of factors.
#
# Adaptation to weighted non-negative factorization of the two-step cross-validation of
# Zeng, Xia & Zhang (double cross-validation for factor models, arXiv:1907.01670) and of
# the "twice cross-validation" for NMF in source apportionment (Stochastic Environmental
# Research and Risk Assessment, 2019, doi:10.1007/s00477-019-01677-z):
#   step 1, leave samples out: the samples are split into K folds; for each fold the model
#           (p factors) is fitted on the other folds -> profiles H;
#   step 2, leave species out: for each held-out sample i and species s, the contributions
#           of sample i are estimated from the other species (weighted NNLS with H) and
#           x_is is predicted;
#   criterion: mean squared scaled prediction error ((x - prediction) / u)^2, also in a
#           robust version (as Q robust, alpha = 4); the number of factors minimizing it
#           is selected (with the one-standard-error rule as a more parsimonious option).

.robust_sq <- function(e, alpha = 4) {
  a <- abs(e)
  ifelse(a <= alpha, e^2, alpha * a)
}

#' Twice cross-validation for the number of factors
#'
#' @param V Data matrix or \code{sa_data} (then \code{U} is ignored).
#' @param U Uncertainty matrix.
#' @param factors Numbers of factors to test.
#' @param folds Number of folds of samples (K).
#' @param fold_type \code{"random"} or \code{"block"} (consecutive samples, for strongly
#'   autocorrelated time series).
#' @param starts Random starts of each training fit (the best by Q is kept).
#' @param method Factorization method of the training fits.
#' @param polish Polish each training fit to its minimum (Levenberg-Marquardt).
#' @param alpha Cut-off of the robust criterion.
#' @param seed Random seed.
#' @param cores Parallel workers (over folds x factors).
#' @param progress Optional function called with a message after each fit.
#' @param ... Further arguments passed to \code{\link{sa_run}} (e.g. \code{max_iter}).
#' @return An object of class \code{sa_cv} with a summary table per number of factors:
#'   \code{cv} (mean squared scaled prediction error), \code{cv_robust}, their standard
#'   errors across folds, and the suggested numbers of factors (minimum and
#'   one-standard-error rule).
#' @references Zeng X., Xia Y., Zhang L. (2019) Double cross validation for the number of
#'   factors in approximate factor models. arXiv:1907.01670.
#' @export
sa_cv_factors <- function(V, U = NULL, factors = 2:8, folds = 10L, fold_type = c("random", "block"),
                          starts = 3L, method = c("ls-nmf", "ws-nmf", "als-nnls"), polish = TRUE,
                          alpha = 4, seed = 42, cores = 1L, progress = NULL, ...) {
  fold_type <- match.arg(fold_type); method <- match.arg(method)
  factors <- force(factors); folds <- force(folds); starts <- force(starts); polish <- force(polish)
  alpha <- force(alpha)
  dots <- list(...)
  vu <- .prepare_vu(V, U)
  V <- vu$V; U <- vu$U
  m <- nrow(V)
  if (folds < 2 || folds > m) stop("folds must be between 2 and the number of samples.")
  set.seed(seed)
  fold_id <- if (fold_type == "random") sample(rep(seq_len(folds), length.out = m))
             else rep(seq_len(folds), each = ceiling(m / folds), length.out = m)
  jobs <- expand.grid(fold = seq_len(folds), p = factors)
  t0 <- Sys.time()
  one <- function(j) {
    fk <- jobs$fold[j]; p <- jobs$p[j]
    tr <- fold_id != fk
    b <- do.call(sa_batch, c(list(V[tr, , drop = FALSE], U[tr, , drop = FALSE], factors = p,
                                  models = starts, method = method, seed = seed + fk), dots))
    fit <- best_model(b)
    if (polish) fit <- sa_polish(fit)
    E <- .cv_predict_cpp(unname(V[!tr, , drop = FALSE]), unname(U[!tr, , drop = FALSE]),
                         unname(fit$H), method != "ws-nmf")
    if (!is.null(progress)) progress(sprintf("CV: %d factors, fold %d/%d", p, fk, folds))
    list(fold = fk, p = p, sse = sum(E^2), sse_r = sum(.robust_sq(E, alpha)), n = length(E))
  }
  res <- .par_apply(seq_len(nrow(jobs)), one, cores)
  r <- do.call(rbind, lapply(res, as.data.frame))
  summ <- do.call(rbind, lapply(factors, function(p) {
    x <- r[r$p == p, ]
    per_fold <- x$sse / x$n; per_fold_r <- x$sse_r / x$n
    data.frame(factors = p, cv = sum(x$sse) / sum(x$n), cv_se = stats::sd(per_fold) / sqrt(nrow(x)),
               cv_robust = sum(x$sse_r) / sum(x$n), cv_robust_se = stats::sd(per_fold_r) / sqrt(nrow(x)))
  }))
  pick <- function(v, se) {
    i <- which.min(v)
    c(min = summ$factors[i], one_se = min(summ$factors[v <= v[i] + se[i]]))
  }
  structure(list(summary = summ, folds = r, fold_id = fold_id,
                 suggested = rbind(cv = pick(summ$cv, summ$cv_se),
                                   cv_robust = pick(summ$cv_robust, summ$cv_robust_se)),
                 params = list(folds = folds, fold_type = fold_type, starts = starts, method = method,
                               polish = polish, alpha = alpha, seed = seed),
                 runtime = as.numeric(difftime(Sys.time(), t0, units = "secs"))),
            class = "sa_cv")
}

#' @export
print.sa_cv <- function(x, ...) {
  p <- x$params
  cat("<sa_cv> twice cross-validation |", p$folds, p$fold_type, "folds |", p$starts, "starts |",
      p$method, sprintf("(%.1f s)\n\n", x$runtime))
  s <- x$summary; s[-1] <- lapply(s[-1], signif, 4)
  print(s, row.names = FALSE)
  cat("\nSuggested number of factors:\n")
  print(x$suggested)
  invisible(x)
}
