# Source apportionment model: port of esat.model.sa.SA and esat.model.batch_sa.BatchSA.

.prepare_vu <- function(V, U) {
  if (inherits(V, "sa_data")) {
    vu <- sa_matrices(V)
    V <- vu$V
    U <- vu$U
  }
  if (is.data.frame(V)) V <- as.matrix(V)
  if (is.data.frame(U)) U <- as.matrix(U)
  storage.mode(V) <- "double"
  storage.mode(U) <- "double"
  if (anyNA(V)) stop("V contains missing values.")
  if (anyNA(U)) stop("U contains missing values.")
  if (any(U < 0)) stop("U contains negative values.")
  if (!identical(dim(V), dim(U))) stop("V and U must have the same dimensions.")
  U[U < .EPSILON] <- .EPSILON
  list(V = V, U = U)
}

#' Initialize the W and H matrices
#'
#' Port of \code{SA.initialize} from ESAT.
#' \describe{
#'   \item{column_mean}{(default) \eqn{H_{fj} = \sqrt{\bar v_j / k}\, z}, \eqn{W_{if} = \sqrt{\bar v_i / k}\, z},
#'     \eqn{z \sim N(0,1)}; non-positive values set to 1e-12 (W only for LS-NMF).}
#'   \item{kmeans}{k-means clustering of the (optionally whitened) data: H = centroids,
#'     W = 1/k except the assigned cluster, drawn from N(1, 0.1).}
#' }
#' Random numbers come from R's generator, so initial matrices are not identical
#' to ESAT's (numpy) for the same seed.
#'
#' @param V Data matrix (m x n).
#' @param factors Number of factors k.
#' @param method \code{"ls-nmf"} or \code{"ws-nmf"}.
#' @param init_method \code{"column_mean"} or \code{"kmeans"}.
#' @param init_norm Whiten the data before k-means.
#' @param H,W Optional user-supplied matrices. If H has fewer than k rows, those
#'   profiles are inserted in the random H, which is then column-normalized (as ESAT).
#' @param seed Random seed.
#' @return A list with \code{W} and \code{H}.
#' @export
sa_initialize <- function(V, factors, method = "ls-nmf", init_method = c("column_mean", "kmeans"),
                          init_norm = TRUE, H = NULL, W = NULL, seed = 42) {
  init_method <- match.arg(init_method)
  set.seed(seed)
  m <- nrow(V); n <- ncol(V); k <- as.integer(factors)
  prior_H <- NULL
  if (!is.null(H) && !identical(dim(H), c(k, n))) {
    prior_H <- H
    H <- NULL
  }
  if (init_method == "kmeans") {
    obs <- V
    if (init_norm) {
      sds <- apply(V, 2, function(x) sqrt(mean((x - mean(x))^2)))
      sds[sds == 0] <- 1
      obs <- sweep(V, 2, sds, "/")
    }
    km <- stats::kmeans(obs, centers = k, nstart = 1, iter.max = 100)
    W <- matrix(1 / k, m, k)
    W[cbind(seq_len(m), km$cluster)] <- stats::rnorm(m, 1, 0.1)
    H <- unname(km$centers)
  } else {
    if (is.null(H)) {
      h_avg <- sqrt(colMeans(V) / k)
      H <- matrix(stats::rnorm(k * n), k, n) * rep(h_avg, each = k)
    }
    if (is.null(W)) {
      w_avg <- sqrt(rowMeans(V) / k)
      W <- matrix(stats::rnorm(m * k), m, k) * w_avg
      if (method != "ws-nmf") W[W <= 0] <- 1e-12
    }
  }
  if (!is.null(prior_H)) {
    prior_H <- as.matrix(prior_H)
    H[seq_len(nrow(prior_H)), ] <- prior_H
    H <- sweep(H, 2, colSums(H), "/")
  }
  H[H <= 0] <- 1e-12
  list(W = unname(W), H = unname(H))
}

#' Run a single source apportionment model
#'
#' Port of ESAT \code{SA.train} (Rust engine). Iteratively updates W (m x k,
#' contributions) and H (k x n, profiles) to minimize
#' \eqn{Q = \sum_{ij} ((v_{ij} - (WH)_{ij}) / u_{ij})^2}.
#'
#' Convergence (as in ESAT): the change of Q over a window of
#' \code{converge_n} iterations is smaller than \code{converge_delta}.
#'
#' @param V Data matrix (samples x species) or an \code{sa_data} object (then \code{U} is ignored).
#' @param U Uncertainty matrix.
#' @param factors Number of factors.
#' @param method \code{"ls-nmf"} (non-negative W and H, multiplicative updates, ESAT),
#'   \code{"ws-nmf"} (weighted semi-NMF: W unconstrained in sign, ESAT) or
#'   \code{"als-nnls"} (extension, not in ESAT: alternating weighted non-negative least
#'   squares; each row of W and column of H is solved exactly, so it converges in far
#'   fewer iterations; a smaller \code{converge_n}, e.g. 20, is appropriate).
#'   Non-negative methods fall back to WS-NMF when V contains negative values, as in ESAT.
#' @param seed Random seed for initialization.
#' @param init_method,init_norm See \code{\link{sa_initialize}}.
#' @param H,W Optional initial matrices.
#' @param max_iter Maximum iterations.
#' @param converge_delta,converge_n Convergence criterion.
#' @param robust_alpha Cut-off of the scaled residuals for Q(robust).
#' @param robust_fit Extension (not in ESAT): if \code{TRUE}, after \code{robust_n}
#'   iterations outliers are down-weighted during the fit (PMF5 robust mode) and
#'   convergence is evaluated on Q(robust). In ESAT, Q(robust) is only reported.
#' @param robust_n Iterations before robust re-weighting starts.
#' @param hold_h Keep H fixed.
#' @param delay_h If > 0, start updating H after this iteration.
#' @param verbose Print progress.
#' @return An object of class \code{sa_model}.
#' @export
sa_run <- function(V, U = NULL, factors, method = c("ls-nmf", "ws-nmf", "als-nnls"), seed = 42,
                   init_method = "column_mean", init_norm = TRUE, H = NULL, W = NULL,
                   max_iter = 20000L, converge_delta = 0.1, converge_n = 100L,
                   robust_alpha = 4, robust_fit = FALSE, robust_n = 200L,
                   hold_h = FALSE, delay_h = -1L, verbose = FALSE) {
  method <- match.arg(method)
  vu <- .prepare_vu(V, U)
  V <- vu$V; U <- vu$U
  if (method %in% c("ls-nmf", "als-nnls") && any(V < 0)) {
    warning("V contains negative values: switching to ws-nmf (as ESAT).")
    method <- "ws-nmf"
  }
  init <- if (!is.null(W) && !is.null(H) && nrow(as.matrix(H)) == factors) {
    list(W = as.matrix(W), H = as.matrix(H))
  } else {
    sa_initialize(V, factors, method, init_method, init_norm, H = H, W = W, seed = seed)
  }
  t0 <- Sys.time()
  fit <- .nmf_fit_cpp(V, U, init$W, init$H, method, as.integer(max_iter), converge_delta,
                      as.integer(converge_n), robust_alpha, hold_h, as.integer(delay_h),
                      robust_fit, as.integer(robust_n), verbose, matrix(0, 0, 0))
  .new_sa_model(fit, V, U, factors, method, seed, init_method, robust_alpha, robust_fit,
                list(max_iter = max_iter, converge_delta = converge_delta, converge_n = converge_n,
                     robust_n = robust_n),
                runtime = as.numeric(difftime(Sys.time(), t0, units = "secs")))
}

.new_sa_model <- function(fit, V, U, factors, method, seed, init_method, robust_alpha,
                          robust_fit, control, runtime) {
  fn <- paste0("Factor ", seq_len(factors))
  W <- fit$W; H <- fit$H
  dimnames(W) <- list(rownames(V), fn)
  dimnames(H) <- list(fn, colnames(V))
  qr <- .q_robust_cpp(V, U, W, H, robust_alpha)
  structure(list(
    W = W, H = H, V = V, U = U,
    Qtrue = .q_true_cpp(V, U, W, H), Qrobust = qr$q,
    converged = fit$converged, iterations = fit$converge_i + 1L, q_list = fit$q_list,
    factors = factors, method = method, seed = seed, init_method = init_method,
    robust_alpha = robust_alpha, robust_fit = robust_fit, control = control,
    runtime = runtime, dn = attr(V, "dn", exact = TRUE)), class = "sa_model")
}

#' Run a batch of source apportionment models
#'
#' Port of ESAT \code{BatchSA}: runs \code{models} factorizations from different
#' random starts and selects the best one by Q(robust) (default) or Q(true).
#'
#' @inheritParams sa_run
#' @param models Number of models (random starts).
#' @param seed Seed used to draw the per-model seeds.
#' @param best_robust Select the best model by Q(robust).
#' @param cores Number of parallel worker processes (1 = sequential). Uses PSOCK
#'   clusters, which also work on Windows.
#' @param ... Further arguments passed to \code{\link{sa_run}}.
#' @return An object of class \code{sa_batch}.
#' @export
sa_batch <- function(V, U = NULL, factors, models = 20L, method = c("ls-nmf", "ws-nmf", "als-nnls"),
                     seed = 42, best_robust = TRUE, cores = 1L, ...) {
  method <- match.arg(method)
  # evaluate all arguments here: lazy promises must not reach the worker processes
  factors <- force(factors); models <- force(models); best_robust <- force(best_robust)
  dots <- list(...)
  vu <- .prepare_vu(V, U)
  set.seed(seed)
  seeds <- sample.int(1e5, models) - 1L
  run_one <- function(s) do.call(unde::sa_run, c(list(vu$V, vu$U, factors = factors, method = method, seed = s), dots))
  t0 <- Sys.time()
  if (cores > 1L) {
    cl <- parallel::makePSOCKcluster(min(cores, models))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterEvalQ(cl, library(unde))
    res <- parallel::parLapply(cl, seeds, run_one)
  } else {
    res <- lapply(seeds, run_one)
  }
  q <- vapply(res, function(r) if (best_robust) r$Qrobust else r$Qtrue, numeric(1))
  structure(list(models = res, best = which.min(q), best_robust = best_robust, seeds = seeds,
                 runtime = as.numeric(difftime(Sys.time(), t0, units = "secs"))),
            class = "sa_batch")
}

#' Summary table of a batch run
#' @param object An \code{sa_batch}.
#' @param ... Unused.
#' @export
summary.sa_batch <- function(object, ...) {
  N <- length(object$models[[1]]$V)
  data.frame(
    model = seq_along(object$models),
    seed = object$seeds,
    Q_true = vapply(object$models, `[[`, numeric(1), "Qtrue"),
    Q_robust = vapply(object$models, `[[`, numeric(1), "Qrobust"),
    MSE_true = vapply(object$models, function(m) m$Qtrue / N, numeric(1)),
    converged = vapply(object$models, `[[`, logical(1), "converged"),
    iterations = vapply(object$models, `[[`, integer(1), "iterations"),
    best = seq_along(object$models) == object$best)
}

#' Best model of a batch
#' @param x An \code{sa_batch}.
#' @export
best_model <- function(x) x$models[[x$best]]

#' @export
print.sa_batch <- function(x, ...) {
  cat("<sa_batch>", length(x$models), "models,", x$models[[1]]$factors, "factors,",
      x$models[[1]]$method, sprintf("(%.1f s)\n", x$runtime))
  s <- summary(x)
  s$Q_true <- round(s$Q_true, 2); s$Q_robust <- round(s$Q_robust, 2); s$MSE_true <- round(s$MSE_true, 4)
  print(s, row.names = FALSE)
  cat("\nBest model:", x$best, "selected by", if (x$best_robust) "Q(robust)" else "Q(true)", "\n")
  invisible(x)
}

#' @export
print.sa_model <- function(x, ...) {
  cat("<sa_model>", x$method, "|", x$factors, "factors |", nrow(x$V), "samples x", ncol(x$V), "species\n")
  cat(sprintf("Q(true) = %.4f   Q(robust) = %.4f   MSE(true) = %.4f\n",
              x$Qtrue, x$Qrobust, x$Qtrue / length(x$V)))
  cat(sprintf("Converged: %s after %d iterations (%.2f s)%s\n", x$converged, x$iterations, x$runtime,
              if (x$robust_fit) "  [robust fit]" else ""))
  invisible(x)
}

#' Loss functions
#'
#' \code{q_true}: \eqn{\sum ((V - WH)/U)^2}. \code{q_robust}: as ESAT/PMF5, scaled
#' residuals larger than \code{alpha} are down-weighted (returns Q and the robust
#' uncertainty matrix). \code{q_factor}: contribution of each factor to Q(true).
#' @param V,U,W,H Matrices.
#' @param alpha Robust cut-off.
#' @name losses
#' @export
q_true <- function(V, U, W, H) .q_true_cpp(as.matrix(V), as.matrix(U), as.matrix(W), as.matrix(H))

#' @rdname losses
#' @export
q_robust <- function(V, U, W, H, alpha = 4) .q_robust_cpp(as.matrix(V), as.matrix(U), as.matrix(W), as.matrix(H), alpha)

#' @rdname losses
#' @export
q_factor <- function(V, U, W, H) .q_factor_cpp(as.matrix(V), as.matrix(U), as.matrix(W), as.matrix(H))

#' Residuals of a model
#' @param object An \code{sa_model}.
#' @param scaled Divide by the uncertainty.
#' @param ... Unused.
#' @export
residuals.sa_model <- function(object, scaled = FALSE, ...) {
  r <- object$V - object$W %*% object$H
  if (scaled) r / object$U else r
}

#' Modelled concentrations (WH)
#' @param object An \code{sa_model}.
#' @param ... Unused.
#' @export
fitted.sa_model <- function(object, ...) object$W %*% object$H

#' Polish a model to its minimum (Levenberg-Marquardt) and normalize it
#'
#' Multiplicative-update solutions (LS-NMF, WS-NMF) satisfy ESAT's convergence rule
#' (change of Q below \code{converge_delta} over \code{converge_n} iterations) while
#' still being above the minimum; on the Baltimore example the gap is typically tens
#' of Q units. \code{sa_polish} continues from the solution with a projected
#' Levenberg-Marquardt solver on W and H jointly (extension, not in ESAT) until Q
#' decreases by less than \code{tol_abs} in two consecutive steps, and returns the
#' solution normalized as in EPA PMF (mean of every contribution column = 1, profiles
#' in concentration units).
#'
#' @param model An \code{sa_model}.
#' @param max_iter Maximum Levenberg-Marquardt steps.
#' @param tol_abs Convergence tolerance on Q.
#' @return The polished \code{sa_model} (\code{polish_drop} gives the decrease of Q).
#' @export
sa_polish <- function(model, max_iter = 500L, tol_abs = 1e-4) {
  stopifnot(inherits(model, "sa_model"))
  q_before <- model$Qtrue
  fit <- .lm_fit_cpp(model$V, model$U, unname(model$W), unname(model$H), matrix(0, 0, 0), -1L,
                     model$method != "ws-nmf", as.integer(max_iter), tol_abs, 1e-12)
  m <- .new_sa_model(list(W = fit$W, H = fit$H, converged = fit$converged,
                          converge_i = fit$converge_i, q_list = c(model$q_list, fit$q_list)),
                     model$V, model$U, model$factors, model$method, model$seed,
                     model$init_method, model$robust_alpha, model$robust_fit, model$control,
                     model$runtime)
  m$polished <- TRUE
  m$polish_drop <- q_before - m$Qtrue
  m
}

#' Normalize a solution as in EPA PMF
#'
#' Rescales every factor so that the mean of its contributions is 1 (profiles then
#' carry the concentration units). WH and Q are unchanged.
#' @param model An \code{sa_model}.
#' @export
sa_normalize <- function(model) {
  s <- colMeans(model$W)
  s[s <= 0] <- 1
  model$W <- sweep(model$W, 2, s, "/")
  model$H <- model$H * s
  model
}
