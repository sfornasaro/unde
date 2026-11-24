# Bootstrap (BS) error estimation: port of esat/error/bootstrap.py, with the
# optimal block length of Politis & White (2004) / Patton et al. (2009) as in
# ESAT's DataHandler (via the 'recombinator' Python package, MIT license).

.flattop <- function(x) {
  ax <- abs(x)
  (ax >= 0 & ax < 0.5) + 2 * (1 - ax) * (ax >= 0.5 & ax <= 1)
}

#' Optimal block length for the block bootstrap
#'
#' Politis & White (2004) estimator with the correction of Patton, Politis &
#' White (2009), as implemented in Patton's Matlab code \code{opt_block_length_REV_dec07}
#' and in the Python package \code{recombinator} used by ESAT. ESAT uses the
#' floor of the mean of the circular-bootstrap estimate over all species.
#'
#' @param x Numeric matrix (samples x variables) or vector, in time order.
#' @param summarize If \code{TRUE} return \code{floor(mean(b_star_cb))} as ESAT,
#'   otherwise a data frame with the stationary (\code{b_star_sb}) and circular
#'   (\code{b_star_cb}) estimates per variable.
#' @return An integer or a data frame.
#' @export
optimal_block_length <- function(x, summarize = TRUE) {
  x <- as.matrix(x)
  n <- nrow(x)
  kn <- max(5L, as.integer(sqrt(log10(n))))
  m_max <- as.integer(ceiling(sqrt(n)) + kn)
  b_max <- ceiling(min(3 * sqrt(n), n / 3))
  crit <- 2 * sqrt(log10(n) / n)
  res <- t(vapply(seq_len(ncol(x)), function(i) {
    d <- x[, i]
    # autocorrelations at lags 1..m_max on the sample trimmed of the first m_max values
    tt <- (m_max + 1):n
    rho <- vapply(seq_len(m_max), function(l) stats::cor(d[tt], d[tt - l]), numeric(1))
    # smallest m such that kn consecutive autocorrelations starting at m are insignificant
    insig <- abs(rho) < crit
    cand <- which(vapply(seq_len(m_max - kn + 1), function(s) all(insig[s:(s + kn - 1)]), logical(1)))
    if (length(cand)) {
      m_hat <- cand[1]
    } else {
      sig <- which(abs(rho) > crit)            # 1-based lag, as in Patton's Matlab code
      m_hat <- if (length(sig)) max(sig) else 0L
    }
    m <- if (2 * m_hat > m_max) m_max else 2 * m_hat
    if (m > 0) {
      tm <- (m + 1):n
      lagged <- vapply(0:m, function(l) d[tm - l], numeric(length(tm)))
      acv <- stats::cov(lagged)[, 1]               # lags 0..m
      kk <- -m:m
      acv_full <- c(rev(acv[-1]), acv)
      lam <- .flattop(kk / m)
      g_hat <- sum(lam * abs(kk) * acv_full)
      s <- sum(lam * acv_full)
      dcb <- (4 / 3) * s^2
      dsb <- 2 * s^2
      c(min(((2 * g_hat^2 / dsb)^(1 / 3)) * n^(1 / 3), b_max),
        min(((2 * g_hat^2 / dcb)^(1 / 3)) * n^(1 / 3), b_max))
    } else c(1, 1)
  }, numeric(2)))
  out <- data.frame(variable = colnames(x) %||% seq_len(ncol(x)),
                    b_star_sb = res[, 1], b_star_cb = res[, 2])
  if (summarize) as.integer(floor(mean(out$b_star_cb))) else out
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# Indices of a block-bootstrap sample (0-based logic of ESAT, returned 1-based).
# esat_compat = TRUE reproduces ESAT's draw ranges, where the last block (and the
# last two start positions for overlapping blocks) can never be drawn.
.block_indices <- function(N, block_size, overlapping = FALSE, esat_compat = FALSE) {
  if (block_size > N / 2) {
    warning("Block size larger than half the samples; set to ", floor(N / 2))
    block_size <- floor(N / 2)
  }
  block_size <- as.integer(block_size)
  M <- ceiling(N / block_size)
  idx <- integer(0)
  for (i in seq_len(M)) {
    if (!overlapping) {
      b <- sample.int(if (esat_compat) M - 1L else M, 1L)
      blk <- ((b - 1L) * block_size + 1L):min(b * block_size, N)
    } else {
      s <- sample.int(if (esat_compat) N - block_size - 1L else N - block_size + 1L, 1L)
      blk <- s:(s + block_size - 1L)
    }
    take <- min(length(blk), N - length(idx))
    idx <- c(idx, blk[seq_len(take)])
  }
  idx
}

.r2 <- function(a, b) {
  r <- suppressWarnings(stats::cor(as.numeric(a), as.numeric(b)))
  if (is.na(r)) 0 else r^2
}

#' Map the factors of one solution onto another
#'
#' Port of ESAT \code{Bootstrap.map_contributions}: each factor of \code{H1} is
#' matched to the factor of \code{H2} whose profile has the highest squared Pearson
#' correlation (ties keep the same index). A match is "mapped" when
#' \eqn{r^2 \ge} \code{threshold}. (ESAT correlates the factor concentration sums
#' \eqn{\sum_i w_{if} h_f}, which are proportional to the profiles, so the result is the same.)
#'
#' @param H1,H2 Profile matrices (factors x species).
#' @param threshold Minimum \eqn{r^2}.
#' @return A data frame with one row per factor of \code{H1}.
#' @export
map_factors <- function(H1, H2, threshold = 0.6) {
  k <- nrow(H1)
  out <- data.frame(factor = seq_len(k), match = NA_integer_, r2 = NA_real_, mapped = NA)
  for (i in seq_len(k)) {
    best <- i
    best_r <- .r2(H1[i, ], H2[i, ])
    for (j in seq_len(nrow(H2))) {
      rj <- .r2(H1[i, ], H2[j, ])
      if (rj > best_r) { best_r <- rj; best <- j }
    }
    out$match[i] <- best
    out$r2[i] <- best_r
    out$mapped[i] <- best_r >= threshold
  }
  out
}

#' Bootstrap error estimation
#'
#' Block bootstrap of a base model, as in PMF5 and ESAT: \code{n} datasets are
#' built by drawing blocks of consecutive samples with replacement; each is fitted
#' starting from the base profiles (\code{keep_H}); bootstrap factors are mapped to
#' base factors by profile correlation.
#'
#' Differences from ESAT: every block can be drawn (ESAT never draws the last block;
#' use \code{esat_compat = TRUE} to reproduce it); profile statistics are computed on the
#' bootstrap factors \emph{mapped} to each base factor (\code{assign = "mapping"},
#' PMF5 behaviour) — ESAT uses the factor with the same index (\code{assign = "index"}).
#'
#' @param model Base \code{sa_model}.
#' @param n Number of bootstrap runs.
#' @param block_size Block length; \code{NULL} uses \code{\link{optimal_block_length}} on V.
#' @param threshold Minimum \eqn{r^2} for mapping.
#' @param seed Seed for the resampling.
#' @param keep_H Start every run from the base profiles.
#' @param reuse_seed Initialize W with the base model seed (as ESAT).
#' @param block Block (TRUE) or single-sample (FALSE) resampling.
#' @param overlapping Allow overlapping blocks.
#' @param assign \code{"mapping"} or \code{"index"}, see Details.
#' @param init_W With \code{keep_H}: \code{"fit"} (default) starts each run from the
#'   contributions fitted exactly (weighted NNLS) to the base profiles, as a PMF5 bootstrap
#'   run starting from the base F; \code{"random"} uses random contributions as ESAT, which
#'   lets the first update permute the factors (the mapping then compensates).
#' @param esat_compat Reproduce ESAT's block draw ranges.
#' @details For a constrained model (\code{\link{sa_constrain}}) every resample is fitted
#'   with the same constraints (hard bounds and soft pulls with their calibrated strengths),
#'   starting from the constrained profiles, as EPA PMF does for bootstrap runs of a
#'   constrained model. Soft constraints on contributions (G) are not applied to resamples,
#'   which may repeat or omit their samples.
#' @param cores Parallel workers.
#' @return An object of class \code{sa_bootstrap}.
#' @export
sa_bootstrap <- function(model, n = 20L, block_size = NULL, threshold = 0.6, seed = 42,
                         keep_H = TRUE, reuse_seed = TRUE, block = TRUE, overlapping = FALSE,
                         assign = c("mapping", "index"), init_W = c("fit", "random"),
                         esat_compat = FALSE, cores = 1L) {
  stopifnot(inherits(model, "sa_model"))
  assign <- match.arg(assign)
  init_W <- match.arg(init_W)
  # evaluate all arguments here: lazy promises must not reach the worker processes
  n <- force(n); threshold <- force(threshold); keep_H <- force(keep_H); reuse_seed <- force(reuse_seed)
  block <- force(block); overlapping <- force(overlapping); esat_compat <- force(esat_compat)
  V <- model$V; U <- model$U; N <- nrow(V)
  if (is.null(block_size)) block_size <- max(1L, optimal_block_length(V))
  spec <- if (.has_spec(model)) model$constrained$spec else NULL
  if (!is.null(spec)) {
    nd <- sum(vapply(spec$soft, function(s) any(s$a$W != 0), logical(1)))
    if (nd) warning(nd, " soft constraint(s) on contributions (G) are not applied to the resamples.")
  }
  set.seed(seed)
  run_seeds <- sample.int(.Machine$integer.max, n)
  ctrl <- model$control
  one <- function(s) {
    set.seed(s)
    idx <- if (block) .block_indices(N, block_size, overlapping, esat_compat) else sample.int(N, N, TRUE)
    Vb <- V[idx, , drop = FALSE]; Ub <- U[idx, , drop = FALSE]
    init_seed <- if (reuse_seed) model$seed else s
    W_start <- NULL
    if (keep_H && init_W == "fit") {
      # contributions fitted exactly to the base profiles (weighted NNLS), as a PMF5 BS run
      # starts from the base F; avoids the factor permutations caused by a random W
      W_start <- .nmf_step_cpp(unname(Vb), 1 / unname(Ub)^2,
                                       matrix(1, nrow(Vb), model$factors), unname(model$H),
                                       if (model$method == "ws-nmf") "ws-als" else "als-nnls",
                                       TRUE)$W
    }
    if (!is.null(spec)) {
      # constrained model: the resample is fitted with the same constraints, starting from
      # the constrained profiles and the contributions fitted to them
      if (is.null(W_start))
        W_start <- .nmf_step_cpp(unname(Vb), 1 / unname(Ub)^2, matrix(1, nrow(Vb), model$factors),
                                 unname(model$H), "als-nnls", TRUE)$W
      sp_b <- .spec_rows(spec, idx)
      f <- .spec_solve(unname(Vb), unname(Ub), W_start, unname(model$H), sp_b,
                       tol = model$constrained$fit_tol %||% 1e-3)
      fn <- rownames(model$H)
      Wf <- f$W; Hf <- f$H
      dimnames(Wf) <- list(rownames(Vb), fn); dimnames(Hf) <- dimnames(model$H)
      m <- list(W = Wf, H = Hf, Qtrue = .q_true_cpp(unname(Vb), unname(Ub), f$W, f$H),
                Qrobust = .q_robust_cpp(unname(Vb), unname(Ub), f$W, f$H, model$robust_alpha)$q,
                converged = f$converged)
    } else {
      m <- unde::sa_run(Vb, Ub, factors = model$factors, method = model$method, seed = init_seed,
                         H = if (keep_H) unname(model$H) else NULL, W = W_start,
                         max_iter = ctrl$max_iter, converge_delta = ctrl$converge_delta,
                         converge_n = ctrl$converge_n, robust_alpha = model$robust_alpha,
                         robust_fit = model$robust_fit, robust_n = ctrl$robust_n %||% 200L)
    }
    # EPA PMF normalization of every resampled solution (mean of each G column = 1), so
    # that profiles are comparable with the (normalized) base solution
    sc <- colMeans(m$W); sc[!is.finite(sc) | sc <= 0] <- 1
    m$W <- sweep(m$W, 2, sc, "/"); m$H <- m$H * sc
    list(W = m$W, H = m$H, Qtrue = m$Qtrue, Qrobust = m$Qrobust, converged = m$converged,
         index = idx, mapping = map_factors(m$H, model$H, threshold))
  }
  t0 <- Sys.time()
  runs <- if (cores > 1L) {
    cl <- parallel::makePSOCKcluster(min(cores, n))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterEvalQ(cl, library(unde))
    parallel::parLapply(cl, run_seeds, one)
  } else lapply(run_seeds, one)
  out <- .bs_compile(model, runs, assign)
  out$params <- list(n = n, block_size = block_size, threshold = threshold, seed = seed,
                     keep_H = keep_H, reuse_seed = reuse_seed, block = block,
                     overlapping = overlapping, assign = assign, init_W = init_W,
                     esat_compat = esat_compat)
  out$runtime <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  out
}

# Compile bootstrap results (port of Bootstrap._build_table/_factor_statistics/_calculate_factors).
.bs_compile <- function(model, runs, assign = "mapping") {
  k <- model$factors
  fn <- paste0("Factor ", seq_len(k))
  tab <- matrix(0, k, k, dimnames = list(paste0("Boot ", fn), paste0("Base ", fn)))
  unmapped <- stats::setNames(numeric(k), paste0("Boot ", fn))
  for (r in runs) for (i in seq_len(k)) {
    if (r$mapping$mapped[i]) tab[i, r$mapping$match[i]] <- tab[i, r$mapping$match[i]] + 1
    else unmapped[i] <- unmapped[i] + 1
  }
  qr <- vapply(runs, `[[`, numeric(1), "Qrobust")
  q_summary <- data.frame(base = model$Qrobust, min = min(qr), p25 = unname(stats::quantile(qr, .25)),
                          median = stats::median(qr), p75 = unname(stats::quantile(qr, .75)), max = max(qr))
  # per base factor: profiles (H rows), percent profiles and species totals of the bootstrap factors
  collect <- function(f, what) {
    rows <- list()
    for (r in runs) {
      ii <- if (assign == "index") f else which(r$mapping$mapped & r$mapping$match == f)
      for (i in ii) rows[[length(rows) + 1L]] <- switch(what,
        H = r$H[i, ],
        percent = (r$H / rep(colSums(r$H), each = k))[i, ],
        conc = sum(r$W[, i]) * r$H[i, ])
    }
    if (length(rows)) do.call(rbind, rows) else matrix(NA_real_, 0, ncol(model$H))
  }
  stats_tab <- profiles <- percent <- conc <- vector("list", k)
  names(stats_tab) <- names(profiles) <- names(percent) <- names(conc) <- fn
  for (f in seq_len(k)) {
    P <- collect(f, "H"); colnames(P) <- colnames(model$H)
    profiles[[f]] <- P
    percent[[f]] <- collect(f, "percent")
    conc[[f]] <- collect(f, "conc")
    base <- model$H[f, ]
    q <- function(p) if (nrow(P)) apply(P, 2, stats::quantile, probs = p, names = FALSE) else NA_real_
    stats_tab[[f]] <- data.frame(
      species = colnames(model$H), base = base,
      within_IQR = base >= q(.25) & base <= q(.75),
      mean = if (nrow(P)) colMeans(P) else NA_real_,
      sd = if (nrow(P) > 1) apply(P, 2, stats::sd) else NA_real_,
      p05 = q(.05), p25 = q(.25), median = q(.5), p75 = q(.75), p95 = q(.95),
      n = nrow(P), row.names = NULL, check.names = FALSE)
  }
  structure(list(base = model, runs = runs, mapping_table = cbind(tab, Unmapped = unmapped),
                 q_summary = q_summary, stats = stats_tab, profiles = profiles,
                 percent = percent, conc = conc), class = "sa_bootstrap")
}

#' @export
print.sa_bootstrap <- function(x, ...) {
  p <- x$params
  cat("<sa_bootstrap>", p$n, "runs, block size", p$block_size, "| r2 threshold", p$threshold,
      "| assign:", p$assign, sprintf("(%.1f s)\n\n", x$runtime))
  cat("Mapping of bootstrap factors to base factors:\n")
  print(x$mapping_table)
  cat("\nQ(robust):\n")
  print(round(x$q_summary, 1), row.names = FALSE)
  invisible(x)
}
