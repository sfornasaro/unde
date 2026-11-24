# Exploration of the number of factors.

#' Common structure left in the residuals
#'
#' Largest eigenvalue of the correlation matrix of the scaled residuals (winsorized at
#' +-4), compared with the upper edge of the Marchenko-Pastur distribution,
#' (1 + sqrt(m / n))^2, the largest eigenvalue expected when the residuals of n samples and
#' m species are uncorrelated noise. A ratio above 1 means that several species still share
#' a common variation the model does not explain: usually a missing factor.
#' @param model An \code{sa_model}.
#' @param top Number of species reported (largest loadings on the first eigenvector).
#' @return A list: \code{ratio} (largest eigenvalue / noise edge), \code{lambda},
#'   \code{edge}, \code{species} (species sharing the structure), \code{loadings}.
#' @export
resid_structure <- function(model, top = 3) {
  R <- stats::residuals(model, scaled = TRUE)
  R <- pmin(pmax(R, -4), 4)
  ok <- apply(R, 2, stats::sd) > 0
  R <- R[, ok, drop = FALSE]
  n <- nrow(R); m <- ncol(R)
  if (m < 2) return(list(ratio = NA_real_, lambda = NA_real_, edge = NA_real_, species = character(0)))
  C <- stats::cor(R)
  e <- eigen(C, symmetric = TRUE)
  edge <- (1 + sqrt(m / n))^2
  v <- e$vectors[, 1]; names(v) <- colnames(R)
  o <- order(-abs(v))
  list(ratio = e$values[1] / edge, lambda = e$values[1], edge = edge,
       species = names(v)[o[seq_len(min(top, m))]], loadings = v)
}

#' Temporal autocorrelation of the residuals
#'
#' Autocorrelation of the scaled residuals (winsorized at +-4) of each species at lags
#' 1..\code{lags}, computed only between samples that are really \code{k} sampling
#' intervals apart (gaps in the series are not bridged), and the Ljung-Box test on these
#' lags. With a missing source that has its own time pattern (episodes, seasonality), the
#' residuals of its tracer species stay correlated from one sample to the next.
#' @param model An \code{sa_model} (sample identifiers should be dates; otherwise the row
#'   order is used as time order with a regular interval).
#' @param lags Largest lag.
#' @return A list: \code{species} (data frame: species, ACF at each lag, Ljung-Box
#'   statistic and p-value, number of pairs at lag 1), \code{median_acf1}, \code{pct_lb}
#'   (\% of species with Ljung-Box p < 0.01), \code{top} (species with the largest lag-1
#'   autocorrelation).
#' @references Ljung G.M., Box G.E.P. (1978) On a measure of lack of fit in time series
#'   models. Biometrika 65, 297-303.
#' @export
resid_autocorr <- function(model, lags = 2L) {
  R <- stats::residuals(model, scaled = TRUE)
  R <- pmin(pmax(R, -4), 4)
  t <- parse_sample_dates(rownames(R))
  pos <- if (is.null(t)) seq_len(nrow(R)) else {
    o <- order(t); R <- R[o, , drop = FALSE]; tt <- as.numeric(t[o])
    dt <- stats::median(diff(tt)); if (!is.finite(dt) || dt <= 0) dt <- 1
    round((tt - tt[1]) / dt)
  }
  n <- nrow(R)
  key <- stats::setNames(seq_len(n), pos)
  pairs <- lapply(seq_len(lags), function(k) {
    j <- key[as.character(pos + k)]
    cbind(seq_len(n), j)[!is.na(j), , drop = FALSE]
  })
  res <- do.call(rbind, lapply(colnames(R), function(s) {
    x <- R[, s] - mean(R[, s])
    v <- sum(x^2) / n
    r <- vapply(pairs, function(pp) if (nrow(pp) > 2 && v > 0) mean(x[pp[, 1]] * x[pp[, 2]]) / v else NA_real_, 1)
    Q <- n * (n + 2) * sum(r^2 / (n - seq_len(lags)), na.rm = TRUE)
    data.frame(species = s, t(stats::setNames(r, paste0("acf", seq_len(lags)))),
               LB = Q, LB_p = stats::pchisq(Q, df = lags, lower.tail = FALSE), n_pairs = nrow(pairs[[1]]),
               check.names = FALSE)
  }))
  o <- order(-res$acf1)
  list(species = res, median_acf1 = stats::median(res$acf1, na.rm = TRUE),
       pct_lb = 100 * mean(res$LB_p < 0.01, na.rm = TRUE), top = res$species[o[seq_len(min(3, nrow(res)))]])
}

.fit_indicators <- function(model, categories = NULL) {
  R <- stats::residuals(model, scaled = TRUE)
  dg <- sa_diagnostics(model)
  qe <- q_expected(model, categories)
  rs <- resid_structure(model)
  ra <- resid_autocorr(model)
  data.frame(Q_true = model$Qtrue, Q_robust = model$Qrobust, Q_exp = qe,
             Q_robust_Qexp = model$Qrobust / qe, Q_true_Qexp = model$Qtrue / qe,
             IM = max(colMeans(R)), IS = max(apply(R, 2, stats::sd)),
             pct_beyond3 = 100 * mean(abs(R) > 3),
             n_species_KS = sum(dg$KS_p < 0.05), pct_species_KS = 100 * mean(dg$KS_p < 0.05),
             mean_r2 = mean(dg$r2), min_r2 = min(dg$r2),
             species_min_r2 = dg$species[which.min(dg$r2)],
             resid_struct = rs$ratio, resid_struct_species = paste(rs$species, collapse = ", "),
             resid_acf1 = ra$median_acf1, pct_species_LB = ra$pct_lb, resid_acf_species = paste(ra$top, collapse = ", "))
}

# profile similarity (r2 of profiles scaled by the species mean concentration)
.profile_r2 <- function(H1, H2, cj) {
  A <- H1 / rep(cj, each = nrow(H1)); B <- H2 / rep(cj, each = nrow(H2))
  outer(seq_len(nrow(A)), seq_len(nrow(B)), Vectorize(function(i, j) .r2(A[i, ], B[j, ])))
}

#' Explore the number of factors
#'
#' For each number of factors: base runs from random starts (the best is polished to its
#' minimum), bootstrap, DISP and optionally the twice cross-validation, summarized as
#' indicators to compare across numbers of factors (Brown et al. 2015; Lee et al. 1999;
#' Ulbrich et al. 2009):
#' \describe{
#'   \item{fit}{Q(true), Q(robust), Q expected and Q/Qexp; the relative decrease of
#'     Q(robust) from the previous number of factors; IM and IS (maximum over species of
#'     the mean and of the standard deviation of the scaled residuals, Lee et al. 1999);
#'     \% of scaled residuals beyond +-3; species whose scaled residuals fail the KS
#'     normality test; observed/predicted r2 (mean and minimum).}
#'   \item{stability of the base runs}{\% of runs within 0.5 \% of the best Q(robust);
#'     reproducibility of the profiles across runs (mean r2 of each run's factors with
#'     the best run's; flagged below 0.9).}
#'   \item{bootstrap}{lowest \% of resamples mapped to a base factor, factors mapped in
#'     less than \code{bs_threshold} \%, \% of unmapped resampled factors.}
#'   \item{DISP}{\% of displacements with factor swaps at the smallest dQmax, largest
#'     relative decrease of Q.}
#'   \item{cross-validation}{optional (\code{\link{sa_cv_factors}}).}
#'   \item{genealogy}{each factor's best match (profile r2) among the factors of the
#'     solution with one factor less. With one factor more, one parent necessarily has two
#'     children (\code{split_parent}); \code{reorganized} > 0 means that more parents do,
#'     i.e. the solution rearranges instead of splitting one factor.}
#' }
#' Flags mark values beyond the given thresholds; they are warnings to examine, not an
#' automatic choice: EPA guidance gives qualitative criteria only (Brown et al. 2015).
#'
#' @param data An \code{sa_data} object (or a list with \code{V}, \code{U}).
#' @param factors Numbers of factors to explore.
#' @param runs Base runs (random starts) per number of factors.
#' @param method Factorization method.
#' @param bs_n Bootstrap resamples (0 = skip).
#' @param disp Run DISP.
#' @param disp_dQmax dQmax levels of DISP (default 4 only, the smallest PMF5 level).
#' @param disp_species Species displaced (default all).
#' @param cv Run the twice cross-validation (\code{\link{sa_cv_factors}}).
#' @param cv_args List of arguments for \code{\link{sa_cv_factors}} (e.g. \code{folds}, \code{starts}).
#' @param bs_threshold Mapping threshold (\%) for the flags.
#' @param seed Random seed.
#' @param cores Parallel workers.
#' @param progress Optional function(message, fraction) called during the computation.
#' @param ... Further arguments passed to \code{\link{sa_batch}} (e.g. \code{max_iter}).
#' @return An object of class \code{sa_explore}.
#' @references Brown S.G., Eberly S., Paatero P., Norris G.A. (2015) Sci. Total Environ.
#'   518-519, 626-635. Lee E., Chan C.K., Paatero P. (1999) Atmos. Environ. 33, 3201-3212.
#'   Ulbrich I.M. et al. (2009) Atmos. Chem. Phys. 9, 2891-2918.
#' @export
sa_explore_factors <- function(data, factors = 3:8, runs = 20L, method = "ls-nmf", bs_n = 50L,
                               disp = TRUE, disp_dQmax = 4, disp_species = NULL,
                               cv = FALSE, cv_args = list(), bs_threshold = 80, seed = 42,
                               cores = 1L, progress = NULL, ...) {
  factors <- sort(unique(force(factors))); runs <- force(runs); bs_n <- force(bs_n)
  disp <- force(disp); disp_dQmax <- force(disp_dQmax); cv <- force(cv)
  t0 <- Sys.time()
  if (inherits(data, "sa_data")) {
    vu <- sa_matrices(data)
    cats <- stats::setNames(data$metrics$Category, rownames(data$metrics))
  } else { vu <- data; cats <- NULL }
  V <- vu$V; U <- vu$U
  cj <- pmax(colMeans(V), 1e-12)
  steps <- length(factors) * (1 + (bs_n > 0) + disp) + cv
  done <- 0
  tick <- function(msg) { done <<- done + 1; if (!is.null(progress)) progress(msg, done / steps) }
  out <- list(); rows <- list(); prevH <- NULL
  for (p in factors) {
    b <- sa_batch(V, U, factors = p, models = runs, method = method, seed = seed, cores = cores, ...)
    best <- best_model(b)
    model <- sa_polish(best)
    tick(sprintf("%d factors: base runs", p))
    s <- summary(b)
    q_best <- min(s$Q_robust)
    rep_r2 <- vapply(b$models[-b$best], function(r) mean(apply(.profile_r2(r$H, best$H, cj), 1, max)), 1)
    row <- data.frame(factors = p, .fit_indicators(model, cats),
                      runs_same_min = 100 * mean(s$Q_robust <= q_best * 1.005),
                      run_profile_r2 = if (length(rep_r2)) mean(rep_r2) else NA_real_,
                      runs_converged = 100 * mean(s$converged))
    bs <- NULL; ds <- NULL
    if (bs_n > 0) {
      bs <- sa_bootstrap(model, n = bs_n, seed = seed, cores = cores)
      mt <- bs$mapping_table
      mapped <- 100 * diag(mt[, seq_len(p), drop = FALSE]) / bs_n
      row$bs_min_mapped <- min(mapped)
      row$bs_n_below <- sum(mapped < bs_threshold)
      row$bs_unmapped <- 100 * sum(mt[, "Unmapped"]) / (bs_n * p)
      tick(sprintf("%d factors: bootstrap", p))
    }
    if (disp) {
      ds <- sa_disp(model, dQmax = disp_dQmax, features = disp_species, cores = cores)
      st <- ds$swap_table
      row$disp_swaps <- max(st[1, ])                      # smallest dQmax, worst factor
      row$disp_dQ_decrease_pct <- 100 * ds$relative_dQ_decrease
      tick(sprintf("%d factors: DISP", p))
    }
    gen <- NULL
    if (!is.null(prevH)) {
      r2 <- .profile_r2(model$H, prevH, cj)
      gen <- data.frame(factors = p, factor = seq_len(p), parent = apply(r2, 1, which.max),
                        r2 = apply(r2, 1, max))
      # with one factor more, at least one parent has two children; more than that means
      # the solution reorganizes instead of splitting one factor
      multi <- table(gen$parent)
      row$reorganized <- max(0, sum(multi[multi > 1] - 1) - 1)
      row$split_parent <- paste(names(multi)[multi > 1], collapse = ",")
      row$min_parent_r2 <- min(gen$r2)
    }
    prevH <- model$H
    rows[[length(rows) + 1L]] <- row
    out[[as.character(p)]] <- list(batch = b, model = model, bootstrap = bs, disp = ds, genealogy = gen)
  }
  tab <- do.call(rbind, lapply(rows, function(r) {
    for (nm in c("bs_min_mapped", "bs_n_below", "bs_unmapped", "disp_swaps", "disp_dQ_decrease_pct",
                 "reorganized", "split_parent", "min_parent_r2")) if (is.null(r[[nm]])) r[[nm]] <- NA
    r
  }))
  tab$dQrobust_pct <- c(NA, -100 * diff(tab$Q_robust) / utils::head(tab$Q_robust, -1))
  cvres <- NULL
  if (cv) {
    cvres <- do.call(sa_cv_factors, c(list(V, U, factors = factors, method = method, seed = seed,
                                           cores = cores), cv_args))
    tab <- merge(tab, cvres$summary, by = "factors", all.x = TRUE)
    tick("cross-validation")
  }
  # flags (warnings to examine)
  flag <- function(cond, txt) ifelse(!is.na(cond) & cond, txt, "")
  tab$flags <- trimws(paste(
    flag(tab$bs_min_mapped < bs_threshold, sprintf("BS<%g%%", bs_threshold)),
    flag(tab$disp_swaps > 0, "DISP swaps"),
    flag(tab$disp_dQ_decrease_pct < -1, "dQ decrease>1%"),
    flag(tab$reorganized > 0, "reorganized"),
    flag(tab$run_profile_r2 < 0.9, "unstable runs")))
  structure(list(table = tab, solutions = out, cv = cvres, factors = factors,
                 params = list(runs = runs, method = method, bs_n = bs_n, disp = disp,
                               disp_dQmax = disp_dQmax, cv = cv, bs_threshold = bs_threshold, seed = seed),
                 runtime = as.numeric(difftime(Sys.time(), t0, units = "secs"))),
            class = "sa_explore")
}

#' Model with a given number of factors from an exploration
#' @param x An \code{sa_explore}.
#' @param factors Number of factors.
#' @export
explore_model <- function(x, factors) {
  s <- x$solutions[[as.character(factors)]]
  if (is.null(s)) stop("No solution with ", factors, " factors.")
  s$model
}

#' @export
print.sa_explore <- function(x, ...) {
  cat("<sa_explore>", min(x$factors), "-", max(x$factors), "factors |", x$params$runs, "runs | BS",
      x$params$bs_n, "| DISP", x$params$disp, "| CV", x$params$cv, sprintf("(%.0f s)\n\n", x$runtime))
  t <- x$table
  show <- intersect(c("factors", "Q_robust_Qexp", "dQrobust_pct", "IM", "IS", "pct_beyond3", "runs_same_min",
                      "bs_min_mapped", "disp_swaps", "split_parent", "reorganized", "cv", "flags"), names(t))
  t <- t[show]
  num <- vapply(t, is.numeric, TRUE); t[num] <- lapply(t[num], signif, 3)
  print(t, row.names = FALSE)
  if (!is.null(x$cv)) { cat("\nCross-validation suggests:\n"); print(x$cv$suggested) }
  invisible(x)
}
