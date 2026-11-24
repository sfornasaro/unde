# Fpeak rotations.
#
# PMF2/EPA PMF: positive Fpeak adds G columns together and subtracts F rows from each
# other (sharper profiles, smeared contributions); negative Fpeak does the reverse
# (Paatero 1997; Paatero et al. 2002; EPA PMF 5.0 User Guide, Sect. 6.1). In PMF2 a
# positive Fpeak adds auxiliary equations that pull the sum of the elements of F
# towards zero (Zhou et al. 2005, citing Paatero et al. 2002). The exact ME-2 equations
# are not published in accessible form, so unde implements the same mechanism
# explicitly, following the ME-2 description (EPA guidance for ME-2: two extra terms,
# one normalizing the F rows, one pulling the G elements):
#   the profiles are normalized: sum_j f_kj / c_j is held at its base value for every
#   factor (c_j = mean concentration of species j);
#   a linear term  -phi * coef * sum_ik g_ik  is added to Q, with
#   coef = kappa * |phi| * Q0 / sum(G0), so that it equals -sign(phi) kappa |phi| Q0 at the base.
# phi < 0 pulls G towards zero: G columns are subtracted from each other (sharper G,
# rows of F added); phi > 0 rewards larger G: G columns are added, F rows subtracted
# (sharper F). The strength scale is specific to unde and is not numerically
# comparable with PMF2 or EPA PMF (which are not comparable with each other either):
# choose Fpeak values by their dQ, as EPA PMF recommends.

.fpeak_one <- function(base, phi, kappa, fit_tol) {
  V <- unname(base$V); U <- unname(base$U); W0 <- unname(base$W); H0 <- unname(base$H)
  m <- nrow(V); n <- ncol(V); k <- base$factors
  nonneg_w <- base$method != "ws-nmf"
  cj <- pmax(colMeans(V), 1e-12)
  lo_W <- matrix(if (nonneg_w) 0 else -Inf, m, k); hi_W <- matrix(Inf, m, k)
  lo_H <- matrix(0, k, n); hi_H <- matrix(Inf, k, n)
  # profiles normalized: sum_j f_kj / c_j fixed at its base value (one constraint per factor)
  ncH <- vapply(seq_len(k), function(f) { a <- matrix(0, k, n); a[f, ] <- 1 / cj; as.vector(a) },
                numeric(k * n))
  nc_t <- rowSums(H0 / rep(cj, each = k))
  # linear term on the contribution sums: -phi * coef * sum_ik g_ik
  # (phi > 0 rewards larger G: G columns are added, F rows subtracted)
  Q0 <- base$Qtrue
  coef <- kappa * abs(phi) * Q0 / sum(W0)
  linW <- matrix(-sign(phi) * coef, m, k)
  fit <- .lm_general_cpp(V, U, W0, H0, lo_W, hi_W, lo_H, hi_H,
                         matrix(0, m * k, 0), matrix(0, k * n, 0), numeric(0), numeric(0),
                         linW, matrix(0, k, n),
                         matrix(0, m * k, k), matrix(ncH, k * n), nc_t, 2000L, fit_tol, 1e-6)
  W <- fit$W; H <- fit$H
  s <- colMeans(W); s[s <= 0] <- 1                    # report normalized as EPA PMF
  W <- sweep(W, 2, s, "/"); H <- H * s
  Tm <- solve(crossprod(W0), crossprod(W0, W))      # T = (G0'G0)^-1 G0'G (ME-2 guidance, eq. 3-2)
  fn <- paste0("Factor ", seq_len(k))
  dimnames(W) <- list(rownames(base$V), fn); dimnames(H) <- list(fn, colnames(base$H))
  dimnames(Tm) <- list(fn, fn)
  qr <- .q_robust_cpp(V, U, unname(W), unname(H), base$robust_alpha)$q
  list(fpeak = phi, W = W, H = H, Qtrue = .q_true_cpp(V, U, unname(W), unname(H)), Qrobust = qr,
       Qaux = fit$Qaux, T = Tm, converged = fit$converged, iterations = fit$iterations)
}

#' Fpeak rotations
#'
#' Explores rotations of a base solution as the Fpeak option of PMF2/EPA PMF: positive
#' values sharpen the profiles (F) and smear the contributions (G), negative values the
#' reverse. See the header of this file (\code{R/fpeak.R}) and Details for the
#' formulation; the strength scale is specific to unde: select values by the resulting
#' dQ (EPA PMF: a dQ below 5 \% of the base Q(robust) is acceptable).
#'
#' @details The profiles are held normalized (\eqn{\sum_j f_{kj}/c_j} fixed per factor,
#' \eqn{c_j} = mean concentration of species \eqn{j}) and a linear term
#' \eqn{-\phi\, c \sum_{ik} g_{ik}} is added to Q, with \eqn{c} such that the term equals
#' \eqn{\kappa |\phi| Q_0} in absolute value at the base. \eqn{\phi > 0} favours larger
#' contributions, reachable at nearly constant fit only by adding G columns and
#' subtracting F rows (sharper F); \eqn{\phi < 0} pulls G towards zero (sharper G). The
#' rotation is summarized by \eqn{T = (G_0^T G_0)^{-1} G_0^T G}; results are reported
#' normalized (mean of each G column = 1).
#'
#' @param model Base \code{sa_model}.
#' @param fpeak Fpeak values (non-zero).
#' @param kappa Strength scale (default 0.03: at the base the linear term is 3 \% of Q
#'   per unit of \eqn{|\phi|}).
#' @param polish Polish the base model first.
#' @param fit_tol Convergence of the fits.
#' @return An object of class \code{sa_fpeak}: a list of runs (W, H, Q, T) and a summary table.
#' @references Paatero P. (1997) Chemometr. Intell. Lab. 37, 23-35. Paatero P., Hopke P.K.,
#'   Song X.-H., Ramadan Z. (2002) Chemometr. Intell. Lab. 60, 253-264.
#' @export
sa_fpeak <- function(model, fpeak = c(-1, -0.5, 0.5, 1), kappa = 0.03, polish = TRUE, fit_tol = 1e-3) {
  stopifnot(inherits(model, "sa_model"))
  if (any(fpeak == 0)) stop("Fpeak = 0 is not allowed (it is the base run).")
  base <- if (polish) sa_polish(model) else sa_normalize(model)
  runs <- lapply(fpeak, function(p) .fpeak_one(base, p, kappa, fit_tol))
  summ <- data.frame(
    fpeak = fpeak,
    Q_true = vapply(runs, `[[`, numeric(1), "Qtrue"),
    Q_robust = vapply(runs, `[[`, numeric(1), "Qrobust"),
    dQ_robust = vapply(runs, `[[`, numeric(1), "Qrobust") - base$Qrobust,
    pct_dQ_robust = 100 * (vapply(runs, `[[`, numeric(1), "Qrobust") - base$Qrobust) / base$Qrobust,
    offdiag_T = vapply(runs, function(r) { t_ <- r$T; diag(t_) <- 0; sum(abs(t_)) }, numeric(1)),
    converged = vapply(runs, `[[`, logical(1), "converged"))
  structure(list(base = base, runs = runs, summary = summ, kappa = kappa), class = "sa_fpeak")
}

#' Extract one Fpeak run as a model
#' @param x An \code{sa_fpeak}.
#' @param fpeak The Fpeak value of the run.
#' @return An \code{sa_model} usable by the error-estimation functions.
#' @export
fpeak_model <- function(x, fpeak) {
  i <- which(abs(x$summary$fpeak - fpeak) < 1e-12)
  if (!length(i)) stop("No run with Fpeak = ", fpeak)
  r <- x$runs[[i]]
  m <- x$base
  m$W <- r$W; m$H <- r$H; m$Qtrue <- r$Qtrue; m$Qrobust <- r$Qrobust
  m$fpeak <- fpeak
  m
}

#' @export
print.sa_fpeak <- function(x, ...) {
  cat("<sa_fpeak>", nrow(x$summary), "runs | base Q(robust) =", round(x$base$Qrobust, 3),
      "| kappa =", x$kappa, "\n")
  s <- x$summary; s[2:6] <- lapply(s[2:6], round, 3)
  print(s, row.names = FALSE)
  if (any(x$summary$pct_dQ_robust > 5))
    cat("\nNote: EPA PMF considers a dQ below 5 % of the base Q(robust) acceptable.\n")
  invisible(x)
}
