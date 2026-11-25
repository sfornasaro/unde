# Constrained runs (EPA PMF 5.0 semantics) on the general constrained LM solver.
#
# Hard constraints ("set to zero", "set to base value", "define limits") are exact
# bounds. Soft constraints ("pull down/up maximally", "pull to value", expressions) are
# auxiliary terms whose strength is adapted so that each one raises Q by its own dQ
# limit, expressed as % of the base Q(robust) (default 0.5 %), as in EPA PMF.

#' Define a constraint
#'
#' @param type One of \code{"set_zero"}, \code{"set_base"}, \code{"limits"} (hard,
#'   no limit on Q), \code{"pull_down"}, \code{"pull_up"}, \code{"pull_to"} (soft, limited by dQ).
#' @param matrix \code{"F"} (profiles, factor x species) or \code{"G"} (contributions,
#'   sample x factor).
#' @param factor Factor index or name (e.g. \code{"Factor 2"}).
#' @param element Species (name or index) for F, sample (row name or index) for G.
#' @param value Target of \code{pull_to}.
#' @param min,max Bounds of \code{limits}.
#' @param dQ_pct Allowed increase of Q as \% of the base Q(robust) (soft constraints).
#' @param dQ Allowed increase of Q in absolute units (overrides \code{dQ_pct}).
#' @return A one-row data frame; combine several with \code{rbind}.
#' @export
constraint <- function(type = c("pull_down", "pull_up", "pull_to", "set_zero", "set_base", "limits"),
                       matrix = c("F", "G"), factor, element, value = NA_real_,
                       min = NA_real_, max = NA_real_, dQ_pct = 0.5, dQ = NA_real_) {
  type <- match.arg(type); matrix <- match.arg(matrix)
  if (type == "pull_to" && is.na(value)) stop("pull_to needs 'value'.")
  if (type == "limits" && (is.na(min) || is.na(max) || min > max)) stop("limits needs min <= max.")
  data.frame(type = type, matrix = matrix, factor = as.character(factor),
             element = as.character(element), value = value, min = min, max = max,
             dQ_pct = dQ_pct, dQ = dQ, stringsAsFactors = FALSE)
}

.resolve_factor <- function(f, k) {
  if (grepl("^[0-9]+$", f)) return(as.integer(f))
  i <- match(tolower(gsub("\\s+", "", f)), paste0("factor", seq_len(k)))
  if (is.na(i)) stop("Unknown factor: ", f)
  i
}
.resolve_species <- function(s, sp) {
  i <- match(s, sp)
  if (is.na(i) && grepl("^[0-9]+$", s)) i <- as.integer(s)
  if (is.na(i) || i < 1 || i > length(sp)) stop("Unknown species: ", s)
  i
}
.resolve_sample <- function(s, rn) {
  i <- if (!is.null(rn)) match(s, rn) else NA
  if (is.na(i) && grepl("^[0-9]+$", s)) i <- as.integer(s)
  if (is.na(i) || i < 1 || i > length(rn %||% seq_len(i))) stop("Unknown sample: ", s)
  i
}

#' Parse a linear expression between factor elements
#'
#' Accepted syntaxes:
#' \itemize{
#'   \item EPA PMF: \code{"[Factor 2|Fe] - 60*[Factor 2|Mn] = 0"} (factor names or
#'     indices, species names; \code{"[Factor 1|#15]"} or a sample row name addresses a
#'     contribution);
#'   \item ESAT (0-based indices, optional absolute dQ after the comma):
#'     \code{"(0.66*[factor:1|feature:2])-(4.2*[factor:2|feature:4])=0,250"}.
#' }
#' @param expr Expression string.
#' @param model The \code{sa_model} whose factors/species/samples are referenced.
#' @return A list with \code{terms} (data frame: matrix, i, j, coef), \code{rhs}, \code{dQ}.
#' @export
parse_expression <- function(expr, model) {
  sp <- colnames(model$H); rn <- rownames(model$V); k <- model$factors
  parts <- strsplit(expr, "=", fixed = TRUE)[[1]]
  if (length(parts) != 2) stop("Expression must contain one '=': ", expr)
  rhs <- strsplit(trimws(parts[2]), ",", fixed = TRUE)[[1]]
  b <- as.numeric(rhs[1]); dQ <- if (length(rhs) > 1) as.numeric(rhs[2]) else NA_real_
  lhs <- trimws(parts[1])
  # one term: optional sign, optional parenthesis, optional "coef*", [element], optional ")"
  rx <- "\\s*([+-]?)\\s*\\(?\\s*(?:([0-9.]+(?:[eE][+-]?[0-9]+)?)\\s*\\*)?\\s*\\[([^]]+)\\]\\s*\\)?\\s*"
  mm <- regmatches(lhs, gregexpr(rx, lhs, perl = TRUE))[[1]]
  if (!length(mm) || nchar(paste(mm, collapse = "")) != nchar(lhs))
    stop("Cannot parse expression: ", expr)
  terms <- do.call(rbind, lapply(mm, function(t) {
    g <- regmatches(t, regexec(rx, t, perl = TRUE))[[1]]
    coef <- if (nzchar(g[3])) as.numeric(g[3]) else 1
    if (g[2] == "-") coef <- -coef
    el <- trimws(g[4])
    e <- regmatches(el, regexec("^factor:([0-9]+)\\|(feature|sample):([0-9]+)$", el))[[1]]
    if (length(e)) {                                  # ESAT, 0-based
      f <- as.integer(e[2]) + 1L; idx <- as.integer(e[4]) + 1L
      if (e[3] == "feature") data.frame(matrix = "F", i = f, j = idx, coef = coef)
      else data.frame(matrix = "G", i = idx, j = f, coef = coef)
    } else {                                          # EPA PMF names
      ab <- trimws(strsplit(el, "|", fixed = TRUE)[[1]])
      if (length(ab) != 2) stop("Bad element: ", el)
      f <- .resolve_factor(ab[1], k)
      if (ab[2] %in% sp) data.frame(matrix = "F", i = f, j = match(ab[2], sp), coef = coef)
      else if (startsWith(ab[2], "#")) data.frame(matrix = "G", i = as.integer(substring(ab[2], 2)), j = f, coef = coef)
      else if (!is.null(rn) && ab[2] %in% rn) data.frame(matrix = "G", i = match(ab[2], rn), j = f, coef = coef)
      else stop("Unknown species or sample in expression: ", ab[2])
    }
  }))
  list(terms = terms, rhs = b, dQ = dQ, text = expr)
}

.el_vec <- function(mtx, i, j, m, k, n, val = 1) {
  aW <- matrix(0, m, k); aH <- matrix(0, k, n)
  if (mtx == "F") aH[i, j] <- val else aW[i, j] <- val
  list(W = as.vector(aW), H = as.vector(aH))
}

#' Constrained model run (EPA PMF 5.0)
#'
#' Starting from a base model (polished and normalized, mean of every contribution
#' column = 1, as all EPA PMF modelling), finds the solution that satisfies the hard
#' constraints exactly and pulls the soft constraints as far as each one's dQ limit
#' allows.
#'
#' Soft pulls are auxiliary terms: a linear term \eqn{\pm\mu_c x_c / s_c} for "pull
#' down/up maximally", and a squared equation \eqn{\mu_c (a_c \cdot x - b_c)^2 / s_c^2} for
#' "pull to value" and for expressions (auto-pull of the equation to its right-hand side,
#' as EPA PMF). Each strength \eqn{\mu_c} is calibrated with the constraint acting
#' alone (together with the hard constraints): the strength at which it raises Q(true)
#' by its dQ limit, found by a monotone 1-D search. A "pull to value" or expression
#' satisfied before using its whole dQ stops there (status "reached"); a pull that drives
#' its element to a bound, e.g. 0, stops there (status "bound"). The problem is not convex:
#' when Q jumps across the limit as the strength increases (the solution changes basin),
#' the strongest pull below the limit is kept (status "jump"). All constraints are
#' then applied together with these strengths. Reported per soft constraint:
#' \code{dQ_alone} (increase of Q(true) at calibration), base and constrained value of the
#' element or expression, strength and status. When constraints interact the combined
#' increase differs from the sum of the limits; the total dQ and \% dQ(robust) are
#' reported as in EPA PMF.
#'
#' The dQ limit is applied to Q(true) (the object function minimized here) and
#' expressed, as in EPA PMF, in \% of the base Q(robust).
#'
#' @param model Base \code{sa_model}.
#' @param constraints Data frame of \code{\link{constraint}} rows (or \code{NULL}).
#' @param expressions Character vector of expressions (see \code{\link{parse_expression}}).
#' @param expr_dQ_pct dQ limit of expressions without an explicit one (\% of base Q(robust)).
#' @param tol Relative tolerance on each soft constraint's dQ.
#' @param max_outer Maximum evaluations of the 1-D strength search of each soft constraint.
#' @param polish Polish the base model first (recommended).
#' @param fit_tol Convergence of each constrained fit (stop when Q changes by less than
#'   this in two consecutive steps). Default: proportional to the smallest dQ limit.
#' @param cores Parallel workers for the calibration of the soft constraints.
#' @return An object of class \code{c("sa_constrained", "sa_model")}.
#' @export
sa_constrain <- function(model, constraints = NULL, expressions = character(0), expr_dQ_pct = 0.5,
                         tol = 0.05, max_outer = 30L, polish = TRUE, fit_tol = NULL, cores = 1L) {
  stopifnot(inherits(model, "sa_model"))
  base <- if (polish) sa_polish(model) else sa_normalize(model)
  V <- unname(base$V); U <- unname(base$U); W0 <- unname(base$W); H0 <- unname(base$H)
  m <- nrow(V); n <- ncol(V); k <- base$factors
  sp <- colnames(base$H); rn <- rownames(base$V)
  nonneg_w <- base$method != "ws-nmf"
  lo_W <- matrix(if (nonneg_w) 0 else -Inf, m, k); hi_W <- matrix(Inf, m, k)
  lo_H <- matrix(0, k, n); hi_H <- matrix(Inf, k, n)
  Q0 <- base$Qtrue; Qr0 <- base$Qrobust
  soft <- list()
  if (!is.null(constraints) && nrow(constraints)) for (r in seq_len(nrow(constraints))) {
    cr <- constraints[r, ]
    f <- .resolve_factor(cr$factor, k)
    if (cr$matrix == "F") { i <- f; j <- .resolve_species(cr$element, sp); x0 <- H0[i, j] }
    else { i <- .resolve_sample(cr$element, rn); j <- f; x0 <- W0[i, j] }
    setb <- function(lo, hi) {
      if (cr$matrix == "F") { lo_H[i, j] <<- lo; hi_H[i, j] <<- hi }
      else { lo_W[i, j] <<- lo; hi_W[i, j] <<- hi }
    }
    switch(cr$type,
      set_zero = setb(0, 0),
      set_base = setb(x0, x0),
      limits = setb(cr$min, cr$max),
      {
        dq <- if (!is.na(cr$dQ)) cr$dQ else cr$dQ_pct / 100 * Qr0
        soft[[length(soft) + 1L]] <- list(
          kind = if (cr$type == "pull_to") "quad" else "lin",
          sign = if (cr$type == "pull_down") 1 else if (cr$type == "pull_up") -1 else 0,
          a = .el_vec(cr$matrix, i, j, m, k, n), b = if (cr$type == "pull_to") cr$value else NA,
          target_dQ = dq, label = sprintf("%s %s[%s, %s]", cr$type, cr$matrix,
                                           if (cr$matrix == "F") paste0("Factor ", i) else rn[i] %||% i,
                                           if (cr$matrix == "F") sp[j] else paste0("Factor ", j)),
          x0 = x0, el = c(cr$matrix, i, j))
      })
  }
  for (e in expressions) {
    pe <- parse_expression(e, base)
    aW <- matrix(0, m, k); aH <- matrix(0, k, n)
    for (t in seq_len(nrow(pe$terms))) {
      tt <- pe$terms[t, ]
      if (tt$matrix == "F") aH[tt$i, tt$j] <- aH[tt$i, tt$j] + tt$coef
      else aW[tt$i, tt$j] <- aW[tt$i, tt$j] + tt$coef
    }
    dq <- if (!is.na(pe$dQ)) pe$dQ else expr_dQ_pct / 100 * Qr0
    soft[[length(soft) + 1L]] <- list(kind = "quad", sign = 0, a = list(W = as.vector(aW), H = as.vector(aH)),
                                      b = pe$rhs, target_dQ = dq, label = e, x0 = NA, el = NULL)
  }
  # start inside the hard bounds
  W <- pmin(pmax(W0, lo_W), hi_W); H <- pmin(pmax(H0, lo_H), hi_H)
  x0v <- c(as.vector(W0), as.vector(H0))
  We <- 1 / U^2
  curv <- function(s) {                              # own curvature of the involved elements
    dW <- matrix(s$a$W, m, k); dH <- matrix(s$a$H, k, n)
    cw <- if (any(dW != 0)) sum((We %*% t(H0^2))[dW != 0] * dW[dW != 0]^2) else 0
    ch <- if (any(dH != 0)) sum((t(W0^2) %*% We)[dH != 0] * dH[dH != 0]^2) else 0
    cw + ch
  }
  for (c_ in seq_along(soft)) {
    s <- soft[[c_]]
    a <- c(s$a$W, s$a$H)
    s$scale <- max(sum(abs(a) * abs(x0v)), 1e-12)
    d <- curv(s)
    s$mu <- if (s$kind == "lin") 2 * sqrt(d * s$target_dQ) * s$scale else d * s$scale^2
    s$mu <- max(s$mu, 1e-12)
    soft[[c_]] <- s
  }
  # adaptive tolerance: proportional to the smallest dQ limit (the calibration needs
  # dQ within tol * limit, not to the last decimal)
  if (is.null(fit_tol))
    fit_tol <- if (length(soft)) max(1e-4, min(1e-2, 2.5e-4 * min(vapply(soft, `[[`, 1, "target_dQ"))))
               else 1e-3
  spec <- list(lo_W = lo_W, hi_W = hi_W, lo_H = lo_H, hi_H = hi_H, soft = list())
  hard_fit <- .spec_solve(V, U, W, H, spec, tol = fit_tol)
  Q_hard <- .q_true_cpp(V, U, hard_fit$W, hard_fit$H)
  # 1-D calibration of each soft constraint alone (with the hard ones): find mu so that
  # Q(true) - Q_hard = target dQ; Q(true) is monotone in mu for a single pull.
  # The calibrations are independent and run in parallel when cores > 1.
  calibrate <- function(c_) .calibrate_soft(V, U, spec, soft[[c_]], hard_fit, Q_hard, x0v,
                                            tol, max_outer, fit_tol)
  cal <- .par_apply(seq_along(soft), calibrate, cores)
  status <- vapply(cal, `[[`, "", "status"); alone_dQ <- vapply(cal, `[[`, 1, "dQ")
  n_evals <- vapply(cal, `[[`, 1L, "n")
  for (c_ in seq_along(soft)) soft[[c_]]$mu <- cal[[c_]]$mu
  spec$soft <- soft
  fit <- if (length(soft)) .spec_solve(V, U, hard_fit$W, hard_fit$H, spec, tol = fit_tol) else hard_fit
  outer <- length(soft)
  W <- fit$W; H <- fit$H
  fn <- paste0("Factor ", seq_len(k))
  dimnames(W) <- list(rownames(base$V), fn); dimnames(H) <- list(fn, sp)
  qr <- .q_robust_cpp(V, U, W, H, base$robust_alpha)$q
  tab <- if (length(soft)) data.frame(
    constraint = vapply(soft, `[[`, character(1), "label"),
    target_dQ = vapply(soft, `[[`, numeric(1), "target_dQ"), dQ_alone = alone_dQ,
    base = vapply(soft, function(s) sum(c(s$a$W, s$a$H) * x0v), numeric(1)),
    constrained = vapply(soft, function(s) sum(c(s$a$W, s$a$H) * c(as.vector(W), as.vector(H))), numeric(1)),
    strength = vapply(soft, `[[`, numeric(1), "mu"), status = status, fits = n_evals,
    stringsAsFactors = FALSE) else NULL
  out <- base
  out$W <- W; out$H <- H
  out$Qtrue <- .q_true_cpp(V, U, unname(W), unname(H)); out$Qrobust <- qr
  out$constrained <- list(
    base = base, Qaux = fit$Qaux, dQ_true = out$Qtrue - Q0, dQ_robust = qr - Qr0,
    pct_dQ_robust = 100 * (qr - Qr0) / Qr0, dQ_hard = Q_hard - Q0, soft = tab, constraints = constraints,
    expressions = expressions, outer_iterations = outer, converged = fit$converged,
    spec = spec, objective = fit$Q, fit_tol = fit_tol)
  class(out) <- c("sa_constrained", "sa_model")
  out
}

#' @export
print.sa_constrained <- function(x, ...) {
  cc <- x$constrained
  cat("<sa_constrained>", x$factors, "factors |", nrow(x$V), "samples x", ncol(x$V), "species\n")
  cat(sprintf("Q(true) = %.3f (dQ %+.3f, of which hard constraints %+.3f)\nQ(robust) = %.3f (dQ %+.3f, %+.2f %%)   Q(aux, incl. linear pull terms) = %.3f\n",
              x$Qtrue, cc$dQ_true, cc$dQ_hard, x$Qrobust, cc$dQ_robust, cc$pct_dQ_robust, cc$Qaux))
  if (abs(cc$pct_dQ_robust) > 1)
    cat("Note: EPA PMF suggests a total increase of Q(robust) up to about 1 % may be acceptable.\n")
  if (!is.null(cc$constraints)) {
    h <- cc$constraints[cc$constraints$type %in% c("set_zero", "set_base", "limits"), ]
    if (nrow(h)) { cat("\nHard constraints:\n"); print(h[, c("type", "matrix", "factor", "element", "min", "max")], row.names = FALSE) }
  }
  if (!is.null(cc$soft)) {
    cat("\nSoft constraints:\n")
    s <- cc$soft; s[, 2:6] <- lapply(s[, 2:6], signif, 4)
    print(s, row.names = FALSE)
  }
  invisible(x)
}

# 1-D strength calibration of one soft constraint (with the hard constraints only).
.calibrate_soft <- function(V, U, spec, s, hard_fit, Q_hard, x0v, tol, max_outer, fit_tol) {
  tq <- s$target_dQ
  lo_v <- c(as.vector(spec$lo_W), as.vector(spec$lo_H)); hi_v <- c(as.vector(spec$hi_W), as.vector(spec$hi_H))
  a <- c(s$a$W, s$a$H)
  evals <- list()
  ev <- function(mu) {
    s$mu <- mu
    sp1 <- spec; sp1$soft <- list(s)
    # continuation: start from the closest weaker pull (or the hard-only solution)
    mus <- vapply(evals, `[[`, 1, "mu")
    below <- which(mus < mu)
    near <- if (length(below)) evals[[below[which.max(mus[below])]]]$fit else hard_fit
    fit <- .spec_solve(V, U, near$W, near$H, sp1, max_iter = 300L, tol = fit_tol)
    x <- c(as.vector(fit$W), as.vector(fit$H))
    xa <- x[a != 0]
    e <- list(mu = mu, fit = fit, dQ = .q_true_cpp(V, U, fit$W, fit$H) - Q_hard,
              bound = s$kind == "lin" && ((s$sign > 0 && all(xa <= lo_v[a != 0] + 1e-12)) ||
                                          (s$sign < 0 && all(xa >= hi_v[a != 0] - 1e-12))),
              reached = s$kind == "quad" && abs(sum(a * x) - s$b) <= 1e-4 * s$scale)
    evals[[length(evals) + 1L]] <<- e
    e
  }
  lo <- NULL; hi <- NULL; mu <- s$mu; st <- "max_eval"; best <- NULL
  for (it in seq_len(max_outer)) {
    e <- ev(mu)
    if (abs(e$dQ - tq) <= tol * tq) { best <- e; break }
    # saturation: much stronger pull, (almost) no further increase of Q
    sat <- !is.null(lo) && e$mu > 50 * lo$mu && e$dQ - lo$dQ < 0.01 * tq
    if (!is.null(lo) && !is.null(hi) && hi$mu / lo$mu < 1.05) {
      # Q jumps across the target (the solution changes basin): keep the side below
      best <- if (e$dQ < tq) e else lo; st <- "jump"; break
    }
    if (e$dQ < tq) {
      if (e$bound || e$reached || sat) {
        best <- e; st <- if (e$bound) "bound" else "reached"
        # smallest strength that keeps it there: bisect down
        if (!is.null(lo)) for (b_ in 1:8) {
          mm <- sqrt(lo$mu * best$mu); e2 <- ev(mm)
          if ((e2$bound || e2$reached) && e2$dQ <= tq) best <- e2 else lo <- e2
        }
        break
      }
      lo <- e
    } else hi <- e
    mu <- if (!is.null(lo) && !is.null(hi)) {
      # interpolate in log(mu) on sqrt(dQ) (dQ ~ mu^2 for small linear pulls)
      l1 <- log(lo$mu); l2 <- log(hi$mu); f1 <- sqrt(max(lo$dQ, 0)); f2 <- sqrt(hi$dQ)
      t_ <- if (f2 > f1) (sqrt(tq) - f1) / (f2 - f1) else 0.5
      exp(l1 + min(max(t_, 0.1), 0.9) * (l2 - l1))
    } else if (is.null(hi)) mu * if (e$dQ > 0) min(max(sqrt(tq / e$dQ) * 1.2, 1.5), 100) else 10
    else mu / if (e$dQ > 0) min(max(sqrt(e$dQ / tq) * 1.2, 1.5), 100) else 10
    best <- e
  }
  if (is.null(best)) best <- evals[[length(evals)]]
  list(mu = best$mu, dQ = best$dQ, n = length(evals),
       status = if (abs(best$dQ - tq) <= tol * tq) "dQ limit" else st)
}
