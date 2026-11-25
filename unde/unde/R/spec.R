# Specification of a constrained problem, reusable by the error-estimation methods.
#
# A spec holds the hard constraints as element bounds (lo/hi for W and H) and the soft
# constraints with their calibrated strengths:
#   list(lo_W, hi_W, lo_H, hi_H, soft = list(list(kind = "lin"|"quad", sign, a = list(W, H),
#        b, scale, mu, ...)))
# The objective is Q_main + sum of the soft terms; every contribution column is kept at
# mean 1 (EPA PMF normalization).

.default_spec <- function(m, k, n, nonneg_w = TRUE, g_lower = 0) {
  list(lo_W = matrix(if (nonneg_w) g_lower else -Inf, m, k), hi_W = matrix(Inf, m, k),
       lo_H = matrix(0, k, n), hi_H = matrix(Inf, k, n), soft = list())
}

.spec_mats <- function(spec, m, k, n, exclude = 0L) {
  act <- spec$soft
  if (exclude > 0) act <- act[-exclude]
  quad <- Filter(function(s) s$kind == "quad", act)
  lin <- Filter(function(s) s$kind == "lin", act)
  eqW <- matrix(if (length(quad)) vapply(quad, function(s) s$a$W, numeric(m * k)) else numeric(0), m * k)
  eqH <- matrix(if (length(quad)) vapply(quad, function(s) s$a$H, numeric(k * n)) else numeric(0), k * n)
  linW <- matrix(0, m, k); linH <- matrix(0, k, n)
  for (s in lin) {
    linW <- linW + s$sign * s$mu / s$scale * matrix(s$a$W, m, k)
    linH <- linH + s$sign * s$mu / s$scale * matrix(s$a$H, k, n)
  }
  list(eqW = eqW, eqH = eqH, eq_b = vapply(quad, `[[`, numeric(1), "b"),
       eq_w = vapply(quad, function(s) s$mu / s$scale^2, numeric(1)),
       linW = if (length(lin)) linW else matrix(0, 0, 0),
       linH = if (length(lin)) linH else matrix(0, 0, 0))
}

# Solve the constrained problem from (W, H). `fix` = c(f, j, value) holds one profile
# element (DISP). Returns the fit with q = objective (Q_main + soft terms).
.spec_solve <- function(V, U, W, H, spec, fix = NULL, exclude = 0L, max_iter = 2000L, tol = 1e-3) {
  m <- nrow(V); n <- ncol(V); k <- nrow(H)
  lo_H <- spec$lo_H; hi_H <- spec$hi_H
  if (!is.null(fix)) { lo_H[fix[1], fix[2]] <- fix[3]; hi_H[fix[1], fix[2]] <- fix[3] }
  W <- pmin(pmax(W, spec$lo_W), spec$hi_W); H <- pmin(pmax(H, lo_H), hi_H)
  mt <- .spec_mats(spec, m, k, n, exclude)
  ncW <- vapply(seq_len(k), function(f) { a <- matrix(0, m, k); a[, f] <- 1 / m; as.vector(a) }, numeric(m * k))
  r <- .lm_general_cpp(V, U, W, H, spec$lo_W, spec$hi_W, lo_H, hi_H, mt$eqW, mt$eqH, mt$eq_b, mt$eq_w,
                       mt$linW, mt$linH, matrix(ncW, m * k), matrix(0, k * n, k), rep(1, k),
                       as.integer(max_iter), tol, 1e-6)
  r$q <- r$Q
  r
}

# Restrict a spec to resampled rows (bootstrap). Bounds on contributions follow their
# samples; soft constraints involving contributions are dropped (a resample can repeat
# or omit their samples).
.spec_rows <- function(spec, idx) {
  m <- nrow(spec$lo_W); k <- ncol(spec$lo_W)
  keep <- vapply(spec$soft, function(s) all(s$a$W == 0), logical(1))
  soft <- spec$soft[keep]
  list(lo_W = spec$lo_W[idx, , drop = FALSE], hi_W = spec$hi_W[idx, , drop = FALSE],
       lo_H = spec$lo_H, hi_H = spec$hi_H,
       soft = lapply(soft, function(s) { s$a$W <- numeric(length(idx) * k); s }),
       dropped = sum(!keep))
}

.has_spec <- function(model) !is.null(model$constrained$spec)
