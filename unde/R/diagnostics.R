# Model diagnostics (EPA PMF 5.0 style).

#' Expected Q
#'
#' EPA PMF 5.0: \eqn{Q_{exp} = n_{strong} \cdot m - p (m + n_{strong})}, with \eqn{m}
#' samples, \eqn{n_{strong}} strong species and \eqn{p} factors (weak species, whose
#' uncertainty is tripled, are not counted).
#' @param model An \code{sa_model}.
#' @param categories Named character vector of the categories of the modelled species
#'   (default: all strong).
#' @export
q_expected <- function(model, categories = NULL) {
  n <- ncol(model$V); m <- nrow(model$V); p <- model$factors
  ns <- if (is.null(categories)) n else sum(categories[colnames(model$V)] == "strong", na.rm = TRUE)
  ns * m - p * (m + ns)
}

#' Per-species diagnostics
#'
#' For each modelled species: observed vs predicted regression (intercept, slope,
#' \eqn{r^2}), Q/Qexp of the species, share of scaled residuals beyond +-3, and the
#' Kolmogorov-Smirnov test of normality of the scaled residuals (as reported by EPA PMF).
#' @param model An \code{sa_model}.
#' @return A data frame.
#' @export
sa_diagnostics <- function(model) {
  V <- model$V; P <- stats::fitted(model); R <- stats::residuals(model, scaled = TRUE)
  m <- nrow(V); p <- model$factors
  out <- lapply(seq_len(ncol(V)), function(j) {
    fit <- stats::lm(V[, j] ~ P[, j])
    r <- R[, j]
    ks <- suppressWarnings(stats::ks.test(r, "pnorm", mean(r), stats::sd(r)))
    data.frame(species = colnames(V)[j], intercept = unname(stats::coef(fit)[1]),
               slope = unname(stats::coef(fit)[2]), r2 = summary(fit)$r.squared,
               Q = sum(r^2), Q_Qexp = sum(r^2) / (m - p),
               beyond3 = mean(abs(r) > 3), KS_stat = unname(ks$statistic), KS_p = ks$p.value)
  })
  do.call(rbind, out)
}

#' Factor contributions to a total variable
#'
#' Contribution of each factor to the total variable (e.g. PM2.5 mass): the time series
#' \eqn{g_{ik} f_{k,total}} and the mean share of each factor, as EPA PMF 5.0. Without a
#' total variable, shares are computed on the sum of all modelled species.
#' @param model An \code{sa_model}.
#' @param total Name of the total variable (a modelled species), or \code{NULL}.
#' @param scale For dispersion normalized models (DN-PMF): contributions in ambient units
#'   (default) or normalized.
#' @return A list with \code{series} (samples x factors) and \code{shares} (data frame).
#' @export
factor_contributions <- function(model, total = NULL, scale = c("ambient", "normalized")) {
  scale <- match.arg(scale)
  W <- ambient_contributions(model, scale); H <- model$H
  if (!is.null(total)) {
    if (!total %in% colnames(H)) stop("Total variable not among the modelled species: ", total)
    ser <- sweep(W, 2, H[, total], "*")
  } else {
    ser <- sweep(W, 2, rowSums(H), "*")
  }
  mean_c <- colMeans(ser)
  list(series = ser,
       shares = data.frame(factor = colnames(W), mean = mean_c, percent = 100 * mean_c / sum(mean_c),
                           row.names = NULL))
}

#' Label the factors of a model
#'
#' Sets display labels (e.g. source names) used by the plotting functions. Internal
#' factor names ("Factor 1", ...) are kept, so constraints and error-estimation results
#' keep referring to them.
#' @param model An \code{sa_model} (or subclass).
#' @param labels Character vector of labels, one per factor (\code{NULL} removes them).
#' @export
label_factors <- function(model, labels) {
  if (!is.null(labels)) stopifnot(length(labels) == model$factors, !anyDuplicated(labels))
  model$factor_labels <- labels
  model
}

#' Factor labels of a model
#' @param model An \code{sa_model}.
#' @export
factor_labels <- function(model) {
  l <- model$factor_labels
  if (is.null(l)) rownames(model$H) %||% paste0("Factor ", seq_len(model$factors)) else l
}

#' Long ("tidy") tables of a model
#'
#' @param model An \code{sa_model}.
#' @param what \code{"profiles"} (concentration, \% of species total, \% of factor total)
#'   or \code{"contributions"}.
#' @return A data frame in long format.
#' @export
tidy_model <- function(model, what = c("profiles", "contributions")) {
  what <- match.arg(what)
  H <- model$H; W <- model$W
  if (what == "profiles") {
    pct_sp <- 100 * H / rep(colSums(H), each = nrow(H))
    pct_f <- 100 * H / rowSums(H)
    pct_sp[!is.finite(pct_sp)] <- 0; pct_f[!is.finite(pct_f)] <- 0
    g <- expand.grid(factor = rownames(H), species = colnames(H), stringsAsFactors = FALSE)
    data.frame(g, concentration = as.vector(H), percent_species = as.vector(pct_sp),
               percent_factor = as.vector(pct_f))
  } else {
    id <- rownames(W) %||% as.character(seq_len(nrow(W)))
    data.frame(sample = rep(id, ncol(W)), index = rep(seq_len(nrow(W)), ncol(W)),
               factor = rep(colnames(W), each = nrow(W)), contribution = as.vector(W),
               stringsAsFactors = FALSE)
  }
}
