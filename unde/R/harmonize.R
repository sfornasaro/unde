# Harmonized detection limits and uncertainties across known method changes, and the check
# of factor trends against the trends of the measured species

#' Harmonize detection limits and uncertainties across known method changes
#'
#' When a monitoring network changes laboratory, instrument or protocol, the method detection
#' limits (MDLs) and the reported uncertainties change with it. In PMF the uncertainties are
#' the weights of the fit, so a step in them is a step in the model even when the
#' concentrations are measured consistently. This function removes the step: for each
#' species it uses one MDL for the whole record, the largest of the median MDLs of the periods
#' between the given dates (\eqn{MDL^*_j}), both for censoring and in the uncertainty, and one
#' relative analytical uncertainty \eqn{r_j}, the median ratio of reported uncertainty to value
#' for values above three times \eqn{MDL^*_j}:
#' \deqn{x_{ij} < MDL^*_j: \quad x_{ij} \leftarrow MDL^*_j / 2, \quad u_{ij} = \tfrac56 MDL^*_j}
#' \deqn{x_{ij} \ge MDL^*_j: \quad u_{ij} = r_j x_{ij} + MDL^*_j / 3}
#' It extends to a weighted multivariate model the censoring of all periods at the highest
#' detection limit used for univariate trends (Helsel 2012). Species without MDLs are left
#' unchanged.
#'
#' @param x An \code{sa_data} object with dates as sample identifiers. Its concentrations must
#'   be the values as reported (not yet replaced below the MDL).
#' @param mdl MDLs of every sample: a matrix or data frame with the layout of the
#'   concentrations (same sample identifiers and species), or a file path read as in
#'   \code{\link{sa_data}}. A named vector (one MDL per species) is also accepted, for data
#'   whose MDL did not change.
#' @param breaks Dates (\code{Date} or \code{"YYYY-MM-DD"}) of the method changes.
#' @param reported Reported analytical uncertainties, same layout as the concentrations;
#'   default the uncertainties of \code{x}.
#' @param min_above Minimum number of values above \eqn{3 MDL^*_j} to estimate \eqn{r_j};
#'   below it, \code{default_rel} is used.
#' @param default_rel Relative uncertainty used when \eqn{r_j} cannot be estimated.
#' @param index_col Sample identifier column when \code{mdl} or \code{reported} are files or
#'   data frames.
#' @return The \code{sa_data} with harmonized concentrations and uncertainties (categories
#'   kept, metrics recomputed) and \code{harmonized}: a data frame with, for each species, the
#'   median MDL of each period, \eqn{MDL^*_j}, \eqn{r_j} and the share of values below the MDL
#'   before and after harmonization; \code{breaks} is stored too.
#' @references Helsel D.R. (2012) Statistics for Censored Environmental Data Using Minitab and
#'   R, 2nd ed., Wiley. Polissar A.V. et al. (1998) J. Geophys. Res. 103, 19045-19057.
#' @examples
#' set.seed(1)
#' days <- seq(as.Date("2014-01-01"), as.Date("2017-12-31"), by = "3 days")
#' conc <- data.frame(Date = format(days), A = rlnorm(length(days)), B = rlnorm(length(days), -2))
#' mdl <- data.frame(Date = format(days), A = 0.05, B = ifelse(days < as.Date("2016-01-01"), 0.02, 0.15))
#' unc <- data.frame(Date = format(days), A = 0.1 * conc$A, B = 0.1 * conc$B)
#' d <- sa_data(conc, unc, index_col = "Date")
#' h <- sa_harmonize(d, mdl, breaks = "2016-01-01", index_col = "Date")
#' h$harmonized
#' @export
sa_harmonize <- function(x, mdl, breaks, reported = NULL, min_above = 10, default_rel = 0.1,
                         index_col = NULL) {
  stopifnot(inherits(x, "sa_data"))
  breaks <- sort(as.Date(breaks))
  if (!length(breaks) || anyNA(breaks)) stop("breaks: one or more dates as Date or \"YYYY-MM-DD\".")
  time <- parse_sample_dates(rownames(x$conc))
  if (is.null(time)) stop("The sample identifiers are not dates: harmonization needs them.")
  if (is.null(index_col)) index_col <- x$index_col
  X <- x$conc
  M <- .align_table(mdl, X, index_col, "mdl")
  S <- if (is.null(reported)) x$unc else .align_table(reported, X, index_col, "reported")
  period <- findInterval(as.Date(time), breaks)
  per_lab <- c(paste0("before ", format(breaks[1])),
               if (length(breaks) > 1) paste0(format(breaks[-length(breaks)]), " to ", format(breaks[-1])),
               paste0("from ", format(breaks[length(breaks)])))
  U <- x$unc; Xn <- X
  rows <- vector("list", ncol(X))
  for (j in seq_len(ncol(X))) {
    sp <- colnames(X)[j]; m <- M[, j]; v <- X[, j]
    med <- vapply(seq_along(per_lab) - 1L, function(k) {
      mk <- m[period == k & is.finite(m) & m > 0]
      if (length(mk)) stats::median(mk) else NA_real_
    }, 1)
    below_before <- 100 * mean(is.finite(v) & is.finite(m) & v < m)
    mh <- if (any(is.finite(med))) max(med, na.rm = TRUE) else NA_real_
    if (!is.finite(mh)) {
      rows[[j]] <- data.frame(species = sp, t(stats::setNames(med, per_lab)), mdl_harmonized = NA_real_,
                              rel_unc = NA_real_, pct_below_before = below_before,
                              pct_below_after = below_before, check.names = FALSE)
      next
    }
    ok <- is.finite(v) & is.finite(S[, j]) & S[, j] > 0 & v > 3 * mh
    r <- if (sum(ok) >= min_above) stats::median(S[ok, j] / v[ok]) else default_rel
    low <- is.finite(v) & v < mh
    Xn[low, j] <- mh / 2
    U[low, j] <- 5 / 6 * mh
    hi <- is.finite(v) & !low
    U[hi, j] <- r * v[hi] + mh / 3
    rows[[j]] <- data.frame(species = sp, t(stats::setNames(med, per_lab)), mdl_harmonized = mh,
                            rel_unc = r, pct_below_before = below_before,
                            pct_below_after = 100 * mean(low), check.names = FALSE)
  }
  cat_old <- x$metrics$Category
  x$conc <- Xn; x$unc <- U
  x$metrics <- .species_metrics(Xn, U); x$metrics$Category <- cat_old
  x$harmonized <- do.call(rbind, rows); rownames(x$harmonized) <- NULL
  x$breaks <- breaks
  x
}

# a table (matrix, data frame or file) aligned to the samples and species of X
.align_table <- function(t, X, index_col, what) {
  if (is.numeric(t) && is.null(dim(t))) {
    if (length(t) == 1L && is.null(names(t))) return(matrix(t, nrow(X), ncol(X), dimnames = dimnames(X)))
    miss <- setdiff(colnames(X), names(t))
    if (length(miss)) stop(what, " missing for: ", paste(miss, collapse = ", "))
    return(matrix(rep(unname(t[colnames(X)]), each = nrow(X)), nrow(X), dimnames = dimnames(X)))
  }
  if (is.matrix(t) && is.numeric(t) && !is.null(rownames(t))) {
    df <- t
  } else {
    d <- if (is.character(t)) .read_table_auto(t) else as.data.frame(t, check.names = FALSE)
    ic <- if (!is.null(index_col) && index_col %in% names(d)) index_col else if (!is.numeric(d[[1]])) names(d)[1] else NULL
    nn <- .as_numeric_df(d, ic)
    df <- as.matrix(nn$data)
    rownames(df) <- if (!is.null(nn$index)) nn$index else rownames(X)
  }
  miss <- setdiff(colnames(X), colnames(df))
  if (length(miss)) stop(what, " table: missing species ", paste(miss, collapse = ", "))
  i <- match(rownames(X), rownames(df))
  if (anyNA(i)) {
    # same dates written differently (e.g. with a time): match on the day
    dx <- format(as.Date(parse_sample_dates(rownames(X)))); dd <- format(as.Date(parse_sample_dates(rownames(df))))
    i <- match(dx, dd)
  }
  if (all(is.na(i))) stop(what, " table: no sample identifier matches the data.")
  out <- df[i, colnames(X), drop = FALSE]
  dimnames(out) <- dimnames(X)
  out
}

#' Check factor trends against the trends of the measured species
#'
#' A factor that carries most of a species should follow its trend: the measured species is a
#' reference that does not depend on the model. For each species (by default, every species of
#' which one factor holds at least \code{min_share} of the modelled mass), the function finds
#' the factor with the largest share of it and compares the two trends (and, with
#' \code{breaks}, the steps at the known dates) computed by \code{\link{sa_tsa}} with the same
#' settings. Large differences point to mass moved between factors by the fit: for example by
#' a change of the uncertainties, which act as weights.
#'
#' @param model An \code{sa_model} with dates as sample identifiers.
#' @param data The \code{sa_data} of the measured species, with the concentrations as
#'   reported (before any harmonization or replacement): the comparison is with what the
#'   instruments saw.
#' @param species Species to check (default: chosen with \code{min_share}).
#' @param min_share Minimum share (0-1) of a species held by one factor for the automatic choice.
#' @param breaks Optional dates of known changes, tested as steps in both series.
#' @param type,total Contribution type and total variable, as in \code{\link{sa_tsa}}.
#' @param ... Further arguments of \code{\link{sa_tsa}} (e.g. \code{n_boot}).
#' @return A data frame of class \code{sa_trend_check}: species, factor, share of the species
#'   in the factor (\%), trends of the species and of the factor (\%/yr, with intervals),
#'   their difference, and the steps at each break with their placebo p-values. The mean
#'   absolute difference is in \code{attr(, "mean_abs_diff")}.
#' @export
sa_trend_check <- function(model, data, species = NULL, min_share = 0.5, breaks = NULL,
                           type = "mass", total = NULL, ...) {
  stopifnot(inherits(model, "sa_model"))
  if (!inherits(data, "sa_data")) stop("data: the sa_data object of the measured species.")
  H <- model$H; W <- model$W
  mass <- sweep(H, 1, colMeans(W, na.rm = TRUE), "*")
  share <- sweep(mass, 2, pmax(colSums(mass), 1e-300), "/")
  sp_all <- intersect(colnames(H), colnames(data$conc))
  if (!is.null(total)) sp_all <- setdiff(sp_all, total)
  if (is.null(species)) {
    best <- apply(share[, sp_all, drop = FALSE], 2, max)
    species <- sp_all[best >= min_share]
    if (!length(species)) stop("No species has ", 100 * min_share, "% of its mass in one factor; lower min_share.")
  } else {
    miss <- setdiff(species, sp_all)
    if (length(miss)) stop("Species not in both the model and the data: ", paste(miss, collapse = ", "))
  }
  k <- apply(share[, species, drop = FALSE], 2, which.max)
  fac <- colnames(tsa_contributions(model, type, total)$X)[k]
  ts_f <- sa_tsa(model, type = type, total = total, factors = unique(k), breaks = breaks, ...)
  ts_s <- sa_tsa(data, factors = species, breaks = breaks, ...)
  sf <- ts_f$summary; ss <- ts_s$summary
  lab <- if (!is.null(model$factor_labels)) model$factor_labels[k] else fac
  out <- data.frame(species = species, factor = lab,
                    share_pct = round(100 * share[cbind(k, match(species, colnames(share)))], 1),
                    stringsAsFactors = FALSE)
  g <- function(s, key, col) { v <- s[[col]]; if (is.null(v)) rep(NA_real_, length(key)) else v[match(key, s$factor)] }
  for (col in c("trend_pct_yr", "trend_lo", "trend_hi")) {
    out[[paste0("species_", col)]] <- g(ss, species, col)
    out[[paste0("factor_", col)]] <- g(sf, fac, col)
  }
  out$factor_id <- fac
  out$difference <- out$factor_trend_pct_yr - out$species_trend_pct_yr
  if (length(breaks)) for (b in seq_along(breaks)) for (col in paste0("step", b, c("_pct", "_p_placebo"))) {
    out[[paste0("species_", col)]] <- g(ss, species, col)
    out[[paste0("factor_", col)]] <- g(sf, fac, col)
  }
  attr(out, "mean_abs_diff") <- mean(abs(out$difference), na.rm = TRUE)
  attr(out, "breaks") <- breaks
  class(out) <- c("sa_trend_check", "data.frame")
  out
}

#' @export
print.sa_trend_check <- function(x, ...) {
  cat("Factor trends against the measured species (%/yr)\n\n")
  y <- as.data.frame(unclass(x)); attr(y, "mean_abs_diff") <- NULL; attr(y, "breaks") <- NULL
  show <- data.frame(species = y$species, factor = y$factor, share = paste0(y$share_pct, "%"),
                     species_trend = sprintf("%+.1f", y$species_trend_pct_yr),
                     factor_trend = sprintf("%+.1f", y$factor_trend_pct_yr),
                     difference = sprintf("%+.1f", y$difference))
  br <- attr(x, "breaks")
  if (length(br)) for (b in seq_along(br)) {
    show[[paste0("step_", format(br[b]), " species/factor")]] <-
      sprintf("%+.0f%% / %+.0f%%", y[[paste0("species_step", b, "_pct")]], y[[paste0("factor_step", b, "_pct")]])
  }
  print(show, row.names = FALSE)
  cat(sprintf("\nMean absolute difference: %.1f %%/yr\n", attr(x, "mean_abs_diff")))
  invisible(x)
}
