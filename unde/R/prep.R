# Data preparation options of EPA PMF 5.0 (equation-based uncertainty, missing values,
# total variable, extra modelling uncertainty, date parsing).

#' Equation-based uncertainty (EPA PMF 5.0)
#'
#' Uncertainty from the method detection limit (MDL) and an error fraction, as the
#' equation-based uncertainty option of EPA PMF 5.0 (Polissar et al. 1998):
#' \eqn{u = \frac56 MDL} if \eqn{x \le MDL}, otherwise
#' \eqn{u = \sqrt{(EF \cdot x)^2 + (0.5 \cdot MDL)^2}}.
#'
#' @param conc Concentration matrix or data frame (samples x species).
#' @param mdl Named numeric vector of MDLs (one per species, names = column names), or a
#'   single value.
#' @param error_fraction Named numeric vector of error fractions (e.g. 0.1), or a single value.
#' @param below_mdl Uncertainty of values at or below the MDL: \code{"five_sixths"}
#'   (5/6 MDL, as written in the EPA PMF 5.0 User Guide) or \code{"equation"} (the same
#'   equation as above the MDL). The second option reproduces the uncertainties that EPA
#'   PMF 5.0 was found to use with an equation-based uncertainty file (checked against the
#'   residuals and Q of a PMF5 run).
#' @return A matrix of uncertainties with the dimensions and names of \code{conc}.
#' @export
uncertainty_from_mdl <- function(conc, mdl, error_fraction, below_mdl = c("five_sixths", "equation")) {
  below_mdl <- match.arg(below_mdl)
  x <- as.matrix(conc)
  sp <- colnames(x)
  pick <- function(v, what) {
    if (length(v) == 1L && is.null(names(v))) return(rep(v, ncol(x)))
    if (is.null(names(v))) { if (length(v) != ncol(x)) stop(what, ": one value per species."); return(v) }
    miss <- setdiff(sp, names(v))
    if (length(miss)) stop(what, " missing for: ", paste(miss, collapse = ", "))
    unname(v[sp])
  }
  md <- rep(pick(mdl, "MDL"), each = nrow(x))
  ef <- rep(pick(error_fraction, "Error fraction"), each = nrow(x))
  u <- sqrt((ef * x)^2 + (0.5 * md)^2)
  if (below_mdl == "five_sixths") {
    low <- !is.na(x) & x <= md
    u[low] <- 5 / 6 * md[low]
  }
  dimnames(u) <- dimnames(x)
  u
}

#' Replace missing values (EPA PMF 5.0 recommendation)
#'
#' Missing concentrations are replaced by the species median and their uncertainty by
#' four times the median (EPA PMF 5.0 User Guide, after Polissar et al. 1998); missing
#' uncertainties of observed values are set to the same value.
#'
#' @param x An \code{sa_data} object.
#' @return The modified \code{sa_data}, with \code{x$replaced} marking replaced cells.
#' @export
sa_replace_missing <- function(x) {
  stopifnot(inherits(x, "sa_data"))
  miss <- is.na(x$conc) | is.na(x$unc)
  for (j in seq_len(ncol(x$conc))) {
    med <- stats::median(x$conc[, j], na.rm = TRUE)
    if (is.na(med)) next
    i <- which(miss[, j])
    x$conc[i[is.na(x$conc[i, j])], j] <- med
    x$unc[i, j] <- 4 * med
  }
  x$replaced <- miss
  x$metrics[c("S/N", "Min", "25th", "50th", "75th", "Max")] <-
    .species_metrics(x$conc, x$unc)[c("S/N", "Min", "25th", "50th", "75th", "Max")]
  x
}

#' Set the total variable
#'
#' Marks a species (e.g. PM2.5 mass) as the total variable: as in EPA PMF 5.0 it is set
#' to "weak" (uncertainty x3) so that it does not drive the solution, and it is used to
#' compute the factor contributions to the total.
#' @param x An \code{sa_data} object.
#' @param species Species name, or \code{NULL} to remove the total variable.
#' @export
set_total <- function(x, species) {
  stopifnot(inherits(x, "sa_data"))
  if (!is.null(x$total) && (is.null(species) || x$total != species))
    x$metrics[x$total, "Category"] <- "strong"
  if (!is.null(species)) {
    if (!species %in% rownames(x$metrics)) stop("Unknown species: ", species)
    x$metrics[species, "Category"] <- "weak"
  }
  x$total <- species
  x
}

#' Extra modelling uncertainty
#'
#' EPA PMF 5.0 option (0-25 \%): \eqn{u' = \sqrt{u^2 + (p \cdot x)^2}}, applied to all
#' species when building the model matrices.
#' @param x An \code{sa_data} object.
#' @param percent Extra modelling uncertainty in percent.
#' @export
set_extra_uncertainty <- function(x, percent = 0) {
  stopifnot(inherits(x, "sa_data"), percent >= 0, percent <= 25)
  x$extra_unc <- percent
  x
}

#' Parse sample identifiers as dates
#'
#' Tries common date and date-time formats (\code{m/d/Y}, \code{d/m/Y}, ISO, with or
#' without time). Returns \code{NULL} when the identifiers are not dates.
#' @param id Character vector.
#' @return A \code{POSIXct} vector or \code{NULL}.
#' @export
parse_sample_dates <- function(id) {
  if (is.null(id) || !length(id)) return(NULL)
  fmts <- c("%m/%d/%Y %H:%M", "%m/%d/%Y", "%d/%m/%Y %H:%M", "%d/%m/%Y", "%Y-%m-%d %H:%M:%S",
            "%Y-%m-%d %H:%M", "%Y-%m-%d", "%d.%m.%Y %H:%M", "%d.%m.%Y", "%Y/%m/%d")
  for (f in fmts) {
    d <- as.POSIXct(strptime(id, f, tz = "UTC"))
    if (all(!is.na(d))) return(d)
  }
  NULL
}
