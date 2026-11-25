# Estimation of detection limits (MDL) from the concentration data.

#' Values reported below the detection limit ("<x")
#'
#' @param v A vector (character or numeric) of reported concentrations.
#' @return A list: \code{value} (numeric, \code{NA} for censored entries), \code{censored}
#'   (logical) and \code{limit} (the number after "<", \code{NA} elsewhere).
#' @export
parse_censored <- function(v) {
  if (is.numeric(v)) return(list(value = v, censored = rep(FALSE, length(v)), limit = rep(NA_real_, length(v))))
  s <- trimws(gsub(",", ".", as.character(v), fixed = TRUE))
  cens <- !is.na(s) & grepl("^<\\s*=?\\s*[0-9.eE+-]+$", s)
  lim <- rep(NA_real_, length(s))
  lim[cens] <- suppressWarnings(as.numeric(sub("^<\\s*=?\\s*", "", s[cens])))
  val <- suppressWarnings(as.numeric(s)); val[cens] <- NA
  list(value = val, censored = cens, limit = lim)
}

#' Replace values reported as "<x" with a fraction of the limit
#'
#' Common practice in PMF studies (Polissar et al. 1998): values below the detection limit
#' are replaced by half the limit, and get the uncertainty of values below the MDL.
#' @param x A data frame of concentrations (columns may be character).
#' @param fraction Fraction of the limit used as value.
#' @param skip Columns to leave untouched (e.g. the sample index).
#' @return The data frame with numeric columns; attribute \code{n_censored}: number of
#'   replaced values per column.
#' @export
replace_censored <- function(x, fraction = 0.5, skip = NULL) {
  n <- integer(0)
  for (j in setdiff(names(x), skip)) {
    if (!is.character(x[[j]])) next
    p <- parse_censored(x[[j]])
    if (!any(p$censored)) next
    v <- p$value; v[p$censored] <- fraction * p$limit[p$censored]
    x[[j]] <- v; n[j] <- sum(p$censored)
  }
  attr(x, "n_censored") <- n
  x
}

.mdl_censored <- function(raw, x, substitution) {
  p <- parse_censored(raw)
  if (sum(p$censored) >= 1) {
    l <- p$limit[p$censored]
    return(list(mdl = stats::median(l), detail = sprintf("%d values reported as '<x' (median limit %s)",
                                                        sum(p$censored), format(signif(stats::median(l), 4)))))
  }
  # fixed value substituted for the values below the MDL: the smallest positive value is
  # much more frequent than the next distinct values
  xp <- x[is.finite(x) & x > 0]
  if (length(xp) < 50) return(NULL)
  tb <- table(signif(xp, 6))
  vals <- as.numeric(names(tb)); o <- order(vals); vals <- vals[o]; cnt <- as.integer(tb)[o]
  if (length(vals) < 4) return(NULL)
  nxt <- stats::median(cnt[2:min(6, length(cnt))])
  if (cnt[1] >= 10 && cnt[1] / length(xp) >= 0.02 && cnt[1] > 3 * nxt) {
    return(list(mdl = vals[1] / substitution,
                detail = sprintf("fixed value %s in %.0f%% of samples, read as MDL x %g", format(signif(vals[1], 4)),
                                 100 * cnt[1] / length(xp), substitution)))
  }
  NULL
}

.mdl_resolution <- function(x) {
  u <- sort(unique(signif(x[is.finite(x) & x > 0], 8)))
  if (length(u) < 5 || length(u) > length(x[is.finite(x)]) / 3) return(NULL)
  d <- diff(u)
  step <- min(d[d > 0])
  k <- d / step
  if (mean(abs(k - round(k)) < 0.02) < 0.95) return(NULL)
  list(mdl = step, detail = sprintf("values recorded in steps of %s (lower bound of the MDL)", format(signif(step, 4))))
}

.mdl_noise <- function(x, time, k, q, max_interval_h) {
  n <- length(x)
  if (n < 50) return(NULL)
  ok_pair <- is.finite(x[-1]) & is.finite(x[-n])
  if (!is.null(time)) {
    dt <- as.numeric(difftime(time[-1], time[-n], units = "hours"))
    med <- stats::median(dt[ok_pair], na.rm = TRUE)
    if (!is.finite(med) || med > max_interval_h)
      return(list(mdl = NA_real_, detail = sprintf("not applicable: sampling interval %.3g h", med)))
    ok_pair <- ok_pair & !is.na(dt) & dt <= 1.5 * med
  }
  # "low" periods selected on a running median (selecting on the values themselves would
  # truncate the noise distribution and underestimate its spread)
  xf <- x; xf[!is.finite(xf)] <- stats::median(x, na.rm = TRUE)
  lvl <- stats::runmed(xf, 7, endrule = "constant")
  # windows with values <= 0 are left out: networks often set negative readings to zero,
  # which would shrink the differences
  clip <- as.numeric(stats::runmed(as.numeric(is.finite(x) & x <= 0), 7, endrule = "constant") > 0 |
                     stats::filter(as.numeric(is.finite(x) & x <= 0), rep(1, 7), sides = 2) > 0)
  clip[is.na(clip)] <- 1
  thr <- stats::quantile(lvl[is.finite(x) & clip == 0], q, na.rm = TRUE)
  low <- ok_pair & lvl[-1] <= thr & lvl[-n] <= thr & clip[-1] == 0 & clip[-n] == 0
  if (sum(low) < 30) return(NULL)
  d <- (x[-1] - x[-n])[low]
  sigma <- stats::mad(d) / sqrt(2)
  if (!is.finite(sigma) || sigma <= 0) return(NULL)
  list(mdl = k * sigma, detail = sprintf("%g x noise of consecutive differences below the %g%% quantile (%d pairs; overestimates if the atmosphere varies at that time scale)",
                                         k, 100 * q, sum(low)))
}

.mdl_percentile <- function(x, p) {
  xp <- x[is.finite(x) & x > 0]
  if (!length(xp)) return(NULL)
  list(mdl = unname(stats::quantile(xp, p)), detail = sprintf("%g%% percentile of the positive values (crude)", 100 * p))
}

#' Estimate detection limits from the concentration data
#'
#' The MDL is a property of the analytical method (blanks, zero checks); when it is not
#' available it can only be estimated from the data, with assumptions. Four methods, used in
#' this order of preference:
#' \describe{
#'   \item{censored}{values reported as "<x" (MDL = median of the limits), or a fixed value
#'     substituted for the values below the MDL (the smallest positive value much more
#'     frequent than the next ones; MDL = value / \code{substitution}).}
#'   \item{noise}{for high time resolution data: \code{k} times the noise sigma estimated from
#'     the differences between consecutive samples when concentrations are low (robust:
#'     MAD / sqrt(2)), the ambient analogue of zero checks (MDL = 3 sigma). It includes real
#'     short-term variability, so it tends to overestimate; not used when the sampling
#'     interval exceeds \code{max_interval_h}.}
#'   \item{resolution}{the step of recorded values, when data are quantized: a lower bound
#'     of the MDL. When the noise estimate is also available the larger of the two is used.}
#'   \item{percentile}{a low percentile of the positive values: a crude last resort.}
#' }
#' @param conc A data frame of concentrations (species in columns, without the sample
#'   index; character columns may hold "<x" entries).
#' @param time Optional sampling times (POSIXct), in the order of the rows.
#' @param methods Methods allowed.
#' @param substitution Fraction of the MDL assumed for substituted values.
#' @param k Multiple of the noise sigma.
#' @param noise_quantile Concentration quantile defining "low" concentrations.
#' @param percentile Percentile for the last method.
#' @param max_interval_h Maximum sampling interval (hours) for the noise method.
#' @return A data frame: species, MDL, method, detail and the estimate of each method.
#' @export
estimate_mdl <- function(conc, time = NULL, methods = c("censored", "noise", "resolution", "percentile"),
                         substitution = 0.5, k = 3, noise_quantile = 0.25, percentile = 0.01,
                         max_interval_h = 3) {
  methods <- match.arg(methods, several.ok = TRUE)
  if (!is.null(time)) { o <- order(time); conc <- conc[o, , drop = FALSE]; time <- time[o] }
  rows <- lapply(names(conc), function(s) {
    raw <- conc[[s]]
    x <- parse_censored(raw)$value
    est <- list(
      censored = if ("censored" %in% methods) .mdl_censored(raw, x, substitution),
      noise = if ("noise" %in% methods) .mdl_noise(x, time, k, noise_quantile, max_interval_h),
      resolution = if ("resolution" %in% methods) .mdl_resolution(x),
      percentile = if ("percentile" %in% methods) .mdl_percentile(x, percentile))
    val <- vapply(est, function(e) if (is.null(e) || !is.finite(e$mdl)) NA_real_ else e$mdl, 1)
    det <- vapply(est, function(e) if (is.null(e)) NA_character_ else e$detail, "")
    pick <- function(m, d = det[[m]]) list(MDL = val[[m]], method = m, detail = d)
    ch <- if (!is.na(val["censored"])) pick("censored")
      else if (!is.na(val["noise"]) && !is.na(val["resolution"]) && val["resolution"] > val["noise"])
        list(MDL = val[["resolution"]], method = "resolution",
             detail = paste0(det[["resolution"]], "; larger than the noise estimate"))
      else if (!is.na(val["noise"])) pick("noise")
      else if (!is.na(val["resolution"])) pick("resolution")
      else if (!is.na(val["percentile"])) pick("percentile")
      else list(MDL = NA_real_, method = NA_character_, detail = "no estimate")
    data.frame(species = s, MDL = ch$MDL, method = ch$method, detail = ch$detail,
               mdl_censored = val[["censored"]], mdl_noise = val[["noise"]],
               mdl_resolution = val[["resolution"]], mdl_percentile = val[["percentile"]],
               note_noise = det[["noise"]], stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows); rownames(out) <- NULL
  out
}
