# Time-series analysis of factor contributions: decomposition, trend and seasonality

#' Contribution series for time-series analysis
#'
#' @param model An \code{sa_model} with dates as sample identifiers.
#' @param type \code{"mass"}: contributions in concentration units (\code{W * H[, total]},
#'   or \code{W * rowSums(H)} without a total variable); \code{"normalized"}: normalized
#'   contributions (mean 1); \code{"emission"}: for a dispersion-normalized model, the
#'   contributions with dilution removed (\code{\link{ambient_contributions}} with
#'   \code{scale = "normalized"}), in mass units.
#' @param total Name of the total variable (for \code{"mass"} and \code{"emission"}).
#' @return A list with \code{time} (POSIXct) and \code{X} (samples x factors).
#' @export
tsa_contributions <- function(model, type = c("mass", "normalized", "emission"), total = NULL) {
  type <- match.arg(type)
  time <- parse_sample_dates(rownames(model$V))
  if (is.null(time)) stop("The sample identifiers are not dates: time-series analysis needs them.")
  if (type == "emission" && !is_dn(model)) stop("Contributions without dilution need a dispersion-normalized model.")
  X <- switch(type,
    normalized = ambient_contributions(model, "ambient"),
    mass = factor_contributions(model, total, "ambient")$series,
    emission = factor_contributions(model, total, "normalized")$series)
  list(time = time, X = as.matrix(X), type = type)
}

#' Measured species series for time-series analysis
#'
#' The concentrations of an \code{sa_data} in the form taken by \code{\link{sa_tsa}}, so that
#' the trends and steps of the measured species can be computed exactly as those of the factors
#' (see also \code{\link{sa_trend_check}}). Values at or below zero are handled as for the
#' factors (a small offset before the logarithm).
#'
#' @param data An \code{sa_data} with dates as sample identifiers.
#' @param species Species to keep (default all).
#' @return A list with \code{time} (POSIXct) and \code{X} (samples x species).
#' @export
tsa_species <- function(data, species = NULL) {
  stopifnot(inherits(data, "sa_data"))
  time <- parse_sample_dates(rownames(data$conc))
  if (is.null(time)) stop("The sample identifiers are not dates: time-series analysis needs them.")
  X <- data$conc
  if (!is.null(species)) X <- X[, species, drop = FALSE]
  list(time = time, X = X, type = "measured")
}

# ---- statistics ---------------------------------------------------------------

# Sen's slope (median of pairwise slopes); t in years
.sen <- function(t, y) {
  ok <- is.finite(t) & is.finite(y); t <- t[ok]; y <- y[ok]
  n <- length(y); if (n < 3) return(NA_real_)
  i <- rep.int(seq_len(n - 1), (n - 1):1); j <- sequence((n - 1):1, 2:n)
  dt <- t[j] - t[i]; k <- dt != 0
  stats::median((y[j] - y[i])[k] / dt[k])
}

# Mann-Kendall test; modified = TRUE applies the variance correction of Hamed and Rao
# (1998) for autocorrelation (ranks of the detrended series, significant lags only)
.mk <- function(t, y, modified = TRUE) {
  ok <- is.finite(t) & is.finite(y); t <- t[ok]; y <- y[ok]
  n <- length(y); if (n < 4) return(c(S = NA, Z = NA, p = NA, n_eff = NA))
  o <- order(t); t <- t[o]; y <- y[o]
  S <- 0
  for (i in seq_len(n - 1)) S <- S + sum(sign(y[(i + 1):n] - y[i]))
  tie <- table(y); tie <- tie[tie > 1]
  v <- (n * (n - 1) * (2 * n + 5) - sum(tie * (tie - 1) * (2 * tie + 5))) / 18
  ratio <- 1
  if (modified) {
    b <- .sen(t, y)
    r <- rank(y - b * t)
    ac <- stats::acf(r, lag.max = n - 1, plot = FALSE)$acf[-1]
    k <- seq_along(ac); sig <- abs(ac) > stats::qnorm(0.975) / sqrt(n)
    ratio <- 1 + 2 / (n * (n - 1) * (n - 2)) * sum(((n - k) * (n - k - 1) * (n - k - 2) * ac)[sig])
    ratio <- max(ratio, 1)                                    # no deflation of the variance
  }
  Z <- if (S > 0) (S - 1) / sqrt(v * ratio) else if (S < 0) (S + 1) / sqrt(v * ratio) else 0
  c(S = S, Z = Z, p = 2 * stats::pnorm(-abs(Z)), n_eff = n / ratio)
}

# Moving-block bootstrap of the residuals around the Sen line: SE and interval of the slope
.sen_block_ci <- function(t, y, n_boot = 1000, level = 0.95) {
  ok <- is.finite(t) & is.finite(y); t <- t[ok]; y <- y[ok]
  n <- length(y); b <- .sen(t, y)
  if (n < 8) return(c(lo = NA, hi = NA, se = NA))
  a <- stats::median(y - b * t); res <- y - a - b * t
  l <- max(2L, round(n^(1 / 3)))
  starts <- seq_len(n - l + 1)
  bs <- vapply(seq_len(n_boot), function(i) {
    idx <- unlist(lapply(sample(starts, ceiling(n / l), replace = TRUE), function(s) s:(s + l - 1)))[seq_len(n)]
    .sen(t, a + b * t + res[idx])
  }, 1)
  q <- stats::quantile(bs, c((1 - level) / 2, 1 - (1 - level) / 2), na.rm = TRUE, names = FALSE)
  c(lo = q[1], hi = q[2], se = stats::sd(bs, na.rm = TRUE))
}

# Multiple seasonal STL (Bandara, Hyndman and Bergmeir 2021): each seasonal component in
# turn, then the trend from the last fit
.mstl <- function(y, periods, s_window, iterate = 2L, robust = TRUE) {
  n <- length(y); keep <- periods < n / 2
  periods <- periods[keep]; s_window <- s_window[keep]
  seas <- matrix(0, n, length(periods), dimnames = list(NULL, as.character(periods)))
  deseas <- y; fit <- NULL
  if (length(periods)) for (it in seq_len(iterate)) for (i in seq_along(periods)) {
    deseas <- deseas + seas[, i]
    fit <- stats::stl(stats::ts(deseas, frequency = periods[i]), s.window = s_window[i], robust = robust)
    seas[, i] <- fit$time.series[, "seasonal"]
    # a daily annual cycle has few values per day of year: smooth it over +-15 days
    if (periods[i] > 60) seas[, i] <- .runmean(seas[, i], 31L)
    deseas <- deseas - seas[, i]
  }
  trend <- if (!is.null(fit)) as.numeric(fit$time.series[, "trend"]) else
    stats::lowess(seq_len(n), deseas, f = 0.3)$y
  list(trend = trend, seasonal = seas, remainder = deseas - trend)
}

.runmean <- function(x, w) {
  h <- w %/% 2; cs <- c(0, cumsum(x)); n <- length(x)
  lo <- pmax(1, seq_len(n) - h); hi <- pmin(n, seq_len(n) + h)
  (cs[hi + 1] - cs[lo]) / (hi - lo + 1)
}

.season_strength <- function(s, r) {
  ok <- is.finite(s) & is.finite(r)
  max(0, 1 - stats::var(r[ok]) / stats::var(s[ok] + r[ok]))
}

# ---- main ---------------------------------------------------------------------

#' Time-series analysis of factor contributions
#'
#' Decomposition, trend and seasonality of each factor's contributions, for daily (or
#' finer, averaged to daily) series, or for sparse sampling such as one sample every 3 or
#' 6 days (speciation networks).
#'
#' The contributions are analysed on a logarithmic scale, where seasonal and long-term
#' changes are multiplicative and episodes weigh less. The daily series is decomposed by
#' multiple seasonal STL (annual and weekly cycles, robust fitting; Bandara et al. 2021),
#' with the annual component smoothed over +-15 days (a daily annual cycle has only one value
#' per day of year and year);
#' missing days are filled for the decomposition only, iteratively by trend plus seasonal
#' components (initially by linear interpolation), and all statistics use observed days.
#' With sparse sampling (median interval above 1.5 days) the trend and annual cycle come
#' from an STL of the monthly means (months with at least \code{min_per_month} samples;
#' missing months filled iteratively) and the weekly cycle from the day-of-week means of
#' the residuals: with one sample every 3 or 6 days the days of the week rotate, so the
#' weekly cycle remains estimable.
#'
#' \describe{
#'   \item{Trend}{Sen's slope of the monthly means of the deseasonalized (log) series,
#'     reported as \% per year (\code{100 (exp(b) - 1)}), with a moving-block bootstrap
#'     interval; Mann-Kendall test with the variance correction of Hamed and Rao (1998) for
#'     autocorrelation. The classic test on the daily values (Sen's slope in \% of the mean
#'     per year, Mann-Kendall without correction) is reported for comparison: its p-values
#'     are too small for autocorrelated data.}
#'   \item{Seasonality}{strength of each seasonal component, \code{max(0, 1 - var(R) /
#'     var(S + R))} (Wang et al. 2006); amplitude of the annual cycle (ratio of the highest to
#'     the lowest monthly mean of the seasonal factor) and month of the maximum; weekend effect
#'     (weekend over weekday mean of the weekly factor, in \%); Kruskal-Wallis test among
#'     months and Wilcoxon test weekday vs weekend on the daily values (independence assumed).}
#'   \item{GAM (optional)}{\code{log(x) ~ s(time) + s(day of year, cyclic) + day of week}
#'     with AR(1) errors (\code{mgcv::bam}), fitted on observed days without filling: a smooth
#'     trend with pointwise 95\% interval and the periods where its rate of change differs
#'     from zero.}
#'   \item{Steps at known dates (optional, \code{breaks})}{a level change at a date known
#'     in advance (a change of laboratory or method, an intervention, a plant closure):
#'     \code{y = s(t) + c_1 I(t >= break_1) + ...} fitted by least squares on the monthly
#'     means of the deseasonalized (log) series, where \code{s(t)} is a natural spline with
#'     about one degree of freedom per two years: the smooth trend can bend but cannot jump,
#'     so a curved trend (a fast decline that levels off) is not taken for a step. Errors are
#'     AR(p), p = 0-2 chosen by AIC (maximum likelihood). Besides the model p-value, a placebo
#'     p-value (\code{step1_p_placebo}) compares the step at the given date with the steps
#'     estimated at every other month (at least 12 months from the ends and from the given
#'     dates): the share of placebo dates with an equal or larger t statistic. It adapts to the
#'     dependence left in the series, and is the one to use for decisions. Reported for each break: the step in \% with its 95\% interval and
#'     p-value (\code{step1_pct}, ...), and the trend net of the steps
#'     (\code{trend_net_pct_yr}, ...). A break needs at least 12 monthly means on each side.}
#'   \item{PMF uncertainty (optional)}{the trend is recomputed with the contributions refitted
#'     to the profiles of each bootstrap run (all factors mapped); the interval of these slopes
#'     (\code{pmf_lo}, \code{pmf_hi}) shows the PMF uncertainty alone, and the block-bootstrap
#'     interval widened by it (\code{combined_lo}, \code{combined_hi}: each half-width
#'     combined in quadrature with 1.96 SD of the bootstrap slopes) both.}
#' }
#'
#' @param x An \code{sa_model}, an \code{sa_data} (the measured species, see
#'   \code{\link{tsa_species}}; \code{factors} then selects species), or the output of
#'   \code{\link{tsa_contributions}}.
#' @param type,total Passed to \code{tsa_contributions} when \code{x} is a model.
#' @param factors Factors to analyse (names or indices; default all).
#' @param gam Fit the GAM trend (needs the mgcv package).
#' @param bootstrap Optional \code{sa_bootstrap} result of the same model, for the PMF
#'   uncertainty of the trend.
#' @param s_window STL seasonal windows (in cycles) for the weekly and annual components:
#'   how fast each cycle may change over time (larger = more stable).
#' @param min_coverage Minimum fraction of observed days for a monthly mean (daily data).
#' @param min_per_month Minimum number of samples for a monthly mean (sparse sampling).
#' @param n_boot Block-bootstrap replicates for the slope interval.
#' @param seed Random seed.
#' @param breaks Optional dates (\code{Date} or \code{"YYYY-MM-DD"}) of known level changes,
#'   tested as steps together with the trend.
#' @return An object of class \code{sa_tsa}: \code{summary} (one row per factor),
#'   \code{decomposition} and \code{gam} (lists by factor), \code{settings}, and, for the
#'   contributions without dilution of a DN-PMF model (\code{type = "emission"}),
#'   \code{dn_check} (see \code{\link{tsa_dn_check}}).
#' @references Bandara K., Hyndman R.J., Bergmeir C. (2021) MSTL: a seasonal-trend
#'   decomposition algorithm for time series with multiple seasonal patterns. arXiv:2107.13462.
#'   Cleveland R.B. et al. (1990) J. Off. Stat. 6, 3-73. Hamed K.H., Rao A.R. (1998)
#'   J. Hydrol. 204, 182-196. Sen P.K. (1968) J. Am. Stat. Assoc. 63, 1379-1389.
#'   Wang X., Smith K., Hyndman R. (2006) Data Min. Knowl. Discov. 13, 335-364.
#'   Wood S.N. (2017) Generalized Additive Models, 2nd ed., CRC Press.
#' @export
sa_tsa <- function(x, type = c("mass", "normalized", "emission"), total = NULL, factors = NULL,
                   gam = FALSE, bootstrap = NULL, s_window = c(weekly = 51, annual = 15),
                   min_coverage = 0.5, min_per_month = 3, n_boot = 1000, seed = 1, breaks = NULL) {
  type <- match.arg(type)
  if (!is.null(breaks)) {
    breaks <- sort(as.Date(breaks))
    if (anyNA(breaks)) stop("breaks: dates as Date or \"YYYY-MM-DD\".")
  }
  model <- if (inherits(x, "sa_model")) x else NULL
  cs <- if (!is.null(model)) tsa_contributions(model, type, total) else if (inherits(x, "sa_data")) tsa_species(x) else x
  X <- cs$X
  if (is.null(factors)) factors <- colnames(X)
  if (is.numeric(factors)) factors <- colnames(X)[factors]
  set.seed(seed)
  day <- as.Date(format(cs$time, "%Y-%m-%d"))
  step_d <- as.numeric(stats::median(diff(sort(unique(day)))))
  sparse <- step_d > 1.5            # e.g. one sample every 3 or 6 days (speciation networks)
  if (step_d > 15) stop("The median sampling interval is ", step_d, " days: too sparse for this analysis.")
  grid <- seq(min(day), max(day), by = "day")
  dm <- function(v) { a <- tapply(v, day, mean); out <- rep(NA_real_, length(grid)); out[match(as.Date(names(a)), grid)] <- a; out }
  D <- sapply(factors, function(f) dm(X[, f]))
  if (is.null(dim(D))) D <- matrix(D, ncol = 1, dimnames = list(NULL, factors))
  years <- as.numeric(diff(range(grid))) / 365.25
  periods <- c(weekly = 7, annual = 365)
  if (years < 2) warning("Less than two years of data: the annual cycle is not estimated.")
  t_year <- as.numeric(format(grid, "%Y")) + (as.numeric(format(grid, "%j")) - 0.5) / 365.25
  month <- as.integer(format(grid, "%m")); wday <- as.POSIXlt(grid)$wday
  weekend <- wday %in% c(0, 6)
  ym <- format(grid, "%Y-%m")

  # sparse sampling: annual cycle and trend from monthly means (STL with frequency 12),
  # weekly cycle from the day-of-week means of the residuals
  months <- sort(unique(ym))
  mid <- as.Date(paste0(months, "-15"))
  month_of <- match(ym, months)
  one_sparse <- function(v, with_details = TRUE) {
    obs <- is.finite(v)
    off <- max(0, -min(v[obs])) + 0.01 * stats::median(abs(v[obs]))
    ly <- log(v + off)
    nm <- tabulate(month_of[obs], length(months))
    lm_ <- tapply(ly[obs], factor(month_of[obs], levels = seq_along(months)), mean)
    lm_[nm < min_per_month] <- NA
    okm <- is.finite(lm_)
    fill <- stats::approx(which(okm), lm_[okm], seq_along(lm_), rule = 2)$y
    wk_eff <- stats::setNames(rep(0, 7), 0:6)
    for (it in 1:3) {
      dm_ <- .mstl(fill, c(annual = 12), s_window["annual"])
      fitted <- dm_$trend + rowSums(dm_$seasonal)
      fill[!okm] <- fitted[!okm]
    }
    has_a <- ncol(dm_$seasonal) > 0
    ann_d <- if (has_a) stats::approx(as.numeric(mid), dm_$seasonal[, 1], as.numeric(grid), rule = 2)$y else rep(0, length(ly))
    tr_d <- stats::approx(as.numeric(mid), dm_$trend, as.numeric(grid), rule = 2)$y
    res <- ly - tr_d - ann_d
    e <- tapply(res[obs], factor(wday[obs], levels = 0:6), mean)
    e[!is.finite(e)] <- 0
    wk_eff <- e - mean(e)
    wk_d <- unname(wk_eff[as.character(wday)])
    S <- cbind(`7` = wk_d); if (has_a) S <- cbind(S, `365` = ann_d)
    dec <- list(trend = tr_d, seasonal = S, remainder = ly - tr_d - rowSums(S))
    des <- ly - rowSums(S)
    mon <- tapply(seq_along(des), ym, function(i) if (sum(obs[i]) >= min_per_month) mean(des[i][obs[i]]) else NA)
    mt <- tapply(t_year, ym, mean)
    b <- .sen(mt, mon); mk <- .mk(mt, mon, TRUE)
    out <- list(slope = b, mk = mk, mt = mt, mon = mon, dec = dec, ly = ly, off = off, obs = obs, des = des)
    if (with_details) out$ci <- .sen_block_ci(mt, mon, n_boot)
    out
  }

  one <- function(v, with_details = TRUE) {
    if (sparse) return(one_sparse(v, with_details))
    obs <- is.finite(v)
    off <- max(0, -min(v[obs])) + 0.01 * stats::median(abs(v[obs]))
    ly <- log(v + off)
    fill <- stats::approx(which(obs), ly[obs], seq_along(ly), rule = 2)$y
    for (it in 1:3) {
      dec <- .mstl(fill, periods, s_window[c("weekly", "annual")])
      fitted <- dec$trend + rowSums(dec$seasonal)
      fill[!obs] <- fitted[!obs]
    }
    S <- dec$seasonal; R <- dec$remainder
    des <- ly - rowSums(S)
    mon <- tapply(seq_along(des), ym, function(i) if (mean(obs[i]) >= min_coverage) mean(des[i][obs[i]]) else NA)
    mt <- tapply(t_year, ym, mean)
    b <- .sen(mt, mon)
    mk <- .mk(mt, mon, TRUE)
    out <- list(slope = b, mk = mk, mt = mt, mon = mon, dec = dec, ly = ly, off = off, obs = obs, des = des)
    if (!with_details) return(out)
    ci <- .sen_block_ci(mt, mon, n_boot)
    out$ci <- ci
    out
  }

  rows <- list(); decs <- list(); gams <- list()
  skipped <- character(0)
  for (f in factors) {
    v <- D[, f]; obs <- is.finite(v)
    # a factor with (almost) no contribution, e.g. none to the total variable, cannot be analysed
    if (sum(obs) < 24 || stats::quantile(v[obs], 0.75) <= 0) { skipped <- c(skipped, f); next }
    r <- tryCatch(one(v), error = function(e) NULL)
    if (is.null(r)) { skipped <- c(skipped, f); next }
    S <- r$dec$seasonal; R <- r$dec$remainder
    st_a <- if ("365" %in% colnames(S)) .season_strength(S[obs, "365"], R[obs]) else NA
    st_w <- if ("7" %in% colnames(S)) .season_strength(S[obs, "7"], R[obs]) else NA
    if ("365" %in% colnames(S)) {
      ma <- tapply(exp(S[, "365"]), month, mean)
      amp <- max(ma) / min(ma); peak <- as.integer(names(ma)[which.max(ma)])
    } else { amp <- NA; peak <- NA }
    wk <- if ("7" %in% colnames(S)) 100 * (mean(exp(S[weekend, "7"])) / mean(exp(S[!weekend, "7"])) - 1) else NA
    # classic tests on the daily values (as commonly done; independence assumed)
    mu <- mean(v[obs])
    b_cl <- .sen(t_year[obs], v[obs])
    mk_cl <- .mk(t_year[obs], v[obs], FALSE)
    kw <- tryCatch(stats::kruskal.test(v[obs], factor(month[obs]))$p.value, error = function(e) NA)
    wx <- tryCatch(stats::wilcox.test(v[obs & !weekend], v[obs & weekend])$p.value, error = function(e) NA)
    pct <- function(z) 100 * (exp(z) - 1)
    row <- data.frame(factor = f, days = sum(obs), interval_days = step_d,
                      pct_filled = if (sparse) NA else round(100 * mean(!obs), 1), mean = mu,
                      trend_pct_yr = pct(r$slope), trend_lo = pct(r$ci["lo"]), trend_hi = pct(r$ci["hi"]),
                      mk_p = r$mk["p"], n_eff = r$mk["n_eff"],
                      direction = ifelse(r$mk["p"] < 0.05, ifelse(r$slope > 0, "increasing", "decreasing"), "not significant"),
                      strength_annual = 100 * st_a, strength_weekly = 100 * st_w,
                      annual_ratio = amp, peak_month = peak, weekend_effect_pct = wk,
                      classic_sen_pct_yr = 100 * b_cl / mu, classic_mk_p = mk_cl["p"],
                      kruskal_month_p = kw, wilcoxon_weekend_p = wx, row.names = NULL)
    # PMF uncertainty from the bootstrap runs
    if (!is.null(bootstrap) && !is.null(model)) {
      bsl <- .tsa_bs_slopes(model, bootstrap, type, total, f, function(v2) one(v2, FALSE)$slope,
                            day, grid)
      if (length(bsl) >= 5) {
        sd_bs <- stats::sd(bsl)        # widen the block interval by the PMF spread
        cl <- r$slope - sqrt((r$slope - r$ci["lo"])^2 + (1.96 * sd_bs)^2)
        chh <- r$slope + sqrt((r$ci["hi"] - r$slope)^2 + (1.96 * sd_bs)^2)
        row$pmf_lo <- pct(stats::quantile(bsl, 0.025, names = FALSE))
        row$pmf_hi <- pct(stats::quantile(bsl, 0.975, names = FALSE))
        row$combined_lo <- pct(cl); row$combined_hi <- pct(chh)
        row$bs_runs <- length(bsl)
      }
    }
    if (length(breaks)) {
      bt <- as.numeric(format(breaks, "%Y")) + (as.numeric(format(breaks, "%j")) - 0.5) / 365.25
      row <- cbind(row, .step_test(as.numeric(r$mt), as.numeric(r$mon), bt))
    }
    rows[[f]] <- row
    decs[[f]] <- data.frame(date = grid, observed = ifelse(obs, v, NA), filled = !obs,
                            log_observed = ifelse(obs, r$ly, NA), trend = r$dec$trend,
                            annual = if ("365" %in% colnames(S)) S[, "365"] else 0,
                            weekly = if ("7" %in% colnames(S)) S[, "7"] else 0, remainder = R,
                            offset = r$off)
    if (gam) gams[[f]] <- tryCatch(.tsa_gam(grid, r$ly, obs, years, gap = if (sparse) 1.5 * step_d else 1),
                                   error = function(e) {
                                     warning("GAM trend not computed for ", f, ": ", conditionMessage(e), call. = FALSE)
                                     NULL
                                   })
  }
  if (length(skipped)) warning("Not analysed (contributions mostly zero or too few values): ",
                                paste(skipped, collapse = ", "))
  if (!length(rows)) stop("No factor could be analysed.")
  sm <- do.call(rbind, rows)
  if (!is.null(bootstrap) && !"pmf_lo" %in% names(sm)) sm$pmf_lo <- NA
  dn <- NULL
  if (cs$type == "emission" && !is.null(model)) {
    dn <- tsa_dn_check(model, sm)
    sm$peak_at_vc_peak <- dn$peak_at_vc_peak
    if (dn$flag) warning(dn$message, call. = FALSE)
  }
  structure(list(summary = sm, decomposition = decs, gam = if (gam) gams else NULL, dn_check = dn,
                 settings = list(type = cs$type, total = total, s_window = s_window, sparse = sparse,
                                 interval_days = step_d, min_per_month = min_per_month,
                                 min_coverage = min_coverage, n_boot = n_boot, years = years,
                                 breaks = breaks)),
            class = "sa_tsa")
}

# Steps at known times on monthly means (log scale): a smooth trend (natural spline, about one
# degree of freedom per two years) plus a level change at each break, so that a curved trend is
# not taken for a step (regression discontinuity); AR errors and a placebo p-value. The trend net of
# the steps is the least-squares slope of the series with the steps removed.
.step_test <- function(t, y, bt) {
  ok <- is.finite(t) & is.finite(y); t <- t[ok]; y <- y[ok]
  nb <- length(bt)
  out <- list()
  cols <- c("_pct", "_lo", "_hi", "_p", "_p_placebo")
  na_row <- function() {
    for (k in seq_len(nb)) out[paste0("step", k, cols)] <- NA_real_
    out[c("trend_net_pct_yr", "trend_net_lo", "trend_net_hi", "trend_net_p")] <- NA_real_
    as.data.frame(out)
  }
  # each break needs 12 monthly means on each side
  if (!length(t) || any(vapply(bt, function(b) min(sum(t < b), sum(t >= b)), 1) < 12)) return(na_row())
  n <- length(y)
  B <- splines::ns(t, df = max(2L, round(diff(range(t)) / 2)))
  fit_steps <- function(br) {
    D <- sapply(br, function(b) as.numeric(t >= b))
    .arima_reg(y, cbind(B, D), ncol(B) + seq_along(br))
  }
  f <- fit_steps(bt)
  if (is.null(f)) return(na_row())
  pct <- function(z) 100 * (exp(z) - 1)
  dfr <- n - ncol(B) - nb - 1 - f$p
  q <- stats::qt(0.975, dfr)
  # placebo dates: every month at least 12 months from the ends and from the true breaks
  cand <- t[t >= t[12] & t <= t[n - 11]]
  for (k in seq_len(nb)) {
    b <- f$b[k]; se <- f$se[k]
    pl <- cand[vapply(cand, function(c0) all(abs(c0 - bt) > 1), TRUE)]
    tp <- vapply(pl, function(c0) {
      g <- fit_steps(c(bt[-k], c0)); if (is.null(g)) NA_real_ else abs(g$b[nb] / g$se[nb])
    }, 1)
    tp <- tp[is.finite(tp)]
    p_pl <- if (length(tp) >= 10) (1 + sum(tp >= abs(b / se))) / (1 + length(tp)) else NA_real_
    out[paste0("step", k, cols)] <- list(pct(b), pct(b - q * se), pct(b + q * se), 2 * stats::pt(-abs(b / se), dfr), p_pl)
  }
  # trend net of the steps: linear trend of the series with the steps removed, AR errors
  D <- sapply(bt, function(b0) as.numeric(t >= b0))
  yn <- y - drop(D %*% f$b)
  g <- .arima_reg(yn, cbind(t - mean(t)), 1)
  if (is.null(g)) {
    out[c("trend_net_pct_yr", "trend_net_lo", "trend_net_hi", "trend_net_p")] <- NA_real_
  } else {
    d2 <- n - 2 - g$p; q2 <- stats::qt(0.975, d2)
    out[c("trend_net_pct_yr", "trend_net_lo", "trend_net_hi", "trend_net_p")] <-
      list(pct(g$b), pct(g$b - q2 * g$se), pct(g$b + q2 * g$se), 2 * stats::pt(-abs(g$b / g$se), d2))
  }
  as.data.frame(out)
}

# Regression with AR(p) errors (p = 0-2 by AIC), maximum likelihood; coefficients and standard
# errors of the columns j of X
.arima_reg <- function(y, X, j) {
  best <- NULL
  for (p in 0:2) {
    f <- tryCatch(suppressWarnings(stats::arima(y, order = c(p, 0, 0), xreg = X, method = "ML")),
                  error = function(e) NULL)
    if (!is.null(f) && all(is.finite(diag(f$var.coef))) && (is.null(best) || f$aic < best$aic)) { best <- f; best$p <- p }
  }
  if (is.null(best)) return(NULL)
  k <- length(best$coef) - ncol(X) + j
  list(b = unname(best$coef[k]), se = unname(sqrt(diag(best$var.coef)[k])), p = best$p)
}

# Trend slopes with the contributions refitted to the profiles of each bootstrap run
.tsa_bs_slopes <- function(model, bootstrap, type, total, f, slope_fun, day, grid) {
  k <- model$factors; fi <- match(f, colnames(model$W))
  V <- unname(model$V); Wt <- 1 / unname(model$U)^2
  vapply(bootstrap$runs, function(run) {
    mp <- run$mapping
    if (!all(mp$mapped) || anyDuplicated(mp$match)) return(NA_real_)
    H <- run$H[order(mp$match), , drop = FALSE]
    W <- .nmf_step_cpp(V, Wt, matrix(1, nrow(V), k), unname(H), "als-nnls", TRUE)$W
    m2 <- model; m2$W <- W; m2$H <- H
    dimnames(m2$W) <- dimnames(model$W); dimnames(m2$H) <- dimnames(model$H)
    xs <- tsa_contributions(m2, type, total)$X[, fi]
    a <- tapply(xs, day, mean); v <- rep(NA_real_, length(grid)); v[match(as.Date(names(a)), grid)] <- a
    tryCatch(slope_fun(v), error = function(e) NA_real_)
  }, 1) -> s
  s[is.finite(s)]
}

# GAM trend with AR(1) errors on the observed days
.tsa_gam <- function(grid, ly, obs, years, gap = 1) {
  if (!requireNamespace("mgcv", quietly = TRUE)) stop("The GAM trend needs the mgcv package.")
  d <- data.frame(y = ly, t = as.numeric(grid - grid[1]) / 365.25, doy = as.numeric(format(grid, "%j")),
                  dow = factor(as.POSIXlt(grid)$wday, levels = 0:6))[obs, ]
  d$ar_start <- c(TRUE, diff(which(obs)) > gap)
  k <- max(5L, min(40L, round(2 * years) + 3L))
  form <- y ~ s(t, k = k) + s(doy, bs = "cc", k = 12) + dow
  kn <- list(doy = c(0.5, 366.5))
  m0 <- mgcv::bam(form, data = d, knots = kn, discrete = TRUE)
  rho <- stats::acf(stats::residuals(m0), lag.max = 1, plot = FALSE)$acf[2]
  m <- mgcv::bam(form, data = d, knots = kn, discrete = TRUE, rho = rho, AR.start = d$ar_start)
  nd <- data.frame(t = seq(min(d$t), max(d$t), length.out = 400), doy = 183, dow = factor(3, levels = 0:6))
  X <- stats::predict(m, nd, type = "lpmatrix")
  ti <- grep("^s\\(t\\)", colnames(X))
  b <- stats::coef(m)[ti]; Vb <- m$Vp[ti, ti]
  fit <- drop(X[, ti] %*% b); se <- sqrt(rowSums((X[, ti] %*% Vb) * X[, ti]))
  eps <- 1e-3
  X2 <- stats::predict(m, transform(nd, t = t + eps), type = "lpmatrix")[, ti]
  Dm <- (X2 - X[, ti]) / eps
  dv <- drop(Dm %*% b); dse <- sqrt(rowSums((Dm %*% Vb) * Dm))
  base <- mean(fit)
  data.frame(date = grid[1] + round(nd$t * 365.25), level = exp(fit - base), lo = exp(fit - base - 1.96 * se),
             hi = exp(fit - base + 1.96 * se), rate_pct_yr = 100 * (exp(dv) - 1),
             rate_lo = 100 * (exp(dv - 1.96 * dse) - 1), rate_hi = 100 * (exp(dv + 1.96 * dse) - 1),
             changing = abs(dv) > 1.96 * dse, rho = rho)
}

#' Check of the dilution-removed seasonality (DN-PMF)
#'
#' In DN-PMF the contributions without dilution are the ambient contributions multiplied
#' by the normalized ventilation coefficient (VC). On a log scale their trend is the
#' ambient trend plus the VC trend, and their annual cycle is the ambient cycle times the
#' VC cycle. Where the VC has a strong annual cycle, or where most factors end up peaking
#' in the month of maximum VC, the dilution-removed seasonality mainly reflects the VC
#' cycle (and its errors) rather than the emissions, and should not be interpreted as an
#' emission cycle.
#' @param model A dispersion-normalized \code{sa_model}.
#' @param summary Optional \code{summary} of an \code{sa_tsa} on that model (for the
#'   factors' peak months).
#' @param amp_max VC annual cycle (ratio of the highest to the lowest monthly mean) above
#'   which the seasonality is flagged.
#' @param alpha The seasonality is also flagged when more factors peak within one month of
#'   the VC peak than expected by chance (one month in four): one-sided binomial test at
#'   this level.
#' @return A list: \code{vc_amplitude}, \code{vc_peak_month}, \code{vc_trend_pct_yr} (added
#'   to every factor's trend by the normalization), \code{peak_at_vc_peak} (by factor),
#'   \code{share_at_vc_peak}, \code{p_share} (binomial test against chance), \code{flag} and
#'   \code{message}.
#' @references Dai Q. et al. (2020) Environ. Sci. Technol. 54, 9917-9927.
#' @export
tsa_dn_check <- function(model, summary = NULL, amp_max = 3, alpha = 0.05) {
  if (!is_dn(model)) stop("The model is not dispersion normalized.")
  ids <- rownames(model$W)
  time <- parse_sample_dates(ids)
  f <- model$dn[ids]
  ok <- is.finite(f) & f > 0 & !is.na(time)
  lf <- log(f[ok]); tm <- time[ok]
  mo <- as.integer(format(tm, "%m"))
  clim <- tapply(lf, factor(mo, levels = 1:12), mean)
  amp <- if (anyNA(clim)) NA_real_ else exp(max(clim) - min(clim))
  pk <- if (anyNA(clim)) NA_integer_ else as.integer(which.max(clim))
  ym <- format(tm, "%Y-%m")
  an <- tapply(lf - clim[mo], ym, mean)                       # deseasonalized monthly means
  ty <- as.numeric(as.Date(paste0(names(an), "-15"))) / 365.25
  tr <- 100 * (exp(.sen(ty, as.numeric(an))) - 1)
  near <- NULL; share <- NA_real_
  if (!is.null(summary) && is.finite(pk)) {
    d <- abs(summary$peak_month - pk); d <- pmin(d, 12 - d)
    near <- stats::setNames(!is.na(d) & d <= 1, summary$factor)
    share <- mean(near)
  }
  p_share <- if (length(near)) stats::pbinom(sum(near) - 1, length(near), 3 / 12, lower.tail = FALSE) else NA_real_
  flag <- isTRUE(amp > amp_max) || isTRUE(p_share < alpha)
  msg <- sprintf("DN-PMF: VC annual cycle max/min %.1f (peak in %s), VC trend %+.1f%%/yr", amp, month.abb[pk], tr)
  if (is.finite(share)) msg <- sprintf("%s, %d of %d factors peak within one month of the VC peak", msg, sum(near), length(near))
  msg <- paste0(msg, ".")
  if (flag) msg <- paste(msg, "The dilution-removed seasonality mainly reflects the VC cycle:",
                         "do not read it as an emission cycle. Trends are the ambient trends plus the VC trend.")
  list(vc_amplitude = amp, vc_peak_month = pk, vc_trend_pct_yr = tr, peak_at_vc_peak = near,
       share_at_vc_peak = share, p_share = p_share, flag = flag, message = msg)
}

#' @export
print.sa_tsa <- function(x, ...) {
  s <- x$summary
  cat("Time-series analysis of", nrow(s), "factor(s),", x$settings$type, "contributions,",
      round(x$settings$years, 1), "years\n\n")
  show <- data.frame(factor = s$factor,
                     trend = sprintf("%+.2f%%/yr [%+.2f, %+.2f]", s$trend_pct_yr, s$trend_lo, s$trend_hi),
                     MK_p = signif(s$mk_p, 2), annual = sprintf("%.0f%%", s$strength_annual),
                     weekly = sprintf("%.0f%%", s$strength_weekly),
                     weekend = sprintf("%+.0f%%", s$weekend_effect_pct))
  print(show, row.names = FALSE)
  cat("\nTrend: Sen's slope of deseasonalized monthly means (log scale), block-bootstrap 95% CI,\n",
      "Mann-Kendall corrected for autocorrelation. annual/weekly: seasonal strength.\n", sep = "")
  br <- x$settings$breaks
  if (length(br)) {
    cat("\nSteps at known dates (smooth trend + step on deseasonalized monthly means, AR errors; 95% CI, placebo p):\n")
    st <- data.frame(factor = s$factor)
    for (k in seq_along(br))
      st[[format(br[k])]] <- sprintf("%+.0f%% [%+.0f, %+.0f] p=%s", s[[paste0("step", k, "_pct")]],
                                     s[[paste0("step", k, "_lo")]], s[[paste0("step", k, "_hi")]],
                                     signif(s[[paste0("step", k, "_p_placebo")]], 2))
    st$trend_net <- sprintf("%+.2f%%/yr p=%s", s$trend_net_pct_yr, signif(s$trend_net_p, 2))
    print(st, row.names = FALSE)
  }
  if (!is.null(x$dn_check)) cat("\n", x$dn_check$message, "\n", sep = "")
  invisible(x)
}

#' Plots of a time-series analysis
#'
#' @param x An \code{sa_tsa} object.
#' @param factor Factor to show.
#' @param type \code{"decomposition"}: observed series (log scale) with trend, annual and
#'   weekly cycles and remainder; \code{"trend"}: GAM trend (relative level, 1 = mean) with
#'   its interval, periods of significant change highlighted, and the Sen trend line;
#'   \code{"cycles"}: annual (by month) and weekly (by day) cycles as \% of the mean level;
#'   \code{"summary"}: trends of all factors with intervals.
#' @return A ggplot object.
#' @export
plot_tsa <- function(x, factor = NULL, type = c("decomposition", "trend", "cycles", "summary")) {
  type <- match.arg(type)
  if (is.null(factor)) factor <- x$summary$factor[1]
  if (type == "summary") {
    s <- x$summary; s$factor <- base::factor(s$factor, levels = rev(s$factor))
    s$sig <- ifelse(s$mk_p < 0.05, "p < 0.05", "not significant")
    p <- ggplot2::ggplot(s, ggplot2::aes(.data$trend_pct_yr, .data$factor)) +
      ggplot2::geom_vline(xintercept = 0, colour = "grey60")
    if ("combined_lo" %in% names(s))
      p <- p + ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$combined_lo, xmax = .data$combined_hi),
                                       width = 0, orientation = "y", linewidth = 3, colour = "#d6e4f5")
    return(p + ggplot2::geom_errorbar(ggplot2::aes(xmin = .data$trend_lo, xmax = .data$trend_hi), width = 0.2, orientation = "y",
                                       colour = "#2a78d6") +
             ggplot2::geom_point(ggplot2::aes(shape = .data$sig), size = 2.6, colour = "#2a78d6") +
             ggplot2::scale_shape_manual(values = c("p < 0.05" = 16, "not significant" = 1), name = NULL) +
             ggplot2::labs(x = "Trend (% per year)", y = NULL,
                           caption = if ("combined_lo" %in% names(s)) "Light band: interval including the PMF (bootstrap) uncertainty" else NULL) +
             theme_unde())
  }
  d <- x$decomposition[[factor]]
  if (type == "cycles") {
    m <- tapply(exp(d$annual), as.integer(format(d$date, "%m")), mean)
    wd <- as.POSIXlt(d$date)$wday; w <- tapply(exp(d$weekly), factor(wd, levels = c(1:6, 0)), mean)
    days <- c("Mon", "Tue", "Wed", "Thu", "Fri", "Sat", "Sun")
    cy <- rbind(data.frame(panel = "Annual cycle", x = month.abb[as.integer(names(m))], pos = seq_along(m),
                           value = 100 * (m / mean(m) - 1)),
                data.frame(panel = "Weekly cycle", x = days, pos = seq_along(w), value = 100 * (w / mean(w) - 1)))
    cy$x <- base::factor(cy$x, levels = c(month.abb, days))
    return(ggplot2::ggplot(cy, ggplot2::aes(.data$x, .data$value)) +
             ggplot2::geom_hline(yintercept = 0, colour = "grey60") +
             ggplot2::geom_col(fill = "#2a78d6", width = 0.7) +
             ggplot2::facet_wrap(~panel, scales = "free_x") +
             ggplot2::labs(x = NULL, y = "% of the mean level", title = factor) + theme_unde())
  }
  if (type == "decomposition") {
    long <- rbind(data.frame(date = d$date, panel = "Observed (log)", value = d$log_observed),
                  data.frame(date = d$date, panel = "Trend", value = d$trend),
                  data.frame(date = d$date, panel = "Annual cycle", value = d$annual),
                  data.frame(date = d$date, panel = "Weekly cycle", value = d$weekly),
                  data.frame(date = d$date, panel = "Remainder", value = ifelse(d$filled, NA, d$remainder)))
    long$panel <- base::factor(long$panel, levels = c("Observed (log)", "Trend", "Annual cycle", "Weekly cycle", "Remainder"))
    tr <- data.frame(date = d$date, panel = base::factor("Observed (log)", levels = levels(long$panel)), value = d$trend)
    sparse <- isTRUE(x$settings$sparse)
    if (sparse) {                    # the weekly cycle is shown by type = "cycles"
      long <- long[long$panel != "Weekly cycle", ]; long$panel <- droplevels(long$panel)
    }
    pts <- if (sparse) long[long$panel %in% c("Observed (log)", "Remainder"), ] else long[0, ]
    lin <- if (sparse) long[!long$panel %in% c("Observed (log)", "Remainder"), ] else long
    return(ggplot2::ggplot(lin, ggplot2::aes(.data$date, .data$value)) +
             ggplot2::geom_line(colour = "#7a8794", linewidth = 0.25, na.rm = TRUE) +
             ggplot2::geom_point(data = pts, colour = "#7a8794", size = 0.5, na.rm = TRUE) +
             ggplot2::geom_line(data = tr, colour = "#2a78d6", linewidth = 0.8) +
             ggplot2::facet_grid(panel ~ ., scales = "free_y", switch = "y") +
             ggplot2::labs(x = NULL, y = NULL, title = factor) + theme_unde() +
             ggplot2::theme(strip.placement = "outside"))
  }
  g <- x$gam[[factor]]
  if (is.null(g)) stop("GAM trend not available for this factor: use sa_tsa(..., gam = TRUE); see the warnings if it failed.")
  ch <- g$changing
  runs <- rle(ch); ends <- cumsum(runs$lengths); starts <- ends - runs$lengths + 1
  bands <- data.frame(xmin = g$date[starts], xmax = g$date[ends])[runs$values, , drop = FALSE]
  ggplot2::ggplot(g, ggplot2::aes(.data$date, .data$level)) +
    (if (nrow(bands)) ggplot2::geom_rect(data = bands, ggplot2::aes(xmin = .data$xmin, xmax = .data$xmax),
                                         ymin = -Inf, ymax = Inf, inherit.aes = FALSE, fill = "#fdf0d5")) +
    ggplot2::geom_hline(yintercept = 1, colour = "grey60") +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), fill = "#2a78d6", alpha = 0.18) +
    ggplot2::geom_line(colour = "#2a78d6", linewidth = 0.9) +
    ggplot2::labs(x = NULL, y = "Level relative to the mean", title = factor,
                  subtitle = "GAM trend with AR(1) errors, 95% interval; shaded: significant change") +
    theme_unde()
}
