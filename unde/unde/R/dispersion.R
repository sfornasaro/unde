# Dispersion normalized PMF (DN-PMF; Dai et al. 2020, Environ. Sci. Technol. 54, 9917-9927).

#' Ventilation coefficient
#'
#' @param mlh Mixing layer (planetary boundary layer) height, m.
#' @param ws Wind speed, m/s.
#' @return VC = mlh x ws (m2/s).
#' @export
ventilation_coefficient <- function(mlh, ws) mlh * ws

#' Download mixing layer height and wind speed from Open-Meteo (ERA5)
#'
#' Hourly boundary layer height and 10 m wind speed of the ERA5 reanalysis from the
#' Open-Meteo historical weather API (no key needed; data licensed CC BY 4.0, cite
#' "Weather data by Open-Meteo.com" and ERA5 (Hersbach et al. 2020)). Needs an internet
#' connection and the \pkg{jsonlite} package. Requests are split by year.
#' @param latitude,longitude Coordinates of the site (decimal degrees).
#' @param start,end First and last day (Date or "YYYY-MM-DD").
#' @param timezone Time zone of the returned times: \code{"auto"} (local time of the
#'   site, the usual choice for monitoring data) or e.g. \code{"GMT"}.
#' @param file Optional csv file where the data are also written.
#' @param model Open-Meteo model: \code{"era5"} (default) keeps the whole series on the
#'   ERA5 reanalysis (0.25 degrees). The API default (\code{"best_match"}) switches to the
#'   ECMWF IFS analysis at 9 km from 2017: a step change in the boundary layer height that,
#'   in complex terrain, doubled the mean ventilation coefficient from one year to the next
#'   and created spurious trends in DN-PMF contributions. Use a single model for trends.
#' @return A data frame: \code{time} (POSIXct, clock time of the chosen time zone stored
#'   as UTC), \code{mlh} (m), \code{ws} (m/s), \code{vc} (m2/s).
#' @export
download_meteo <- function(latitude, longitude, start, end, timezone = "auto", file = NULL,
                           model = "era5") {
  if (!requireNamespace("jsonlite", quietly = TRUE)) stop("Package 'jsonlite' is needed.")
  start <- as.Date(start); end <- as.Date(end)
  yrs <- seq(as.integer(format(start, "%Y")), as.integer(format(end, "%Y")))
  out <- lapply(yrs, function(y) {
    s <- max(start, as.Date(sprintf("%d-01-01", y))); e <- min(end, as.Date(sprintf("%d-12-31", y)))
    url <- sprintf(paste0("https://archive-api.open-meteo.com/v1/archive?latitude=%.4f&longitude=%.4f",
                          "&start_date=%s&end_date=%s&hourly=boundary_layer_height,wind_speed_10m",
                          "&wind_speed_unit=ms&timezone=%s%s"), latitude, longitude, s, e,
                   utils::URLencode(timezone, reserved = TRUE),
                   if (is.null(model) || model %in% c("", "best_match")) "" else paste0("&models=", model))
    js <- tryCatch(jsonlite::fromJSON(url), error = function(err)
      stop("Open-Meteo download failed (", conditionMessage(err), "). Check the internet connection.", call. = FALSE))
    if (!is.null(js$error) && isTRUE(js$error)) stop("Open-Meteo: ", js$reason, call. = FALSE)
    h <- js$hourly
    if (is.null(h$boundary_layer_height)) stop("Open-Meteo did not return the boundary layer height.", call. = FALSE)
    data.frame(time = as.POSIXct(h$time, format = "%Y-%m-%dT%H:%M", tz = "UTC"),
               mlh = as.numeric(h$boundary_layer_height), ws = as.numeric(h$wind_speed_10m))
  })
  d <- do.call(rbind, out)
  d$vc <- ventilation_coefficient(d$mlh, d$ws)
  attr(d, "source") <- sprintf("Open-Meteo (%s), lat %.4f lon %.4f, time zone %s", model %||% "best_match",
                               latitude, longitude, timezone)
  if (!is.null(file)) {
    out <- d; out$time <- format(d$time, "%Y-%m-%d %H:%M")
    utils::write.csv(out, file, row.names = FALSE)
  }
  d
}

#' Ventilation coefficient of each sample
#'
#' Averages the (hourly) ventilation coefficient over the sampling period of each
#' sample, from its start time to the start of the next one (the median sampling
#' interval for the last one). With meteorological data at the same or coarser resolution
#' than the samples, the value of the period that contains the sample start is used.
#' @param sample_time Start times of the samples (POSIXct).
#' @param met_time Times of the meteorological data (POSIXct, same clock as the samples).
#' @param vc Ventilation coefficient at \code{met_time}.
#' @return A data frame: sample time, vc (NA when no meteorological value falls in the
#'   sampling period), n (number of meteorological values averaged).
#' @export
sample_vc <- function(sample_time, met_time, vc) {
  ok <- is.finite(vc) & !is.na(met_time)
  met_time <- met_time[ok]; vc <- vc[ok]
  o <- order(met_time); mt <- as.numeric(met_time[o]); v <- vc[o]
  st <- as.numeric(sample_time)
  dt <- stats::median(diff(sort(unique(st))))
  if (!is.finite(dt)) dt <- 3600
  met_step <- stats::median(diff(mt))
  if (!is.finite(met_step)) met_step <- 3600
  if (dt <= met_step) {
    i <- findInterval(st, mt)
    i[i == 0] <- NA
    hit <- !is.na(i) & (st - mt[pmax(i, 1)]) < met_step
    val <- ifelse(hit, v[pmax(i, 1)], NA)
    return(data.frame(time = sample_time, vc = val, n = as.integer(hit)))
  }
  cs <- c(0, cumsum(v))
  so <- order(st); end <- st
  end[so] <- c(st[so][-1], utils::tail(st[so], 1) + dt)
  end <- pmin(end, st + 1.5 * dt)                       # gaps: one interval at most
  a <- findInterval(st - 1e-6, mt) + 1L; b <- findInterval(end - 1e-6, mt)
  n <- pmax(b - a + 1L, 0L)
  val <- ifelse(n > 0, (cs[b + 1L] - cs[a]) / pmax(n, 1L), NA)
  data.frame(time = sample_time, vc = val, n = n)
}

#' Dispersion normalization of the data (DN-PMF)
#'
#' Multiplies concentrations and uncertainties of each sample by VC / mean(VC), the
#' ventilation coefficient of the sample relative to its mean (Dai et al. 2020), to reduce
#' the variations due to dilution. The factorization then works on the normalized data;
#' the contributions can be converted back to ambient concentrations
#' (\code{\link{ambient_contributions}}). S/N ratios do not change.
#' @param data An \code{sa_data}.
#' @param vc Ventilation coefficients: named by sample (the row names of the data) or in
#'   the order of the samples.
#' @return The normalized \code{sa_data}, with \code{dn} (factor of each sample) and
#'   \code{dn_vc} (ventilation coefficients).
#' @references Dai Q. et al. (2020) Dispersion normalized PMF provides insights into the
#'   significant changes in source contributions to PM2.5 after the COVID-19 outbreak.
#'   Environ. Sci. Technol. 54, 9917-9927.
#' @export
sa_dispersion_normalize <- function(data, vc) {
  stopifnot(inherits(data, "sa_data"))
  if (!is.null(data$dn)) stop("The data are already dispersion normalized.")
  ids <- rownames(data$conc)
  if (!is.null(names(vc))) vc <- vc[ids] else if (length(vc) != length(ids)) stop("vc must have one value per sample.")
  bad <- !is.finite(vc) | vc <= 0
  if (any(bad)) stop(sprintf("Ventilation coefficient missing or not positive for %d samples (first: %s).",
                             sum(bad), paste(utils::head(ids[bad], 3), collapse = ", ")), call. = FALSE)
  f <- vc / mean(vc)
  names(f) <- ids; names(vc) <- ids
  data$conc <- data$conc * f
  data$unc <- data$unc * f
  cats <- data$metrics$Category
  data$metrics <- .species_metrics(data$conc, data$unc)
  data$metrics$Category <- cats
  data$dn <- f
  data$dn_vc <- vc
  data
}

#' Contributions in ambient units (DN-PMF)
#'
#' For a model fitted on dispersion normalized data, divides each sample's contributions
#' by its normalization factor, so that \code{W H} reproduces the measured (ambient)
#' concentrations. For other models returns the contributions unchanged.
#' @param model An \code{sa_model}.
#' @param scale \code{"ambient"} or \code{"normalized"}.
#' @export
ambient_contributions <- function(model, scale = c("ambient", "normalized")) {
  scale <- match.arg(scale)
  if (scale == "normalized" || is.null(model$dn)) return(model$W)
  f <- model$dn[rownames(model$W)]
  if (anyNA(f)) stop("Normalization factors missing for some samples.")
  model$W / f
}

#' Is the model fitted on dispersion normalized data?
#' @param model An \code{sa_model}.
#' @export
is_dn <- function(model) !is.null(model$dn)
