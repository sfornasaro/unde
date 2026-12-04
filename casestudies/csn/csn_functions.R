# Functions of the CSN case study (sourced by run_csn.R)

`%||%` <- function(a, b) if (is.null(a)) b else a

default_config <- function() list(
  years = c(2010, 2019),      # 2010+: after the CSN carbon method change (IMPROVE_A, 2007-2009);
                              # up to 2019: before the COVID-19 period (run it separately if wanted)
  factors = 4:10,             # numbers of factors explored
  runs = 20, max_iter = 20000, bs_n = 100, cores = max(1L, parallel::detectCores() - 1L),
  min_coverage = 0.75,        # species (and PM2.5 mass): minimum share of sample days with a valid value
  min_species_day = 0.75,     # sample days: minimum share of the selected species present
  sn_bad = 0.5, sn_weak = 1,  # S/N thresholds (EPA PMF 5.0 guide)
  bdl_weak = 0.5,             # species with more than 50% of values below MDL: weak
  evls_sigma = "disp",        # PMF-EVLS profile uncertainty ("disp", "bsdisp", "bs")
  factors_override = NULL,    # named vector site = number of factors, to replace the index choice
  # key tracers kept at least as weak even with low S/N (residual oil: V, Ni)
  force_weak = c("Vanadium", "Nickel"),
  # duplicates of better-measured species, excluded: S (XRF) = sulfate/3; Na (XRF) = Na+ (IC)
  force_bad = c("Sulfur", "Sodium"),
  # species with a network-wide step at the 2015 laboratory change (check_steps_species.R) that
  # would otherwise be strong: demoted to weak with the option --lab-weak (bad ones stay bad)
  lab_weak = NULL,
  # harmonized uncertainties across the laboratory change (option --harmonize): one MDL per
  # species for the whole period, the larger of the median MDLs before and after the break,
  # used for censoring and uncertainty, and one relative analytical uncertainty per species
  # (median of reported uncertainty / value above 3 MDL), so that the weights of the fit do not
  # change at the break (censoring at the highest detection limit, Helsel 2012)
  harmonize = FALSE,
  # species whose measured values (not only their MDL) change stepwise at the laboratory change
  # at most sites (check_steps_species.R on harmonized data): excluded with the option --lab-bad
  lab_bad = NULL,
  # concentration corrections of Kaur et al. (2024, Aerosol Sci. Technol. 58:1318, Table S5),
  # from collocated IMPROVE sites: ions of the DRI period (2015-11-20 to 2018-09-30) and EC of
  # the Sunset period (from 2018-10-01); option --kaur
  kaur = FALSE,
  # known level changes tested as steps in the trends: CSN laboratory change (UC Davis; elements
  # and ions from samples of 2015-11-20, carbon from 2016-01-01; EPA data advisory, 2022)
  # second date: ions back from the DRI laboratory, carbon to Sunset analyzers, XRF protocol
  # (2018-10-01; Kaur et al. 2024, Zhang et al. 2025)
  breaks = c("2015-11-20", "2018-10-01"),
  # elements whose MDL rose by 2x or more in 2016 at all sites (check_mdl.R); a factor holding
  # at least 40% of one of them is marked as exposed to the step
  mdl_step_elements = c("Barium", "Bromine", "Calcium", "Copper", "Iron", "Lead", "Manganese",
                        "Selenium", "Strontium")
)

log_msg <- function(dir, ...) {
  m <- paste0(format(Sys.time(), "%Y-%m-%d %H:%M"), "  ", paste0(...))
  cat(m, "\n"); cat(m, "\n", file = file.path(dir, "log.txt"), append = TRUE)
}

norm_code <- function(x) gsub("[^0-9]", "", as.character(x))

# ---- download ----------------------------------------------------------------

fetch <- function(url, dest) {
  if (file.exists(dest) && file.size(dest) > 1000) return(dest)
  cat("Downloading", basename(dest), "...\n")
  old <- options(timeout = max(3600, getOption("timeout"))); on.exit(options(old))
  utils::download.file(url, dest, mode = "wb", quiet = FALSE)
  dest
}

fed_files <- function(years) {
  blocks <- c("2000_2004", "2005_2009", "2010_2014", "2015_2019", "2020_2024")
  b0 <- as.numeric(substr(blocks, 1, 4)); b1 <- as.numeric(substr(blocks, 6, 9))
  sel <- blocks[b1 >= years[1] & b0 <= years[2]]
  extra <- if (years[2] >= 2025) as.character(2025:years[2]) else character(0)
  c(sel, extra)
}

fed_path <- function(block, data_dir)
  fetch(sprintf("https://vibe.cira.colostate.edu/data/export/EPACSN/EPACSN_%s.txt.zip", block),
        file.path(data_dir, sprintf("EPACSN_%s.txt.zip", block)))

# Reads the FED files; with sites, only their lines are kept (filtered while unzipping)
read_fed <- function(cfg, data_dir, sites = NULL, select = NULL) {
  out <- lapply(fed_files(cfg$years), function(b) {
    f <- fed_path(b, data_dir)
    inner <- utils::unzip(f, list = TRUE)$Name[1]
    cmd <- sprintf("unzip -p '%s' '%s'", f, inner)
    hdr <- names(fread(cmd = cmd, sep = "|", nrows = 0))
    if (!is.null(sites)) {
      # site codes may be written with or without separators: match on the digits
      pat <- paste(norm_code(sites), collapse = "|")
      cmd <- sprintf("%s | awk -F'|' 'NR==1 {print; next} {s=$1; gsub(/[^0-9]/, \"\", s); if (s ~ /^(%s)$/) print}'",
                     cmd, pat)
    }
    x <- fread(cmd = cmd, sep = "|", header = TRUE, select = select, colClasses = list(character = "SiteCode"),
               showProgress = FALSE)
    if (!"SiteCode" %in% names(x) && length(hdr)) setnames(x, names(x), hdr[seq_along(names(x))])
    x
  })
  x <- rbindlist(out, fill = TRUE)
  x[, site := norm_code(SiteCode)]
  x[, date := as.Date(substr(FactDate, 1, 10))]
  x[date >= as.Date(paste0(cfg$years[1], "-01-01")) & date <= as.Date(paste0(cfg$years[2], "-12-31"))]
}

# Site and parameter metadata from EPA AirData daily speciation files
airdata_spec <- function(year, data_dir) {
  f <- fetch(sprintf("https://aqs.epa.gov/aqsweb/airdata/daily_SPEC_%d.zip", year),
             file.path(data_dir, sprintf("daily_SPEC_%d.zip", year)))
  fread(cmd = sprintf("unzip -p '%s'", f), showProgress = FALSE,
        select = c("State Code", "County Code", "Site Num", "Parameter Code", "Parameter Name",
                   "Latitude", "Longitude", "Local Site Name", "City Name", "State Name", "Units of Measure"))
}

site_meta <- function(cfg, data_dir) {
  cache <- file.path(data_dir, sprintf("meta_%d_%d.rds", cfg$years[1], cfg$years[2]))
  if (file.exists(cache)) return(readRDS(cache))
  a <- rbindlist(lapply(unique(c(cfg$years[2], cfg$years[1])), airdata_spec, data_dir = data_dir))
  a[, site := sprintf("%02d%03d%04d", as.integer(`State Code`), as.integer(`County Code`), as.integer(`Site Num`))]
  m <- unique(a[, .(site, name = `Local Site Name`, city = `City Name`, state = `State Name`,
                    lat = Latitude, lon = Longitude)], by = "site")
  p <- unique(a[, .(param = as.character(`Parameter Code`), param_name = `Parameter Name`,
                    units = `Units of Measure`)], by = "param")
  attr(m, "params") <- p
  saveRDS(m, cache); m
}

list_sites <- function(cfg, data_dir) {
  x <- read_fed(cfg, data_dir, select = c("SiteCode", "FactDate", "AQSParamCode", "Status"))
  x <- x[substr(Status, 1, 1) == "V"]
  days <- as.numeric(diff(as.Date(paste0(cfg$years, c("-01-01", "-12-31"))))) / 3
  st <- x[, .(n_days = uniqueN(date), n_params = uniqueN(AQSParamCode),
              first = min(date), last = max(date)), by = site]
  st[, coverage_pct := round(100 * n_days / days)]
  meta <- site_meta(cfg, data_dir)
  st <- merge(st, meta, by = "site", all.x = TRUE)
  if (all(is.na(st$name))) warning("Site codes of the FED and AirData files did not match: check the SiteCode format.")
  st[order(-n_days)]
}

read_csn <- function(sites, cfg, data_dir) {
  x <- read_fed(cfg, data_dir, sites = sites)
  if (!nrow(x)) stop("No data for these sites: check the codes against csn_sites.csv.")
  x[, param := as.character(AQSParamCode)]
  x
}

# ---- preparation ---------------------------------------------------------------

# Parameters not used as species: carbon fractions and alternative carbon methods,
# sampler and meteorological channels, counts
exclude_pattern <- paste(c("OC[1-4]", "EC[1-3]", "OP ", "OP PM", "Pyrolyzed", "Optical", "TOT\\b",
                           "Black Carbon", "Volume", "Flow", "Temperature", "Pressure", "Count",
                           "Humidity", "Wind", "Total Carbon", "Elapsed", "Mass Loading"), collapse = "|")

prepare_site <- function(x, params, cfg, out) {
  for (v in c("FactValue", "Unc", "MDL")) if (v %in% names(x)) set(x, j = v, value = suppressWarnings(as.numeric(x[[v]])))
  x <- x[substr(Status, 1, 1) == "V" & is.finite(FactValue)]
  if (!nrow(x)) stop("no valid values for this site")
  # one sampler (POC) per parameter: the one with most values
  best_poc <- x[, .N, by = .(param, POC)][order(param, -N)][, .SD[1], by = param]
  x <- x[best_poc, on = .(param, POC)][, N := NULL]
  x <- merge(x, params, by = "param", all.x = TRUE)
  # parameters without a name in the EPA tables are not used (except PM2.5 mass)
  x <- x[!is.na(param_name) | param %in% c("88502", "88101")]
  x[is.na(param_name), param_name := paste0("PM2.5 Mass (", param, ")")]
  x <- x[!grepl(exclude_pattern, param_name, ignore.case = TRUE)]
  # total mass: PM2.5 mass (88502 speciation-network mass, 88101 FRM) when it covers enough
  # days; reconstructed mass and other mass fractions are never used as species
  x <- x[!grepl("Reconstructed|Soil", param_name)]
  ndays0 <- uniqueN(x$date)
  tot <- x[param %in% c("88502", "88101") | (grepl("PM2.5", param_name) & grepl("Mass", param_name)),
           .(coverage = uniqueN(date) / ndays0), by = .(param, param_name)][order(-coverage)]
  total <- if (nrow(tot) && tot$coverage[1] >= cfg$min_coverage) tot$param_name[1] else NULL
  if (nrow(tot)) {
    log_msg(out, sprintf("PM2.5 mass: %s (%.0f%% of days)%s", tot$param_name[1], 100 * tot$coverage[1],
                         if (is.null(total)) " - too few: no total variable, contributions as sum of species" else ""))
    x <- x[!(param_name %in% setdiff(tot$param_name, total))]
  }
  ndays <- uniqueN(x$date)
  cover <- x[, .(coverage = uniqueN(date) / ndays), by = param_name]
  info <- unique(x[, intersect(c("param_name", "param", "Units", "units"), names(x)), with = FALSE], by = "param_name")
  fwrite(merge(cover, info, by = "param_name")[order(-coverage)],
         file.path(out, "parameters_coverage.csv"))
  keep <- cover[coverage >= cfg$min_coverage, param_name]
  x <- x[param_name %in% keep]
  # names: short and unique
  pn <- sort(unique(x$param_name))
  short <- gsub("\\s+", " ", trimws(gsub("\\bPM2\\.5\\b|\\bPm2\\.5\\b|\\bLC\\b|\\bTOR\\b|CSN_Rev|Unadjusted|\\s*\\(.*\\)", "", pn)))
  short[short == ""] <- pn[short == ""]
  short <- make.unique(short, sep = "_")
  if (!is.null(total) && total %in% pn) { short[pn == total] <- "PM2.5"; total <- "PM2.5" } else total <- NULL
  x[, species := short[match(param_name, pn)]]
  if (isTRUE(cfg$kaur)) x <- kaur_correct(x, out)
  # uncertainty: below MDL -> MDL/2 with 5/6 MDL (Polissar et al. 1998); otherwise the
  # reported uncertainty plus one third of the MDL; without a reported uncertainty, 10% + MDL/3
  x[, mdl := fifelse(is.finite(MDL) & MDL > 0, MDL, NA_real_)]
  if (isTRUE(cfg$harmonize) && length(cfg$breaks)) {
    brk <- sort(as.Date(cfg$breaks))
    x[, period := findInterval(date, brk)]
    hm <- x[, .(m = stats::median(mdl, na.rm = TRUE)), by = .(species, period)][, .(mdl_h = max(m, na.rm = TRUE)), by = species]
    x[hm, mdl_h := i.mdl_h, on = "species"]
    x[!is.finite(mdl_h), mdl_h := NA_real_]
    ef <- x[is.finite(Unc) & Unc > 0 & is.finite(mdl_h) & FactValue > 3 * mdl_h,
            .(ef = stats::median(Unc / FactValue)), by = species]
    x[ef, ef := i.ef, on = "species"]
    x[!is.finite(ef), ef := 0.1]
    x[, below := is.finite(mdl_h) & FactValue < mdl_h]
    x[, conc := fifelse(below, mdl_h / 2, FactValue)]
    x[, unc := fifelse(below, 5 / 6 * mdl_h, ef * pmax(FactValue, 0) + fifelse(is.finite(mdl_h), mdl_h / 3, 0))]
    log_msg(out, "harmonized uncertainties: one MDL per species (the larger of the period medians) and one relative uncertainty per species, across ", paste(format(brk), collapse = " and "))
  } else {
    x[, below := is.finite(mdl) & FactValue < mdl]
    x[, conc := fifelse(below, mdl / 2, FactValue)]
    x[, unc := fifelse(below, 5 / 6 * mdl,
                       fifelse(is.finite(Unc) & Unc > 0, Unc, 0.1 * pmax(FactValue, 0)) + fifelse(is.finite(mdl), mdl / 3, 0))]
  }
  x[!is.finite(unc) | unc <= 0, unc := pmax(0.1 * abs(conc), 1e-4)]
  cw <- dcast(x, date ~ species, value.var = "conc", fun.aggregate = mean)
  uw <- dcast(x, date ~ species, value.var = "unc", fun.aggregate = mean)
  bdl <- x[, .(pct_below_mdl = 100 * mean(below)), by = species]
  # sample days with most species present (and the total, if any)
  sp <- setdiff(names(cw), "date")
  okd <- rowMeans(!is.na(as.matrix(cw[, ..sp]))) >= cfg$min_species_day
  if (!is.null(total) && total %in% names(cw)) okd <- okd & !is.na(cw[[total]])
  cw <- cw[okd]; uw <- uw[okd]
  id <- format(cw$date, "%Y-%m-%d")
  d <- sa_data(data.frame(Date = id, as.data.frame(cw[, ..sp]), check.names = FALSE),
               data.frame(Date = id, as.data.frame(uw[, ..sp]), check.names = FALSE), index_col = "Date")
  d <- sa_replace_missing(d)
  # species still incomplete after replacement (e.g. no value at all on the kept days)
  incomplete <- colnames(d$conc)[colSums(!is.finite(d$conc) | !is.finite(d$unc)) > 0]
  if (length(incomplete)) {
    log_msg(out, "dropped (no usable values): ", paste(incomplete, collapse = ", "))
    keep <- setdiff(colnames(d$conc), incomplete)
    d <- sa_data(data.frame(Date = rownames(d$conc), d$conc[, keep, drop = FALSE], check.names = FALSE),
                 data.frame(Date = rownames(d$conc), d$unc[, keep, drop = FALSE], check.names = FALSE),
                 index_col = "Date")
  }
  sn <- d$metrics[["S/N"]]; names(sn) <- rownames(d$metrics)
  sp_all <- colnames(d$conc)
  bad <- intersect(names(sn)[is.na(sn) | sn < cfg$sn_bad], sp_all)
  weak <- union(names(sn)[!is.na(sn) & sn >= cfg$sn_bad & sn < cfg$sn_weak],
                bdl[is.finite(pct_below_mdl) & pct_below_mdl > 100 * cfg$bdl_weak, species])
  weak <- setdiff(intersect(weak[!is.na(weak)], sp_all), bad)
  fw <- intersect(cfg$force_weak, sp_all); fb <- intersect(cfg$force_bad, sp_all)
  bad <- union(setdiff(bad, fw), fb); weak <- setdiff(union(weak, fw), fb)
  lb <- setdiff(intersect(cfg$lab_bad, sp_all), bad)
  if (length(lb)) { bad <- union(bad, lb); weak <- setdiff(weak, lb); log_msg(out, "bad (measured values step at the laboratory change): ", paste(lb, collapse = ", ")) }
  lw <- setdiff(intersect(cfg$lab_weak, sp_all), c(bad, weak))
  if (length(lw)) { weak <- union(weak, lw); log_msg(out, "weak (step at the laboratory change): ", paste(lw, collapse = ", ")) }
  if (length(fw)) log_msg(out, "kept as weak (key tracers): ", paste(fw, collapse = ", "))
  if (length(fb)) log_msg(out, "excluded (duplicates): ", paste(fb, collapse = ", "))
  if (length(bad)) d <- set_category(d, bad, "bad")
  if (length(weak)) d <- set_category(d, weak, "weak")
  if (!is.null(total) && total %in% sp_all) d <- set_total(d, total) else total <- NULL
  tab <- data.frame(species = rownames(d$metrics), category = d$metrics$Category, sn = round(sn, 2),
                    pct_below_mdl = round(bdl$pct_below_mdl[match(rownames(d$metrics), bdl$species)], 1),
                    param = pn[match(rownames(d$metrics), short)])
  fwrite(tab, file.path(out, "species.csv"))
  log_msg(out, sprintf("data: %d sample days, %d species (%d strong, %d weak, %d bad), total = %s",
                       nrow(d$conc), ncol(d$conc), sum(tab$category == "strong"), sum(tab$category == "weak"),
                       sum(tab$category == "bad"), total %||% "none"))
  list(data = d, total = total)
}

# Daily mean ventilation coefficient (local date) for DN-PMF
daily_vc <- function(meta, dates, out) {
  f <- file.path(out, "meteo.csv")
  met <- if (file.exists(f)) { m <- fread(f); m[, time := as.POSIXct(time, tz = "UTC")]; m } else
    as.data.table(download_meteo(meta$lat, meta$lon, min(dates), max(dates), timezone = "auto", file = f))
  met[, date := as.Date(format(time, "%Y-%m-%d"))]
  v <- met[, .(vc = mean(vc, na.rm = TRUE), n = sum(is.finite(vc))), by = date][n >= 18]
  v$vc[match(dates, v$date)]
}

# Labels from the species each factor explains most (share of the species total)
auto_labels <- function(model, total) {
  H <- model$H; sp <- setdiff(colnames(H), total)
  share <- sweep(H[, sp, drop = FALSE], 2, pmax(colSums(H[, sp, drop = FALSE]), 1e-12), "/")
  vapply(seq_len(nrow(H)), function(k) {
    top <- names(sort(share[k, ], decreasing = TRUE))[1:2]
    sprintf("F%d %s", k, paste(top, collapse = "/"))
  }, "")
}

# Optimal matching of the factors of b onto those of a (cosine of relative profiles)
match_to <- function(a, b, total) {
  rel <- function(H) { sp <- setdiff(colnames(H), total); H[, sp, drop = FALSE] / rowSums(H[, sp, drop = FALSE]) }
  A <- rel(a$H); B <- rel(b$H)
  S <- tcrossprod(A / sqrt(rowSums(A^2)), B / sqrt(rowSums(B^2)))
  m <- as.integer(clue::solve_LSAP(S, maximum = TRUE))
  data.frame(factor_a = seq_len(nrow(A)), factor_b = m, cosine = S[cbind(seq_len(nrow(A)), m)])
}

stage <- function(out, name, expr) {
  f <- file.path(out, paste0(name, ".rds"))
  if (file.exists(f)) return(readRDS(f))
  t0 <- Sys.time(); log_msg(out, "start ", name)
  v <- tryCatch(expr, error = function(e) { log_msg(out, "ERROR in ", name, ": ", conditionMessage(e)); NULL })
  if (!is.null(v)) { saveRDS(v, f); log_msg(out, "done ", name, " (", format(round(Sys.time() - t0, 1)), ")") }
  v
}

# ---- pipeline ------------------------------------------------------------------

run_site <- function(site, x, meta, params, cfg, out) {
  prep <- stage(out, "01_data", prepare_site(x, params, cfg, out))
  if (is.null(prep)) stop("data preparation failed (see the error above)")
  d <- prep$data; total <- prep$total
  # 1. number of factors
  ex <- stage(out, "02_explore", sa_explore_factors(d, factors = cfg$factors, runs = cfg$runs, bs_n = 50,
                                                    disp = TRUE, cv = TRUE, seed = 1, cores = cfg$cores,
                                                    max_iter = cfg$max_iter))
  if (is.null(ex)) stop("exploration of the number of factors failed")
  fi <- sa_factor_index(ex)
  fwrite(fi$index, file.path(out, "factor_index.csv")); fwrite(fi$scores, file.path(out, "factor_index_scores.csv"))
  p <- cfg$factors_override[[site]] %||% cfg$use_factors %||% fi$best
  sfx <- if (p == fi$best) "" else sprintf("_p%d", p)
  of <- function(name) file.path(out, sub("(\\.[a-z]+)$", paste0(sfx, "\\1"), name))
  log_msg(out, sprintf("factors: index best %d (%s%% of weight draws), equivalent %s; used %d",
                       fi$best, round(fi$index$pct_best[fi$index$factors == fi$best]), paste(fi$equivalent, collapse = ","), p))
  ggplot2::ggsave(file.path(out, "fig_factor_index.png"), plot_factor_index(fi, "index"), width = 7, height = 4, dpi = 200)
  ggplot2::ggsave(file.path(out, "fig_factor_lights.png"), plot_factor_index(fi, "lights"), width = 9, height = 6, dpi = 200)
  # 2. base model with p factors, error estimation
  m <- stage(out, sprintf("03_base_%d", p), {
    mm <- sa_polish(best_model(sa_batch(d, factors = p, models = cfg$runs, seed = 1, max_iter = cfg$max_iter)))
    label_factors(mm, auto_labels(mm, total))
  })
  if (is.null(m)) stop("base model failed")
  bs <- stage(out, sprintf("04_bootstrap_%d", p), sa_bootstrap(m, n = cfg$bs_n, cores = cfg$cores))
  disp <- stage(out, sprintf("05_disp_%d", p), sa_disp(m, cores = cfg$cores))
  ggplot2::ggsave(of("fig_profiles.png"), plot_profiles(m), width = 10, height = 2 + 1.5 * p, dpi = 200)
  prof <- data.frame(species = colnames(m$H), t(m$H), check.names = FALSE)
  names(prof)[-1] <- factor_labels(m); fwrite(prof, of("profiles.csv"))
  # 3. PMF-EVLS
  ev <- stage(out, sprintf("06_evls_%d", p), sa_evls(m, profile_sigma = cfg$evls_sigma, bootstrap = bs, disp = disp, total = total))
  # 4. time-series analysis of the contributions (with the PMF uncertainty from the bootstrap)
  ts_conv <- stage(out, sprintf("07_tsa_%d", p), sa_tsa(m, "mass", total = total, gam = TRUE, bootstrap = bs))
  # 5. DN-PMF: same number of factors on dispersion-normalized data
  dates <- as.Date(rownames(d$conc))
  vc <- stage(out, "08_vc", daily_vc(meta, dates, out))
  mdn <- NULL; ts_dn <- NULL
  if (!is.null(vc)) {
    ok <- is.finite(vc)
    log_msg(out, sprintf("VC available for %d of %d sample days", sum(ok), length(ok)))
    mdn <- stage(out, sprintf("09_dn_base_%d", p), {
      dd <- d
      if (any(!ok)) { keep <- which(ok); dd$conc <- dd$conc[keep, , drop = FALSE]; dd$unc <- dd$unc[keep, , drop = FALSE]
                      if (!is.null(dd$replaced)) dd$replaced <- dd$replaced[keep, , drop = FALSE] }
      dn <- sa_dispersion_normalize(dd, stats::setNames(vc[ok], rownames(d$conc)[ok]))
      mm <- sa_polish(best_model(sa_batch(dn, factors = p, models = cfg$runs, seed = 1, max_iter = cfg$max_iter)))
      mt <- match_to(m, mm, total)
      lab <- character(p); lab[mt$factor_b] <- factor_labels(m)[mt$factor_a]
      label_factors(mm, lab)
    })
    if (!is.null(mdn)) ts_dn <- stage(out, sprintf("10_tsa_dn_%d", p), sa_tsa(mdn, "emission", total = total, gam = TRUE))
  }
  # 6. rolling PMF (anchored, default windows)
  ro <- stage(out, sprintf("11_rolling_%d", p), sa_rolling(d, m, cores = cfg$cores, seed = 1))
  if (!is.null(ro)) tryCatch(ggplot2::ggsave(of("fig_rolling.png"), plot_rolling(ro, "profiles"),
                                             width = 10, height = 2 + 1.5 * p, dpi = 200), error = function(e) NULL)
  # ---- tables and figures
  if (!is.null(ts_conv)) {
    s <- ts_conv$summary; s$label <- factor_labels(m)[match(s$factor, colnames(m$W))]
    cmp <- data.frame(site = site, factor = s$factor, label = s$label, mean_ugm3 = s$mean,
                      trend = s$trend_pct_yr, trend_lo = s$trend_lo, trend_hi = s$trend_hi,
                      trend_pmf_lo = s$combined_lo %||% NA, trend_pmf_hi = s$combined_hi %||% NA, mk_p = s$mk_p,
                      classic_sen = s$classic_sen_pct_yr, classic_mk_p = s$classic_mk_p,
                      annual_ratio = s$annual_ratio, peak_month = s$peak_month, weekend_pct = s$weekend_effect_pct)
    if (!is.null(ts_dn)) {
      sd <- ts_dn$summary; sd$label <- factor_labels(mdn)[match(sd$factor, colnames(mdn$W))]
      j <- match(cmp$label, sd$label)
      cmp$dn_trend <- sd$trend_pct_yr[j]; cmp$dn_trend_lo <- sd$trend_lo[j]; cmp$dn_trend_hi <- sd$trend_hi[j]
      cmp$dn_mk_p <- sd$mk_p[j]; cmp$dn_annual_ratio <- sd$annual_ratio[j]; cmp$dn_peak_month <- sd$peak_month[j]
      # ventilation check (computed here, so cached DN results need no rerun)
      ck <- unde::tsa_dn_check(mdn, ts_dn$summary)
      cmp$dn_at_vc_peak <- unname(ck$peak_at_vc_peak[sd$factor[j]])
      cmp$vc_amplitude <- ck$vc_amplitude; cmp$vc_peak_month <- ck$vc_peak_month
      cmp$vc_trend <- ck$vc_trend_pct_yr; cmp$dn_season_flag <- ck$flag
      log_msg(out, ck$message)
    }
    # steps at known dates (laboratory change), on the conventional contributions
    if (length(cfg$breaks)) {
      ts_st <- tryCatch(suppressWarnings(sa_tsa(m, "mass", total = total, breaks = cfg$breaks, n_boot = 200)),
                        error = function(e) { log_msg(out, "step test failed: ", conditionMessage(e)); NULL })
      if (!is.null(ts_st)) {
        ss <- ts_st$summary[match(cmp$factor, ts_st$summary$factor), ]
        cmp$step_pct <- ss$step1_pct; cmp$step_lo <- ss$step1_lo; cmp$step_hi <- ss$step1_hi; cmp$step_p <- ss$step1_p_placebo; cmp$step_p_model <- ss$step1_p
        for (k in seq_along(cfg$breaks)[-1]) for (q in c("pct", "lo", "hi", "p_placebo", "p"))
          cmp[[sprintf("step%d_%s", k, q)]] <- ss[[sprintf("step%d_%s", k, q)]]
        cmp$trend_net <- ss$trend_net_pct_yr; cmp$trend_net_lo <- ss$trend_net_lo
        cmp$trend_net_hi <- ss$trend_net_hi; cmp$trend_net_p <- ss$trend_net_p
      }
      # exposure to the elements whose MDL changed: largest share of one of them in the factor
      H <- sweep(m$H, 1, colMeans(m$W), "*")          # mean mass of each species in each factor
      share <- sweep(H, 2, pmax(colSums(H), 1e-12), "/")
      ex <- intersect(cfg$mdl_step_elements, colnames(H))
      if (length(ex)) {
        sh <- share[, ex, drop = FALSE]
        cmp$mdl_exposure <- apply(sh, 1, max)[match(cmp$factor, rownames(H))]
        cmp$mdl_elements <- apply(sh, 1, function(z) paste(names(z)[z >= 0.4], collapse = " "))[match(cmp$factor, rownames(H))]
      } else { cmp$mdl_exposure <- 0; cmp$mdl_elements <- "" }
    }
    fwrite(cmp, of("trends.csv"))
    ggplot2::ggsave(of("fig_trends.png"), plot_trends(cmp), width = 8, height = 1.5 + 0.45 * p, dpi = 200)
  }
  log_msg(out, "site done")
}

plot_trends <- function(cmp) {
  long <- data.frame(label = cmp$label, model = "PMF (receptor)", trend = cmp$trend, lo = cmp$trend_lo, hi = cmp$trend_hi,
                     sig = cmp$mk_p < 0.05)
  if (!is.null(cmp$dn_trend)) long <- rbind(long, data.frame(label = cmp$label, model = "DN-PMF (dilution removed)",
                                                            trend = cmp$dn_trend, lo = cmp$dn_trend_lo, hi = cmp$dn_trend_hi,
                                                            sig = cmp$dn_mk_p < 0.05))
  long$label <- factor(long$label, levels = rev(cmp$label))
  ggplot2::ggplot(long, ggplot2::aes(trend, label, colour = model)) +
    ggplot2::geom_vline(xintercept = 0, colour = "grey60") +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = lo, xmax = hi), width = 0.2, orientation = "y", position = ggplot2::position_dodge(0.5)) +
    ggplot2::geom_point(ggplot2::aes(shape = sig), size = 2.4, position = ggplot2::position_dodge(0.5)) +
    ggplot2::scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), labels = c(`TRUE` = "p < 0.05", `FALSE` = "n.s."), name = NULL) +
    ggplot2::scale_colour_manual(values = c("PMF (receptor)" = "#2a78d6", "DN-PMF (dilution removed)" = "#eb6834"), name = NULL) +
    ggplot2::labs(x = "Trend (% per year), 95% CI", y = NULL,
                  subtitle = "Mann-Kendall corrected for autocorrelation") + theme_unde()
}

summarise_sites <- function(res_dir, sites) {
  f <- file.path(res_dir, sites, "trends.csv"); f <- f[file.exists(f)]
  if (!length(f)) return(invisible(NULL))
  all <- rbindlist(lapply(f, fread), fill = TRUE)
  fwrite(all, file.path(res_dir, "all_sites_trends.csv"))
  # how often the conclusion on the trend changes
  all[, classic_sig := classic_mk_p < 0.05][, corrected_sig := mk_p < 0.05]
  cat("\nTrend significance, classic test on daily values vs corrected test:\n")
  print(all[, .N, by = .(classic_sig, corrected_sig)])
  if ("dn_trend" %in% names(all)) {
    all[, dn_sig := dn_mk_p < 0.05]
    cat("\nTrend significance, receptor PMF vs DN-PMF (corrected tests):\n")
    print(all[, .N, by = .(corrected_sig, dn_sig)])
    if ("step_pct" %in% names(all)) {
      all[, exposed := mdl_exposure >= 0.4][, step_sig := step_p < 0.05][, net_sig := trend_net_p < 0.05]
      cat("\nStep at ", paste(default_config()$breaks, collapse = ", "),
          " (laboratory change): significant steps by exposure to the elements whose MDL changed:\n", sep = "")
      print(all[, .(factors = .N, step_significant = sum(step_sig, na.rm = TRUE),
                    median_step_pct = round(stats::median(step_pct, na.rm = TRUE))), by = exposed])
      cat("\nTrend significance, corrected test vs trend net of the step:\n")
      print(all[, .N, by = .(corrected_sig, net_sig)])
      cat("\nFactors with a significant step:\n")
      cat("(step p-value: placebo test, the step at the date against those at every other month)\n")
      print(all[step_sig == TRUE, .(site, label, trend = round(trend, 1), step_pct = round(step_pct),
                                    step_p = signif(step_p, 2), trend_net = round(trend_net, 1),
                                    exposed, mdl_elements)])
    }
    if ("vc_amplitude" %in% names(all)) {
      cat("\nVentilation check by site (DN seasonality flagged when the VC cycle dominates):\n")
      print(all[, .(vc_amplitude = round(vc_amplitude[1], 1), vc_peak_month = vc_peak_month[1],
                    vc_trend = round(vc_trend[1], 1), median_trend_shift = round(stats::median(dn_trend - trend, na.rm = TRUE), 1),
                    at_vc_peak = paste0(sum(dn_at_vc_peak, na.rm = TRUE), "/", .N), flag = dn_season_flag[1]), by = site])
    }
  }
  invisible(all)
}


# Kaur et al. 2024, Table S5: y_adj = m3 * y + b3 by concentration bin (ug/m3) of the CSN value
kaur_table <- function() list(
  "Sulfate"       = list(period = c("2015-11-20", "2018-09-30"), upper = c(0.5, 1, Inf),
                         m3 = c(1.254, 1.116, 1.010), b3 = c(-0.027, 0.012, 0.092)),
  "Total Nitrate" = list(period = c("2015-11-20", "2018-09-30"), upper = c(0.5, 1, 5, Inf),
                         m3 = c(1.202, 1.610, 1.103, 1), b3 = c(0.013, -0.292, 0.062, 0)),
  "Ammonium Ion"  = list(period = c("2015-11-20", "2018-09-30"), upper = c(0.5, Inf),
                         m3 = c(1.106, 0.992), b3 = c(0.014, 0.110)),
  "EC"            = list(period = c("2018-10-01", "2100-01-01"), upper = c(0.5, 1, Inf),
                         m3 = c(0.985, 0.818, 0.749), b3 = c(-0.034, 0.093, 0.183)))

kaur_correct <- function(x, out) {
  for (sp in names(kaur_table())) {
    k <- kaur_table()[[sp]]
    i <- which(x$species == sp & x$date >= as.Date(k$period[1]) & x$date <= as.Date(k$period[2]) & is.finite(x$FactValue))
    if (!length(i)) { log_msg(out, "Kaur correction: no ", sp, " in the period"); next }
    b <- findInterval(x$FactValue[i], c(-Inf, k$upper), left.open = TRUE)
    b <- pmin(pmax(b, 1), length(k$m3))
    old <- x$FactValue[i]
    x$FactValue[i] <- k$m3[b] * old + k$b3[b]
    if ("Unc" %in% names(x)) x$Unc[i] <- k$m3[b] * x$Unc[i]
    log_msg(out, sprintf("Kaur correction: %s, %d values, median change %+.1f%%", sp, length(i),
                         100 * stats::median((x$FactValue[i] - old) / pmax(abs(old), 1e-6))))
  }
  x
}
