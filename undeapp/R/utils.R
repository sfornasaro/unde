# Helpers: file reading, example datasets, export.

read_any <- function(path, name = path) {
  ext <- tolower(tools::file_ext(name))
  if (ext %in% c("xlsx", "xls")) {
    as.data.frame(readxl::read_excel(path, sheet = 1), check.names = FALSE)
  } else {
    first <- readLines(path, n = 1L, warn = FALSE)
    sep <- if (grepl("\t", first)) "\t" else if (grepl(";", first) && !grepl(",", first)) ";" else ","
    x <- utils::read.table(path, header = TRUE, sep = sep, check.names = FALSE, stringsAsFactors = FALSE,
                           na.strings = c("", "NA", "NaN", "nan"), comment.char = "", quote = "\"",
                           strip.white = TRUE, blank.lines.skip = TRUE)
    names(x) <- trimws(gsub("\r", "", names(x), fixed = TRUE))
    # Windows line endings / stray spaces: clean text columns and convert numeric ones
    x[] <- lapply(x, function(v) {
      if (!is.character(v)) return(v)
      v <- trimws(gsub("\r", "", v, fixed = TRUE))
      v[v == ""] <- NA
      num <- suppressWarnings(as.numeric(v))
      if (all(is.na(num) == is.na(v))) num else v
    })
    x
  }
}

example_files <- function(name) {
  f <- switch(name,
    Baltimore = c("Dataset-Baltimore_con.txt", "Dataset-Baltimore_unc.txt"),
    StLouis = c("Dataset-StLouis-con.csv", "Dataset-StLouis-unc.csv"),
    BatonRouge = c("Dataset-BatonRouge-con.csv", "Dataset-BatonRouge-unc.csv"))
  vapply(f, function(x) system.file("extdata", x, package = "unde"), "")
}

# guess the identifier column: named like a date/time, else the first non-numeric column
guess_index <- function(df) {
  nm <- names(df)
  hit <- nm[tolower(nm) %in% c("date", "datetime", "date_time", "time", "sample", "id", "data")]
  if (length(hit)) return(hit[1])
  nonnum <- nm[!vapply(df, function(x) is.numeric(x) || all(is.na(suppressWarnings(as.numeric(x))) == is.na(x)), TRUE)]
  if (length(nonnum)) nonnum[1] else NULL
}

# MDL / error-fraction table, two accepted layouts:
#  * EPA PMF 5.0 equation-based file: header = species names, first row = MDL, second row =
#    error fraction in percent (e.g. 10 = 10 %);
#  * long table with columns species, MDL and EF (fraction, e.g. 0.1) or EF_pct (percent).
parse_mdl_table <- function(mdl_df, species) {
  nm <- tolower(names(mdl_df))
  if ("species" %in% nm) {
    names(mdl_df) <- nm
    if (!"mdl" %in% nm) stop("MDL table: column 'MDL' missing")
    ef <- if ("ef" %in% nm) mdl_df$ef else if ("ef_pct" %in% nm) mdl_df$ef_pct / 100
          else stop("MDL table: column 'EF' (fraction) or 'EF_pct' (percent) missing")
    sp <- trimws(as.character(mdl_df$species))
    mdl <- stats::setNames(as.numeric(mdl_df$mdl), sp); ef <- stats::setNames(as.numeric(ef), sp)
  } else {
    # EPA PMF wide layout; an optional first label column (e.g. "MDL", "Error Fraction") is dropped
    first <- mdl_df[[1]]
    if (!is.numeric(first)) mdl_df <- mdl_df[-1]
    if (nrow(mdl_df) < 2) stop("EPA PMF equation file: two rows expected (MDL, error fraction %).")
    sp <- names(mdl_df)
    mdl <- stats::setNames(as.numeric(unlist(mdl_df[1, ])), sp)
    ef <- stats::setNames(as.numeric(unlist(mdl_df[2, ])) / 100, sp)
  }
  miss <- setdiff(species, names(mdl))
  if (length(miss)) stop("MDL/error fraction missing for: ", paste(miss, collapse = ", "))
  if (anyNA(mdl[species]) || anyNA(ef[species])) stop("MDL table contains non-numeric values.")
  list(mdl = mdl[species], ef = ef[species])
}

# MDL and EF values found in a file (no check that all species are present)
read_mdl_values <- function(mdl_df) {
  nm <- tolower(names(mdl_df))
  if ("species" %in% nm) {
    names(mdl_df) <- nm
    ef <- if ("ef" %in% nm) 100 * as.numeric(mdl_df$ef) else if ("ef_pct" %in% nm) as.numeric(mdl_df$ef_pct)
          else rep(NA_real_, nrow(mdl_df))
    sp <- trimws(as.character(mdl_df$species))
    return(data.frame(species = sp, MDL = as.numeric(mdl_df$mdl %||% NA), EF_pct = ef, stringsAsFactors = FALSE))
  }
  if (!is.numeric(mdl_df[[1]])) mdl_df <- mdl_df[-1]
  data.frame(species = names(mdl_df), MDL = as.numeric(unlist(mdl_df[1, ])),
             EF_pct = if (nrow(mdl_df) >= 2) as.numeric(unlist(mdl_df[2, ])) else NA_real_, stringsAsFactors = FALSE)
}

conc_species <- function(cdf, index_col) setdiff(names(cdf), index_col)
# species columns of a concentration table with no numeric value at all
empty_species <- function(cdf, species) {
  species[vapply(species, function(s) !is.null(cdf[[s]]) && !any(is.finite(suppressWarnings(as.numeric(cdf[[s]])))), TRUE)]
}

# uncertainties from the MDL/EF table of the app (species, MDL, EF_pct)
mdl_table_uncertainty <- function(conc_df, tab, index_col, below_mdl = "equation") {
  x <- conc_df
  if (!is.null(index_col)) x[[index_col]] <- NULL
  x[] <- lapply(x, function(v) suppressWarnings(as.numeric(v)))
  empty <- empty_species(x, names(x))
  if (length(empty)) stop(sprintf(tr("conc_empty"), paste(empty, collapse = ", ")), call. = FALSE)
  tab <- tab[match(names(x), tab$species), ]
  bad <- names(x)[is.na(tab$MDL) | tab$MDL <= 0 | is.na(tab$EF_pct) | tab$EF_pct < 0]
  if (length(bad)) stop(tr("mdl_missing"), ": ", paste(bad, collapse = ", "), ". ", tr("mdl_missing_hint"), call. = FALSE)
  u <- unde::uncertainty_from_mdl(x, stats::setNames(tab$MDL, names(x)), stats::setNames(tab$EF_pct / 100, names(x)),
                                   below_mdl = below_mdl)
  out <- as.data.frame(u, check.names = FALSE)
  if (!is.null(index_col)) out <- cbind(stats::setNames(list(conc_df[[index_col]]), index_col), out)
  out
}

mdl_uncertainty <- function(conc_df, mdl_df, index_col, below_mdl = "five_sixths") {
  x <- conc_df
  if (!is.null(index_col)) x[[index_col]] <- NULL
  x[] <- lapply(x, function(v) suppressWarnings(as.numeric(v)))
  p <- parse_mdl_table(mdl_df, names(x))
  u <- unde::uncertainty_from_mdl(x, p$mdl, p$ef, below_mdl = below_mdl)
  out <- as.data.frame(u, check.names = FALSE)
  if (!is.null(index_col)) out <- cbind(stats::setNames(list(conc_df[[index_col]]), index_col), out)
  out
}

model_tables <- function(rv) {
  m <- rv$model
  out <- list()
  if (!is.null(m)) {
    lab <- unde::factor_labels(m)
    H <- m$H; rownames(H) <- lab
    W <- m$W; colnames(W) <- lab
    out$profiles_conc <- data.frame(factor = lab, H, check.names = FALSE)
    out$profiles_pct_species <- data.frame(factor = lab, 100 * H / rep(colSums(H), each = nrow(H)), check.names = FALSE)
    out$contributions <- data.frame(sample = rownames(m$W) %||% seq_len(nrow(W)), W, check.names = FALSE)
    if (!is.null(rv$data$total) && rv$data$total %in% colnames(m$H)) {
      fc <- unde::factor_contributions(m, rv$data$total)
      ser <- fc$series; colnames(ser) <- lab
      out$contributions_total <- data.frame(sample = rownames(m$W) %||% seq_len(nrow(W)), ser, check.names = FALSE)
      sh <- fc$shares; sh$factor <- lab
      out$shares_total <- sh
    }
    out$diagnostics <- unde::sa_diagnostics(m)
    out$run_summary <- data.frame(Q_true = m$Qtrue, Q_robust = m$Qrobust,
                                  Q_expected = unde::q_expected(m, stats::setNames(rv$data$metrics$Category, rownames(rv$data$metrics))),
                                  factors = m$factors, method = m$method)
  }
  if (!is.null(rv$batch)) out$base_runs <- summary(rv$batch)
  if (!is.null(rv$bs)) {
    out$bs_mapping <- data.frame(boot_factor = rownames(rv$bs$mapping_table), rv$bs$mapping_table, check.names = FALSE)
    out$bs_stats <- do.call(rbind, lapply(names(rv$bs$stats), function(f) data.frame(factor = f, rv$bs$stats[[f]])))
  }
  if (!is.null(rv$disp)) { out$disp_intervals <- rv$disp$intervals
    out$disp_swaps <- data.frame(level = rownames(rv$disp$swap_table), rv$disp$swap_table, check.names = FALSE) }
  if (!is.null(rv$bsdisp)) out$bsdisp_intervals <- rv$bsdisp$intervals
  if (!is.null(rv$fpeak)) out$fpeak_runs <- rv$fpeak$summary
  if (!is.null(rv$explore)) {
    out$factor_number <- rv$explore$table
    gen <- do.call(rbind, lapply(rv$explore$solutions, `[[`, "genealogy"))
    if (!is.null(gen)) out$factor_genealogy <- gen
  }
  if (!is.null(rv$constrained)) {
    cc <- rv$constrained$constrained
    if (!is.null(cc$soft)) out$constrained_soft <- cc$soft
    if (!is.null(cc$constraints)) out$constraints <- cc$constraints
  }
  out
}

# ---- background exploration of the number of factors
start_explore <- function(data, args, pfile) {
  callr::r_bg(function(data, args, pfile) {
    args$progress <- function(msg, frac) {
      tmp <- paste0(pfile, ".tmp")
      writeLines(c(format(frac), msg), tmp); file.rename(tmp, pfile)
    }
    do.call(unde::sa_explore_factors, c(list(data), args))
  }, args = list(data = data, args = args, pfile = pfile), supervise = TRUE)
}

read_progress <- function(pfile) {
  if (is.null(pfile) || !file.exists(pfile)) return(NULL)
  l <- tryCatch(readLines(pfile, warn = FALSE), error = function(e) character(0))
  if (length(l) < 2) return(NULL)
  list(frac = as.numeric(l[1]), msg = l[2])
}

stop_job <- function(job) {
  tryCatch(job$kill_tree(), error = function(e) tryCatch(job$kill(), error = function(e) NULL))
}

fmt_secs <- function(s) if (s < 120) sprintf("%.0f s", s) else sprintf("%.0f min %02.0f s", s %/% 60, s %% 60)

explore_table <- function(x) {
  t <- x$table
  keep <- intersect(c("factors", "flags", "Q_robust", "Q_exp", "Q_robust_Qexp", "dQrobust_pct", "IM", "IS",
                      "pct_beyond3", "n_species_KS", "resid_struct", "resid_struct_species", "resid_acf1",
                      "pct_species_LB", "resid_acf_species", "mean_r2", "min_r2", "species_min_r2",
                      "runs_same_min", "run_profile_r2", "bs_min_mapped", "bs_n_below", "bs_unmapped",
                      "disp_swaps", "disp_dQ_decrease_pct", "split_parent", "reorganized", "min_parent_r2",
                      "cv", "cv_se", "cv_robust"), names(t))
  t <- t[keep]
  num <- vapply(t, is.numeric, TRUE); t[num] <- lapply(t[num], signif, 3)
  t
}

# Italian version of the details returned by unde::estimate_mdl()
detail_text <- function(x) {
  if (!identical(getOption("undeapp.lang", "en"), "it")) return(x)
  rep <- list(
    c("^(\\d+) values reported as '<x' \\(median limit ([^)]+)\\)", "\\1 valori riportati come '<x' (limite mediano \\2)"),
    c("^fixed value ([^ ]+) in ([0-9]+)% of samples, read as MDL x ([0-9.]+)", "valore fisso \\1 nel \\2% dei campioni, letto come MDL x \\3"),
    c("^([0-9.]+) x noise of consecutive differences below the ([0-9.]+)% quantile \\((\\d+) pairs; overestimates if the atmosphere varies at that time scale\\)",
      "\\1 x rumore delle differenze consecutive sotto il quantile \\2% (\\3 coppie; sovrastima se l'atmosfera varia a quella scala temporale)"),
    c("^values recorded in steps of ([^ ]+) \\(lower bound of the MDL\\)", "valori registrati a passi di \\1 (limite inferiore dell'MDL)"),
    c("; larger than the noise estimate", "; maggiore della stima dal rumore"),
    c("^([0-9.]+)% percentile of the positive values \\(crude\\)", "percentile \\1% dei valori positivi (grezzo)"),
    c("^not applicable: sampling interval ([^ ]+) h", "non applicabile: intervallo di campionamento \\1 h"),
    c("^no estimate$", "nessuna stima"))
  for (r in rep) x <- gsub(r[1], r[2], x)
  x
}

# ---- dispersion normalization (DN-PMF)
sample_times <- function(v) {
  if (inherits(v, "POSIXct")) return(as.POSIXct(format(v, "%Y-%m-%d %H:%M:%S"), tz = "UTC"))
  if (inherits(v, "Date")) return(as.POSIXct(format(v), tz = "UTC"))
  v <- as.character(v)
  t <- unde::parse_sample_dates(v)
  if (is.null(t)) t <- unde::parse_sample_dates(sub("T", " ", v))
  t
}

read_met <- function(df, name = "file") {
  nm <- tolower(gsub("[^a-z0-9]", "", tolower(names(df))))
  tcol <- which(vapply(df, function(v) !is.null(sample_times(v)), TRUE))[1]
  if (is.na(tcol)) stop(tr("met_cols"), call. = FALSE)
  t <- sample_times(df[[tcol]])
  pick <- function(keys) { i <- which(nm %in% keys | startsWith(nm, keys[1])); if (length(i)) as.numeric(df[[i[1]]]) else NULL }
  vc <- pick(c("vc", "ventilation", "ventilationcoefficient"))
  mlh <- pick(c("mlh", "blh", "pblh", "boundarylayerheight", "mixingheight", "hmix", "mixinglayerheight"))
  ws <- pick(c("ws", "wind", "windspeed", "windspeed10m", "wspd"))
  if (is.null(vc)) {
    if (is.null(mlh) || is.null(ws)) stop(tr("met_cols"), call. = FALSE)
    vc <- unde::ventilation_coefficient(mlh, ws)
  }
  list(time = t, vc = vc, mlh = mlh, ws = ws, source = name)
}

dn_normalize <- function(d, met) {
  if (is.null(met)) stop(tr("met_missing"), call. = FALSE)
  ids <- rownames(d$conc)
  tt <- sample_times(ids)
  if (is.null(tt)) stop(tr("sample_dates_needed"), call. = FALSE)
  sv <- unde::sample_vc(tt, met$time, met$vc)
  bad <- !is.finite(sv$vc) | sv$vc <= 0
  if (any(bad)) stop(sprintf(tr("met_no_samples"), sum(bad), length(ids), paste(utils::head(ids[bad], 3), collapse = ", ")),
                     call. = FALSE)
  out <- unde::sa_dispersion_normalize(d, stats::setNames(sv$vc, ids))
  out$dn_source <- met$source
  out
}

start_rolling <- function(data, reference, args, pfile) {
  callr::r_bg(function(data, reference, args, pfile) {
    args$progress <- function(msg, frac) {
      tmp <- paste0(pfile, ".tmp")
      writeLines(c(format(frac), msg), tmp); file.rename(tmp, pfile)
    }
    do.call(unde::sa_rolling, c(list(data, reference), args))
  }, args = list(data = data, reference = reference, args = args, pfile = pfile), supervise = TRUE)
}

tr_family <- function(f) vapply(f, function(x) tr(paste0("fi_fam_", x)), "")
