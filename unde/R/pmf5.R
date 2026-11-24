# Import of EPA PMF 5.0 output files and comparison with unde.

.xl_sheet <- function(file, sheet = 1) {
  if (!requireNamespace("readxl", quietly = TRUE)) stop("Package 'readxl' is needed to read PMF5 files.")
  x <- suppressMessages(suppressWarnings(
    readxl::read_excel(file, sheet = sheet, col_names = FALSE, col_types = "text", .name_repair = "minimal")))
  x <- as.data.frame(x, stringsAsFactors = FALSE)
  names(x) <- paste0("c", seq_along(x))
  x
}
.num <- function(v) suppressWarnings(as.numeric(gsub("%", "", v)))
.find <- function(x, pattern, col = NULL) {
  cols <- if (is.null(col)) seq_along(x) else col
  hits <- lapply(cols, function(j) which(grepl(pattern, x[[j]], fixed = TRUE)))
  r <- sort(unique(unlist(hits)))
  r
}
# value at the right of a label ("Number of base runs:" -> 20)
.label_value <- function(x, label) {
  for (j in seq_along(x)) {
    i <- which(trimws(x[[j]]) == label)
    if (length(i)) {
      row <- unlist(x[i[1], -seq_len(j)])
      row <- row[!is.na(row) & nzchar(row)]
      return(if (length(row)) row[[1]] else NA)
    }
  }
  NA
}
# block of a table starting at the header row `h`: rows until the first empty label cell
.block <- function(x, h, label_col, first_col, ncol = NULL, nrow = NULL) {
  r <- h + 1L
  rows <- integer(0)
  while (r <= nrow(x) && !is.na(x[[label_col]][r]) && nzchar(x[[label_col]][r]) &&
         (is.null(nrow) || length(rows) < nrow)) { rows <- c(rows, r); r <- r + 1L }
  hdr <- unlist(x[h, ])
  cols <- first_col:(if (is.null(ncol)) max(which(!is.na(hdr) & nzchar(hdr))) else first_col + ncol - 1L)
  m <- sapply(cols, function(j) .num(x[[j]][rows]))
  m <- matrix(m, length(rows), length(cols))
  dimnames(m) <- list(x[[label_col]][rows], hdr[cols])
  m
}
.excel_date <- function(v) {
  n <- .num(v)
  if (all(!is.na(n))) {
    d <- as.POSIXct(as.Date(n, origin = "1899-12-30"))
    d <- d + round((n - floor(n)) * 86400)
    if (all(n == floor(n))) return(format(as.Date(n, origin = "1899-12-30")))
    return(format(d, "%Y-%m-%d %H:%M", tz = "UTC"))
  }
  v
}

.read_pmf5_base <- function(file) {
  out <- list()
  p <- .xl_sheet(file, "Profiles")
  h <- .find(p, "Factor 1")
  sec <- function(title) {
    t <- .find(p, title)
    if (!length(t)) return(NULL)
    hh <- h[h > t[1]][1]
    .block(p, hh, 2, 3)
  }
  out$F <- sec("conc. of species")
  out$F_percent_species <- sec("% of species sum")
  out$F_percent_factor <- sec("% of factor total")
  out$run <- .num(p$c1[h[1] + 1L])
  g <- .xl_sheet(file, "Contributions")
  hg <- .find(g, "Factor 1")[1]
  rows <- (hg + 1L):nrow(g)
  rows <- rows[!is.na(g$c3[rows]) & !is.na(.num(g$c3[rows]))]
  run <- .num(g$c1[rows])
  if (length(unique(run)) > 1) rows <- rows[run == out$run]
  hdr <- unlist(g[hg, ]); fc <- which(grepl("^Factor", hdr))
  G <- sapply(fc, function(j) .num(g[[j]][rows]))
  G <- matrix(G, length(rows))
  dates <- .excel_date(g$c2[rows])
  dimnames(G) <- list(dates, hdr[fc])
  out$G <- G
  sheets <- readxl::excel_sheets(file)
  if ("Residuals" %in% sheets) {
    r <- .xl_sheet(file, "Residuals")
    hr <- which(r$c1 == "Run")
    get <- function(h) {
      rows <- (h + 1L):nrow(r)
      stop_at <- which(is.na(.num(r$c1[rows])))[1]
      if (!is.na(stop_at)) rows <- rows[seq_len(stop_at - 1L)]
      hdr <- unlist(r[h, ]); sc <- which(!is.na(hdr) & nzchar(hdr))[-(1:2)]
      M <- matrix(sapply(sc, function(j) .num(r[[j]][rows])), length(rows))
      dimnames(M) <- list(.excel_date(r$c2[rows]), hdr[sc])
      M
    }
    if (length(hr) >= 1) out$residuals <- get(hr[1])
    if (length(hr) >= 2) out$scaled_residuals <- get(hr[2])
  }
  out
}

.read_pmf5_diag <- function(file) {
  sheets <- readxl::excel_sheets(file)
  out <- list()
  if ("Input" %in% sheets) {
    x <- .xl_sheet(file, "Input")
    h <- which(x$c1 == "Species")[1]
    rows <- integer(0); r <- h + 1L
    while (r <= nrow(x) && !is.na(x$c1[r]) && nzchar(x$c1[r])) { rows <- c(rows, r); r <- r + 1L }
    out$input <- data.frame(species = x$c1[rows], category = tolower(x$c2[rows]), SN = .num(x$c3[rows]),
                            stringsAsFactors = FALSE)
    ex <- which(x$c1 == "Excluded Samples")
    out$excluded <- if (length(ex)) { v <- unlist(x[(ex + 1L):nrow(x), 1]); v[!is.na(v)] } else character(0)
  }
  if ("Base Runs" %in% sheets) {
    x <- .xl_sheet(file, "Base Runs")
    out$settings <- list(runs = .num(.label_value(x, "Number of base runs:")),
                         seed = .num(.label_value(x, "Base random seed:")),
                         factors = .num(.label_value(x, "Number of factors:")),
                         extra_unc = .num(.label_value(x, "Extra modeling uncertainty (%):")))
    h <- which(x$c2 == "Run #")[1]
    rows <- integer(0); r <- h + 1L
    while (r <= nrow(x) && !is.na(.num(x$c2[r]))) { rows <- c(rows, r); r <- r + 1L }
    out$runs <- data.frame(run = .num(x$c2[rows]), Q_robust = .num(x$c3[rows]), Q_true = .num(x$c4[rows]),
                           converged = x$c5[rows] == "Yes", steps = .num(x$c6[rows]),
                           Qtrue_Qexp = .num(x$c7[rows]))
  }
  if ("Bootstrap Runs" %in% sheets) {
    x <- .xl_sheet(file, "Bootstrap Runs")
    out$bs_settings <- list(n = .num(.label_value(x, "Number of bootstrap runs:")),
                            seed = .num(.label_value(x, "Bootstrap random seed:")),
                            r = .num(.label_value(x, "Min. Correlation R-Value:")))
    h <- which(x$c2 == "Run #")[1]
    if (!is.na(h)) {
      rows <- integer(0); r <- h + 1L
      while (r <= nrow(x) && !is.na(.num(x$c2[r]))) { rows <- c(rows, r); r <- r + 1L }
      out$bs_runs <- data.frame(run = .num(x$c2[rows]), Q_robust = .num(x$c3[rows]), Q_true = .num(x$c4[rows]),
                                converged = x$c5[rows] == "Yes", steps = .num(x$c6[rows]))
    }
  }
  out
}

.read_pmf5_errsum <- function(file) {
  x <- .xl_sheet(file, 1)
  out <- list()
  out$disp_species <- {
    s <- .find(x, "DISP Displaced Species:", 1)
    if (length(s)) { r <- s + 1L; v <- character(0)
      while (r <= nrow(x) && is.na(x$c1[r]) && !is.na(x$c2[r])) { v <- c(v, x$c2[r]); r <- r + 1L }
      v } else character(0)
  }
  lv <- function(label) .num(.label_value(x, label))
  sw <- .find(x, "Swaps by Factor:")
  out$disp_diag <- list(error_code = lv("Error Code:"), largest_dQ_decrease = lv("Largest Decrease in Q:"),
                        pct_dQ = lv("%dQ:"),
                        swaps = if (length(sw)) { v <- .num(unlist(x[sw[1], ])); v[!is.na(v)] } else NULL)
  mp <- .find(x, "BS Mapping:", 1)
  if (length(mp)) {
    h <- mp[1] + 1L
    out$bs_mapping <- .block(x, h, 1, 2)
  }
  kinds <- c("Concentrations for Factor" = "conc", "Percent of Species Sum for Factor" = "percent_species",
             "Percent of Factor Total for Factor" = "percent_factor")
  rows <- list()
  for (lab in names(kinds)) for (t in .find(x, lab, 1)) {
    f <- as.integer(sub(".*Factor ", "", x$c1[t]))
    h <- t + 1L
    b <- .block(x, h, 1, 2)
    cn <- colnames(b)
    df <- data.frame(kind = kinds[[lab]], factor = f, species = rownames(b), stringsAsFactors = FALSE)
    key <- c("Base Value" = "base", "BS 5th" = "bs_p05", "BS 25th" = "bs_p25", "BS 50th" = "bs_p50",
             "BS 75th" = "bs_p75", "BS 95th" = "bs_p95", "BS-DISP 5th" = "bsdisp_p05",
             "BS-DISP Average" = "bsdisp_mean", "BS-DISP 95th" = "bsdisp_p95", "DISP Min" = "disp_min",
             "DISP Average" = "disp_mean", "DISP Max" = "disp_max")
    for (k in names(key)) df[[key[[k]]]] <- if (k %in% cn) b[, k] else NA_real_
    rows[[length(rows) + 1L]] <- df
  }
  out$intervals <- do.call(rbind, rows)
  rownames(out$intervals) <- NULL
  out
}

#' Read one EPA PMF 5.0 DISP result file (DISPres1-4.txt)
#'
#' @param file Path of a \code{_DISPres<i>.txt} file.
#' @param species Species names (in the order of the PMF5 input).
#' @param factors Number of factors.
#' @return A list with the error code, the largest decrease of Q, the swap counts and the
#'   minimum and maximum profiles (concentration and \% of species sum).
#' @export
read_pmf5_disp <- function(file, species, factors) {
  l <- readLines(file, warn = FALSE)
  tok <- lapply(strsplit(trimws(l), "[[:space:]]+"), function(v) v[nzchar(v)])
  n <- length(species); k <- factors
  first <- which(lengths(tok) > 0)[1]
  head <- .num(tok[[first]])
  sw <- do.call(rbind, lapply(tok[first + 1:4], .num))
  # numeric blocks of rows with k values, separated by blank lines
  blocks <- list(); cur <- list()
  for (i in (first + 5L):length(tok)) {
    if (!length(tok[[i]])) { if (length(cur)) { blocks[[length(blocks) + 1L]] <- do.call(rbind, cur); cur <- list() } }
    else cur[[length(cur) + 1L]] <- .num(tok[[i]])
  }
  if (length(cur)) blocks[[length(blocks) + 1L]] <- do.call(rbind, cur)
  fix <- function(b) { b <- b[seq_len(n), seq_len(k), drop = FALSE]; b[abs(b) < 1e-12] <- 0
    dimnames(b) <- list(species, paste("Factor", seq_len(k))); b }
  list(error_code = head[1], largest_dQ_decrease = head[2], swaps = sw,
       min = fix(blocks[[1]]), max = fix(blocks[[2]]),
       pmin = 100 * fix(blocks[[3]]), pmax = 100 * fix(blocks[[4]]))
}

#' Read EPA PMF 5.0 output files
#'
#' Reads the files written by EPA PMF 5.0 for one analysis: \code{<prefix>_base.xlsx}
#' (profiles, contributions, residuals), \code{<prefix>_diagnostics.xlsx} (settings, base and
#' bootstrap runs, input statistics), \code{<prefix>_BaseErrorEstimationSummary.xlsx} (BS,
#' DISP and BS-DISP intervals, DISP diagnostics) and \code{<prefix>_DISPres1-4.txt} (DISP
#' intervals for dQmax = 4, 8, 16, 32). Only the base file is required.
#'
#' @param path A directory, or a vector of file paths (e.g. uploaded files).
#' @param prefix Output prefix of the PMF5 analysis (detected from the base file if
#'   \code{NULL}).
#' @param file_names Original names of the files, when \code{path} holds temporary
#'   copies with other names (Shiny uploads).
#' @return An object of class \code{pmf5_output}.
#' @export
read_pmf5 <- function(path, prefix = NULL, file_names = NULL) {
  files <- if (length(path) == 1L && dir.exists(path)) list.files(path, full.names = TRUE) else path
  nm <- if (is.null(file_names)) basename(files) else file_names
  pick <- function(pattern) {
    i <- grep(pattern, nm, ignore.case = TRUE)
    if (!is.null(prefix)) i <- i[startsWith(nm[i], prefix)]
    if (length(i)) files[i[1]] else NULL
  }
  fb <- pick("_base\\.xlsx?$")
  if (is.null(fb)) stop("PMF5 base results file (<prefix>_base.xlsx) not found.")
  if (is.null(prefix)) prefix <- sub("_base\\.xlsx?$", "", nm[match(fb, files)], ignore.case = TRUE)
  out <- list(prefix = prefix)
  out <- c(out, .read_pmf5_base(fb))
  fd <- pick("_diagnostics\\.xlsx?$"); if (!is.null(fd)) out$diagnostics <- .read_pmf5_diag(fd)
  fe <- pick("ErrorEstimationSummary\\.xlsx?$"); if (!is.null(fe)) out$errors <- .read_pmf5_errsum(fe)
  sp <- rownames(out$F); k <- ncol(out$F)
  out$disp <- list()
  for (i in 1:4) {
    f <- pick(sprintf("_DISPres%d\\.txt$", i))
    if (!is.null(f)) out$disp[[as.character(c(4, 8, 16, 32)[i])]] <- read_pmf5_disp(f, sp, k)
  }
  out$factors <- k
  out$species <- sp
  structure(out, class = "pmf5_output")
}

#' @export
print.pmf5_output <- function(x, ...) {
  cat("<pmf5_output>", x$prefix, "|", x$factors, "factors |", length(x$species), "species |",
      nrow(x$G), "samples\n")
  if (!is.null(x$diagnostics$runs)) {
    r <- x$diagnostics$runs
    cat(sprintf("Base runs: %d, Q(robust) %.1f - %.1f, Q(true) of the lowest-Q run %.1f\n",
                nrow(r), min(r$Q_robust), max(r$Q_robust), r$Q_true[which.min(r$Q_robust)]))
  }
  cat("Bootstrap intervals:", !is.null(x$errors$intervals) && any(!is.na(x$errors$intervals$bs_p05)),
      "| DISP levels:", if (length(x$disp)) paste(names(x$disp), collapse = ", ") else "-",
      "| BS-DISP:", !is.null(x$errors$intervals) && any(!is.na(x$errors$intervals$bsdisp_p05)), "\n")
  invisible(x)
}

#' unde model from a PMF5 base solution
#'
#' Builds an \code{sa_model} from the profiles and contributions of a PMF5 base run and
#' the concentrations and uncertainties of \code{data}, so that the PMF5 solution can be
#' checked (Q recomputed with the unde uncertainties) and used as starting point of the
#' unde error estimation (bootstrap, DISP, BS-DISP).
#' @param x A \code{pmf5_output}.
#' @param data The \code{sa_data} used for the PMF5 run (same samples and species).
#' @param g_lower Lower bound of the normalized contributions in the unde re-fits of
#'   this model (DISP). EPA PMF 5.0 lets contributions go slightly negative, down to
#'   -0.2 times the factor mean; use 0 for strict non-negativity.
#' @return An \code{sa_model} with the attribute \code{pmf5} (the input).
#' @export
pmf5_model <- function(x, data, g_lower = -0.2) {
  vu <- if (inherits(data, "sa_data")) sa_matrices(data) else data
  V <- vu$V; U <- vu$U
  sp <- intersect(colnames(V), rownames(x$F))
  miss <- setdiff(rownames(x$F), colnames(V))
  if (length(miss)) stop("Species of the PMF5 results not in the data: ", paste(miss, collapse = ", "))
  if (nrow(x$G) != nrow(V))
    stop(sprintf("The PMF5 contributions have %d samples, the data %d (excluded samples or different data?).",
                 nrow(x$G), nrow(V)))
  V <- V[, rownames(x$F), drop = FALSE]; U <- U[, rownames(x$F), drop = FALSE]
  k <- ncol(x$F)
  m <- .new_sa_model(list(W = unname(x$G), H = unname(t(x$F)), converged = TRUE, converge_i = 0L,
                          q_list = numeric(0)), V, U, k, "ls-nmf", 42L, "pmf5", 4, FALSE,
                     list(max_iter = 20000L, converge_delta = 0.1, converge_n = 100L, robust_n = 200L), 0)
  m$source <- "EPA PMF 5.0"
  # EPA PMF 5.0 lets the normalized contributions go down to -0.2 (observed: the minima of
  # PMF5 contributions stop at -0.2 x the factor mean); the unde re-fits of this model
  # (polishing, DISP) use the same lower bound
  m$g_lower <- g_lower
  attr(m, "pmf5") <- x
  m
}

# best one-to-one matching of the factors of two solutions (profile r2 on species-scaled
# profiles): exhaustive for up to 8 factors, greedy beyond
.match_factors <- function(Ha, Hb, cj) {
  r2 <- .profile_r2(Ha, Hb, cj)
  k <- nrow(r2)
  if (k <= 8) {
    perms <- .perms(k)
    sc <- apply(perms, 1, function(p) sum(r2[cbind(seq_len(k), p)]))
    p <- perms[which.max(sc), ]
  } else {
    p <- integer(k); used <- integer(0)
    for (i in order(-apply(r2, 1, max))) { cand <- setdiff(seq_len(k), used); p[i] <- cand[which.max(r2[i, cand])]; used <- c(used, p[i]) }
  }
  list(perm = p, r2 = r2[cbind(seq_len(k), p)])
}
.perms <- function(k) {
  if (k == 1) return(matrix(1L, 1, 1))
  p <- .perms(k - 1L)
  do.call(rbind, lapply(seq_len(k), function(i) cbind(i, matrix(c(seq_len(k)[-i])[p], nrow(p)))))
}

#' Compare an unde analysis with EPA PMF 5.0 results
#'
#' @param pmf5 A \code{pmf5_output} (\code{\link{read_pmf5}}).
#' @param data The \code{sa_data} of the analysis.
#' @param model Optional unde base model (its factors are matched to the PMF5 factors by
#'   profile similarity).
#' @param disp,bootstrap Optional unde DISP and bootstrap results; when computed on the
#'   PMF5 solution (\code{\link{pmf5_model}}) the intervals are directly comparable.
#' @return An object of class \code{pmf5_comparison} with tables:
#'   \code{summary} (Q of the PMF5 solution recomputed with the unde uncertainties and
#'   Q reported by PMF5, Q of the unde model), \code{factors} (matching, profile r2,
#'   contribution correlation), \code{profiles} (base values and intervals, long format).
#' @export
compare_pmf5 <- function(pmf5, data, model = NULL, disp = NULL, bootstrap = NULL) {
  pm <- pmf5_model(pmf5, data)
  k <- pmf5$factors; sp <- pmf5$species
  q_rep <- pmf5$diagnostics$runs
  q_rep <- if (!is.null(q_rep)) q_rep$Q_true[q_rep$run == pmf5$run][1] else NA
  summ <- data.frame(item = c("Q(true) of the PMF5 solution, reported by PMF5",
                              "Q(true) of the PMF5 solution, with the unde uncertainties",
                              "Q(robust) of the PMF5 solution, with the unde uncertainties"),
                     value = c(q_rep, pm$Qtrue, pm$Qrobust), stringsAsFactors = FALSE)
  cj <- pmax(colMeans(pm$V), 1e-12)
  fac <- NULL; perm <- seq_len(k)
  if (!is.null(model)) {
    if (model$factors != k) stop("The unde model has ", model$factors, " factors, PMF5 ", k, ".")
    Hm <- model$H[, sp, drop = FALSE]
    mt <- .match_factors(pm$H, Hm, cj)
    perm <- mt$perm
    rG <- vapply(seq_len(k), function(f) stats::cor(pm$W[, f], model$W[, perm[f]]), 1)
    fac <- data.frame(pmf5_factor = paste("Factor", seq_len(k)), unde_factor = rownames(model$H)[perm],
                      profile_r2 = mt$r2, contribution_r = rG,
                      pmf5_mean_conc_share = NA_real_, stringsAsFactors = FALSE)
    summ <- rbind(summ, data.frame(item = c("Q(true) of the unde model", "Q(robust) of the unde model"),
                                   value = c(model$Qtrue, model$Qrobust)))
  }
  # long table of profile elements (concentration units of the profiles)
  base <- data.frame(factor = rep(seq_len(k), each = length(sp)), species = rep(sp, k),
                     pmf5 = as.vector(pmf5$F), stringsAsFactors = FALSE)
  if (!is.null(model)) base$unde <- as.vector(t(model$H[perm, sp, drop = FALSE]))
  key <- paste(base$factor, base$species)
  ei <- pmf5$errors$intervals
  if (!is.null(ei)) {
    ec <- ei[ei$kind == "conc", ]
    idx <- match(key, paste(ec$factor, ec$species))
    for (v in c("bs_p05", "bs_p95", "bsdisp_p05", "bsdisp_p95"))
      base[[paste0("pmf5_", v)]] <- ec[[v]][idx]
  }
  for (lv in names(pmf5$disp)) {
    d <- pmf5$disp[[lv]]
    base[[paste0("pmf5_disp", lv, "_min")]] <- as.vector(d$min)
    base[[paste0("pmf5_disp", lv, "_max")]] <- as.vector(d$max)
  }
  if (!is.null(disp)) {
    inv <- disp$intervals
    # factors of the DISP base: matched to PMF5 like the model
    Hd <- disp$H0; colnames(Hd) <- colnames(disp$base$H); Hd <- Hd[, sp, drop = FALSE]
    pd <- .match_factors(pm$H, Hd, cj)$perm
    for (lv in unique(inv$dQmax)) {
      x <- inv[inv$dQmax == lv, ]
      i <- match(paste(pd[base$factor], base$species), paste(x$factor, x$species))
      base[[paste0("unde_disp", lv, "_min")]] <- x$min[i]
      base[[paste0("unde_disp", lv, "_max")]] <- x$max[i]
    }
  }
  if (!is.null(bootstrap)) {
    bh <- bootstrap$base$H[, sp, drop = FALSE]
    pb <- .match_factors(pm$H, bh, cj)$perm
    st <- bootstrap$stats
    get <- function(f, s, q) { t <- st[[rownames(bootstrap$base$H)[pb[f]]]]; t[[q]][match(s, t$species)] }
    base$unde_bs_p05 <- mapply(get, base$factor, base$species, MoreArgs = list(q = "p05"))
    base$unde_bs_p95 <- mapply(get, base$factor, base$species, MoreArgs = list(q = "p95"))
  }
  structure(list(summary = summ, factors = fac, profiles = base, model_pmf5 = pm,
                 levels = intersect(names(pmf5$disp), as.character(unique(disp$intervals$dQmax)))),
            class = "pmf5_comparison")
}

#' @export
print.pmf5_comparison <- function(x, ...) {
  cat("<pmf5_comparison>\n")
  s <- x$summary; s$value <- round(s$value, 2); print(s, row.names = FALSE)
  if (!is.null(x$factors)) { cat("\nFactors:\n"); f <- x$factors[1:4]; f[3:4] <- lapply(f[3:4], round, 3); print(f, row.names = FALSE) }
  p <- x$profiles
  for (lv in x$levels) {
    a <- p[[paste0("pmf5_disp", lv, "_max")]] - p[[paste0("pmf5_disp", lv, "_min")]]
    b <- p[[paste0("unde_disp", lv, "_max")]] - p[[paste0("unde_disp", lv, "_min")]]
    cat(sprintf("\nDISP dQmax=%s: median ratio of interval widths unde/PMF5 = %.2f", lv,
                stats::median(b[a > 0] / a[a > 0])))
  }
  cat("\n")
  invisible(x)
}
