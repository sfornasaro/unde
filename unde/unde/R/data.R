# Data handling: port of esat.data.datahandler.DataHandler (core preprocessing).

.EPSILON <- 1e-12

.read_table_auto <- function(path) {
  first <- readLines(path, n = 1L, warn = FALSE)
  sep <- if (grepl("\t", first)) "\t" else if (grepl(";", first) && !grepl(",", first)) ";" else ","
  utils::read.table(path, header = TRUE, sep = sep, check.names = FALSE,
                    stringsAsFactors = FALSE, na.strings = c("", "NA", "NaN", "nan"),
                    comment.char = "", quote = "\"")
}

.as_numeric_df <- function(df, index_col) {
  idx <- NULL
  if (!is.null(index_col)) {
    if (!index_col %in% names(df)) stop("index_col '", index_col, "' not found in data.")
    idx <- as.character(df[[index_col]])
    df[[index_col]] <- NULL
  }
  df[] <- lapply(df, function(x) suppressWarnings(as.numeric(x)))
  list(data = df, index = idx)
}

#' Create a source apportionment dataset
#'
#' Reads (or takes) a concentration table and an uncertainty table with the same
#' layout (samples in rows, species in columns) and computes the PMF5/ESAT
#' species metrics (signal-to-noise and concentration quantiles). All species
#' start in category \code{"strong"}.
#'
#' @param conc,unc File paths (csv, tab or semicolon separated text) or data frames.
#' @param index_col Name of the sample identifier column (e.g. \code{"Date"}). If
#'   \code{NULL} and the first column is not numeric, the first column is used.
#' @param drop_cols Columns to exclude.
#' @return An object of class \code{sa_data}.
#' @examples
#' d <- sa_data(system.file("extdata", "Dataset-Baltimore_con.txt", package = "unde"),
#'              system.file("extdata", "Dataset-Baltimore_unc.txt", package = "unde"),
#'              index_col = "Date")
#' d
#' @export
sa_data <- function(conc, unc, index_col = NULL, drop_cols = NULL) {
  c_df <- if (is.character(conc)) .read_table_auto(conc) else as.data.frame(conc, check.names = FALSE)
  u_df <- if (is.character(unc)) .read_table_auto(unc) else as.data.frame(unc, check.names = FALSE)
  if (is.null(index_col) && !is.numeric(c_df[[1]])) index_col <- names(c_df)[1]
  if (!is.null(drop_cols)) {
    c_df <- c_df[, setdiff(names(c_df), drop_cols), drop = FALSE]
    u_df <- u_df[, setdiff(names(u_df), drop_cols), drop = FALSE]
  }
  cc <- .as_numeric_df(c_df, index_col)
  uu <- .as_numeric_df(u_df, index_col)
  if (!identical(dim(cc$data), dim(uu$data)))
    stop("Concentration and uncertainty tables must have the same dimensions.")
  if (!identical(names(cc$data), names(uu$data)))
    stop("Concentration and uncertainty tables must have the same columns.")

  # drop rows where all values are missing (as ESAT)
  all_na <- apply(is.na(cc$data), 1, all) | apply(is.na(uu$data), 1, all)
  conc_m <- as.matrix(cc$data[!all_na, , drop = FALSE])
  unc_m <- as.matrix(uu$data[!all_na, , drop = FALSE])
  idx <- if (!is.null(cc$index)) cc$index[!all_na] else as.character(seq_len(nrow(conc_m)))
  rownames(conc_m) <- rownames(unc_m) <- idx

  structure(list(conc = conc_m, unc = unc_m, index_col = index_col,
                 metrics = .species_metrics(conc_m, unc_m)),
            class = "sa_data")
}

# Species metrics as in ESAT DataHandler._load_data:
# d = (x - s) / s if x > s else 0 ; S/N = mean(d) ; quantiles with linear interpolation.
.species_metrics <- function(conc, unc) {
  d <- (conc - unc) / unc
  d[conc <= unc] <- 0
  sn <- colSums(d, na.rm = TRUE) / nrow(d)
  q <- function(p) apply(conc, 2, stats::quantile, probs = p, na.rm = TRUE, type = 7, names = FALSE)
  data.frame(Category = rep("strong", ncol(conc)), `S/N` = sn,
             Min = apply(conc, 2, min, na.rm = TRUE), `25th` = q(0.25), `50th` = q(0.5),
             `75th` = q(0.75), Max = apply(conc, 2, max, na.rm = TRUE),
             row.names = colnames(conc), check.names = FALSE, stringsAsFactors = FALSE)
}

#' Set the category of one or more species
#'
#' \code{"strong"}: unchanged; \code{"weak"}: uncertainty multiplied by 3;
#' \code{"bad"}: species excluded from the model (as in PMF5 and ESAT).
#'
#' @param x An \code{sa_data} object.
#' @param species Character vector of species names.
#' @param category One of \code{"strong"}, \code{"weak"}, \code{"bad"}.
#' @return The modified \code{sa_data} object.
#' @export
set_category <- function(x, species, category = c("strong", "weak", "bad")) {
  stopifnot(inherits(x, "sa_data"))
  category <- match.arg(category)
  miss <- setdiff(species, rownames(x$metrics))
  if (length(miss)) stop("Unknown species: ", paste(miss, collapse = ", "))
  x$metrics[species, "Category"] <- category
  x
}

#' Model-ready matrices
#'
#' Applies the species categories and returns the data (V) and uncertainty (U)
#' matrices passed to the factorization, following ESAT \code{DataHandler.get_data}:
#' bad species removed, weak species uncertainty x3, zeros replaced by 1e-12. The extra
#' modelling uncertainty (\code{\link{set_extra_uncertainty}}), if any, is applied first.
#'
#' Unlike ESAT, rows with a missing value in either table are removed (ESAT's
#' filter keeps them unless both tables are missing, which then makes the model
#' validation fail).
#'
#' @param x An \code{sa_data} object.
#' @return A list with matrices \code{V} and \code{U}.
#' @export
sa_matrices <- function(x) {
  stopifnot(inherits(x, "sa_data"))
  cat_ <- x$metrics$Category
  keep <- rownames(x$metrics)[cat_ != "bad"]
  weak <- rownames(x$metrics)[cat_ == "weak"]
  V <- x$conc[, keep, drop = FALSE]
  U <- x$unc[, keep, drop = FALSE]
  if (!is.null(x$extra_unc) && x$extra_unc > 0) U <- sqrt(U^2 + (x$extra_unc / 100 * V)^2)
  if (length(weak)) U[, weak] <- U[, weak] * 3
  ok <- stats::complete.cases(V) & stats::complete.cases(U)
  if (any(!ok)) warning(sum(!ok), " sample(s) with missing values removed.")
  V <- V[ok, , drop = FALSE]
  U <- U[ok, , drop = FALSE]
  V[V == 0] <- .EPSILON
  U[U == 0] <- .EPSILON
  # dispersion normalized data: factor of each sample, carried to the models
  if (!is.null(x$dn)) attr(V, "dn") <- x$dn[rownames(V)]
  list(V = V, U = U)
}

#' @export
print.sa_data <- function(x, ...) {
  cat("<sa_data>", nrow(x$conc), "samples x", ncol(x$conc), "species\n")
  tab <- table(factor(x$metrics$Category, levels = c("strong", "weak", "bad")))
  cat("Categories:", paste(names(tab), tab, sep = "=", collapse = ", "), "\n")
  if (!is.null(x$total)) cat("Total variable:", x$total, "\n")
  if (!is.null(x$extra_unc) && x$extra_unc > 0) cat("Extra modelling uncertainty:", x$extra_unc, "%\n")
  cat("\n")
  m <- x$metrics
  m[-1] <- lapply(m[-1], signif, 4)
  print(m)
  invisible(x)
}
