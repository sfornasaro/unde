# Comparison of two models (e.g. conventional PMF and DN-PMF).

.species_share <- function(model, scale = "ambient") {
  W <- ambient_contributions(model, scale)
  m <- colMeans(W) * model$H                       # factors x species: mean modelled conc.
  sweep(m, 2, pmax(colSums(m), 1e-300), "/") * 100
}

#' Compare two models
#'
#' Matches the factors of two models with the same number of factors (best one-to-one
#' matching of the profiles scaled by the species means) and compares profiles and
#' contributions. Typical use: conventional PMF against dispersion normalized PMF
#' (DN-PMF), where contributions are compared in ambient units.
#' @param a,b Two \code{sa_model}s.
#' @param labels Names of the two models.
#' @return An object of class \code{sa_model_comparison}: \code{factors} (matching,
#'   profile r2, correlation of the ambient contributions, mean share of the species sum
#'   in both models), \code{species} (share of each species attributed to each factor in
#'   the two models), the models with \code{b}'s factors reordered as \code{a}'s.
#' @export
compare_models <- function(a, b, labels = c("A", "B")) {
  if (a$factors != b$factors) stop("The models have different numbers of factors (", a$factors, ", ", b$factors, ").")
  sp <- intersect(colnames(a$H), colnames(b$H))
  if (length(sp) < 2) stop("The models have fewer than two species in common.")
  ids <- intersect(rownames(a$W), rownames(b$W))
  cj <- pmax(colMeans(a$V[, sp, drop = FALSE]), 1e-12)
  mt <- .match_factors(a$H[, sp, drop = FALSE], b$H[, sp, drop = FALSE], cj)
  p <- mt$perm
  Wa <- ambient_contributions(a); Wb <- ambient_contributions(b)
  rG <- vapply(seq_len(a$factors), function(k)
    if (length(ids) > 2) stats::cor(Wa[ids, k], Wb[ids, p[k]]) else NA_real_, 1)
  sa <- .species_share(a)[, sp, drop = FALSE]; sb <- .species_share(b)[p, sp, drop = FALSE]
  la <- .flab(a); lb <- .flab(b)
  fac <- data.frame(factor_a = la, factor_b = lb[p], profile_r2 = mt$r2, contribution_r = rG,
                    share_a = rowMeans(sa), share_b = rowMeans(sb), stringsAsFactors = FALSE)
  names(fac) <- c(labels[1], labels[2], "profile_r2", "contribution_r",
                  paste0("mean_species_share_", labels))
  spec <- data.frame(factor = rep(la, length(sp)), species = rep(sp, each = a$factors),
                     a = as.vector(sa), b = as.vector(sb), stringsAsFactors = FALSE)
  names(spec)[3:4] <- labels
  structure(list(factors = fac, species = spec, a = a, b = b, perm = p, labels = labels, ids = ids),
            class = "sa_model_comparison")
}

#' @export
print.sa_model_comparison <- function(x, ...) {
  cat("<sa_model_comparison>", x$labels[1], "vs", x$labels[2], "|", nrow(x$factors), "factors |",
      length(x$ids), "common samples\n")
  f <- x$factors; num <- vapply(f, is.numeric, TRUE); f[num] <- lapply(f[num], round, 3)
  print(f, row.names = FALSE)
  invisible(x)
}

.time_of <- function(model, ids) {
  t <- parse_sample_dates(ids)
  if (is.null(t)) stop("Sample identifiers are not dates: no time patterns.")
  t
}

#' Plot the comparison of two models
#'
#' @param x An \code{sa_model_comparison}.
#' @param type \code{"species"} (share of each species attributed to each factor),
#'   \code{"timeseries"}, \code{"diel"} (mean by hour of the day; sub-daily data) or
#'   \code{"seasonal"} (mean by month) of the contributions.
#' @param scale_b Contributions of the second model: \code{"ambient"} or
#'   \code{"normalized"} (for a DN-PMF model, the normalized contributions follow the
#'   emissions more closely).
#' @export
plot_compare_models <- function(x, type = c("species", "timeseries", "diel", "seasonal"),
                                scale_b = c("ambient", "normalized")) {
  type <- match.arg(type); scale_b <- match.arg(scale_b)
  lab <- x$labels
  cols <- stats::setNames(.pal[1:2], lab)
  if (type == "species") {
    d <- rbind(data.frame(model = lab[1], factor = x$species$factor, species = x$species$species, value = x$species[[lab[1]]]),
               data.frame(model = lab[2], factor = x$species$factor, species = x$species$species, value = x$species[[lab[2]]]))
    d$model <- factor(d$model, levels = lab)
    d$species <- factor(d$species, levels = unique(x$species$species))
    d$factor <- factor(d$factor, levels = unique(x$species$factor))
    return(ggplot2::ggplot(d, ggplot2::aes(.data$species, .data$value, fill = .data$model)) +
      ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8), width = 0.75) +
      ggplot2::scale_fill_manual(values = cols, name = NULL) +
      ggplot2::facet_wrap(~factor, ncol = 1) +
      ggplot2::labs(x = NULL, y = "% of species total", title = "Share of each species, by factor",
                    subtitle = paste(lab, collapse = " vs ")) +
      theme_unde() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1)))
  }
  ids <- x$ids
  Wa <- ambient_contributions(x$a)[ids, , drop = FALSE]
  Wb <- ambient_contributions(x$b, scale_b)[ids, x$perm, drop = FALSE]
  # each series relative to its own mean, so that the two models share one axis
  Wa <- sweep(Wa, 2, colMeans(Wa), "/"); Wb <- sweep(Wb, 2, colMeans(Wb), "/")
  fl <- .flab(x$a)
  t <- .time_of(x$a, ids)
  lb <- if (is_dn(x$b) && scale_b == "normalized") paste(lab[2], "(normalized)") else lab[2]
  cols <- stats::setNames(.pal[1:2], c(lab[1], lb))
  long <- function(W, nm) data.frame(model = nm, factor = rep(fl, each = nrow(W)), t = rep(t, ncol(W)),
                                     value = as.vector(W))
  d <- rbind(long(Wa, lab[1]), long(Wb, lb))
  d$model <- factor(d$model, levels = c(lab[1], lb)); d$factor <- factor(d$factor, levels = fl)
  ylab <- "Contribution / its mean"
  if (type == "timeseries") {
    return(ggplot2::ggplot(d, ggplot2::aes(.data$t, .data$value, colour = .data$model)) +
      ggplot2::geom_line(linewidth = 0.35, alpha = 0.8) +
      ggplot2::scale_colour_manual(values = cols, name = NULL) +
      ggplot2::facet_wrap(~factor, ncol = 1, scales = "free_y") +
      ggplot2::labs(x = NULL, y = ylab, title = "Factor contributions") + theme_unde())
  }
  if (type == "diel") {
    hr <- as.integer(format(d$t, "%H"))
    if (length(unique(hr)) < 4) stop("Daily or coarser data: no diel cycle.")
    d$g <- hr; xl <- "Hour of the day"; br <- seq(0, 23, 3)
  } else {
    d$g <- as.integer(format(d$t, "%m")); xl <- "Month"; br <- 1:12
  }
  a <- stats::aggregate(value ~ model + factor + g, d, mean)
  ggplot2::ggplot(a, ggplot2::aes(.data$g, .data$value, colour = .data$model)) +
    ggplot2::geom_hline(yintercept = 1, colour = .ink[["muted"]], linewidth = 0.3, linetype = "dashed") +
    ggplot2::geom_line(linewidth = 0.8) + ggplot2::geom_point(size = 1.6) +
    ggplot2::scale_colour_manual(values = cols, name = NULL) +
    ggplot2::scale_x_continuous(breaks = br) +
    ggplot2::facet_wrap(~factor, scales = "free_y") +
    ggplot2::labs(x = xl, y = paste("Mean", tolower(ylab)),
                  title = if (type == "diel") "Diel cycle of the contributions" else "Seasonal cycle of the contributions") +
    theme_unde()
}
