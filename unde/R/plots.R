# Plotting functions (ggplot2). Colour: a fixed-order categorical palette validated for
# colour-vision deficiencies (8 slots); text in neutral inks; one y axis per panel (the
# EPA PMF profile chart, which mixes a log concentration axis and a % axis, is drawn as
# two aligned panels).

.pal <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948")
.ink <- c(primary = "#0b0b0b", secondary = "#52514e", muted = "#8a8984", grid = "#e7e6e2",
          surface = "#fcfcfb")

#' unde colour palette and theme
#'
#' \code{unde_palette(n)} returns the first \code{n} colours of the fixed categorical
#' order (at most 8: beyond that, plots use small multiples instead of more hues).
#' \code{theme_unde()} is the ggplot2 theme used by all plots.
#' @param n Number of colours.
#' @param base_size Base font size.
#' @export
unde_palette <- function(n) {
  if (n > length(.pal)) stop("At most ", length(.pal), " categorical colours; use small multiples.")
  .pal[seq_len(n)]
}

#' @rdname unde_palette
#' @export
theme_unde <- function(base_size = 11) {
  ggplot2::theme_minimal(base_size = base_size) +
    ggplot2::theme(
      text = ggplot2::element_text(colour = .ink[["primary"]]),
      axis.text = ggplot2::element_text(colour = .ink[["secondary"]]),
      axis.title = ggplot2::element_text(colour = .ink[["secondary"]]),
      strip.text = ggplot2::element_text(colour = .ink[["primary"]], face = "bold", hjust = 0),
      panel.grid.major = ggplot2::element_line(colour = .ink[["grid"]], linewidth = 0.3),
      panel.grid.minor = ggplot2::element_blank(),
      plot.background = ggplot2::element_rect(fill = .ink[["surface"]], colour = NA),
      legend.position = "bottom",
      legend.title = ggplot2::element_blank(),
      plot.title = ggplot2::element_text(face = "bold", size = base_size * 1.15),
      plot.subtitle = ggplot2::element_text(colour = .ink[["secondary"]]))
}

.factor_scale <- function(labels, aes = c("fill", "colour")) {
  aes <- match.arg(aes)
  cols <- if (length(labels) <= length(.pal)) stats::setNames(.pal[seq_along(labels)], labels)
          else stats::setNames(rep(.pal[1], length(labels)), labels)
  if (aes == "fill") ggplot2::scale_fill_manual(values = cols, breaks = labels)
  else ggplot2::scale_colour_manual(values = cols, breaks = labels)
}

.flab <- function(model) {
  l <- factor_labels(model)
  stats::setNames(l, rownames(model$H))
}

.xaxis <- function(model) {
  d <- parse_sample_dates(rownames(model$W))
  x <- if (is.null(d)) seq_len(nrow(model$W)) else d
  # segments: a gap longer than 5x the median sampling interval breaks the lines
  dx <- as.numeric(diff(x))
  seg <- if (length(dx)) cumsum(c(0, dx > 5 * stats::median(dx))) else 0
  list(x = x, date = !is.null(d), seg = seg)
}

#' Factor profiles (EPA PMF style)
#'
#' Left panel: concentration of each species in each factor (log scale), with optional
#' error bars from a bootstrap (5th-95th percentile) or DISP (interval at a dQmax).
#' Right panel: \% of each species total apportioned to the factor.
#'
#' @param model An \code{sa_model}.
#' @param errors Optional \code{sa_bootstrap}, \code{sa_disp} or \code{sa_bsdisp} of the same model.
#' @param dQmax For DISP/BS-DISP errors, the dQmax level (default: the smallest).
#' @param type \code{"both"}, \code{"concentration"} or \code{"percent"}.
#' @param species Species to show (default all).
#' @return A ggplot (or a patchwork for \code{"both"}).
#' @export
plot_profiles <- function(model, errors = NULL, dQmax = NULL,
                          type = c("both", "concentration", "percent"), species = NULL) {
  type <- match.arg(type)
  lab <- .flab(model)
  d <- tidy_model(model, "profiles")
  if (!is.null(species)) d <- d[d$species %in% species, ]
  d$label <- factor(lab[d$factor], levels = lab)
  d$species <- factor(d$species, levels = colnames(model$H))
  pos <- d$concentration[d$concentration > 0]
  # floor: the smallest value, but not below 1e-5 of the largest (multiplicative updates leave
  # elements near 1e-70 that would squash the scale)
  floor_ <- if (length(pos)) 10^floor(log10(max(min(pos), 1e-5 * max(pos)))) else 1e-6
  d$conc_plot <- pmax(d$concentration, floor_)
  # error bars
  e <- NULL
  if (!is.null(errors)) {
    if (inherits(errors, "sa_bootstrap")) {
      e <- do.call(rbind, lapply(names(errors$stats), function(f) {
        s <- errors$stats[[f]]
        data.frame(factor = f, species = s$species, lo = s$p05, hi = s$p95)
      }))
    } else if (inherits(errors, c("sa_disp", "sa_bsdisp"))) {
      iv <- errors$intervals
      lev <- dQmax %||% min(iv$dQmax)
      iv <- iv[iv$dQmax == lev, ]
      fac <- if (is.numeric(iv$factor)) paste0("Factor ", iv$factor) else iv$factor
      # intervals are on the normalized base; rescale to the model's profiles
      e <- data.frame(factor = fac, species = iv$species, lo = iv$min, hi = iv$max, base = iv$base)
      cur <- d$concentration[match(paste(e$factor, e$species), paste(d$factor, d$species))]
      sc <- ifelse(is.finite(cur / e$base) & e$base > 0, cur / e$base, 1)
      e$lo <- e$lo * sc; e$hi <- e$hi * sc
    }
    if (!is.null(e)) {
      if (!is.null(species)) e <- e[e$species %in% species, ]
      e$label <- factor(lab[e$factor], levels = lab)
      e$species <- factor(e$species, levels = colnames(model$H))
      e$lo <- pmax(e$lo, floor_); e$hi <- pmax(e$hi, floor_)
    }
  }
  base_x <- ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1, vjust = 1, size = 8))
  pc <- ggplot2::ggplot(d, ggplot2::aes(x = .data$species)) +
    ggplot2::geom_segment(ggplot2::aes(xend = .data$species, y = floor_, yend = .data$conc_plot,
                                       colour = .data$label), linewidth = 3.2, lineend = "butt") +
    ggplot2::scale_y_log10(labels = function(x) formatC(x, format = "g", digits = 2)) +
    .factor_scale(levels(d$label), "colour") +
    ggplot2::facet_wrap(~label, ncol = 1, strip.position = "top") +
    ggplot2::labs(x = NULL, y = "Concentration (log scale)", title = "Factor profiles") +
    theme_unde() + base_x + ggplot2::theme(legend.position = "none")
  if (!is.null(e)) pc <- pc + ggplot2::geom_errorbar(data = e, ggplot2::aes(ymin = .data$lo, ymax = .data$hi),
                                                       width = 0.35, linewidth = 0.4, colour = .ink[["primary"]])
  pp <- ggplot2::ggplot(d, ggplot2::aes(x = .data$species, y = .data$percent_species)) +
    ggplot2::geom_col(ggplot2::aes(fill = .data$label), width = 0.7) +
    ggplot2::scale_y_continuous(breaks = c(0, 50, 100)) +
    ggplot2::coord_cartesian(ylim = c(0, 100)) +
    .factor_scale(levels(d$label), "fill") +
    ggplot2::facet_wrap(~label, ncol = 1) +
    ggplot2::labs(x = NULL, y = "% of species total", title = "Share of each species") +
    theme_unde() + base_x + ggplot2::theme(legend.position = "none")
  switch(type, concentration = pc, percent = pp,
         both = patchwork::wrap_plots(pc, pp, ncol = 2))
}

#' Factor contributions over time
#'
#' @param model An \code{sa_model}.
#' @param total Optional total variable: contributions in its units (\eqn{g_{ik} f_{k,total}}).
#' @param factors Factors to show (internal names or labels).
#' @param scale For dispersion normalized models (DN-PMF): ambient or normalized contributions.
#' @return A ggplot (small multiples, one panel per factor).
#' @export
plot_contributions <- function(model, total = NULL, factors = NULL, scale = c("ambient", "normalized")) {
  scale <- match.arg(scale)
  lab <- .flab(model)
  ser <- if (is.null(total)) ambient_contributions(model, scale) else factor_contributions(model, total, scale)$series
  ax <- .xaxis(model)
  d <- data.frame(x = rep(ax$x, ncol(ser)), factor = rep(colnames(ser), each = nrow(ser)),
                  value = as.vector(ser), seg = rep(ax$seg, ncol(ser)))
  d$label <- factor(lab[d$factor], levels = lab)
  if (!is.null(factors)) d <- d[d$factor %in% factors | as.character(d$label) %in% factors, ]
  ylab <- if (is.null(total)) "Normalized contribution (mean = 1)" else paste0("Contribution to ", total)
  if (is_dn(model)) ylab <- paste0(ylab, if (scale == "ambient") ", ambient (DN-PMF)" else ", dispersion normalized")
  ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$value, colour = .data$label,
                                  group = interaction(.data$label, .data$seg))) +
    ggplot2::geom_line(linewidth = 0.5) + ggplot2::geom_point(size = 0.6) +
    .factor_scale(levels(d$label), "colour") +
    ggplot2::facet_wrap(~label, ncol = 1, scales = "free_y") +
    ggplot2::labs(x = if (ax$date) NULL else "Sample", y = ylab, title = "Factor contributions") +
    theme_unde() + ggplot2::theme(legend.position = "none")
}

#' Factor shares of the total
#' @param model An \code{sa_model}.
#' @param total Optional total variable (otherwise the sum of the modelled species).
#' @export
plot_factor_shares <- function(model, total = NULL) {
  lab <- .flab(model)
  s <- factor_contributions(model, total)$shares
  s$label <- factor(lab[s$factor], levels = rev(lab))
  ggplot2::ggplot(s, ggplot2::aes(.data$percent, .data$label, fill = .data$label)) +
    ggplot2::geom_col(width = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = sprintf("%.1f %%", .data$percent)), hjust = -0.15,
                       colour = .ink[["primary"]], size = 3.6) +
    .factor_scale(lab, "fill") +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.15))) +
    ggplot2::labs(x = paste0("% of ", total %||% "total of modelled species"), y = NULL,
                  title = "Factor contributions to the total") +
    theme_unde() + ggplot2::theme(legend.position = "none", panel.grid.major.y = ggplot2::element_blank())
}

#' Factor fingerprints
#'
#' Share of each species total apportioned to each factor, as stacked bars (one per
#' species). With more than 8 factors, small multiples are used.
#' @param model An \code{sa_model}.
#' @export
plot_fingerprint <- function(model) {
  lab <- .flab(model)
  d <- tidy_model(model, "profiles")
  d$label <- factor(lab[d$factor], levels = rev(lab))
  d$species <- factor(d$species, levels = rev(colnames(model$H)))
  if (model$factors > length(.pal)) {
    return(ggplot2::ggplot(d, ggplot2::aes(.data$percent_species, .data$species)) +
             ggplot2::geom_col(fill = .pal[1], width = 0.7) + ggplot2::facet_wrap(~label) +
             ggplot2::labs(x = "% of species total", y = NULL, title = "Fingerprints") + theme_unde())
  }
  ggplot2::ggplot(d, ggplot2::aes(.data$percent_species, .data$species, fill = .data$label)) +
    ggplot2::geom_col(width = 0.75, colour = .ink[["surface"]], linewidth = 0.4) +
    .factor_scale(lab, "fill") +
    ggplot2::scale_x_continuous(expand = c(0, 0)) +
    ggplot2::guides(fill = ggplot2::guide_legend(nrow = 1)) +
    ggplot2::labs(x = "% of species total", y = NULL, title = "Fingerprints") + theme_unde()
}

#' G-space plot
#'
#' Scatter of the contributions of two factors (EPA PMF G-space plot), used to judge
#' rotational ambiguity: well-defined solutions have points along both axes (edges).
#' @param model An \code{sa_model}.
#' @param f1,f2 Factor indices or internal names.
#' @export
plot_gspace <- function(model, f1 = 1, f2 = 2) {
  lab <- .flab(model)
  n1 <- if (is.numeric(f1)) colnames(model$W)[f1] else f1
  n2 <- if (is.numeric(f2)) colnames(model$W)[f2] else f2
  d <- data.frame(x = model$W[, n1], y = model$W[, n2])
  ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$y)) +
    ggplot2::geom_hline(yintercept = 0, colour = .ink[["muted"]], linewidth = 0.3) +
    ggplot2::geom_vline(xintercept = 0, colour = .ink[["muted"]], linewidth = 0.3) +
    ggplot2::geom_point(colour = .pal[1], alpha = 0.6, size = 1.6) +
    ggplot2::labs(x = lab[[n1]], y = lab[[n2]], title = "G-space",
                  subtitle = "Normalized contributions of two factors") +
    theme_unde()
}

#' Scaled residuals
#' @param model An \code{sa_model}.
#' @param species Species to show (default all).
#' @param bins Histogram bins.
#' @export
plot_residuals <- function(model, species = NULL, bins = 30) {
  R <- stats::residuals(model, scaled = TRUE)
  sp <- species %||% colnames(R)
  d <- data.frame(species = factor(rep(sp, each = nrow(R)), levels = sp), r = as.vector(R[, sp, drop = FALSE]))
  ggplot2::ggplot(d, ggplot2::aes(.data$r)) +
    ggplot2::geom_histogram(bins = bins, fill = .pal[1], colour = .ink[["surface"]], linewidth = 0.2) +
    ggplot2::geom_vline(xintercept = c(-3, 3), linetype = "dashed", colour = .ink[["secondary"]], linewidth = 0.4) +
    ggplot2::facet_wrap(~species, scales = "free_y") +
    ggplot2::labs(x = "Scaled residual (residual / uncertainty)", y = "Samples", title = "Scaled residuals",
                  subtitle = "Dashed lines: +-3") + theme_unde()
}

#' Observed vs predicted concentrations
#' @param model An \code{sa_model}.
#' @param species One species.
#' @param type \code{"scatter"} or \code{"time"}.
#' @export
plot_obs_pred <- function(model, species, type = c("scatter", "time")) {
  type <- match.arg(type)
  obs <- model$V[, species]; pre <- stats::fitted(model)[, species]
  if (type == "scatter") {
    fit <- stats::lm(obs ~ pre)
    d <- data.frame(pred = pre, obs = obs)
    lim <- range(c(obs, pre))
    ggplot2::ggplot(d, ggplot2::aes(.data$pred, .data$obs)) +
      ggplot2::geom_abline(slope = 1, intercept = 0, colour = .ink[["muted"]], linetype = "dashed") +
      ggplot2::geom_point(colour = .pal[1], alpha = 0.6, size = 1.6) +
      ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = .pal[2], linewidth = 0.8) +
      ggplot2::coord_equal(xlim = lim, ylim = lim) +
      ggplot2::labs(x = "Predicted", y = "Observed", title = species,
                    subtitle = sprintf("r2 = %.3f, slope = %.3f, intercept = %.3g (dashed: 1:1)",
                                       summary(fit)$r.squared, stats::coef(fit)[2], stats::coef(fit)[1])) +
      theme_unde()
  } else {
    ax <- .xaxis(model)
    d <- data.frame(x = rep(ax$x, 2), value = c(obs, pre), seg = rep(ax$seg, 2),
                    what = factor(rep(c("Observed", "Predicted"), each = length(obs)), levels = c("Observed", "Predicted")))
    ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$value, colour = .data$what,
                                    group = interaction(.data$what, .data$seg))) +
      ggplot2::geom_line(linewidth = 0.5) +
      ggplot2::scale_colour_manual(values = c(Observed = .ink[["muted"]], Predicted = .pal[1])) +
      ggplot2::labs(x = if (ax$date) NULL else "Sample", y = "Concentration", title = species) + theme_unde()
  }
}

#' Q of the runs of a batch
#' @param batch An \code{sa_batch}.
#' @export
plot_q_runs <- function(batch) {
  s <- summary(batch)
  s$run <- factor(s$model, levels = s$model[order(s$Q_robust, decreasing = TRUE)])
  s$status <- ifelse(s$best, "Selected", ifelse(s$converged, "Converged", "Not converged"))
  ggplot2::ggplot(s, ggplot2::aes(.data$Q_robust, .data$run, colour = .data$status, shape = .data$status)) +
    ggplot2::geom_point(size = 2.6) +
    ggplot2::scale_colour_manual(values = c(Selected = .pal[2], Converged = .pal[1], `Not converged` = .ink[["muted"]])) +
    ggplot2::scale_shape_manual(values = c(Selected = 18, Converged = 16, `Not converged` = 4)) +
    ggplot2::labs(x = "Q(robust)", y = "Run", title = "Base runs") + theme_unde()
}

#' Signal-to-noise and categories of the species
#' @param x An \code{sa_data}.
#' @export
plot_sn <- function(x) {
  m <- x$metrics
  d <- data.frame(species = factor(rownames(m), levels = rev(rownames(m))), sn = m$`S/N`,
                  category = factor(m$Category, levels = c("strong", "weak", "bad")))
  ggplot2::ggplot(d, ggplot2::aes(.data$sn, .data$species, fill = .data$category)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::scale_fill_manual(values = c(strong = .pal[1], weak = .pal[4], bad = .ink[["muted"]]), drop = FALSE) +
    ggplot2::geom_vline(xintercept = c(0.2, 2), linetype = "dashed", colour = .ink[["secondary"]], linewidth = 0.3) +
    ggplot2::labs(x = "Signal-to-noise (S/N)", y = NULL, title = "Species signal-to-noise",
                  subtitle = "EPA PMF guidance: S/N < 0.2 bad, 0.2-2 weak") + theme_unde()
}

#' Concentration time series of a species
#' @param x An \code{sa_data}.
#' @param species One or more species.
#' @export
plot_species_ts <- function(x, species) {
  d <- parse_sample_dates(rownames(x$conc))
  xx <- if (is.null(d)) seq_len(nrow(x$conc)) else d
  dd <- data.frame(x = rep(xx, length(species)), species = rep(species, each = nrow(x$conc)),
                   value = as.vector(x$conc[, species, drop = FALSE]))
  ggplot2::ggplot(dd, ggplot2::aes(.data$x, .data$value)) +
    ggplot2::geom_line(colour = .pal[1], linewidth = 0.5) +
    ggplot2::facet_wrap(~species, ncol = 1, scales = "free_y") +
    ggplot2::labs(x = if (is.null(d)) "Sample" else NULL, y = "Concentration", title = "Input data") + theme_unde()
}

#' Bootstrap profile distributions
#' @param bs An \code{sa_bootstrap}.
#' @export
plot_bootstrap <- function(bs) {
  lab <- .flab(bs$base)
  d <- do.call(rbind, lapply(names(bs$stats), function(f) data.frame(factor = f, bs$stats[[f]])))
  d$label <- factor(lab[d$factor], levels = lab)
  d$species <- factor(d$species, levels = colnames(bs$base$H))
  pos <- c(d$base, d$p05)[c(d$base, d$p05) > 0]
  fl <- if (length(pos)) 10^floor(log10(max(min(pos, na.rm = TRUE), 1e-5 * max(pos, na.rm = TRUE)))) else 1e-6
  for (v in c("p05", "p25", "median", "p75", "p95", "base")) d[[v]] <- pmax(d[[v]], fl)
  ggplot2::ggplot(d, ggplot2::aes(x = .data$species)) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = .data$p05, ymax = .data$p95), colour = .ink[["muted"]], linewidth = 0.5) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = .data$p25, ymax = .data$p75, colour = .data$label), linewidth = 3) +
    ggplot2::geom_point(ggplot2::aes(y = .data$base), shape = 23, size = 2, fill = .ink[["surface"]], colour = .ink[["primary"]]) +
    .factor_scale(levels(d$label), "colour") +
    ggplot2::scale_y_log10() + ggplot2::facet_wrap(~label, ncol = 1) +
    ggplot2::labs(x = NULL, y = "Concentration (log scale)", title = "Bootstrap profiles",
                  subtitle = "Bar: 25th-75th percentile; line: 5th-95th; diamond: base run") +
    theme_unde() + ggplot2::theme(legend.position = "none",
                                   axis.text.x = ggplot2::element_text(angle = 60, hjust = 1, size = 8))
}

#' DISP or BS-DISP intervals
#' @param x An \code{sa_disp} or \code{sa_bsdisp}.
#' @param dQmax dQmax level (default: the smallest).
#' @export
plot_disp <- function(x, dQmax = NULL) {
  iv <- x$intervals
  lev <- dQmax %||% min(iv$dQmax)
  iv <- iv[iv$dQmax == lev, ]
  lab <- .flab(x$base)
  fac <- if (is.numeric(iv$factor)) paste0("Factor ", iv$factor) else iv$factor
  iv$label <- factor(lab[fac], levels = lab)
  iv$species <- factor(iv$species, levels = colnames(x$base$H))
  pos <- c(iv$base, iv$min)[c(iv$base, iv$min) > 0]
  fl <- if (length(pos)) 10^floor(log10(max(min(pos, na.rm = TRUE), 1e-5 * max(pos, na.rm = TRUE)))) else 1e-6
  for (v in c("base", "min", "max")) iv[[v]] <- pmax(iv[[v]], fl)
  ttl <- if (inherits(x, "sa_bsdisp")) "BS-DISP intervals" else "DISP intervals"
  ggplot2::ggplot(iv, ggplot2::aes(x = .data$species)) +
    ggplot2::geom_linerange(ggplot2::aes(ymin = .data$min, ymax = .data$max, colour = .data$label), linewidth = 2.5) +
    ggplot2::geom_point(ggplot2::aes(y = .data$base), shape = 23, size = 2, fill = .ink[["surface"]], colour = .ink[["primary"]]) +
    .factor_scale(levels(iv$label), "colour") +
    ggplot2::scale_y_log10() + ggplot2::facet_wrap(~label, ncol = 1) +
    ggplot2::labs(x = NULL, y = "Concentration (log scale)", title = ttl,
                  subtitle = sprintf("dQmax = %g; diamond: base run", lev)) +
    theme_unde() + ggplot2::theme(legend.position = "none",
                                   axis.text.x = ggplot2::element_text(angle = 60, hjust = 1, size = 8))
}

#' Compare the profiles of two models
#'
#' \% of species total of each factor in two solutions (e.g. base vs constrained, base vs
#' an Fpeak run), side by side.
#' @param a,b \code{sa_model} objects with the same factors and species.
#' @param labels Names of the two solutions.
#' @export
plot_compare_profiles <- function(a, b, labels = c("Base", "Alternative")) {
  da <- tidy_model(a, "profiles"); db <- tidy_model(b, "profiles")
  da$run <- labels[1]; db$run <- labels[2]
  d <- rbind(da, db)
  lab <- .flab(a)
  d$label <- factor(lab[d$factor], levels = lab)
  d$species <- factor(d$species, levels = colnames(a$H))
  d$run <- factor(d$run, levels = labels)
  ggplot2::ggplot(d, ggplot2::aes(.data$species, .data$percent_species, fill = .data$run)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8), width = 0.75) +
    ggplot2::scale_fill_manual(values = stats::setNames(c(.ink[["muted"]], .pal[1]), labels)) +
    ggplot2::facet_wrap(~label, ncol = 1) +
    ggplot2::scale_y_continuous(breaks = c(0, 50, 100)) +
    ggplot2::coord_cartesian(ylim = c(0, 100)) +
    ggplot2::labs(x = NULL, y = "% of species total", title = "Profile comparison") +
    theme_unde() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 60, hjust = 1, size = 8))
}

#' Fpeak: change of Q(robust)
#' @param fp An \code{sa_fpeak}.
#' @export
plot_fpeak <- function(fp) {
  s <- fp$summary
  s <- rbind(data.frame(fpeak = 0, pct_dQ_robust = 0), s[, c("fpeak", "pct_dQ_robust")])
  s <- s[order(s$fpeak), ]
  ggplot2::ggplot(s, ggplot2::aes(.data$fpeak, .data$pct_dQ_robust)) +
    ggplot2::geom_hline(yintercept = 5, linetype = "dashed", colour = .ink[["secondary"]], linewidth = 0.4) +
    ggplot2::geom_line(colour = .pal[1], linewidth = 0.7) +
    ggplot2::geom_point(colour = .pal[1], size = 2.4) +
    ggplot2::labs(x = "Fpeak", y = "% change of Q(robust)", title = "Fpeak runs",
                  subtitle = "Dashed: 5 % (EPA PMF guidance for an acceptable dQ)") + theme_unde()
}

#' Indicators against the number of factors
#'
#' Small multiples (one panel and one y axis per indicator) from \code{\link{sa_explore_factors}}.
#' Dashed lines mark the reference values (Q/Qexp = 1, mapping threshold, 0 swaps).
#' @param x An \code{sa_explore}.
#' @param indicators Columns of \code{x$table} to show.
#' @export
plot_explore <- function(x, indicators = NULL) {
  t <- x$table
  lab <- c(Q_robust_Qexp = "Q(robust)/Qexp", dQrobust_pct = "Q(robust) decrease from p-1 (%)",
           IM = "IM (max mean scaled residual)", IS = "IS (max SD scaled residual)",
           pct_beyond3 = "Scaled residuals beyond +-3 (%)", n_species_KS = "Species failing KS test",
           mean_r2 = "Mean obs/pred r2", run_profile_r2 = "Profile reproducibility across runs (r2)",
           bs_min_mapped = "Lowest BS mapping (%)", bs_unmapped = "Unmapped BS factors (%)",
           disp_swaps = "DISP swaps at smallest dQmax (%)", min_parent_r2 = "Lowest r2 with parent factor",
           cv = "Cross-validation error")
  if (is.null(indicators)) indicators <- names(lab)
  indicators <- intersect(indicators, names(t))
  indicators <- indicators[vapply(indicators, function(i) any(is.finite(t[[i]])), TRUE)]
  d <- do.call(rbind, lapply(indicators, function(i)
    data.frame(factors = t$factors, indicator = lab[[i]], value = t[[i]], se = if (i == "cv") t$cv_se else NA)))
  d$indicator <- factor(d$indicator, levels = unname(lab[indicators]))
  ref <- data.frame(indicator = factor(c(lab[["Q_robust_Qexp"]], lab[["bs_min_mapped"]], lab[["disp_swaps"]]),
                                       levels = levels(d$indicator)),
                    y = c(1, x$params$bs_threshold, 0))
  ref <- ref[!is.na(ref$indicator), ]
  d <- d[is.finite(d$value), ]
  multi <- d[d$indicator %in% names(which(table(d$indicator) > 1)), ]
  ggplot2::ggplot(d, ggplot2::aes(.data$factors, .data$value)) +
    ggplot2::geom_hline(data = ref, ggplot2::aes(yintercept = .data$y), linetype = "dashed",
                        colour = .ink[["muted"]], linewidth = 0.4) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$value - .data$se, ymax = .data$value + .data$se),
                           width = 0.15, colour = .pal[1], na.rm = TRUE) +
    ggplot2::geom_line(data = multi, colour = .pal[1], linewidth = 0.7) +
    ggplot2::geom_point(colour = .pal[1], size = 2.2) +
    ggplot2::facet_wrap(~indicator, scales = "free_y", ncol = 3) +
    ggplot2::scale_x_continuous(breaks = x$factors) +
    ggplot2::labs(x = "Number of factors", y = NULL, title = "Choice of the number of factors") +
    theme_unde()
}

#' Factor genealogy
#'
#' Each factor of the solution with p factors linked to its most similar factor (r2 of the
#' profiles scaled by species means) in the solution with p-1 factors.
#' @param x An \code{sa_explore}.
#' @param labels Optional named list (by number of factors) of factor labels.
#' @export
plot_genealogy <- function(x, labels = NULL) {
  nodes <- do.call(rbind, lapply(x$solutions, function(s) {
    p <- nrow(s$model$H)
    lb <- if (!is.null(labels[[as.character(p)]])) labels[[as.character(p)]] else .top_species(s$model)
    data.frame(factors = p, factor = seq_len(p), label = lb)
  }))
  edges <- do.call(rbind, lapply(x$solutions, `[[`, "genealogy"))
  # display order: children placed under their parents to limit crossings
  pos <- list()
  for (p in x$factors) {
    e <- edges[!is.null(edges) & edges$factors == p, , drop = FALSE]
    pos[[as.character(p)]] <- if (is.null(e) || !nrow(e)) seq_len(p) else {
      pp <- pos[[as.character(p - 1)]]
      order(order(pp[e$parent], -e$r2))
    }
  }
  ypos <- function(p, f) mapply(function(a, b) pos[[as.character(a)]][b], p, f)
  nodes$y <- ypos(nodes$factors, nodes$factor)
  if (!is.null(edges) && nrow(edges)) {
    edges$y0 <- ypos(edges$factors - 1, edges$parent); edges$y1 <- ypos(edges$factors, edges$factor)
  }
  g <- ggplot2::ggplot()
  if (!is.null(edges) && nrow(edges)) {
    edges$r2 <- pmax(edges$r2, 0)
    g <- g + ggplot2::geom_segment(data = edges, ggplot2::aes(x = .data$factors - 1, y = .data$y0,
                                                              xend = .data$factors, yend = .data$y1,
                                                              linewidth = .data$r2, alpha = .data$r2),
                                   colour = .pal[1], lineend = "round") +
      ggplot2::scale_linewidth(range = c(0.2, 2), limits = c(0, 1), name = "Profile r2") +
      ggplot2::scale_alpha(range = c(0.25, 1), limits = c(0, 1), name = "Profile r2")
  }
  g + ggplot2::geom_point(data = nodes, ggplot2::aes(.data$factors, .data$y), size = 3,
                          colour = .ink[["primary"]], fill = "white", shape = 21, stroke = 1) +
    ggplot2::geom_label(data = nodes, ggplot2::aes(.data$factors, .data$y, label = .data$label),
                        size = 2.7, hjust = 0, nudge_x = 0.1, colour = .ink[["secondary"]], fill = "white",
                        label.size = 0, label.padding = ggplot2::unit(0.1, "lines")) +
    ggplot2::scale_x_continuous(breaks = x$factors, expand = ggplot2::expansion(add = c(0.2, 0.8))) +
    ggplot2::scale_y_reverse(breaks = NULL) +
    ggplot2::labs(x = "Number of factors", y = NULL, title = "Factor genealogy",
                  subtitle = "Links: most similar factor with one factor less (width = profile r2); labels: main species") +
    theme_unde() + ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
}

.top_species <- function(model, n = 2) {
  H <- model$H; sh <- sweep(H, 2, pmax(colSums(H), 1e-12), "/")
  apply(sh, 1, function(r) paste(colnames(H)[order(r, decreasing = TRUE)[seq_len(min(n, ncol(H)))]], collapse = ", "))
}

#' Cross-validation error against the number of factors
#' @param x An \code{sa_cv} (or an \code{sa_explore} computed with \code{cv = TRUE}).
#' @param robust Plot the robust criterion.
#' @export
plot_cv <- function(x, robust = FALSE) {
  if (inherits(x, "sa_explore")) x <- x$cv
  if (is.null(x)) stop("No cross-validation results.")
  s <- x$summary
  y <- if (robust) s$cv_robust else s$cv; se <- if (robust) s$cv_robust_se else s$cv_se
  d <- data.frame(factors = s$factors, y = y, lo = y - se, hi = y + se)
  sug <- x$suggested[if (robust) "cv_robust" else "cv", ]
  d$mark <- ifelse(d$factors == sug[["one_se"]], "One-SE rule", ifelse(d$factors == sug[["min"]], "Minimum", "Other"))
  d$mark[d$factors == sug[["one_se"]] & d$factors == sug[["min"]]] <- "Minimum and one-SE rule"
  ggplot2::ggplot(d, ggplot2::aes(.data$factors, .data$y)) +
    ggplot2::geom_hline(yintercept = min(d$hi[d$factors == sug[["min"]]]), linetype = "dashed",
                        colour = .ink[["muted"]], linewidth = 0.4) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = .data$lo, ymax = .data$hi), width = 0.15, colour = .pal[1]) +
    ggplot2::geom_line(colour = .pal[1], linewidth = 0.7) +
    ggplot2::geom_point(ggplot2::aes(fill = .data$mark), shape = 21, size = 3, colour = "white", stroke = 0.8) +
    ggplot2::scale_fill_manual(values = c(Other = .pal[1], Minimum = .pal[2], `One-SE rule` = .pal[3],
                                          `Minimum and one-SE rule` = .pal[2]), name = NULL) +
    ggplot2::scale_x_continuous(breaks = d$factors) + ggplot2::scale_y_log10() +
    ggplot2::labs(x = "Number of factors", y = if (robust) "Robust CV error (log)" else "CV error (log)",
                  title = "Twice cross-validation", subtitle = "Mean +- SE over folds; dashed: one-SE threshold") +
    theme_unde()
}

#' Profiles and intervals: unde against EPA PMF 5.0
#'
#' For each factor (one panel) and species: the PMF5 base value and the unde value, with
#' the intervals of the chosen method (DISP at one dQmax level, or the bootstrap 5th-95th
#' percentiles) from both programs.
#' @param x A \code{pmf5_comparison} (\code{\link{compare_pmf5}}).
#' @param interval \code{"disp"} or \code{"bs"}.
#' @param dQmax DISP level (default: the smallest available).
#' @param log Logarithmic concentration axis.
#' @export
plot_compare_pmf5 <- function(x, interval = c("disp", "bs"), dQmax = NULL, log = TRUE) {
  interval <- match.arg(interval)
  p <- x$profiles
  if (interval == "disp") {
    lv <- dQmax %||% (x$levels[1] %||% sub("pmf5_disp(\\d+)_min", "\\1", grep("^pmf5_disp\\d+_min$", names(p), value = TRUE)[1]))
    cols <- list(PMF5 = paste0("pmf5_disp", lv, c("_min", "_max")), unde = paste0("unde_disp", lv, c("_min", "_max")))
    sub <- sprintf("DISP intervals, dQmax = %s", lv)
  } else {
    cols <- list(PMF5 = c("pmf5_bs_p05", "pmf5_bs_p95"), unde = c("unde_bs_p05", "unde_bs_p95"))
    sub <- "Bootstrap 5th-95th percentiles"
  }
  base_col <- c(PMF5 = "pmf5", unde = if ("unde" %in% names(p)) "unde" else "pmf5")
  d <- do.call(rbind, lapply(names(cols), function(s) {
    if (!all(cols[[s]] %in% names(p))) return(NULL)
    data.frame(program = s, factor = paste("Factor", p$factor), species = p$species,
               lo = p[[cols[[s]][1]]], hi = p[[cols[[s]][2]]],
               base = if (s == "PMF5") p$pmf5 else p[[base_col[["unde"]]]])
  }))
  if (is.null(d) || !nrow(d)) stop("No intervals to plot.")
  d$program <- factor(d$program, levels = c("PMF5", "unde"))
  d$species <- factor(d$species, levels = rev(unique(p$species)))
  d$y <- as.numeric(d$species) + ifelse(d$program == "PMF5", 0.17, -0.17)
  floor_v <- if (log) max(min(c(d$lo, d$base)[c(d$lo, d$base) > 0], na.rm = TRUE) / 3, 1e-6) else 0
  if (log) { d$lo <- pmax(d$lo, floor_v); d$hi <- pmax(d$hi, floor_v); d$base <- pmax(d$base, floor_v) }
  g <- ggplot2::ggplot(d) +
    ggplot2::geom_segment(ggplot2::aes(x = .data$lo, xend = .data$hi, y = .data$y, yend = .data$y,
                                       colour = .data$program), linewidth = 1.6, lineend = "round", alpha = 0.55) +
    ggplot2::geom_point(ggplot2::aes(.data$base, .data$y, colour = .data$program), size = 2.2) +
    ggplot2::scale_colour_manual(values = c(PMF5 = .pal[2], unde = .pal[1]), name = NULL, drop = FALSE) +
    ggplot2::scale_y_continuous(breaks = seq_along(levels(d$species)), labels = levels(d$species)) +
    ggplot2::facet_wrap(~factor, scales = "free_x") +
    ggplot2::labs(x = if (log) "Concentration in the profile (log)" else "Concentration in the profile", y = NULL,
                  title = "unde vs EPA PMF 5.0", subtitle = paste0(sub, "; points: PMF5 base run and unde model")) +
    theme_unde() + ggplot2::theme(panel.grid.minor = ggplot2::element_blank())
  if (log) g <- g + ggplot2::scale_x_log10(breaks = scales::breaks_log(4), labels = function(x) formatC(x, format = "g", digits = 2),
                                           guide = ggplot2::guide_axis(check.overlap = TRUE))
  g + ggplot2::theme(panel.spacing.x = ggplot2::unit(1.2, "lines"))
}

#' Dispersion normalization factors
#'
#' Time series of the factor VC / mean(VC) applied to each sample by
#' \code{\link{sa_dispersion_normalize}} (log scale: values above 1 are samples collected
#' with better than average dispersion, whose concentrations were scaled up).
#' @param data A dispersion normalized \code{sa_data}.
#' @export
plot_dispersion <- function(data) {
  if (is.null(data$dn)) stop("The data are not dispersion normalized.")
  t <- parse_sample_dates(names(data$dn))
  d <- data.frame(x = if (is.null(t)) seq_along(data$dn) else t, f = unname(data$dn))
  g <- ggplot2::ggplot(d, ggplot2::aes(.data$x, .data$f)) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed", colour = .ink[["muted"]], linewidth = 0.4)
  sub_daily <- !is.null(t) && length(unique(format(t, "%H"))) > 3
  if (sub_daily && nrow(d) > 400) {
    # many sub-daily values: faint values and their daily mean
    day <- as.Date(t)
    dm <- stats::aggregate(f ~ day, data.frame(day = day, f = d$f), mean)
    dm <- data.frame(x = as.POSIXct(paste(dm$day, "12:00"), tz = "UTC"), f = dm$f)
    g <- g + ggplot2::geom_line(colour = .pal[1], linewidth = 0.25, alpha = 0.25) +
      ggplot2::geom_line(data = dm, colour = .pal[1], linewidth = 0.8)
  } else g <- g + ggplot2::geom_line(colour = .pal[1], linewidth = 0.35)
  g +
    ggplot2::scale_y_log10() +
    ggplot2::labs(x = NULL, y = "VC / mean VC (log)", title = "Dispersion normalization factor",
                  subtitle = if (sub_daily && nrow(d) > 400) "> 1: better than average dispersion (concentrations scaled up); bold line: daily mean"
                             else "> 1: better than average dispersion (concentrations scaled up)") +
    theme_unde()
}
