# Composite index for the choice of the number of factors, with a traffic light per criterion.

#' Default criteria of the composite index
#'
#' One row per criterion: identifier, family, label, column of the exploration table it is
#' computed from, direction (\code{"lower"} or \code{"higher"} is better) and the two
#' thresholds. The score is 1 at or beyond the green threshold, 0 at or beyond the red one,
#' linear in between; the traffic light is green, red or (in between) yellow.
#' \describe{
#'   \item{fit}{\code{qqexp}: |log(Q(robust)/Qexp)|; \code{gain}: decrease of Q(robust) from p-1
#'     factors divided by the decrease of Qexp, i.e. by the degrees of freedom the p-th
#'     factor consumes (about 1 when it only fits noise); \code{next}: the same ratio for
#'     p+1 factors (a large value means that p leaves real structure unexplained). Together
#'     they look at both sides of p, as the "elbow" of the Q curve. At the edges of the
#'     explored range they are unknown and scored 0.5, so explore one factor beyond the
#'     plausible range.}
#'   \item{residuals}{\code{beyond3}: \% of scaled residuals beyond +-3; \code{is}: largest SD
#'     of the scaled residuals of a species (IS, Lee et al. 1999); \code{struct}: cross-correlation of the residuals
#'     between species (\code{\link{resid_structure}}) relative to its minimum over the
#'     numbers of factors explored (1 = least structure reachable with these data);
#'     \code{acf}: temporal autocorrelation of the residuals (median lag-1 ACF over species,
#'     \code{\link{resid_autocorr}}) above its minimum over the numbers of factors explored.
#'     Both residual-correlation criteria are relative because real data have a floor
#'     (near-duplicate species, meteorology) that no number of factors removes.}
#'   \item{stability}{\code{bs}: lowest bootstrap mapping (\%); \code{disp}: \% of DISP
#'     swaps at the smallest dQmax; \code{dispdq}: largest decrease of Q in DISP (\%);
#'     \code{runs}: reproducibility of the profiles across base runs (r2).}
#'   \item{structure}{\code{reorg}: parents with more than the one expected split (the
#'     solution reorganizes instead of splitting a factor).}
#'   \item{cv}{\code{cv}: twice cross-validation error above its minimum, in standard
#'     errors of the minimum.}
#' }
#' The share of species failing the KS normality test stays in the exploration table but is
#' not a default criterion: on real data it was red at every number of factors (with many
#' samples the test rejects the heavy tails left by outliers). In general, a criterion red at
#' every number of factors points to the data or their uncertainties, not to the number of
#' factors. Thresholds were checked on the synthetic benchmark (true number recovered in
#' 40/40 replicates) and on the EPA example datasets.
#' @return A data frame.
#' @export
factor_index_criteria <- function() {
  data.frame(
    id = c("qqexp", "gain", "next", "beyond3", "is", "struct", "acf", "bs", "disp", "dispdq", "runs", "reorg", "cv"),
    family = c("fit", "fit", "fit", "residuals", "residuals", "residuals", "residuals",
               "stability", "stability", "stability", "stability", "structure", "cv"),
    label = c("|log(Q/Qexp)|", "Q decrease / expected decrease",
              "Same, for one more factor", "Residuals beyond +-3 (%)", "Largest residual SD (IS)",
              "Residual cross-correlation (relative)",
              "Residual autocorrelation, lag 1 (above min.)", "Lowest BS mapping (%)",
              "DISP swaps (%)", "DISP Q decrease (%)", "Profile reproducibility (r2)",
              "Reorganized parents", "CV error above minimum (SE)"),
    direction = c("lower", "higher", "lower", "lower", "lower", "lower", "lower", "higher", "lower", "lower", "higher", "lower", "lower"),
    green = c(log(1.5), 3, 1.5, 2, 2, 1.25, 0.05, 80, 0, 0.1, 0.95, 0, 1),
    red = c(log(3), 1.5, 3, 10, 4, 2, 0.15, 50, 10, 1, 0.8, 2, 3),
    stringsAsFactors = FALSE)
}

.criterion_values <- function(t) {
  cvz <- if (!is.null(t$cv) && any(is.finite(t$cv))) {
    i <- which.min(t$cv); se <- t$cv_se[i]
    (t$cv - t$cv[i]) / ifelse(is.finite(se) && se > 0, se, NA)
  } else rep(NA_real_, nrow(t))
  rs <- t$resid_struct
  # qqexp: Qexp <= 0 (too many factors for the data) gets the worst value
  list(qqexp = ifelse(is.finite(t$Q_robust_Qexp) & t$Q_robust_Qexp > 0, abs(log(pmax(t$Q_robust_Qexp, 1e-12))), 99),
       gain = .gain_ratio(t), `next` = c(.gain_ratio(t)[-1], NA), beyond3 = t$pct_beyond3, is = t$IS,
       ks = t$pct_species_KS, struct = if (!is.null(rs) && any(is.finite(rs))) rs / min(rs, na.rm = TRUE) else NA,
       acf = if (!is.null(t$resid_acf1) && any(is.finite(t$resid_acf1))) t$resid_acf1 - min(t$resid_acf1, na.rm = TRUE) else NA,
       bs = t$bs_min_mapped, disp = t$disp_swaps, dispdq = if (!is.null(t$disp_dQ_decrease_pct)) pmax(-t$disp_dQ_decrease_pct, 0) else NA,
       runs = t$run_profile_r2, reorg = t$reorganized, cv = cvz)
}

#' Composite index for the number of factors
#'
#' Turns the indicators of \code{\link{sa_explore_factors}} into scores in [0, 1] with
#' declared thresholds (\code{\link{factor_index_criteria}}), averages them within families
#' (fit, residuals, stability, structure, cross-validation) and combines the families with
#' user weights: I(p) = sum_f w_f s_f(p) / sum_f w_f. Criteria not computed (e.g. no
#' bootstrap) are left out and the weights renormalized. The index is a decision aid that
#' makes the trade-off explicit, not an automatic choice: the traffic lights show why a
#' number of factors scores better than another. Robustness to the weights: the index is
#' recomputed with weights drawn from a Dirichlet distribution centred on the chosen ones
#' (\code{concentration} controls the spread) and the share of draws won by each p is
#' reported. Numbers of factors within \code{tie} of the best index are reported as
#' equivalent.
#' @param x An \code{sa_explore}.
#' @param weights Named weights of the families (\code{fit}, \code{residuals},
#'   \code{stability}, \code{structure}, \code{cv}).
#' @param criteria Criteria table (default \code{factor_index_criteria()}); criteria can
#'   be dropped or their thresholds changed.
#' @param n_draws,concentration Weight draws for the robustness analysis.
#' @param tie Index difference within which numbers of factors are equivalent.
#' @param seed Random seed of the draws.
#' @return An object of class \code{sa_factor_index}: \code{index} (one row per number of
#'   factors: I, family scores, share of weight draws won, equivalence), \code{scores} (one
#'   row per criterion and number of factors: value, score, light), \code{best},
#'   \code{equivalent}, \code{weights}, \code{criteria}.
#' @export
sa_factor_index <- function(x, weights = c(fit = 1, residuals = 1, stability = 1, structure = 1, cv = 1),
                            criteria = factor_index_criteria(), n_draws = 2000L, concentration = 5,
                            tie = 0.03, seed = 1) {
  t <- x$table[order(x$table$factors), ]
  vals <- .criterion_values(t)
  p <- t$factors
  sc <- do.call(rbind, lapply(seq_len(nrow(criteria)), function(i) {
    cr <- criteria[i, ]
    v <- vals[[cr$id]]; if (is.null(v) || length(v) != length(p)) v <- rep(NA_real_, length(p))
    v <- as.numeric(v)
    if (cr$direction == "lower") s <- (cr$red - v) / (cr$red - cr$green) else s <- (v - cr$red) / (cr$green - cr$red)
    if (cr$green == cr$red) s <- as.numeric(if (cr$direction == "lower") v <= cr$green else v >= cr$green)
    s <- pmin(pmax(s, 0), 1)
    light <- ifelse(is.na(s), "n/a", ifelse(s >= 1, "green", ifelse(s <= 0, "red", "yellow")))
    # edges of the explored range: the gain of the first p and of the p after the last are
    # unknown, not missing; a neutral score keeps the edges from being favoured
    if (cr$id %in% c("gain", "next") && any(is.finite(v))) s[is.na(s)] <- 0.5
    data.frame(factors = p, id = cr$id, family = cr$family, label = cr$label, value = v, score = s,
               light = light, stringsAsFactors = FALSE)
  }))
  fams <- unique(criteria$family)
  fs <- vapply(fams, function(f) {
    vapply(p, function(k) { s <- sc$score[sc$family == f & sc$factors == k]; if (all(is.na(s))) NA_real_ else mean(s, na.rm = TRUE) }, 1)
  }, numeric(length(p)))
  fs <- matrix(fs, length(p), dimnames = list(p, fams))
  w <- weights[fams]; w[is.na(w)] <- 0
  avail <- colSums(is.finite(fs)) > 0 & w > 0
  combine <- function(wv) {
    vapply(seq_len(nrow(fs)), function(r) {
      ok <- avail & is.finite(fs[r, ])
      if (!any(ok)) NA_real_ else sum(wv[ok] * fs[r, ok]) / sum(wv[ok])
    }, 1)
  }
  I <- combine(w)
  set.seed(seed)
  wins <- integer(length(p))
  if (sum(avail) > 1 && n_draws > 0) {
    a <- concentration * w[avail] / mean(w[avail])
    for (d in seq_len(n_draws)) {
      g <- stats::rgamma(length(a), shape = a); wd <- w; wd[avail] <- g / sum(g)
      Id <- combine(wd); b <- which.max(Id); if (length(b)) wins[b] <- wins[b] + 1L
    }
  }
  best <- p[which.max(I)]
  eq <- p[is.finite(I) & I >= max(I, na.rm = TRUE) - tie]
  idx <- data.frame(factors = p, I = I, fs, pct_best = if (n_draws > 0) 100 * wins / n_draws else NA,
                    equivalent = p %in% eq, check.names = FALSE)
  structure(list(index = idx, scores = sc, best = best, equivalent = eq, weights = w[fams],
                 criteria = criteria, families = fams[avail]), class = "sa_factor_index")
}

#' @export
print.sa_factor_index <- function(x, ...) {
  cat("<sa_factor_index> weights:", paste(names(x$weights), x$weights, sep = "=", collapse = ", "), "\n")
  i <- x$index; num <- vapply(i, is.numeric, TRUE); i[num] <- lapply(i[num], round, 3)
  print(i, row.names = FALSE)
  cat(sprintf("\nHighest index: %d factors%s\n", x$best,
              if (length(x$equivalent) > 1) paste0(" (equivalent: ", paste(x$equivalent, collapse = ", "), ")") else ""))
  invisible(x)
}

.fam_label <- function(v) {
  m <- c(fit = "Fit", residuals = "Residuals", stability = "Stability", structure = "Structure", cv = "CV")
  ifelse(v %in% names(m), m[v], tools::toTitleCase(v))
}

# Observed decrease of Q(robust) from p-1 to p, divided by the decrease of Qexp
# (the degrees of freedom one more factor consumes): about 1 when the extra
# factor only fits noise, much larger when it explains real structure.
.gain_ratio <- function(t) {
  dq <- c(NA, -diff(t$Q_robust)); de <- c(NA, -diff(t$Q_exp))
  ok <- c(FALSE, diff(t$factors) == 1)
  ifelse(ok & de > 0, dq / de, NA_real_)
}

.light_cols <- c(green = "#2e9d5b", yellow = "#e8a33d", red = "#d1403a", `n/a` = "#d9d9d9")

#' Plot the composite index
#'
#' \code{"index"}: I(p) as stacked bars, each segment the weighted contribution of a family,
#' with the share of weight draws won by each number of factors. \code{"lights"}: traffic
#' lights of every criterion (rows) for every number of factors (columns), with the values.
#' @param x An \code{sa_factor_index}.
#' @param type \code{"index"} or \code{"lights"}.
#' @export
plot_factor_index <- function(x, type = c("index", "lights")) {
  type <- match.arg(type)
  if (type == "lights") {
    s <- x$scores
    s$label <- factor(s$label, levels = rev(unique(x$criteria$label)))
    s$txt <- ifelse(is.na(s$value), "", ifelse(abs(s$value) < 0.001, "0", formatC(signif(s$value, 3), format = "fg", digits = 3)))
    s$light <- factor(s$light, levels = names(.light_cols))
    return(ggplot2::ggplot(s, ggplot2::aes(factor(.data$factors), .data$label, fill = .data$light)) +
      ggplot2::geom_tile(colour = "white", linewidth = 1.2) +
      ggplot2::geom_text(ggplot2::aes(label = .data$txt), size = 3, colour = "white", fontface = "bold") +
      ggplot2::scale_fill_manual(values = .light_cols, drop = FALSE, name = NULL,
                                 labels = c(green = "Good", yellow = "Check", red = "Problem", `n/a` = "Not computed")) +
      ggplot2::facet_grid(family ~ ., scales = "free_y", space = "free_y",
                          labeller = ggplot2::as_labeller(.fam_label)) +
      ggplot2::labs(x = "Number of factors", y = NULL, title = "Diagnostic traffic lights",
                    subtitle = "Values in the cells; thresholds in factor_index_criteria()") +
      theme_unde() + ggplot2::theme(panel.grid = ggplot2::element_blank(),
                                     strip.text.y = ggplot2::element_text(angle = 0, hjust = 0)))
  }
  i <- x$index
  fams <- x$families
  w <- x$weights[fams]
  d <- do.call(rbind, lapply(seq_len(nrow(i)), function(r) {
    s <- unlist(i[r, fams]); ok <- is.finite(s)
    data.frame(factors = i$factors[r], family = fams, part = ifelse(ok, w * s / sum(w[ok]), 0))
  }))
  d$family <- factor(.fam_label(d$family), levels = rev(.fam_label(fams)))
  lab <- data.frame(factors = i$factors, I = i$I,
                    txt = ifelse(is.na(i$pct_best), sprintf("%.2f", i$I), sprintf("%.2f\n%s%% of draws", i$I, round(i$pct_best))))
  cols <- stats::setNames(.pal[seq_along(fams)], .fam_label(fams))
  ggplot2::ggplot(d, ggplot2::aes(factor(.data$factors), .data$part, fill = .data$family)) +
    ggplot2::geom_col(width = 0.65, colour = "white", linewidth = 0.4) +
    ggplot2::geom_text(data = lab, inherit.aes = FALSE, ggplot2::aes(factor(.data$factors), .data$I, label = .data$txt),
                       vjust = -0.3, size = 3, colour = .ink[["secondary"]], lineheight = 0.9) +
    ggplot2::scale_fill_manual(values = cols, name = NULL, breaks = .fam_label(fams)) +
    ggplot2::scale_y_continuous(limits = c(0, 1.15), breaks = seq(0, 1, 0.25)) +
    ggplot2::labs(x = "Number of factors", y = "Composite index I(p)", title = "Composite index",
                  subtitle = sprintf("Highest: %d factors%s; share of random weight draws won above the bars", x$best,
                                     if (length(x$equivalent) > 1) paste0(" (equivalent: ", paste(x$equivalent, collapse = ", "), ")") else "")) +
    theme_unde()
}
