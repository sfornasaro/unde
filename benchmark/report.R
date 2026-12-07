# ==============================================================================
# Summary tables and figures of the benchmark
# Usage: Rscript report.R [quick|full]
# ==============================================================================
suppressPackageStartupMessages(library(ggplot2))
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "quick"
here <- function(...) file.path(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1]))), ...)
dir <- here("results", mode)
B <- readRDS(file.path(dir, "benchmark.rds")); R <- B$results
for (n in c("profiles", "contrib")) if (!is.null(R[[n]])) R[[n]]$method <- sub("VC [^0-9]+([0-9]+%)", "VC error \\1", R[[n]]$method, useBytes = TRUE)
fig <- file.path(dir, "figures"); dir.create(fig, showWarnings = FALSE)

# categorical palette (fixed order; checked for colour-vision deficiency) and plain theme
pal <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948")
theme_b <- theme_minimal(base_size = 10) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(colour = "#ebebeb", linewidth = 0.3),
        legend.position = "bottom", strip.text = element_text(face = "bold"), plot.title.position = "plot")
scen_levels <- vapply(B$scenarios, `[[`, "", "name")
fs <- function(x) factor(x, levels = intersect(scen_levels, unique(x)))
`%||%` <- function(a, b) if (is.null(a)) b else a
msd <- function(x, d = 2) sprintf(paste0("%.", d, "f (%.", d, "f)"), mean(x, na.rm = TRUE), stats::sd(x, na.rm = TRUE))
save_tab <- function(x, name) utils::write.csv(x, file.path(dir, paste0("summary_", name, ".csv")), row.names = FALSE)

# ---- 1. Choice of the number of factors (true = 5)
if (!is.null(R$selection)) {
  s <- R$selection
  tab <- do.call(rbind, lapply(split(s, s$scenario), function(x) data.frame(
    scenario = x$scenario[1], n = nrow(x), pct_correct = 100 * mean(x$selected == 5),
    pct_true_equivalent = 100 * mean(x$true_in_equivalent), median_pct_draws_true = stats::median(x$pct_draws_true),
    selected = paste(names(table(x$selected)), table(x$selected), sep = ":", collapse = " "),
    pct_cv_correct = if (all(is.na(x$cv_one_se))) NA else 100 * mean(x$cv_one_se == 5, na.rm = TRUE))))
  save_tab(tab, "selection"); print(tab)
  idx <- R$index; idx$scenario <- fs(idx$scenario)
  p <- ggplot(idx, aes(factors, I, group = seed)) +
    geom_line(colour = pal[1], alpha = 0.35, linewidth = 0.5) + geom_point(colour = pal[1], size = 1.2, alpha = 0.6) +
    geom_vline(xintercept = 5, linetype = 2, colour = "grey40") + facet_wrap(~scenario, nrow = 1) +
    scale_y_continuous(limits = c(0, 1)) +
    labs(x = "Number of factors", y = "Composite index I(p)", title = "Composite index across replicates",
         subtitle = "One line per replicate; dashed line = true number of sources") + theme_b
  ggsave(file.path(fig, "fig1_index.png"), p, width = 9, height = 3.2, dpi = 200)
  # mean traffic light: % of replicates with a red light by criterion and p
  sc <- R$scores; sc$scenario <- fs(sc$scenario)
  red <- stats::aggregate(red ~ scenario + label + factors, transform(sc, red = 100 * (light == "red")), mean)
  p <- ggplot(red, aes(factor(factors), label, fill = red)) + geom_tile(colour = "white", linewidth = 0.6) +
    geom_text(aes(label = round(red), colour = ifelse(red > 55, "white", "#333333")), size = 2.6) +
    scale_colour_identity() +
    scale_fill_gradient(low = "#f4f4f4", high = "#d1403a", limits = c(0, 100), name = "% red") +
    facet_wrap(~scenario, nrow = 1) + labs(x = "Number of factors", y = NULL,
                                           title = "Which criteria flag each number of factors",
                                           subtitle = "% of replicates with a red light") + theme_b
  ggsave(file.path(fig, "fig2_lights.png"), p, width = 11, height = 4.2, dpi = 200)
}

# ---- 2. Profiles: SID and PD with the JRC acceptance criteria
pr <- R$profiles; pr$scenario <- fs(pr$scenario)
tab <- stats::aggregate(cbind(cosine, SID, PD) ~ scenario + method + source, pr, function(x) round(mean(x), 3))
tab$pct_accepted <- stats::aggregate(ok ~ scenario + method + source, transform(pr, ok = 100 * (SID < 1 & PD < 0.4)), mean)$ok
save_tab(tab, "profiles")
mcols <- setNames(pal[seq_along(unique(pr$method))], unique(pr$method))
p <- ggplot(pr, aes(SID, PD, colour = method, shape = method)) +
  annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 0.4, fill = "#2e9d5b", alpha = 0.07) +
  geom_point(size = 1.8, alpha = 0.75) + facet_grid(scenario ~ source) +
  scale_colour_manual(values = mcols, name = NULL) + scale_shape_manual(values = c(16, 17, 15, 18)[seq_along(mcols)], name = NULL) +
  coord_cartesian(xlim = c(0, max(1.2, max(pr$SID, na.rm = TRUE))), ylim = c(0, max(0.5, max(pr$PD, na.rm = TRUE)))) +
  labs(title = "Recovered profiles vs true profiles",
       subtitle = "Shaded: JRC/CEN acceptance (SID < 1, PD < 0.4)") + theme_b
ggsave(file.path(fig, "fig3_profiles.png"), p, width = 10, height = 2 + 1.6 * nlevels(pr$scenario), dpi = 200)

# ---- 3. Mass contributions
co <- R$contrib; co$scenario <- fs(co$scenario)
tab <- do.call(rbind, lapply(split(co, list(co$scenario, co$method, co$truth), drop = TRUE), function(x) data.frame(
  scenario = x$scenario[1], method = x$method[1], truth = x$truth[1],
  nrmse_pct = msd(x$nrmse_pct, 1), bias_pct = msd(x$bias_pct, 1), r2 = msd(x$r2, 3))))
save_tab(tab, "contributions"); print(tab[tab$truth == "ambient", ])
for (tt in c("ambient", "emission")) {
  x <- co[co$truth == tt, ]; if (!nrow(x)) next
  p <- ggplot(x, aes(source, r2, colour = method)) +
    geom_boxplot(outlier.size = 0.6, linewidth = 0.4, width = 0.7, position = position_dodge(0.8)) +
    facet_wrap(~scenario, nrow = 1) + scale_colour_manual(values = mcols, name = NULL) +
    scale_y_continuous(limits = c(0, 1)) + coord_flip() +
    labs(x = NULL, y = expression(r^2 ~ "with the true contributions"),
         title = if (tt == "ambient") "Contributions at the receptor (mass)" else
           "Emission-related contributions (dilution removed)") + theme_b
  ggsave(file.path(fig, sprintf("fig4_contrib_%s.png", tt)), p, width = 10, height = 3.8, dpi = 200)
}

# ---- 4. Coverage of the EVLS intervals
if (!is.null(R$evls)) {
  ev <- R$evls; ev$scenario <- fs(ev$scenario)
  tab <- stats::aggregate(cbind(coverage_1sd, coverage_2sd, median_rel_sd) ~ scenario + source, ev, function(x) round(mean(x), 1))
  save_tab(tab, "evls"); print(tab)
  e2 <- rbind(data.frame(ev[, c("scenario", "source", "seed")], level = "1 SD (nominal 68%)", coverage = ev$coverage_1sd),
              data.frame(ev[, c("scenario", "source", "seed")], level = "2 SD (nominal 95%)", coverage = ev$coverage_2sd))
  p <- ggplot(e2, aes(source, coverage)) + geom_hline(data = data.frame(level = unique(e2$level), y = c(68.3, 95.4)),
                                                       aes(yintercept = y), linetype = 2, colour = "grey40") +
    geom_point(colour = pal[1], alpha = 0.6, size = 1.4) + facet_grid(level ~ scenario) + coord_flip() +
    scale_y_continuous(limits = c(0, 100)) +
    labs(x = NULL, y = "Empirical coverage of the true contributions (%)", title = "PMF-EVLS uncertainty") + theme_b
  ggsave(file.path(fig, "fig5_evls.png"), p, width = 10, height = 4.2, dpi = 200)
}

# ---- 5. Rolling PMF: error of the profiles over time, compared with the static profile
if (!is.null(R$rolling)) {
  ro <- R$rolling; ro$scenario <- fs(ro$scenario)
  tab <- stats::aggregate(cbind(SID, SID_static, PD, PD_static) ~ scenario + mode + source, ro, function(x) round(mean(x), 3))
  save_tab(tab, "rolling"); print(tab)
  # ratios of the drifting species: levoglucosan/OC (biomass burning), EC/(Cu+Zn) (traffic)
  rr <- ro[is.finite(ro$ratio_true %||% NA), ]
  if (nrow(rr)) {
    tab <- do.call(rbind, lapply(split(rr, list(rr$scenario, rr$mode, rr$source), drop = TRUE), function(d) data.frame(
      scenario = d$scenario[1], mode = d$mode[1], source = d$source[1],
      true_range = sprintf("%.2f-%.2f", min(d$ratio_true), max(d$ratio_true)),
      r_rolling = round(mean(vapply(split(d, d$seed), function(z) suppressWarnings(stats::cor(z$ratio, z$ratio_true)), 1)), 3),
      mare_rolling_pct = round(100 * mean(abs(d$ratio / d$ratio_true - 1)), 1),
      mare_static_pct = round(100 * mean(abs(d$ratio_static / d$ratio_true - 1)), 1))))
    save_tab(tab, "rolling_ratios"); print(tab, row.names = FALSE)
    agg <- stats::aggregate(cbind(ratio, ratio_true, ratio_static) ~ scenario + mode + source + center, rr, mean)
    long <- rbind(data.frame(agg[, c("scenario", "source", "center")], model = paste("Rolling,", agg$mode), value = agg$ratio),
                  unique(data.frame(agg[, c("scenario", "source", "center")], model = "Static PMF", value = agg$ratio_static)),
                  unique(data.frame(agg[, c("scenario", "source", "center")], model = "True", value = agg$ratio_true)))
    long$source <- ifelse(long$source == "Traffic", "Traffic: EC/(Cu+Zn)", "Biomass burning: Levoglucosan/OC")
    for (sc in unique(as.character(long$scenario))) {
      x <- long[long$scenario == sc, ]
      p <- ggplot(x, aes(center, value, colour = model, linetype = model)) + geom_line(linewidth = 0.7) +
        facet_wrap(~source, ncol = 1, scales = "free_y") +
        scale_colour_manual(values = c("Rolling, anchored" = pal[1], "Rolling, free" = pal[2],
                                       "Static PMF" = pal[4], "True" = "#333333"), name = NULL) +
        scale_linetype_manual(values = c("Rolling, anchored" = 1, "Rolling, free" = 1, "Static PMF" = 2, "True" = 3), name = NULL) +
        labs(x = NULL, y = "Ratio in the profile", title = paste("Profile drift:", sc),
             subtitle = "Mean over replicates; one point per window centre") + theme_b
      ggsave(file.path(fig, sprintf("fig6_rolling_%s.png", gsub("[^a-z]+", "_", sc))), p, width = 8, height = 4.5, dpi = 200)
    }
  }
}
cat("Tables and figures in", dir, "\n")
