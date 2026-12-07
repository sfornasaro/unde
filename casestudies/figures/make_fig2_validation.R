# Figure 2: validation on synthetic data.
# Usage: Rscript make_fig2_validation.R BENCH EVLS_CSV STEPS_SUMMARY_CSV OUT_DIR
#   BENCH: benchmark/results/benchmark.rds, or a folder with its tables index.csv and selection.csv
#   EVLS_CSV: coverage of EVLS intervals by source, run and way of deriving the SD
#   STEPS_SUMMARY_CSV: calibration of the step test (steps_summary.csv)
# (a) composite index by scenario; (b) coverage of EVLS intervals;
# (c) false positives of the step test; (d) detection of true steps.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("Usage: Rscript make_fig2_validation.R BENCH EVLS_CSV STEPS_SUMMARY_CSV OUT_DIR")
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(here, "fig_common.R"))
B <- args[1]; EVLS <- args[2]; STEPS <- args[3]; OUT <- args[4]

SCEN <- c("base", "dilution", "drift", "dilution+drift")
SCOL <- c(base = "#2a78d6", dilution = "#eb6834", drift = "#1baf7a", `dilution+drift` = "#eda100")
SHAPES <- c(flat = "flat", linear = "linear\ndecline", curved = "levelling\noff", late = "decline\nafter break")

# (a) composite index ---------------------------------------------------------------------------
ix <- bench_table(B, "index")
sel <- bench_table(B, "selection")
ix$scenario <- factor(ix$scenario, levels = SCEN)
med <- aggregate(I ~ scenario + factors, ix, median)
pa <- ggplot(ix, aes(factors, I, colour = scenario)) +
  geom_vline(xintercept = 5, colour = INK2, linewidth = 0.4, linetype = DASH) +
  geom_line(aes(group = interaction(scenario, seed)), linewidth = 0.25, alpha = 0.25) +
  geom_line(data = med, linewidth = 0.9) +
  geom_point(data = med, size = 1.2) +
  scale_colour_manual(values = SCOL) +
  scale_x_continuous(breaks = sort(unique(ix$factors))) +
  labs(x = "number of factors p", y = "composite index I(p)",
       title = sprintf("(a) True p = 5 chosen in %d/%d runs", sum(sel$selected == 5), nrow(sel))) +
  guides(colour = guide_legend(ncol = 2)) +
  theme_unde() + theme(legend.position = c(0.5, 0.12))

# (b) EVLS coverage -----------------------------------------------------------------------------
ev <- read_csv0(EVLS)
SIG <- data.frame(sigma = c("DISP (dQ)", "DISP (half)"),
                  lab = c("SD from full DISP interval", "SD = half DISP interval (default)"),
                  col = c(C_STD, C_COR), k = 0:1)
pts <- do.call(rbind, lapply(seq_len(nrow(SIG)), function(i) {
  e <- ev[ev$sigma == SIG$sigma[i], ]
  do.call(rbind, lapply(0:1, function(lev) {
    v <- e[[c("coverage_1sd", "coverage_2sd")[lev + 1]]]
    xx <- lev + (SIG$k[i] - 0.5) * 0.3
    data.frame(x = xx + jitter_u(length(v), 0.06, 10 * lev + i), y = v, xc = xx, med = stats::median(v),
               lab = SIG$lab[i])
  }))
}))
pts$lab <- factor(pts$lab, levels = SIG$lab)
mb <- unique(pts[, c("xc", "med", "lab")])
pb <- ggplot(pts) +
  geom_hline(yintercept = c(68.3, 95.4), colour = INK2, linewidth = 0.4, linetype = DASH) +
  geom_point(aes(x, y, colour = lab), size = 0.6, alpha = 0.45, stroke = 0) +
  geom_segment(data = mb, aes(x = xc - 0.12, xend = xc + 0.12, y = med, yend = med), colour = INK, linewidth = 0.7) +
  scale_colour_manual(values = setNames(SIG$col, SIG$lab)) +
  scale_x_continuous(breaks = 0:1, labels = c("±1 SD (nominal 68%)", "±2 SD (nominal 95%)"),
                     limits = c(-0.45, 1.45)) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "coverage of true daily\ncontributions (%)", title = "(b) EVLS intervals") +
  guides(colour = guide_legend(override.aes = list(size = 2.2, alpha = 0.6))) +
  theme_unde() + theme(legend.position = c(0.62, 0.14), panel.grid.major.x = element_blank())

# (c, d) step test ------------------------------------------------------------------------------
st <- read_csv0(STEPS)
st <- st[st$shape %in% names(SHAPES), ]
st$shape <- factor(st$shape, levels = names(SHAPES), labels = SHAPES)

s0 <- st[st$step_true_pct == 0, ]
c_long <- rbind(data.frame(shape = s0$shape, pct = s0$rejected_model_pct, what = "model p-value"),
                data.frame(shape = s0$shape, pct = s0$rejected_placebo_pct, what = "permutation p-value"))
c_long$what <- factor(c_long$what, levels = c("model p-value", "permutation p-value"))
pc <- ggplot(c_long, aes(shape, pct, fill = what)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.72) +
  geom_hline(yintercept = 5, colour = INK2, linewidth = 0.4, linetype = DASH) +
  annotate("text", x = 0.45, y = 5.5, label = "5%", hjust = 0, vjust = 0, size = 8 / .pt, colour = INK2) +
  scale_fill_manual(values = c(C_STD, C_COR)) +
  scale_y_continuous(limits = c(0, 20), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "series with p < 0.05 (%)", title = "(c) Step test, no true step") +
  theme_unde() + theme(legend.position = c(0.5, 0.88), panel.grid.major.x = element_blank())

s1 <- st[st$step_true_pct %in% c(20, 40), ]
s1$tru <- factor(sprintf("true step +%d%%", s1$step_true_pct))
pd <- ggplot(s1, aes(shape, rejected_placebo_pct, fill = tru)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.72) +
  geom_text(aes(label = sprintf("%+.0f", median_est_pct), y = rejected_placebo_pct + 1.2),
            position = position_dodge(width = 0.72), vjust = 0, size = 7.5 / .pt, colour = INK) +
  scale_fill_manual(values = c("#1baf7a", "#eda100")) +
  scale_y_continuous(limits = c(0, 62), breaks = seq(0, 60, 10), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "series with permutation p < 0.05 (%)", title = "(d) Step test, true steps") +
  theme_unde() + theme(legend.position = c(0.25, 0.9), panel.grid.major.x = element_blank())

# Methods:
# 1. (a) Composite index I(p) of every benchmark run (thin lines) and its median by scenario (thick), 10 runs per scenario.
# 2. (b) Share of true daily contributions inside the EVLS intervals at +-1 and +-2 SD, one point per source and run; bar: median.
# 3. (c) Share of the 100 synthetic series per trend shape with p < 0.05 for a step that is not there (model and permutation p-values).
# 4. (d) Same with true steps of +20% and +40% (permutation p-value); numbers: median estimated step (%).
p <- (pa | pb) / (pc | pd) + plot_layout(heights = c(1, 1))
save_fig(p, OUT, "Figure2_validation", 7.0, 5.8)
