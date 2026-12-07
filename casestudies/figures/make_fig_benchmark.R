# Figure S2: synthetic benchmark with known truth.
# Usage: Rscript make_fig_benchmark.R BENCH OUT_DIR EVLS_CSV
#   BENCH: benchmark/results/benchmark.rds, or a folder with its tables index.csv, selection.csv,
#     profiles.csv and contrib.csv
#   EVLS_CSV: coverage of EVLS intervals by source, run and way of deriving the SD

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("Usage: Rscript make_fig_benchmark.R BENCH OUT_DIR EVLS_CSV")
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(here, "fig_common.R"))
B <- args[1]; OUT <- args[2]; EVLS <- args[3]

SCEN <- c("base", "dilution", "drift", "dilution+drift")
SCOL <- c(base = "#2a78d6", dilution = "#eb6834", drift = "#1baf7a", `dilution+drift` = "#eda100")
SRC <- c(Traffic = "traffic", BiomassBurning = "biomass burning", SecondarySulfate = "secondary sulfate",
         CrustalDust = "crustal dust", MarineIndustrial = "marine/industrial")

# a  composite index
ix <- bench_table(B, "index"); sel <- bench_table(B, "selection")
ix$scenario <- factor(ix$scenario, levels = SCEN)
med <- aggregate(I ~ scenario + factors, ix, median)
pa <- ggplot(ix, aes(factors, I, colour = scenario)) +
  geom_vline(xintercept = 5, colour = INK2, linewidth = 0.4, linetype = DASH) +
  geom_line(aes(group = interaction(scenario, seed)), linewidth = 0.25, alpha = 0.25) +
  geom_line(data = med, linewidth = 0.9) + geom_point(data = med, size = 1.2) +
  scale_colour_manual(values = SCOL) +
  scale_x_continuous(breaks = sort(unique(ix$factors))) +
  labs(x = "number of factors", y = "composite index I(p)",
       title = sprintf("a  Factors: 5 chosen in %d/%d", sum(sel$selected == 5), nrow(sel))) +
  guides(colour = guide_legend(ncol = 2)) +
  theme_unde() + theme(legend.position = c(0.5, 0.12))

# b  profile recovery (conventional PMF)
pr <- bench_table(B, "profiles"); pr <- pr[pr$method == "PMF", ]
pr$k <- match(pr$source, names(SRC))
pp <- rbind(data.frame(x = pr$SID, y = pr$k + jitter_u(nrow(pr), 0.18, 1), what = "SID"),
            data.frame(x = pr$PD, y = pr$k + jitter_u(nrow(pr), 0.18, 2), what = "PD"))
acc <- 100 * mean(pr$SID < 1 & pr$PD < 0.4)
pb <- ggplot(pp, aes(x, y, colour = what)) +
  geom_vline(xintercept = 1, colour = C_COR, linewidth = 0.4, linetype = DASH) +
  geom_vline(xintercept = 0.4, colour = C_STD, linewidth = 0.4, linetype = DASH) +
  geom_point(size = 0.6, alpha = 0.5, stroke = 0) +
  scale_colour_manual(values = c(SID = C_COR, PD = C_STD), guide = "none") +
  scale_x_continuous(limits = c(0, 1.1)) +
  scale_y_continuous(breaks = seq_along(SRC), labels = unname(SRC)) +
  labs(x = "SID (blue), PD (orange)\nlines: JRC acceptance limits", y = NULL,
       title = sprintf("b  Profiles: %.0f%% accepted", acc)) +
  theme_unde() + theme(panel.grid.major.y = element_blank())

# c  dilution-free contributions
co <- bench_table(B, "contrib")
co <- co[co$truth == "emission" & co$scenario %in% c("dilution", "dilution+drift"), ]
meth <- data.frame(m = c("PMF", "DN-PMF (VC error 30%)", "DN-PMF (VC true)"),
                   lab = c("PMF", "DN\n±30%\nVC", "DN\ntrue\nVC"), col = c(C_STD, "#1baf7a", C_COR))
cc <- do.call(rbind, lapply(seq_len(nrow(meth)), function(k) {
  v <- co$nrmse_pct[co$method == meth$m[k]]
  data.frame(x = k + jitter_u(length(v), 0.18, k), y = v, k = k, med = stats::median(v))
}))
cm <- unique(cc[, c("k", "med")])
pc <- ggplot(cc) +
  geom_point(aes(x, y, colour = factor(k)), size = 0.6, alpha = 0.45, stroke = 0) +
  geom_segment(data = cm, aes(x = k - 0.3, xend = k + 0.3, y = med, yend = med), colour = INK, linewidth = 0.8) +
  geom_text(data = cm, aes(x = k + 0.33, y = med, label = sprintf("%.0f", med)), hjust = 0, size = 8 / .pt, colour = INK) +
  scale_colour_manual(values = meth$col, guide = "none") +
  scale_x_continuous(breaks = seq_len(nrow(meth)), labels = meth$lab, limits = c(0.5, 3.75)) +
  scale_y_log10(breaks = c(20, 50, 100, 200, 400), labels = lab_g) +
  labs(x = NULL, y = "nRMSE of dilution-free\ncontributions (%)", title = "c  Removing dilution") +
  theme_unde() + theme(panel.grid.major.x = element_blank())

# d  EVLS coverage
ev <- read_csv0(EVLS)
SIG <- data.frame(sigma = c("DISP (dQ)", "DISP (half)"), lab = c("DISP, dQ", "DISP, half (default)"),
                  col = c(C_STD, C_COR), k = 0:1)
pts <- do.call(rbind, lapply(seq_len(nrow(SIG)), function(i) {
  e <- ev[ev$sigma == SIG$sigma[i], ]
  do.call(rbind, lapply(0:1, function(lev) {
    v <- e[[c("coverage_1sd", "coverage_2sd")[lev + 1]]]
    xx <- lev + (SIG$k[i] - 0.5) * 0.3
    data.frame(x = xx + jitter_u(length(v), 0.06, 10 * lev + i), y = v, xc = xx, med = stats::median(v), lab = SIG$lab[i])
  }))
}))
pts$lab <- factor(pts$lab, levels = SIG$lab)
mb <- unique(pts[, c("xc", "med", "lab")])
pd <- ggplot(pts) +
  geom_hline(yintercept = c(68.3, 95.4), colour = INK2, linewidth = 0.4, linetype = DASH) +
  geom_point(aes(x, y, colour = lab), size = 0.6, alpha = 0.45, stroke = 0) +
  geom_segment(data = mb, aes(x = xc - 0.12, xend = xc + 0.12, y = med, yend = med), colour = INK, linewidth = 0.7) +
  scale_colour_manual(values = setNames(SIG$col, SIG$lab)) +
  scale_x_continuous(breaks = 0:1, labels = c("±1 SD\n(68%)", "±2 SD\n(95%)"), limits = c(-0.45, 1.45)) +
  scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20), expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "coverage of the true contributions (%)", title = "d  Uncertainty intervals") +
  guides(colour = guide_legend(override.aes = list(size = 2.2, alpha = 0.6))) +
  theme_unde() + theme(legend.position = c(0.65, 0.14), panel.grid.major.x = element_blank())

# Methods:
# 1. Synthetic benchmark: five sources, three years of daily data, four scenarios (base, variable dilution,
#    profile drift, both) with ten replicates each.
# 2. (a) Composite index of each run (thin) and median by scenario (thick); (b) SID and PD of the recovered profiles
#    of conventional PMF, one point per source and run; (c) normalized RMSE of the dilution-free contributions in the
#    two dilution scenarios for PMF and DN-PMF with a ventilation coefficient with 30% error or the true one
#    (bar and number: median); (d) coverage of EVLS intervals at +-1 and +-2 SD for two ways of deriving the SD
#    from DISP (bar: median).
p <- (pa | pb) / (pc | pd)
save_fig(p, OUT, "figS_benchmark", 7.0, 5.9)
