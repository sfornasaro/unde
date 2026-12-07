# Figures 3-5 and S4 of the article, Table 1 and the table of trends behind Fig. 5.
# Usage: Rscript make_figs.R PAPER_DATA OUT_DIR
#   PAPER_DATA: CSV files written by casestudies/csn/export_paper.R
# Outputs: fig2_symptom (Fig. 3), fig3_causes (Fig. 4), fig4_check (Fig. 5), fig5_other and
#          figS4_other (Fig. S4), trend_comparison.csv, table1_sites.csv

args <- commandArgs(trailingOnly = TRUE)
D <- if (length(args) > 0) args[1] else "paper_data"
OUT <- if (length(args) > 1) args[2] else "figs"
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(here, "fig_common.R"))
suppressPackageStartupMessages(library(ggrepel))
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

ORDER <- unname(SITES)
trends <- function(kind, s) read_csv0(file.path(D, sprintf("trends_%s_%s.csv", kind, s)))

# Factor of the final solution holding most of a species (profiles x mean contributions)
main_factor_final <- function(s, species) {
  P <- read_csv0(file.path(D, sprintf("profiles_final_%s.csv", s)))
  t <- trends("final", s)
  frac <- sweep(as.matrix(P[, -1]), 2, colSums(as.matrix(P[, -1])), "/")
  mass <- frac[P$species == species, ] * t$mean_ugm3[match(colnames(frac), t$factor)]
  t$label[match(names(which.max(mass)), t$factor)]
}
# Factor of the standard solution holding the largest share of a species before the break
main_factor_standard <- function(s, species) {
  sh <- read_csv0(file.path(D, "results__shares.csv"))
  sh <- sh[sh$site == SITES[[s]] & sh$species == species, ]
  sh$factor[which.max(sh$share_before)]
}

meas <- read_csv0(file.path(D, "results_harmonized__steps_species.csv"))

# ---------------------------------------------------------------- table of trends (Fig. 5)
TR <- do.call(rbind, lapply(names(SITES), function(s) {
  do.call(rbind, lapply(list(c("Sulfate", "SO4"), c("Total Nitrate", "NO3")), function(sp) {
    fs <- main_factor_standard(s, sp[1]); ff <- main_factor_final(s, sp[1])
    ts <- trends("standard", s); ts <- ts[ts$label == fs, ]
    tf <- trends("final", s); tf <- tf[tf$label == ff, ]
    data.frame(site = SITES[[s]], species = sp[2],
               measured = meas$trend[meas$site_name == SITES[[s]] & meas$species == sp[1]],
               factor_standard = fs, trend_standard = ts$trend, step_standard = ts$step_pct, step_p_standard = ts$step_p,
               factor_final = ff, trend_final = tf$trend, step_final = tf$step_pct, step_p_final = tf$step_p)
  }))
}))
utils::write.csv(TR, file.path(OUT, "trend_comparison.csv"), row.names = FALSE)

# ---------------------------------------------------------------- Fig. 3: the symptom
# Monthly geometric mean and centred 12-month running mean (at least 6 months with data)
monthly <- function(date, v) {
  m <- as.Date(format(date, "%Y-%m-01"))
  months <- seq(min(m), max(m), by = "month")
  lx <- tapply(log(pmax(v, 1e-3)), factor(m, levels = as.character(months)), mean)
  lx <- as.numeric(lx)
  run <- vapply(seq_along(lx), function(i) {
    w <- lx[max(1, i - 6):min(length(lx), i + 5)]
    if (sum(!is.na(w)) >= 6) mean(w, na.rm = TRUE) else NA_real_
  }, numeric(1))
  data.frame(date = months, m = exp(lx), r = exp(run))
}

symptom_panel <- function(s, sp, short) {
  X <- read_csv0(file.path(D, sprintf("species_%s.csv", s)))
  cs <- read_csv0(file.path(D, sprintf("contrib_standard_%s.csv", s)))
  cf <- read_csv0(file.path(D, sprintf("contrib_final_%s.csv", s)))
  fs <- main_factor_standard(s, sp); ff <- main_factor_final(s, sp)
  labs <- c(sprintf("measured %s", short), "factor, standard PMF", "factor, corrected PMF")
  d <- rbind(
    cbind(monthly(as.Date(X$date), X[[sp]]), what = labs[1]),
    cbind(monthly(as.Date(cs$date[cs$factor == fs]), cs$ugm3[cs$factor == fs]), what = labs[2]),
    cbind(monthly(as.Date(cf$date[cf$factor == ff]), cf$ugm3[cf$factor == ff]), what = labs[3]))
  d$what <- factor(d$what, levels = labs)
  ggplot(d, aes(date, colour = what)) +
    geom_vline(xintercept = BREAKS[1], colour = INK2, linewidth = 0.4, linetype = DASH) +
    annotate("text", x = BREAKS[1] + 40, y = Inf, label = "laboratory change\n20 Nov 2015", hjust = 0, vjust = 1.1,
             size = 8 / .pt, colour = INK2, lineheight = 0.95) +
    geom_line(aes(y = m), linewidth = 0.3, alpha = 0.35, na.rm = TRUE) +
    geom_line(aes(y = r), linewidth = 1, na.rm = TRUE) +
    scale_colour_manual(values = c(C_MEAS, C_STD, C_COR)) +
    scale_y_log10(labels = lab_g) +
    scale_x_years() +
    labs(x = NULL, y = "µg/m³ (monthly geometric mean;\nline: 12-month running mean)",
         title = sprintf("%s: %s", SITES[[s]], short)) +
    theme_unde()
}
p3 <- (symptom_panel("360810124", "Sulfate", "sulfate") + theme(legend.position = c(0.33, 0.17))) |
  (symptom_panel("060658001", "Total Nitrate", "nitrate") + theme(legend.position = "none"))
# Methods:
# 1. Daily values of the measured species and daily contributions of the factor that carries most of it,
#    standard treatment (orange) and final treatment with harmonized MDLs and uncertainties (blue).
# 2. Standard factor: largest share of the species before the break; final factor: largest apportioned mass.
# 3. Monthly geometric means (values below 0.001 ug/m3 set to 0.001; thin lines) and centred 12-month
#    running means of the log values with at least 6 months of data (thick lines); log scale.
save_fig(p3, OUT, "fig2_symptom", 7.2, 2.7)

# ---------------------------------------------------------------- Fig. 4: the mechanisms
st <- read_csv0(file.path(D, "results__steps_species.csv"))
sh <- read_csv0(file.path(D, "results_harmonized__steps_species.csv"))
summ <- function(d) {
  data.frame(species = sort(unique(d$species)),
             med = as.numeric(tapply(d$step_pct, d$species, median)[sort(unique(d$species))]),
             nsig = as.numeric(tapply(d$step_p < 0.05, d$species, sum)[sort(unique(d$species))]))
}
A <- summ(st); B <- summ(sh)
keep <- c("Cerium", "Barium", "Lead", "Selenium", "Manganese", "Copper", "Arsenic", "Titanium", "EC", "OC",
          "Total Nitrate", "Sulfate", "Vanadium", "Potassium Ion", "Ammonium Ion", "Chlorine", "Phosphorus")
keep <- keep[keep %in% A$species]
A <- A[match(keep, A$species), ]; B <- B[match(keep, B$species), ]
lev <- A$species[order(A$med)]
dd <- rbind(cbind(A, what = "standard data treatment"), cbind(B, what = "harmonized MDL and uncertainty"))
dd$what <- factor(dd$what, levels = c("standard data treatment", "harmonized MDL and uncertainty"))
dd$species <- factor(dd$species, levels = lev)
dd$x <- pmin(pmax(dd$med, -100), 600)
seg <- data.frame(species = factor(keep, levels = lev), x0 = pmin(pmax(A$med, -100), 600), x1 = pmin(pmax(B$med, -100), 600))
big <- dd[dd$what == "standard data treatment" & dd$med > 600, ]
pa <- ggplot(dd, aes(x, species)) +
  geom_vline(xintercept = 0, colour = INK2, linewidth = 0.4) +
  geom_segment(data = seg, aes(x = x0, xend = x1, y = species, yend = species), colour = GRID, linewidth = 1.2) +
  geom_point(aes(colour = what, size = nsig)) +
  geom_text(data = big, aes(label = sprintf("%+.0f%%", med)), hjust = -0.25, size = 8 / .pt, colour = C_STD) +
  scale_colour_manual(values = c(C_STD, C_COR)) +
  scale_size(range = c(1.6, 3.6), limits = c(0, 6), guide = "none") +
  scale_x_continuous(breaks = seq(-100, 600, 100), limits = c(-100, 680)) +
  labs(x = "step at 20 Nov 2015 in the measured species (median of 6 sites, %)\nmarker size: number of sites with permutation p < 0.05",
       y = NULL, title = "a  Steps in the measured species") +
  guides(colour = guide_legend(override.aes = list(size = 2.6))) +
  theme_unde() + theme(legend.position = c(0.83, 0.12))

u0 <- read_csv0(file.path(D, "results__uncertainty_step.csv"))
u1 <- read_csv0(file.path(D, "results_final__uncertainty_step.csv"))
sp_b <- c("Iron", "Copper", "Bromine", "Calcium", "Aluminum", "Silicon", "OC", "EC", "Total Nitrate", "Sulfate")
ub <- data.frame(species = factor(sp_b, levels = sp_b),
                 m0 = as.numeric(tapply(u0$ratio, u0$species, median)[sp_b]),
                 m1 = as.numeric(tapply(u1$ratio, u1$species, median)[sp_b]))
pb <- ggplot(ub, aes(y = species)) +
  geom_vline(xintercept = 1, colour = INK2, linewidth = 0.4) +
  geom_segment(aes(x = m1, xend = m0, yend = species), colour = GRID, linewidth = 1.2) +
  geom_point(aes(x = m0), colour = C_STD, size = 1.8) +
  geom_point(aes(x = m1), colour = C_COR, size = 1.8) +
  scale_x_log10(breaks = c(1, 2, 4), labels = c("×1", "×2", "×4")) +
  labs(x = "relative uncertainty in the fit, after / before\n(median of sites)", y = NULL,
       title = "b  Weights change at the break") +
  theme_unde()

topshare <- function(f) {
  d <- read_csv0(file.path(D, f)); d <- d[d$species == "Sulfate", ]
  d <- do.call(rbind, lapply(split(d, d$site), function(g) g[which.max(g$share_before), ]))
  d[match(ORDER, d$site), ]
}
t0 <- topshare("results__shares.csv"); t1 <- topshare("results_final__shares.csv")
arr <- rbind(data.frame(y = seq_along(ORDER) + 0.15, x0 = 100 * t0$share_before, x1 = 100 * t0$share_after, what = "standard"),
             data.frame(y = seq_along(ORDER) - 0.15, x0 = 100 * t1$share_before, x1 = 100 * t1$share_after, what = "corrected"))
arr$what <- factor(arr$what, levels = c("standard", "corrected"))
pc <- ggplot(arr) +
  geom_segment(aes(x = x0, xend = x1, y = y, yend = y, colour = what), linewidth = 0.7,
               arrow = arrow(length = unit(4, "pt"), type = "closed")) +
  scale_colour_manual(values = c(C_STD, C_COR)) +
  scale_y_continuous(breaks = seq_along(ORDER), labels = ORDER, limits = c(0.4, length(ORDER) + 1.1)) +
  scale_x_continuous(limits = c(45, 102), breaks = seq(50, 100, 10)) +
  labs(x = "sulfate in its factor (%), before → after the break", y = NULL,
       title = "c  PMF moves sulfate between factors") +
  guides(colour = guide_legend(nrow = 1, override.aes = list(arrow = NULL))) +
  theme_unde() + theme(legend.position = c(0.4, 0.95))

p4 <- pa / (pb | pc) + plot_layout(heights = c(1.3, 1))
# Methods:
# 1. (a) Step at 20 Nov 2015 of each measured species at each of the six sites (step test with permutation p-value);
#    median over sites, standard data and harmonized MDLs and uncertainties; marker size: sites with p < 0.05;
#    steps above +600% drawn at 600 with their value.
# 2. (b) Ratio of the median relative uncertainty used in the fit after/before the break, median over sites,
#    standard (orange) and final (blue) treatment; log scale.
# 3. (c) Share of sulfate in the factor that holds most of it, before and after the break, at each site.
save_fig(p4, OUT, "fig3_causes", 7.2, 6.8)

# ---------------------------------------------------------------- Fig. 5: the check
check_panel <- function(sp, title) {
  d <- TR[TR$species == sp, ]
  lo <- min(d$measured, d$trend_standard, d$trend_final) - 1.5
  hi <- max(1.5, max(d$trend_standard) + 1)
  mae0 <- mean(abs(d$trend_standard - d$measured)); mae1 <- mean(abs(d$trend_final - d$measured))
  pts <- rbind(data.frame(x = d$measured, y = d$trend_standard, what = "standard PMF", site = d$site),
               data.frame(x = d$measured, y = d$trend_final, what = "corrected PMF", site = d$site))
  pts$what <- factor(pts$what, levels = c("standard PMF", "corrected PMF"))
  ggplot(pts, aes(x, y)) +
    geom_abline(slope = 1, intercept = 0, colour = INK2, linewidth = 0.4, linetype = DASH) +
    annotate("text", x = lo + 1, y = lo + 0.4, label = "1:1", hjust = 0, vjust = 0, size = 8 / .pt, colour = INK2) +
    geom_segment(data = d, aes(x = measured, xend = measured, y = trend_standard, yend = trend_final),
                 colour = GRID, linewidth = 0.8) +
    geom_point(aes(colour = what), size = 2) +
    geom_text_repel(data = pts[pts$what == "standard PMF", ], aes(label = site), size = 8 / .pt, colour = INK2,
                    family = FONT, hjust = 0, nudge_x = 0.3, direction = "y", min.segment.length = Inf,
                    box.padding = 0.15, seed = 1) +
    scale_colour_manual(values = c(C_STD, C_COR)) +
    scale_x_continuous() + scale_y_continuous() +
    coord_equal(xlim = c(lo, hi), ylim = c(lo, hi), expand = FALSE) +
    labs(x = "trend of the measured species (%/yr)", y = "trend of the PMF factor (%/yr)",
         title = sprintf("%s: mean |difference| %.1f → %.1f %%/yr", title, mae0, mae1)) +
    theme_unde()
}
p5 <- (check_panel("SO4", "a  Sulfate") + theme(legend.position = c(0.25, 0.92))) |
  (check_panel("NO3", "b  Nitrate") + theme(legend.position = "none"))
# Methods:
# 1. Trend (%/yr, Sen slope of deseasonalized monthly means) of measured sulfate and nitrate at each site, harmonized data.
# 2. Trend of the factor that carries most of the species: standard treatment (orange) and final treatment (blue).
# 3. Factor chosen as in Fig. 3; title: mean absolute difference from the measured trend over the six sites.
save_fig(p5, OUT, "fig4_check", 7.2, 3.4)

# ---------------------------------------------------------------- Fig. S4: trend tests and dilution normalization
F <- do.call(rbind, lapply(names(SITES), function(s) {
  t <- trends("final", s)
  data.frame(site_name = SITES[[s]], classic_mk_p = t$classic_mk_p, mk_p = t$mk_p,
             dn_trend = t$dn_trend, trend = t$trend, vc_trend = t$vc_trend)
}))
F$pc <- pmax(F$classic_mk_p, 1e-12); F$pm <- pmax(F$mk_p, 1e-12)
disc <- F$pc < 0.05 & F$pm >= 0.05
lab_disc <- sprintf("significant only with the classic test (%d of %d)", sum(disc), nrow(F))
F$what <- factor(ifelse(disc, lab_disc, "agree"), levels = c("agree", lab_disc))
pow10 <- function(x) parse(text = paste0("10^", log10(x)))
psa <- ggplot(F, aes(pc, pm)) +
  geom_vline(xintercept = 0.05, colour = INK2, linewidth = 0.4, linetype = DASH) +
  geom_hline(yintercept = 0.05, colour = INK2, linewidth = 0.4, linetype = DASH) +
  geom_point(aes(colour = what, size = what, alpha = what)) +
  scale_colour_manual(values = c(C_MEAS, C_STD)) +
  scale_size_manual(values = c(1.5, 1.9)) +
  scale_alpha_manual(values = c(0.7, 1)) +
  scale_x_log10(breaks = 10^seq(-12, 0, 2), labels = pow10) +
  scale_y_log10(breaks = 10^seq(-10, 0, 2), labels = pow10) +
  labs(x = "p, Mann-Kendall on daily values", y = "p, corrected for autocorrelation", title = "a  Trend tests") +
  guides(colour = guide_legend(ncol = 1)) +
  theme_unde() + theme(legend.position = c(0.56, 0.1), legend.direction = "vertical",
                       legend.background = element_rect(fill = "white", colour = NA))

F$shift <- F$dn_trend - F$trend
g <- do.call(rbind, lapply(split(F, F$site_name), function(x)
  data.frame(site = x$site_name[1], vc = x$vc_trend[1], shift = median(x$shift), lo = min(x$shift), hi = max(x$shift))))
psb <- ggplot(g, aes(vc, shift)) +
  annotate("segment", x = -4, xend = 3, y = -4, yend = 3, colour = INK2, linewidth = 0.4, linetype = DASH) +
  geom_linerange(aes(ymin = lo, ymax = hi), colour = C_COR, linewidth = 0.5) +
  geom_point(colour = C_COR, size = 1.8) +
  geom_text_repel(aes(label = site), size = 8 / .pt, colour = INK2, family = FONT, nudge_x = 0.25, nudge_y = -0.35,
                  hjust = 0, min.segment.length = Inf, box.padding = 0.2, seed = 1) +
  scale_x_continuous(breaks = -4:3) + scale_y_continuous() +
  labs(x = "trend of the ventilation coefficient (%/yr)",
       y = "DN-PMF trend − PMF trend (%/yr)\n(median and range of factors)",
       title = "b  Dilution normalization adds the VC trend") +
  theme_unde()
pS4 <- psa | psb
# Methods:
# 1. (a) p-values of the trends of the 38 factors of the final solutions: classic Mann-Kendall test on daily values
#    against the test on deseasonalized monthly means corrected for autocorrelation; values below 1e-12 drawn at 1e-12.
# 2. (b) Difference between the trend of the dilution-normalized and of the ordinary factor contributions,
#    median and range over the factors of each site, against the trend of the ventilation coefficient (ERA5).
save_fig(pS4, OUT, "fig5_other", 7.2, 3.1)
save_fig(pS4, OUT, "figS4_other", 7.2, 3.1)

# ---------------------------------------------------------------- Table 1
CITY <- c("Queens" = "New York, NY", "Birmingham" = "Birmingham, AL", "Rubidoux" = "Riverside, CA",
          "Houston" = "Houston, TX", "Salt Lake City" = "Salt Lake City, UT", "Horicon" = "Horicon, WI")
q3 <- function(x) {
  q <- stats::quantile(x, c(0.5, 0.25, 0.75), na.rm = TRUE, names = FALSE)
  sprintf("%.2f (%.2f–%.2f)", q[1], q[2], q[3])
}
SCHEDULE <- seq(as.Date("2010-01-02"), as.Date("2019-12-31"), by = 3)   # CSN one-in-three-day schedule
T1 <- do.call(rbind, lapply(names(SITES), function(s) {
  n <- SITES[[s]]
  X <- read_csv0(file.path(D, sprintf("species_%s.csv", s))); t <- trends("final", s)
  dt <- as.Date(X$date)
  miss <- !(SCHEDULE %in% dt)
  r <- rle(miss); runs <- r$lengths[r$values]
  data.frame(Site = n, `AQS ID` = s, Location = CITY[[n]], `Valid days` = length(dt),
             `Missing (%)` = round(100 * mean(miss), 1), `Single-sample gaps (%)` = round(100 * mean(runs == 1)),
             `Longest gap (days)` = 3 * max(runs), `Off-schedule samples` = sum(!(dt %in% SCHEDULE)),
             `Most missing in one year` = max(tapply(miss, format(SCHEDULE, "%Y"), sum)),
             `Sulfate (ug/m3)` = q3(X$Sulfate), `Nitrate (ug/m3)` = q3(X$`Total Nitrate`), `OC (ug/m3)` = q3(X$OC),
             Factors = nrow(t), `VC max/min` = round(t$vc_amplitude[1], 1), `VC trend (%/yr)` = round(t$vc_trend[1], 1),
             check.names = FALSE)
}))
utils::write.csv(T1, file.path(OUT, "table1_sites.csv"), row.names = FALSE, fileEncoding = "UTF-8")
print(format(TR, digits = 3), row.names = FALSE)
print(T1, row.names = FALSE)
