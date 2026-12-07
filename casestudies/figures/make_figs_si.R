# Supplementary figures S3, S5-S13.
# Usage: Rscript make_figs_si.R PAPER_DATA OUT_DIR TRENDTESTS_CSV STEPS_STD_CSV STEPS_HARM_CSV
#   PAPER_DATA: CSV files written by casestudies/csn/export_paper.R
#   TRENDTESTS_CSV: false positives and power of the trend tests (trendtests_summary.csv)
#   STEPS_STD_CSV, STEPS_HARM_CSV: steps of the measured species at both dates, standard and
#     harmonized data (steps_species.csv of the two runs)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 5) stop("Usage: Rscript make_figs_si.R PAPER_DATA OUT_DIR TRENDTESTS_CSV STEPS_STD_CSV STEPS_HARM_CSV")
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]))
source(file.path(here, "fig_common.R"))
D <- args[1]; OUT <- args[2]; TT <- args[3]; SSTD <- args[4]; SFIN <- args[5]

site_cols <- setNames(CAT[seq_along(SITES)], unname(SITES))
vbreaks <- function() geom_vline(xintercept = BREAKS, colour = INK2, linewidth = 0.35, linetype = DASH)
bold_titles <- theme(plot.title = element_text(face = "bold"))

# ---------------- Figure S3: trend tests --------------------------------------------------------
t <- read_csv0(TT)
tt <- rbind(data.frame(ar = t$ar, tr = t$trend_true_pct, pct = t$significant_classic_pct, what = "classic MK, individual samples"),
            data.frame(ar = t$ar, tr = t$trend_true_pct, pct = t$significant_corrected_pct, what = "corrected MK, monthly means"))
tt$what <- factor(tt$what, levels = c("classic MK, individual samples", "corrected MK, monthly means"))
s3 <- function(tr, title, ylim, legend) {
  d <- tt[tt$tr == tr, ]; d <- d[order(d$ar), ]
  p <- ggplot(d, aes(ar, pct, colour = what)) +
    geom_line(linewidth = 0.8) + geom_point(size = 1.8) +
    scale_colour_manual(values = c(C_STD, C_COR)) +
    scale_x_continuous(breaks = c(0, 0.3, 0.6, 0.8)) +
    scale_y_continuous(limits = ylim) +
    labs(x = "AR(1) coefficient of the noise", y = "Series with p < 0.05 (%)", title = title) +
    theme_unde() + bold_titles + theme(panel.grid.major.x = element_blank(), legend.position = legend)
  if (tr == 0) p <- p + geom_hline(yintercept = 5, colour = INK2, linewidth = 0.4, linetype = DASH) +
    annotate("text", x = 0.81, y = 6.5, label = "nominal 5%", hjust = 1, vjust = 0, size = 8 / .pt, colour = INK2)
  p
}
pS3 <- s3(0, "(a) No true trend: false positives", c(0, 55), c(0.35, 0.88)) |
  s3(-3, "(b) True trend −3 %/yr: power", c(75, 101), "none")
# Methods:
# 1. Synthetic monthly series with CSN sampling (every third day, 2010-2019), seasonal cycle and AR(1) noise,
#    true trend 0 or -3 %/yr, 200 series per combination.
# 2. Share of series with p < 0.05: classic Mann-Kendall test on individual samples and test corrected for
#    autocorrelation on deseasonalized monthly means.
save_fig(pS3, OUT, "figS3_trendtests", 7.0, 2.8)

# ---------------- Figure S5: MDL by year --------------------------------------------------------
m <- read_csv0(file.path(D, "results__mdl_check.csv"))
els <- c("Iron", "Barium", "Lead", "Calcium", "Copper", "Bromine", "Manganese", "Chlorine", "Sulfur")
m <- m[m$element %in% els, ]
m$element <- factor(m$element, levels = els)
m$site_name <- factor(m$site_name, levels = unname(SITES))
m <- m[order(m$site_name, m$element, m$year), ]
yb <- c(2015 + 324 / 365, 2018 + 273 / 365)
pS5 <- ggplot(m, aes(year, 1000 * mdl_median, colour = site_name)) +
  geom_vline(xintercept = yb, colour = INK2, linewidth = 0.35, linetype = DASH) +
  geom_line(linewidth = 0.5) + geom_point(size = 0.9) +
  facet_wrap(~element, ncol = 3, scales = "free_y") +
  scale_colour_manual(values = site_cols) +
  scale_y_log10(labels = lab_g) +
  scale_x_continuous(breaks = c(2010, 2013, 2016, 2019)) +
  labs(x = NULL, y = "median MDL (ng/m³)") +
  guides(colour = guide_legend(nrow = 1)) +
  theme_unde() + theme(legend.position = "bottom", strip.text = element_text(face = "bold", hjust = 0, size = 8.5),
                       panel.spacing = unit(10, "pt"))
# Methods:
# 1. Median MDL reported for each element by site and calendar year, standard data (values in ug/m3 times 1000).
# 2. Dashed lines: laboratory changes of 20 Nov 2015 and 1 Oct 2018; log scale.
save_fig(pS5, OUT, "figS5_mdl", 7.0, 6.0)

# ---------------- Figure S6: species steps at both dates ------------------------------------------
std <- read_csv0(SSTD); fin <- read_csv0(SFIN)
med_abs <- tapply(std$step_pct, std$species, median)
sp <- names(sort(abs(med_abs), decreasing = TRUE))
short <- c("Queens" = "Q", "Birmingham" = "B", "Rubidoux" = "R", "Houston" = "Ho", "Salt Lake City" = "SLC", "Horicon" = "Hor")
panels <- list(list(std, "step_pct", "step_p", "(a) Standard, 2015"), list(std, "step2_pct", "step2_p", "(b) Standard, 2018"),
               list(fin, "step_pct", "step_p", "(c) Harmon., 2015"), list(fin, "step2_pct", "step2_p", "(d) Harmon., 2018"))
hm <- do.call(rbind, lapply(panels, function(p) {
  d <- p[[1]]
  data.frame(species = d$species, site = short[d$site_name], v = d[[p[[2]]]], p = d[[p[[3]]]], panel = p[[4]])
}))
hm$species <- factor(hm$species, levels = rev(sp))
hm$site <- factor(hm$site, levels = unname(short))
hm$panel <- factor(hm$panel, levels = vapply(panels, `[[`, "", 4))
pS6 <- ggplot(hm, aes(site, species)) +
  geom_tile(aes(fill = pmax(pmin(v, 100), -100))) +
  geom_point(data = hm[!is.na(hm$p) & hm$p < 0.05, ], size = 0.6, colour = "#2b2a27") +
  facet_wrap(~panel, nrow = 1) +
  scale_fill_gradient2(low = C_COR, mid = "#f7f6f2", high = C_STD, midpoint = 0, limits = c(-100, 100),
                       breaks = seq(-100, 100, 50), labels = lab_g, na.value = "white",
                       name = "Step (%), clipped at ±100; dot: permutation p < 0.05") +
  scale_x_discrete(expand = c(0, 0)) + scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL) +
  guides(fill = guide_colourbar(title.position = "bottom", title.hjust = 0.5, barwidth = unit(9, "cm"),
                                barheight = unit(0.25, "cm"))) +
  theme_unde(grid = FALSE) +
  theme(legend.position = "bottom", legend.title = element_text(size = 8), axis.line = element_blank(),
        axis.ticks = element_blank(), strip.text = element_text(face = "bold", hjust = 0, size = 8),
        panel.spacing = unit(4, "pt"))
# Methods:
# 1. Step test at 20 Nov 2015 and 1 Oct 2018 for every measured species and site: standard data (a, b) and
#    harmonized MDLs and uncertainties (c, d).
# 2. Colour: estimated step (%), clipped at +-100; dot: permutation p-value below 0.05.
# 3. Species ordered by the absolute median step over the six sites in (a).
save_fig(pS6, OUT, "figS6_species_steps", 7.0, 8.6)

# ---------------- Figures S7-S12: profiles and contributions --------------------------------------
k <- 7
for (s in names(SITES)) {
  nm <- SITES[[s]]
  P <- read_csv0(file.path(D, sprintf("profiles_final_%s.csv", s)))
  C <- read_csv0(file.path(D, sprintf("contrib_final_%s.csv", s)))
  Tr <- read_csv0(file.path(D, sprintf("trends_final_%s.csv", s)))
  M <- as.matrix(P[, -1]); rownames(M) <- P$species
  mean_c <- Tr$mean_ugm3[match(colnames(M), Tr$factor)]
  mass <- sweep(sweep(M, 2, colSums(M), "/"), 2, mean_c, "*")     # species mass apportioned to each factor
  share <- mass / ifelse(rowSums(mass) == 0, NA, rowSums(mass))  # share of each species in each factor
  labs_f <- Tr$label[match(colnames(M), Tr$factor)]
  ttl <- gsub("Total Nitrate", "Nitrate", labs_f)
  nf <- ncol(M)
  cols <- setNames(CAT[(seq_len(nf) - 1) %% length(CAT) + 1], ttl)
  sh <- data.frame(species = factor(rep(rownames(M), nf), levels = rownames(M)),
                   f = factor(rep(ttl, each = nrow(M)), levels = ttl), v = 100 * as.vector(share))
  C$month <- as.Date(format(as.Date(C$date), "%Y-%m-01"))
  cm <- aggregate(ugm3 ~ factor + month, C, mean)
  cm$f <- factor(ttl[match(cm$factor, labs_f)], levels = ttl)
  left <- ggplot(sh, aes(species, v, fill = f)) +
    geom_col(width = 0.75, na.rm = TRUE) +
    facet_wrap(~f, ncol = 1) +
    scale_fill_manual(values = cols, guide = "none") +
    scale_y_continuous(limits = c(0, 100), breaks = c(0, 50, 100), expand = expansion(mult = c(0, 0.04))) +
    labs(x = NULL, y = "share of species in factor (%)") +
    theme_unde() +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = if (nrow(M) > 30) 6.5 else 8),
          panel.grid.major.x = element_blank(), strip.text = element_text(face = "bold", hjust = 0, size = 8),
          panel.spacing = unit(8, "pt"))
  right <- ggplot(cm, aes(month, ugm3, colour = f)) +
    vbreaks() +
    geom_line(linewidth = 0.5) +
    facet_wrap(~f, ncol = 1, scales = "free_y") +
    scale_colour_manual(values = cols, guide = "none") +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
    scale_x_years() +
    labs(x = NULL, y = "µg/m³ (monthly mean)") +
    theme_unde() + theme(strip.text = element_text(colour = NA, size = 8), panel.spacing = unit(8, "pt"))
  p <- (left | right) + plot_layout(widths = c(1.35, 1)) +
    plot_annotation(title = sprintf("%s: final solution, %d factors", nm, nf),
                    theme = theme(plot.title = element_text(face = "bold", size = 9, family = FONT)))
  # Methods:
  # 1. Final solution at the site (harmonized MDLs and uncertainties; 100 bootstrap runs and DISP).
  # 2. Left: share of the modelled mass of each species apportioned to each factor (profile normalized to unit sum
  #    times mean factor contribution, divided by the total over factors).
  # 3. Right: monthly mean of the daily factor contributions; dashed lines: 20 Nov 2015 and 1 Oct 2018.
  save_fig(p, OUT, sprintf("figS%d_%s", k, gsub(" ", "", nm)), 7.0, 1.15 * nf + 0.6 + (if (nrow(M) > 30) 0.4 else 0.2))
  k <- k + 1
}

# ---------------- Figure S13: ventilation coefficient ---------------------------------------------
vc <- do.call(rbind, lapply(names(SITES), function(s) {
  v <- read_csv0(file.path(D, sprintf("meteo_%s.csv", s)))
  v$month <- as.Date(paste0(substr(v$time, 1, 7), "-01"))
  mon <- aggregate(vc ~ month, v, mean)
  mon$m <- as.integer(format(mon$month, "%m"))
  clim <- aggregate(vc ~ m, mon, mean)
  lm <- log(mon$vc)
  des <- lm - ave(lm, mon$m)
  run <- vapply(seq_along(des), function(i) {
    w <- des[max(1, i - 6):min(length(des), i + 5)]
    if (sum(!is.na(w)) >= 6) mean(w, na.rm = TRUE) else NA_real_
  }, numeric(1))
  list(clim = data.frame(site = SITES[[s]], m = clim$m, vc = clim$vc),
       run = data.frame(site = SITES[[s]], month = mon$month, r = exp(run)))
}))
clim <- do.call(rbind, vc[, "clim"]); run <- do.call(rbind, vc[, "run"])
clim$site <- factor(clim$site, levels = unname(SITES)); run$site <- factor(run$site, levels = unname(SITES))
pa13 <- ggplot(clim, aes(m, vc, colour = site)) +
  geom_line(linewidth = 0.6) + geom_point(size = 0.9) +
  scale_colour_manual(values = site_cols) +
  scale_x_continuous(breaks = 1:12, labels = strsplit("JFMAMJJASOND", "")[[1]]) +
  scale_y_log10(breaks = c(200, 300, 500, 1000, 2000, 3000, 5000), labels = lab_g) +
  labs(x = NULL, y = "VC (m²/s), monthly mean", title = "(a) Annual cycle") +
  guides(colour = guide_legend(nrow = 1)) +
  theme_unde() + bold_titles
pb13 <- ggplot(run, aes(month, r, colour = site)) +
  geom_hline(yintercept = 1, colour = INK2, linewidth = 0.3) +
  vbreaks() +
  geom_line(linewidth = 0.6, na.rm = TRUE) +
  scale_colour_manual(values = site_cols) +
  scale_y_continuous() + scale_x_years() +
  labs(x = NULL, y = "VC ratio to site mean\n(deseasonalized, 12-month)", title = "(b) Trend") +
  theme_unde() + bold_titles + guides(colour = "none")
pS13 <- (pa13 + theme(legend.position = "bottom")) + pb13 +
  plot_layout(widths = c(1, 1.6), guides = "collect") & theme(legend.position = "bottom")
# Methods:
# 1. Daily ventilation coefficient (mean over the local day of hourly ERA5 boundary-layer height x 10 m wind speed).
# 2. (a) Mean of the monthly means by calendar month, log scale.
# 3. (b) Log monthly means minus their calendar-month mean, centred 12-month running mean (at least 6 months),
#    back-transformed as ratio to the site mean; dashed lines: dates of the laboratory changes.
save_fig(pS13, OUT, "figS13_vc", 7.0, 2.9)
