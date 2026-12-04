# ==============================================================================
# Steps at the CSN laboratory change in the measured species (not in the PMF factors)
# A step that comes from the laboratory appears at the same date, with the same sign and a
# similar size, at every site; a real change of emissions differs from site to site. A step
# in a factor that is absent from its species points to the PMF solution instead.
#
# Usage (from this folder, after run_csn.R):
#   Rscript check_steps_species.R [RESULTS_DIR] [SITE1 SITE2 ...]     (default: results, six sites)
# Writes <RESULTS_DIR>/steps_species.csv and <RESULTS_DIR>/steps_species.png
# ==============================================================================
suppressPackageStartupMessages({ library(unde); library(data.table); library(ggplot2) })
here <- function(...) file.path(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1]))), ...)
if (is.na(here())) here <- function(...) file.path(getwd(), ...)
source(here("csn_functions.R"))
cfg <- default_config()
args <- commandArgs(trailingOnly = TRUE)
rdir <- if (length(args) && !grepl("^[0-9]+$", args[1])) args[1] else "results"
sites <- args[grepl("^[0-9]+$", args)]
if (!length(sites)) sites <- c("360810124", "010730023", "060658001", "482011039", "490353006", "550270001")
names_site <- c("360810124" = "Queens", "010730023" = "Birmingham", "060658001" = "Rubidoux",
                "482011039" = "Houston", "490353006" = "Salt Lake City", "550270001" = "Horicon")

res <- list()
for (s in sites) {
  f <- here(rdir, s, "01_data.rds")
  if (!file.exists(f)) { cat("no prepared data for", s, "- run run_csn.R first\n"); next }
  prep <- readRDS(f)
  X <- prep$data$conc
  X <- X[, colSums(is.finite(X) & X > 0) > 0.5 * nrow(X), drop = FALSE]
  X[!is.finite(X) | X <= 0] <- NA
  tm <- as.POSIXct(paste(rownames(X), "00:00"), tz = "UTC")
  cat(s, ": ", ncol(X), " species...\n", sep = "")
  r <- tryCatch(suppressWarnings(sa_tsa(list(time = tm, X = X, type = "mass"), breaks = cfg$breaks, n_boot = 50)),
                error = function(e) { cat("  failed:", conditionMessage(e), "\n"); NULL })
  if (is.null(r)) next
  sm <- as.data.table(r$summary)
  res[[s]] <- sm[, .(site = s, site_name = names_site[s], species = factor, trend = trend_pct_yr, mk_p,
                     step_pct = step1_pct, step_lo = step1_lo, step_hi = step1_hi,
                     step_p = step1_p_placebo, trend_net = trend_net_pct_yr, trend_net_p,
                     step2_pct = if ("step2_pct" %in% names(sm)) step2_pct else NA_real_,
                     step2_lo = if ("step2_lo" %in% names(sm)) step2_lo else NA_real_,
                     step2_hi = if ("step2_hi" %in% names(sm)) step2_hi else NA_real_,
                     step2_p = if ("step2_p_placebo" %in% names(sm)) step2_p_placebo else NA_real_)]
}
all <- rbindlist(res)
fwrite(all, here(rdir, "steps_species.csv"))

all[, sig := step_p < 0.05]
cat("\nSteps at ", cfg$breaks[1], " in the measured species (placebo p < 0.05):\n", sep = "")
by_sp <- all[, .(sites = .N, significant = sum(sig, na.rm = TRUE),
                 down = sum(sig & step_pct < 0, na.rm = TRUE), up = sum(sig & step_pct > 0, na.rm = TRUE),
                 median_step_pct = round(stats::median(step_pct, na.rm = TRUE)),
                 range = paste0(round(min(step_pct, na.rm = TRUE)), " / ", round(max(step_pct, na.rm = TRUE)))),
             by = species][order(-significant, median_step_pct)]
print(by_sp, nrows = 200)
cat("\nSpecies with a significant step at 4 or more of the sites, all in the same direction",
    "(the signature of a network-wide laboratory change):\n")
print(by_sp[significant >= 4 & (down == significant | up == significant)])

g <- ggplot(all, aes(site_name, species, fill = pmax(pmin(step_pct, 100), -100))) +
  geom_tile(colour = "white") +
  geom_text(data = all[!is.na(step_pct)], aes(label = ifelse(sig %in% TRUE, sprintf("%+.0f", step_pct), "")), size = 2.6) +
  scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-100, 100),
                       name = "Step (%)") +
  labs(x = NULL, y = NULL, title = paste("Step at", cfg$breaks[1], "in the measured species"),
       subtitle = "Number shown where the placebo p < 0.05") +
  theme_minimal(base_size = 9) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
ggsave(here(rdir, "steps_species.png"), g, width = 7, height = 8, dpi = 200)
if (length(cfg$breaks) > 1) {
  all[, sig2 := step2_p < 0.05]
  cat("\nSteps at ", cfg$breaks[2], " (second change) in the measured species:\n", sep = "")
  by2 <- all[, .(sites = .N, significant = sum(sig2, na.rm = TRUE),
                 down = sum(sig2 & step2_pct < 0, na.rm = TRUE), up = sum(sig2 & step2_pct > 0, na.rm = TRUE),
                 median_step2_pct = round(stats::median(step2_pct, na.rm = TRUE))), by = species][order(-significant)]
  print(by2, nrows = 200)
  cat("\nKey species, both dates (step %, placebo p):\n")
  print(all[species %in% c("Sulfate", "Sulfur", "Ammonium Ion", "Potassium Ion", "Potassium", "Total Nitrate", "OC", "EC", "Chlorine", "Chloride Ion"),
            .(site_name, species, step1 = round(step_pct), p1 = signif(step_p, 2), step2 = round(step2_pct), p2 = signif(step2_p, 2),
              trend = round(trend, 1), trend_net = round(trend_net, 1))][order(species, site_name)], nrows = 200)
  g2 <- ggplot(all, aes(site_name, species, fill = pmax(pmin(step2_pct, 100), -100))) +
    geom_tile(colour = "white") +
    geom_text(data = all[!is.na(step2_pct)], aes(label = ifelse(sig2 %in% TRUE, sprintf("%+.0f", step2_pct), "")), size = 2.6) +
    scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", limits = c(-100, 100), name = "Step (%)") +
    labs(x = NULL, y = NULL, title = paste("Step at", cfg$breaks[2], "in the measured species"),
         subtitle = "Number shown where the placebo p < 0.05") +
    theme_minimal(base_size = 9) + theme(axis.text.x = element_text(angle = 30, hjust = 1))
  ggsave(here(rdir, "steps_species_2.png"), g2, width = 7, height = 8, dpi = 200)
}
cat("\nWritten", here(rdir, "steps_species.csv"), "and", here(rdir, "steps_species.png"), "\n")
