# ==============================================================================
# Check of the detection limits (MDL) of the CSN elements over time
# Does the MDL, the share of values below it or the analytical method change in some
# year (for example with a change of laboratory)? A step of this kind can create
# spurious trends in the factors that carry those elements.
#
# Usage (from this folder, after run_csn.R has downloaded the data):
#   Rscript check_mdl.R [SITE1 SITE2 ...] [--years 2010 2019]
# Without sites, the six sites of the article.
# Writes results/mdl_check.csv (one row per site, element and year),
#        results/mdl_steps.csv (year-to-year changes of the median MDL by 2x or more),
#        results/mdl_check.png
# ==============================================================================
suppressPackageStartupMessages({ library(unde); library(data.table); library(ggplot2) })
here <- function(...) file.path(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1]))), ...)
if (is.na(here())) here <- function(...) file.path(getwd(), ...)
source(here("csn_functions.R"))

args <- commandArgs(trailingOnly = TRUE)
cfg <- default_config()
i <- match("--years", args)
if (!is.na(i)) { cfg$years <- as.numeric(args[i + 1:2]); args <- args[-(i + 0:2)] }
sites <- if (length(args)) args else c("360810124", "010730023", "060658001", "482011039", "490353006", "550270001")

elements <- c("Aluminum", "Arsenic", "Barium", "Bromine", "Calcium", "Chlorine", "Chromium", "Copper",
              "Iron", "Lead", "Manganese", "Nickel", "Potassium", "Selenium", "Silicon", "Sodium",
              "Strontium", "Sulfur", "Titanium", "Vanadium", "Zinc")

cat("Reading the CSN files for", length(sites), "sites...\n")
x <- read_csn(sites, cfg, here("data"))
params <- attr(site_meta(cfg, here("data")), "params")
x <- merge(x, params[, .(param, param_name)], by = "param")
x[, element := sub(" PM2.5.*$", "", param_name)]
x <- x[element %in% elements & grepl("PM2.5", param_name)]
for (v in c("FactValue", "Unc", "MDL")) set(x, j = v, value = suppressWarnings(as.numeric(x[[v]])))
x <- x[substr(Status, 1, 1) == "V" & is.finite(FactValue)]
# one sampler (POC) per site and element, as in the pipeline
best <- x[, .N, by = .(site, element, POC)][order(site, element, -N)][, .SD[1], by = .(site, element)]
x <- x[best[, .(site, element, POC)], on = .(site, element, POC)]
x[, year := as.integer(format(date, "%Y"))]

mode_of <- function(v) { v <- v[!is.na(v)]; if (!length(v)) NA_character_ else names(sort(table(v), decreasing = TRUE))[1] }
yr <- x[, .(n = .N,
            mdl_median = median(MDL, na.rm = TRUE),
            value_median = median(FactValue),
            below_mdl_pct = 100 * mean(FactValue < MDL, na.rm = TRUE),
            rel_unc_median = median(Unc / pmax(FactValue, MDL), na.rm = TRUE),
            method = mode_of(as.character(Method)),
            n_methods = uniqueN(Method)),
        by = .(site, element, year)][order(site, element, year)]
names_site <- c("360810124" = "Queens", "010730023" = "Birmingham", "060658001" = "Rubidoux",
                "482011039" = "Houston", "490353006" = "Salt Lake City", "550270001" = "Horicon")
yr[, site_name := ifelse(site %in% names(names_site), names_site[site], site)]
fwrite(yr, here("results", "mdl_check.csv"))

# year-to-year steps of the median MDL (2x or more), with the method change if any
yr[, `:=`(mdl_ratio = mdl_median / shift(mdl_median), method_before = shift(method),
          below_before = shift(below_mdl_pct)), by = .(site, element)]
steps <- yr[is.finite(mdl_ratio) & (mdl_ratio >= 2 | mdl_ratio <= 0.5),
            .(site_name, element, year, mdl_ratio = round(mdl_ratio, 2),
              below_before = round(below_before), below_after = round(below_mdl_pct),
              method_before, method_after = method)]
fwrite(steps, here("results", "mdl_steps.csv"))

cat("\nChanges of the median MDL by 2x or more from one year to the next:\n")
if (nrow(steps)) {
  print(steps[, .N, by = .(year)][order(year)])
  cat("\nBy element (number of sites with a step, and its year):\n")
  print(steps[, .(sites = .N, years = paste(sort(unique(year)), collapse = " "),
                  median_ratio = round(median(mdl_ratio), 2)), by = element][order(-sites)])
} else cat("none\n")
cat("\nAnalytical methods (most common code by year, first site):\n")
print(dcast(yr[site == sites[1]], element ~ year, value.var = "method"))

g <- ggplot(yr, aes(year, mdl_median, colour = site_name)) +
  geom_line() + geom_point(size = 0.8) +
  scale_y_log10() + facet_wrap(~ element, scales = "free_y", ncol = 5) +
  labs(x = NULL, y = "Median MDL (µg/m³, log scale)", colour = NULL) +
  theme_bw(base_size = 9) + theme(legend.position = "bottom")
ggsave(here("results", "mdl_check.png"), g, width = 11, height = 9, dpi = 200)
g2 <- ggplot(yr, aes(year, below_mdl_pct, colour = site_name)) +
  geom_line() + geom_point(size = 0.8) + facet_wrap(~ element, ncol = 5) +
  labs(x = NULL, y = "Values below MDL (%)", colour = NULL) +
  theme_bw(base_size = 9) + theme(legend.position = "bottom")
ggsave(here("results", "mdl_below.png"), g2, width = 11, height = 9, dpi = 200)
cat("\nWritten results/mdl_check.csv, results/mdl_steps.csv, results/mdl_check.png, results/mdl_below.png\n")
