# ==============================================================================
# Signal-to-noise ratio and collinearity of each species by period
#
# Usage (from this folder, after the runs of the article and export_si_tables.R):
#   Rscript tracer_sn_periods.R [results_standard] [results_final]
# defaults: results and results_final.
#
# For each site and treatment, reads the data passed to the factorization
# (01_data.rds) and computes, in the three periods separated by the laboratory
# changes (before 20 Nov 2015; 20 Nov 2015 - 30 Sep 2018; from 1 Oct 2018):
#   sn      S/N as in EPA PMF 5.0 and ESAT: mean over samples of (x - u)/u if x > u, else 0
#   r2max   largest squared Pearson correlation with any other species used in the fit
#           (strong or weak, total variable excluded), and that species
# These are the two criteria of Dinh et al. (Atmos. Meas. Tech. 18, 6817-6833, 2025)
# for a tracer able to resolve its own source: S/N >= 3 and R2 < 0.3.
#
# Writes paper_data/tracer_sn_periods.csv (long format), adds the columns
# sn_p1, sn_p2, sn_p3, r2max_p1, r2max_p2, r2max_p3 to paper_data/Table_S5_species.csv
# (if present) and prints a summary for the main tracers.
# ==============================================================================
suppressPackageStartupMessages({ library(unde); library(data.table) })
args <- commandArgs(trailingOnly = TRUE)
r_std <- if (length(args) >= 1) args[1] else "results"
r_fin <- if (length(args) >= 2) args[2] else "results_final"
sites <- c("360810124" = "Queens", "010730023" = "Birmingham", "060658001" = "Rubidoux",
           "482011039" = "Houston", "490353006" = "Salt Lake City", "550270001" = "Horicon")
brk <- as.Date(c("2015-11-20", "2018-10-01"))
dir.create("paper_data", showWarnings = FALSE)

sn_of <- function(x, u) { d <- (x - u) / u; d[!(x > u)] <- 0; mean(d, na.rm = TRUE) }

one <- function(d, total) {
  dates <- as.Date(rownames(d$conc))
  per <- findInterval(dates, brk) + 1L                       # 1, 2, 3
  cat_sp <- d$metrics$Category; names(cat_sp) <- rownames(d$metrics)
  used <- setdiff(names(cat_sp)[cat_sp != "bad"], total)
  rbindlist(lapply(sort(unique(per)), function(k) {
    i <- per == k
    X <- d$conc[i, , drop = FALSE]; U <- d$unc[i, , drop = FALSE]
    R2 <- suppressWarnings(stats::cor(X[, used, drop = FALSE], use = "pairwise.complete.obs"))^2
    rbindlist(lapply(colnames(X), function(s) {
      others <- setdiff(used, s)
      r2 <- if (!length(others)) NA else if (s %in% used) R2[s, others] else
        suppressWarnings(stats::cor(X[, s], X[, others, drop = FALSE], use = "pairwise.complete.obs"))[1, ]^2
      j <- if (length(others) && any(is.finite(r2))) which.max(r2) else NA
      data.table(species = s, category = cat_sp[[s]], period = k, n = sum(i),
                 sn = round(sn_of(X[, s], U[, s]), 2),
                 r2max = if (is.na(j)) NA_real_ else round(r2[j], 2),
                 r2max_with = if (is.na(j)) NA_character_ else others[j])
    }))
  }))
}

res <- rbindlist(lapply(c(standard = r_std, final = r_fin), function(r) {
  rbindlist(lapply(names(sites), function(s) {
    f <- file.path(r, s, "01_data.rds")
    if (!file.exists(f)) { message("missing: ", f); return(NULL) }
    p <- readRDS(f)
    one(p$data, p$total)[, `:=`(site = sites[[s]], site_code = s)]
  }))
}), idcol = "treatment")
setcolorder(res, c("site", "site_code", "treatment", "species", "category", "period", "n"))
fwrite(res, "paper_data/tracer_sn_periods.csv")
cat("tracer_sn_periods.csv:", nrow(res), "rows\n")

# ---- wide columns in Table S5
f5 <- "paper_data/Table_S5_species.csv"
if (file.exists(f5)) {
  s5 <- fread(f5, colClasses = list(character = "site_code"))
  old <- intersect(names(s5), c(paste0("sn_p", 1:3), paste0("r2max_p", 1:3)))
  if (length(old)) s5[, (old) := NULL]
  w <- dcast(res, site_code + treatment + species ~ period, value.var = c("sn", "r2max"), sep = "_p")
  s5 <- merge(s5, w, by = c("site_code", "treatment", "species"), all.x = TRUE, sort = FALSE)
  setcolorder(s5, c("site", "site_code", "treatment", "species", "param", "category", "sn", "pct_below_mdl"))
  fwrite(s5, f5)
  cat("Table S5: columns sn_p1-3 and r2max_p1-3 added\n")
}

# ---- summary: main tracers, standard and final treatment
tr <- c("Iron", "Calcium", "Silicon", "Aluminum", "Titanium", "Potassium", "Zinc", "Copper", "Bromine",
        "Manganese", "Lead", "Nickel", "Vanadium", "EC", "OC", "Sulfate", "Total Nitrate", "Sodium Ion")
cat("\nS/N by period (median over sites, in brackets the number of sites with S/N >= 3)\n")
cat("periods: 1 = before 20 Nov 2015, 2 = 20 Nov 2015 - 30 Sep 2018, 3 = from 1 Oct 2018\n")
for (tt in c("standard", "final")) {
  sm <- res[treatment == tt & species %in% tr,
            .(sn = sprintf("%5.1f (%d)", median(sn, na.rm = TRUE), sum(sn >= 3, na.rm = TRUE)),
              r2 = sprintf("%.2f", median(r2max, na.rm = TRUE))), by = .(species, period)]
  out <- dcast(sm, species ~ period, value.var = c("sn", "r2"))
  out <- out[order(match(species, tr))]
  cat("\n", tt, " treatment\n", sep = "")
  print(out, row.names = FALSE)
}
cross <- res[treatment == "standard" & category != "bad",
             .(before = sn[period == 1], after = sn[period == 2]), by = .(site, species)][
             before >= 3 & after < 3]
cat("\nStandard treatment: species used in the fit whose S/N fell from >= 3 before the change to < 3 after it\n")
if (nrow(cross)) print(cross[order(species, site)], row.names = FALSE) else cat("none\n")
