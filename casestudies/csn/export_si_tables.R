# ==============================================================================
# Tables S5 and S9 of the Supplementary Material (CSV files)
#
# Usage (from this folder, after the runs of the article):
#   Rscript export_si_tables.R [results_standard] [results_final]
# defaults: results and results_final.
#
# Writes, in the folder paper_data/:
#   Table_S5_species.csv     species by site and treatment: category, S/N, % below MDL
#   Table_S9_candidates.csv  trends of the main sulfate and nitrate factors in every
#                            candidate solution (4-10 factors) of the final treatment
# and prints, for each site, the largest change of those trends across the candidates.
# ==============================================================================
suppressPackageStartupMessages({ library(unde); library(data.table) })
args <- commandArgs(trailingOnly = TRUE)
r_std <- if (length(args) >= 1) args[1] else "results"
r_fin <- if (length(args) >= 2) args[2] else "results_final"
sites <- c("360810124" = "Queens", "010730023" = "Birmingham", "060658001" = "Rubidoux",
           "482011039" = "Houston", "490353006" = "Salt Lake City", "550270001" = "Horicon")
chosen <- c("360810124" = 6, "010730023" = 8, "060658001" = 6, "482011039" = 7,
            "490353006" = 6, "550270001" = 5)
dir.create("paper_data", showWarnings = FALSE)

# ---- Table S5
s5 <- rbindlist(lapply(c(standard = r_std, final = r_fin), function(r) {
  rbindlist(lapply(names(sites), function(s) {
    f <- file.path(r, s, "species.csv")
    if (!file.exists(f)) { message("missing: ", f); return(NULL) }
    x <- fread(f); x[, `:=`(site = sites[[s]], site_code = s)]
  }))
}), idcol = "treatment")
setcolorder(s5, c("site", "site_code", "treatment", "species", "param", "category", "sn", "pct_below_mdl"))
fwrite(s5, "paper_data/Table_S5_species.csv")
cat("Table S5:", nrow(s5), "rows\n")

# ---- Table S9
main_factor <- function(m, sp) {
  if (!sp %in% colnames(m$H)) return(NA_integer_)
  H <- sweep(m$H, 1, colMeans(m$W), "*")
  which.max(H[, sp] / sum(H[, sp]))
}
s9 <- rbindlist(lapply(names(sites), function(s) {
  f <- file.path(r_fin, s, "02_explore.rds")
  if (!file.exists(f)) { message("missing: ", f); return(NULL) }
  ex <- readRDS(f)
  rbindlist(lapply(names(ex$solutions), function(p) {
    m <- ex$solutions[[p]]$model
    ts <- tryCatch(suppressWarnings(sa_tsa(m, "mass")), error = function(e) NULL)
    if (is.null(ts)) return(NULL)
    rbindlist(lapply(c("Sulfate", "Total Nitrate"), function(sp) {
      k <- main_factor(m, sp); if (is.na(k)) return(NULL)
      H <- sweep(m$H, 1, colMeans(m$W), "*")
      row <- ts$summary[ts$summary$factor == colnames(m$W)[k], ]
      data.table(site = sites[[s]], factors = as.integer(p), chosen = as.integer(p) == chosen[[s]],
                 species = sp, share_pct = round(100 * H[k, sp] / sum(H[, sp]), 1),
                 trend_pct_yr = round(row$trend_pct_yr, 2), trend_lo = round(row$trend_lo, 2),
                 trend_hi = round(row$trend_hi, 2), mk_p = signif(row$mk_p, 3))
    }))
  }))
}))
fwrite(s9, "paper_data/Table_S9_candidates.csv")
cat("Table S9:", nrow(s9), "rows\n\n")
if (nrow(s9)) {
  ref <- s9[chosen == TRUE, .(site, species, ref = trend_pct_yr)]
  d <- merge(s9, ref, by = c("site", "species"))
  cat("Largest change of the trend (%/yr) across candidate solutions, relative to the chosen one:\n")
  print(d[, .(max_abs_diff = round(max(abs(trend_pct_yr - ref)), 2),
              candidates = paste(sort(factors), collapse = ",")), by = .(site, species)])
  cat("\nOverall maximum:", round(max(abs(d$trend_pct_yr - d$ref)), 2), "%/yr\n")
}

# ---- check of the index choice (Table S8, column "Best p by the index")
# unde 0.14.0 left four criteria out of the composite index; recompute it from the saved
# explorations with unde >= 0.14.1 (no new runs) and compare with Table S8.
table_s8 <- c("360810124" = 5, "010730023" = 10, "060658001" = 7, "482011039" = 9,
              "490353006" = 8, "550270001" = 5)
cat("\nComposite index recomputed with unde", as.character(packageVersion("unde")), "\n")
chk <- rbindlist(lapply(c(standard = r_std, final = r_fin), function(r) rbindlist(lapply(names(sites), function(s) {
  f <- file.path(r, s, "02_explore.rds"); if (!file.exists(f)) return(NULL)
  fi <- sa_factor_index(readRDS(f))
  data.table(site = sites[[s]], best = fi$best, pct = round(fi$index$pct_best[fi$index$factors == fi$best]),
             equivalent = paste(fi$equivalent, collapse = ","), table_S8 = table_s8[[s]])
}))), idcol = "treatment")
print(chk)
fwrite(chk, "paper_data/index_check.csv")
cat("If 'best' differs from 'table_S8' in the treatment used for Table S8, send paper_data/index_check.csv.\n")
