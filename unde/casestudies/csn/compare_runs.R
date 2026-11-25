# ==============================================================================
# Compare two runs of the CSN pipeline factor by factor (for example the default species
# categories and --lab-weak): factors matched on their profiles, then trends and steps
# at the laboratory change side by side.
#
# Usage (from this folder):
#   Rscript compare_runs.R [results_a] [results_b] [SITE1 SITE2 ...]
# defaults: results and results_labweak, the six sites of the article.
# Writes <results_b>/compare_runs.csv
# ==============================================================================
suppressPackageStartupMessages({ library(unde); library(data.table) })
here <- function(...) file.path(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1]))), ...)
if (is.na(here())) here <- function(...) file.path(getwd(), ...)
args <- commandArgs(trailingOnly = TRUE)
ra <- if (length(args) >= 1) args[1] else "results"
rb <- if (length(args) >= 2) args[2] else "results_labweak"
sites <- if (length(args) >= 3) args[-(1:2)] else
  c("360810124", "010730023", "060658001", "482011039", "490353006", "550270001")
names_site <- c("360810124" = "Queens", "010730023" = "Birmingham", "060658001" = "Rubidoux",
                "482011039" = "Houston", "490353006" = "Salt Lake City", "550270001" = "Horicon")

load_run <- function(dir, s) {
  tr <- fread(here(dir, s, "trends.csv"))
  p <- nrow(tr)
  f <- here(dir, s, sprintf("03_base_%d.rds", p))
  if (!file.exists(f)) stop("no base model for ", s, " in ", dir)
  m <- readRDS(f); if (!inherits(m, "sa_model") && !is.null(m$model)) m <- m$model
  list(trends = tr, H = m$H)
}

rows <- list()
for (s in sites) {
  a <- tryCatch(load_run(ra, s), error = function(e) { cat(conditionMessage(e), "\n"); NULL })
  b <- tryCatch(load_run(rb, s), error = function(e) { cat(conditionMessage(e), "\n"); NULL })
  if (is.null(a) || is.null(b)) next
  sp <- intersect(colnames(a$H), colnames(b$H))
  rel <- function(H) { H <- H[, sp, drop = FALSE]; H / rowSums(H) }
  A <- rel(a$H); B <- rel(b$H)
  S <- tcrossprod(A / sqrt(rowSums(A^2)), B / sqrt(rowSums(B^2)))
  if (nrow(S) <= ncol(S)) {
    m <- as.integer(clue::solve_LSAP(S, maximum = TRUE)); ia <- seq_len(nrow(S)); ib <- m
  } else {
    m <- as.integer(clue::solve_LSAP(t(S), maximum = TRUE)); ib <- seq_len(ncol(S)); ia <- m
  }
  ta <- a$trends[ia]; tb <- b$trends[ib]
  rows[[s]] <- data.table(site = names_site[s], factor_a = ta$label, factor_b = tb$label,
                          cosine = round(S[cbind(ia, ib)], 2),
                          trend_a = round(ta$trend, 1), trend_b = round(tb$trend, 1),
                          step_a = round(ta$step_pct), step_p_a = signif(ta$step_p, 2),
                          step_b = round(tb$step_pct), step_p_b = signif(tb$step_p, 2),
                          trend_net_a = round(ta$trend_net, 1), trend_net_b = round(tb$trend_net, 1))
  if (nrow(a$trends) != nrow(b$trends))
    cat(s, ": ", nrow(a$trends), " factors in ", ra, ", ", nrow(b$trends), " in ", rb, " (unmatched ones left out)\n", sep = "")
}
all <- rbindlist(rows)
fwrite(all, here(rb, "compare_runs.csv"))
options(width = 200)
print(all, nrows = 200)
cat("\nSignificant steps at the laboratory change (placebo p < 0.05):",
    sum(all$step_p_a < 0.05, na.rm = TRUE), "in", ra, "->", sum(all$step_p_b < 0.05, na.rm = TRUE), "in", rb, "\n")
cat("Median |step|:", round(stats::median(abs(all$step_a), na.rm = TRUE)), "% ->",
    round(stats::median(abs(all$step_b), na.rm = TRUE)), "%\n")
cat("Profiles matched with cosine >= 0.9:", sum(all$cosine >= 0.9), "of", nrow(all), "\n")
cat("Written", here(rb, "compare_runs.csv"), "\n")
