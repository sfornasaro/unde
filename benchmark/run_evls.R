# ==============================================================================
# Additional experiment: coverage of PMF-EVLS intervals with different profile uncertainties
# In the full benchmark, with the profile SD taken from DISP (dQ), coverage was below nominal
# (+/-1 SD 53-60% instead of 68%; +/-2 SD 85-89% instead of 95%). This script compares:
#   DISP (dQ), DISP (half, Diemoz et al. 2026), BS, BS-DISP (dQ), BS-DISP (half).
# Usage: Rscript run_evls.R [replicates] [cores] [bsdisp: yes/no]     (default 10, cores-1, yes)
# Writes results/evls/evls_coverage.csv, summary_evls_sigma.csv and fig_evls_sigma.png
# ==============================================================================
suppressPackageStartupMessages({ library(unde); library(parallel); library(ggplot2) })
here <- function(...) file.path(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1]))), ...)
for (f in c("generate.R", "metrics.R", "pipeline.R")) source(here("R", f))

args <- commandArgs(trailingOnly = TRUE)
n_rep <- if (length(args)) as.integer(args[1]) else 10L
cores <- if (length(args) > 1) as.integer(args[2]) else max(1L, parallel::detectCores() - 1L)
do_bsdisp <- if (length(args) > 2) tolower(args[3]) %in% c("si", "yes", "true", "1") else TRUE
if (.Platform$OS.type == "windows") cores <- 1L

cfg <- list(runs = 20, max_iter = 20000, bs_n = 50, bsdisp_n = 20)
daily <- list(start = as.Date("2019-01-01"), end = as.Date("2021-12-31"), resolution = "daily")
scenarios <- list(base = c(daily, dilution = FALSE, drift = FALSE),
                  dilution = c(daily, dilution = TRUE, drift = FALSE),
                  drift = c(daily, dilution = FALSE, drift = TRUE),
                  `dilution+drift` = c(daily, dilution = TRUE, drift = TRUE))
# BS-DISP is expensive (one DISP per bootstrap replicate): two scenarios only
bsdisp_scen <- c("base", "dilution")
out_dir <- here("results", "evls"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
jobs <- expand.grid(s = names(scenarios), seed = seq_len(n_rep), stringsAsFactors = FALSE)

run_job <- function(i) {
  sc <- jobs$s[i]; seed <- jobs$seed[i]
  f <- file.path(out_dir, sprintf("job_%s_%02d.rds", gsub("[^a-z]+", "_", sc), seed))
  if (file.exists(f)) return(readRDS(f))
  r <- tryCatch({
    b <- do.call(generate_pmf_benchmark, c(scenarios[[sc]], list(seed = seed)))
    d <- bench_sa_data(b); k <- length(b$sources)
    model <- fit_base(d, k, cfg, seed)
    a <- aligned_solution(model, true_mean_profiles(b))
    ord <- a$match$est_for_true
    disp <- sa_disp(model, dQmax = 4)
    bs <- sa_bootstrap(model, n = cfg$bs_n, seed = seed)
    bsd <- if (do_bsdisp && sc %in% bsdisp_scen)
      sa_bsdisp(model, bootstrap = sa_bootstrap(model, n = cfg$bsdisp_n, seed = seed), dQmax = 4) else NULL
    variants <- list("DISP (dQ)" = list(profile_sigma = "disp", disp_sigma = "dq"),
                     "DISP (half)" = list(profile_sigma = "disp", disp_sigma = "half"),
                     "BS" = list(profile_sigma = "bs"),
                     "BS-DISP (dQ)" = list(profile_sigma = "bsdisp", disp_sigma = "dq"),
                     "BS-DISP (half)" = list(profile_sigma = "bsdisp", disp_sigma = "half"))
    if (is.null(bsd)) variants <- variants[!grepl("BS-DISP", names(variants))]
    do.call(rbind, lapply(names(variants), function(v) {
      ev <- do.call(sa_evls, c(list(model, bootstrap = bs, disp = disp, bsdisp = bsd, total = "PM"), variants[[v]]))
      S <- ev$total$S[, ord, drop = FALSE]; Ssd <- ev$total$S_sd[, ord, drop = FALSE]
      colnames(S) <- colnames(Ssd) <- b$sources
      m <- interval_metrics(S, Ssd, b$G_true)
      # SD of the standardized residuals (S - G) / SD: 1 if the SDs are right, > 1 if too narrow
      m$z_sd <- vapply(seq_len(ncol(S)), function(s) {
        z <- (S[, s] - b$G_true[, s]) / Ssd[, s]; stats::sd(z[is.finite(z)]) }, 1)
      m$z_bias <- vapply(seq_len(ncol(S)), function(s) {
        z <- (S[, s] - b$G_true[, s]) / Ssd[, s]; mean(z[is.finite(z)]) }, 1)
      tag(m, sigma = v, scenario = sc, seed = seed)
    }))
  }, error = function(e) data.frame(scenario = sc, seed = seed, error = conditionMessage(e)))
  saveRDS(r, f); r
}
cat(sprintf("%d jobs (%d scenarios x %d replicates), %d cores, BS-DISP: %s\n", nrow(jobs), length(scenarios), n_rep, cores, do_bsdisp))
res <- mclapply(seq_len(nrow(jobs)), run_job, mc.cores = cores, mc.preschedule = FALSE)
err <- do.call(rbind, Filter(function(x) "error" %in% names(x), res)); if (!is.null(err)) print(err)
all <- do.call(rbind, Filter(function(x) "coverage_1sd" %in% names(x), res))
utils::write.csv(all, file.path(out_dir, "evls_coverage.csv"), row.names = FALSE)

tab <- do.call(rbind, lapply(split(all, list(all$sigma, all$scenario), drop = TRUE), function(d) data.frame(
  scenario = d$scenario[1], sigma = d$sigma[1], n = length(unique(d$seed)),
  coverage_1sd = round(mean(d$coverage_1sd), 1), coverage_2sd = round(mean(d$coverage_2sd), 1),
  z_sd = round(stats::median(d$z_sd), 2), z_bias = round(stats::median(d$z_bias), 2),
  median_rel_sd = round(stats::median(d$median_rel_sd), 3))))
tab <- tab[order(factor(tab$scenario, names(scenarios)), tab$sigma), ]
utils::write.csv(tab, file.path(out_dir, "summary_evls_sigma.csv"), row.names = FALSE)
print(tab, row.names = FALSE)

pal <- c("DISP (dQ)" = "#2a78d6", "DISP (half)" = "#1baf7a", "BS" = "#eda100", "BS-DISP (dQ)" = "#eb6834", "BS-DISP (half)" = "#e87ba4")
long <- rbind(data.frame(all[, c("scenario", "sigma", "source")], level = "+/-1 SD (nominal 68%)", coverage = all$coverage_1sd),
              data.frame(all[, c("scenario", "sigma", "source")], level = "+/-2 SD (nominal 95%)", coverage = all$coverage_2sd))
long$scenario <- factor(long$scenario, names(scenarios))
nom <- data.frame(level = unique(long$level), y = c(68.3, 95.4))
p <- ggplot(long, aes(sigma, coverage, colour = sigma)) +
  geom_hline(data = nom, aes(yintercept = y), linetype = 2, colour = "grey40") +
  geom_boxplot(outlier.size = 0.6, width = 0.6) + facet_grid(level ~ scenario, scales = "free_y") +
  scale_colour_manual(values = pal, guide = "none") +
  labs(x = NULL, y = "Coverage of the true contributions (%)", title = "PMF-EVLS: source of the profile uncertainty",
       subtitle = "Each box: 5 sources x replicates; dashed: nominal coverage") +
  theme_minimal(base_size = 10) + theme(axis.text.x = element_text(angle = 35, hjust = 1),
                                        panel.grid.minor = element_blank(), strip.text = element_text(face = "bold"))
ggsave(file.path(out_dir, "fig_evls_sigma.png"), p, width = 10, height = 5.5, dpi = 200)
cat("Results in", out_dir, "\n")
