# ==============================================================================
# Scenario aggiuntivo: lunghezza delle finestre del rolling PMF con dati giornalieri
# Può il rolling seguire una deriva STAGIONALE dei profili (biomassa, Levoglucosan/OC)
# con dati giornalieri? Con finestre di un anno la stagione si annulla; qui si provano
# finestre da 60 a 365 giorni, ancorate (a = 0.2 e a = 0.5) e libere. Con a = 0.2 ogni
# specie dei profili ancorati può scostarsi al massimo del 20% dal riferimento: una
# deriva più ampia (qui Levoglucosan/OC varia di circa +-30-45%) non può essere seguita.
# Uso: Rscript run_windows.R [n_repliche] [core]      (default 10 repliche)
# ==============================================================================
suppressPackageStartupMessages({ library(unde); library(parallel); library(ggplot2) })
here <- function(...) file.path(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1]))), ...)
for (f in c("generate.R", "metrics.R", "pipeline.R")) source(here("R", f))

args <- commandArgs(trailingOnly = TRUE)
n_rep <- if (length(args)) as.integer(args[1]) else 10L
cores <- if (length(args) > 1) as.integer(args[2]) else max(1L, parallel::detectCores() - 1L)
if (.Platform$OS.type == "windows") cores <- 1L

# finestre (giorni) e passo: circa un quarto della finestra, al massimo 30 giorni
windows <- data.frame(window = c(60, 90, 120, 180, 365), step = c(15, 20, 30, 30, 30))
# con finestre corte i campioni sono pochi (60 per 19 variabili): si abbassa la soglia
# minima di campioni per finestra, che di default è max(50, 5 x variabili)
min_samples <- 45
cfg <- list(runs = 20, max_iter = 20000, rolling_runs = 3)
modes <- c("anchored a=0.2" = 0.2, "anchored a=0.5" = 0.5, free = NA)
scen <- list(name = "dilution+drift", gen = list(start = as.Date("2019-01-01"), end = as.Date("2021-12-31"),
                                                 resolution = "daily", dilution = TRUE, drift = TRUE))
out_dir <- here("results", "windows"); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

run_seed <- function(seed) {
  f <- file.path(out_dir, sprintf("job_%02d.rds", seed))
  if (file.exists(f)) return(readRDS(f))
  r <- tryCatch({
    b <- do.call(generate_pmf_benchmark, c(scen$gen, list(seed = seed)))
    d <- bench_sa_data(b); k <- length(b$sources)
    model <- fit_base(d, k, cfg, seed)
    a <- aligned_solution(model, true_mean_profiles(b))
    id <- list(scenario = scen$name, seed = seed)
    res <- NULL
    for (i in seq_len(nrow(windows))) for (mode in names(modes)) {
      ro <- tryCatch(sa_rolling(d, model, window = windows$window[i], step = windows$step[i],
                                anchor = if (is.finite(modes[[mode]])) seq_len(k) else NULL,
                                a_value = if (is.finite(modes[[mode]])) modes[[mode]] else 0.2,
                                runs = cfg$rolling_runs, min_samples = min_samples, seed = seed),
                     error = function(e) NULL)
      if (is.null(ro)) next
      m <- rolling_metrics(ro, b, a, mode, id)
      if (is.null(m)) next
      m$window_days <- windows$window[i]
      m$pct_windows_accepted <- 100 * mean(ro$windows$accepted)
      res <- rbind(res, m)
    }
    res
  }, error = function(e) data.frame(seed = seed, error = conditionMessage(e)))
  saveRDS(r, f); r
}
cat(sprintf("%d repliche x %d finestre x %d modi, %d core\n", n_rep, nrow(windows), length(modes), cores))
all <- do.call(rbind, Filter(function(x) is.data.frame(x) && "ratio" %in% names(x),
                             mclapply(seq_len(n_rep), run_seed, mc.cores = cores, mc.preschedule = FALSE)))
utils::write.csv(all, file.path(out_dir, "windows_rolling.csv"), row.names = FALSE)

# ---- riepilogo: inseguimento dei rapporti che derivano
rr <- all[is.finite(all$ratio_true), ]
tab <- do.call(rbind, lapply(split(rr, list(rr$window_days, rr$mode, rr$source), drop = TRUE), function(d) data.frame(
  source = d$source[1], mode = d$mode[1], window_days = d$window_days[1],
  true_range = sprintf("%.2f-%.2f", min(d$ratio_true), max(d$ratio_true)),
  r_rolling = round(mean(vapply(split(d, d$seed), function(z) suppressWarnings(stats::cor(z$ratio, z$ratio_true)), 1), na.rm = TRUE), 3),
  mare_rolling_pct = round(100 * mean(abs(d$ratio / d$ratio_true - 1)), 1),
  mare_static_pct = round(100 * mean(abs(d$ratio_static / d$ratio_true - 1)), 1),
  pct_windows_accepted = round(mean(d$pct_windows_accepted), 1))))
tab <- tab[order(tab$source, tab$mode, tab$window_days), ]
utils::write.csv(tab, file.path(out_dir, "summary_windows.csv"), row.names = FALSE)
print(tab, row.names = FALSE)

pal <- c("anchored a=0.2" = "#2a78d6", "anchored a=0.5" = "#1baf7a", free = "#eb6834")
theme_b <- theme_minimal(base_size = 10) + theme(panel.grid.minor = element_blank(), legend.position = "bottom",
                                                 strip.text = element_text(face = "bold"))
long <- rbind(data.frame(tab[, c("source", "mode", "window_days")], metric = "Correlation with the true ratio", value = tab$r_rolling),
              data.frame(tab[, c("source", "mode", "window_days")], metric = "Mean abs. error of the ratio (%)", value = tab$mare_rolling_pct))
st <- unique(data.frame(source = tab$source, metric = "Mean abs. error of the ratio (%)", value = tab$mare_static_pct))
p <- ggplot(long, aes(window_days, value, colour = mode)) + geom_line(linewidth = 0.7) + geom_point(size = 2) +
  geom_hline(data = st, aes(yintercept = value), linetype = 2, colour = "grey40") +
  facet_grid(metric ~ source, scales = "free_y") + scale_colour_manual(values = pal, name = NULL) +
  scale_x_continuous(breaks = windows$window) +
  labs(x = "Window length (days)", y = NULL, title = "Rolling PMF on daily data: window length",
       subtitle = "Dashed: static PMF. Biomass: seasonal Levoglucosan/OC; traffic: multi-year EC/(Cu+Zn)") + theme_b
ggsave(file.path(out_dir, "fig_windows.png"), p, width = 8, height = 5.5, dpi = 200)

# serie temporale del rapporto della biomassa per tre finestre (media delle repliche)
x <- rr[rr$source == "BiomassBurning" & rr$window_days %in% c(60, 120, 365), ]
x$center <- as.Date(x$center)
agg <- stats::aggregate(cbind(ratio, ratio_true, ratio_static) ~ mode + window_days + center, x, mean)
agg$panel <- factor(paste(agg$window_days, "days"), levels = paste(c(60, 120, 365), "days"))
ref <- unique(agg[, c("panel", "center", "ratio_true", "ratio_static")])
p2 <- ggplot(agg, aes(center)) +
  geom_line(data = ref, aes(y = ratio_true), colour = "#333333", linetype = 3, linewidth = 0.7) +
  geom_line(data = ref, aes(y = ratio_static), colour = "#888888", linetype = 2) +
  geom_line(aes(y = ratio, colour = mode), linewidth = 0.8) +
  facet_wrap(~ panel, ncol = 1) + scale_colour_manual(values = pal, name = NULL) +
  labs(x = NULL, y = "Levoglucosan/OC in the biomass profile",
       title = "Seasonal profile drift, rolling PMF on daily data",
       subtitle = "Dotted: true; dashed: static PMF (mean over replicates)") + theme_b
ggsave(file.path(out_dir, "fig_windows_biomass.png"), p2, width = 8, height = 6, dpi = 200)
cat("Risultati in", out_dir, "\n")
