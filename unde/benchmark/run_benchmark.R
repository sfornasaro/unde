# ==============================================================================
# Benchmark sintetico di unde: esecuzione di tutti gli scenari
# Uso: Rscript run_benchmark.R [quick|full] [cores]
# ==============================================================================
suppressPackageStartupMessages({ library(unde); library(parallel) })
here <- function(...) file.path(dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1]))), ...)
if (is.na(here())) here <- function(...) file.path(getwd(), ...)
for (f in c("generate.R", "metrics.R", "pipeline.R")) source(here("R", f))

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "quick"
cores <- if (length(args) > 1) as.integer(args[2]) else max(1L, parallel::detectCores() - 1L)
if (.Platform$OS.type == "windows") cores <- 1L       # mclapply usa il fork (Mac/Linux)

# --- Impostazioni: "full" per il paper, "quick" per una verifica (minuti invece di ore)
cfg <- switch(mode,
  full  = list(seeds = 1:20, factors = 3:7, runs_explore = 20, runs = 20, bs_n = 50, disp_explore = TRUE, cv = TRUE,
               max_iter = 20000, rolling_runs = 3, a_value = 0.2),
  quick = list(seeds = 1:2, factors = 4:6, runs_explore = 5, runs = 5, bs_n = 10, disp_explore = FALSE, cv = FALSE,
               max_iter = 4000, rolling_runs = 2, a_value = 0.2))

# --- Scenari: disegno fattoriale (diluizione x deriva) su 3 anni di dati giornalieri,
#     più uno scenario orario (4 mesi, autunno-inverno) per il rolling PMF a finestre brevi
daily <- list(start = as.Date("2019-01-01"), end = as.Date("2021-12-31"), resolution = "daily")
scenarios <- list(
  list(name = "base",            gen = c(daily, dilution = FALSE, drift = FALSE), dn = FALSE, rolling = FALSE),
  list(name = "dilution",        gen = c(daily, dilution = TRUE,  drift = FALSE), dn = TRUE,  rolling = FALSE),
  list(name = "drift",           gen = c(daily, dilution = FALSE, drift = TRUE),  dn = FALSE, rolling = TRUE),
  list(name = "dilution+drift",  gen = c(daily, dilution = TRUE,  drift = TRUE),  dn = TRUE,  rolling = TRUE),
  list(name = "hourly drift",    gen = list(start = as.Date("2020-10-01"), end = as.Date("2021-01-28"),
                                            resolution = "hourly", dilution = TRUE, drift = TRUE, drift_bb = 0.4,
                                            drift_traffic = 0.2),
       dn = TRUE, rolling = TRUE, explore = FALSE)
)

jobs <- expand.grid(s = seq_along(scenarios), seed = cfg$seeds)
out_dir <- here("results", mode); dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
cat(sprintf("%d jobs (%d scenari x %d repliche), %d core\n", nrow(jobs), length(scenarios), length(cfg$seeds), cores))

run_job <- function(i) {
  sc <- scenarios[[jobs$s[i]]]; seed <- jobs$seed[i]
  f <- file.path(out_dir, sprintf("job_%s_%02d.rds", gsub("[^a-z]+", "_", sc$name), seed))
  if (file.exists(f)) return(readRDS(f))                # ripresa dopo un'interruzione
  c2 <- modifyList(cfg, list(explore = sc$explore %||% TRUE, evls = TRUE, dn = sc$dn, rolling = sc$rolling,
                             window = NULL, step = NULL))
  r <- tryCatch(run_replicate(sc, seed, c2), error = function(e) list(error = data.frame(
    scenario = sc$name, seed = seed, stage = "replicate", message = conditionMessage(e))))
  saveRDS(r, f)
  r
}
`%||%` <- function(a, b) if (is.null(a)) b else a
res <- mclapply(seq_len(nrow(jobs)), run_job, mc.cores = cores, mc.preschedule = FALSE)

bind <- function(name) do.call(rbind, lapply(res, `[[`, name))
tables <- c("selection", "index", "scores", "profiles", "contrib", "evls", "rolling", "time", "error")
all_error <- NULL
all <- setNames(lapply(tables, bind), tables)
for (n in tables) if (!is.null(all[[n]])) utils::write.csv(all[[n]], file.path(out_dir, paste0(n, ".csv")), row.names = FALSE)
saveRDS(list(results = all, cfg = cfg, scenarios = scenarios, session = sessionInfo()), file.path(out_dir, "benchmark.rds"))
if (!is.null(all$error)) print(all$error)
cat("Risultati in", out_dir, "\n")
