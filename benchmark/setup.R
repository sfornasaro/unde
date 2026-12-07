# Installs what the benchmark needs. Usage: Rscript setup.R  (from any folder)
# unde is installed from the source in this repository (folder ../unde), so the benchmark
# always runs on the version it is distributed with. Building it needs a C++ toolchain
# (Xcode command line tools on macOS, Rtools on Windows, build-essential on Linux).
options(repos = c(CRAN = "https://cloud.r-project.org"))
here <- dirname(normalizePath(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)[1])))

pkgs <- c("Rcpp", "RcppArmadillo", "ggplot2", "patchwork", "scales", "rlang", "clue", "mgcv", "jsonlite")
miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss)

src <- normalizePath(file.path(here, "..", "unde"), mustWork = FALSE)
if (!file.exists(file.path(src, "DESCRIPTION")))
  stop("unde source not found in ", src, ": run this script from a clone of the repository")
install.packages(src, repos = NULL, type = "source")

library(unde)
cat("\nunde", as.character(packageVersion("unde")), "installed.\n")
cat("Cores available:", parallel::detectCores(), "\n")
mem <- tryCatch(switch(Sys.info()[["sysname"]],
  Darwin = as.numeric(system("sysctl -n hw.memsize", intern = TRUE)) / 1024^3,
  Linux = as.numeric(sub("\\D*(\\d+).*", "\\1", grep("^MemTotal", readLines("/proc/meminfo"), value = TRUE))) / 1024^2,
  NA), error = function(e) NA)
if (is.finite(mem)) cat("Physical memory (GB):", round(mem), "\n")
