# Installazione di quanto serve al benchmark. Uso: Rscript setup.R
options(repos = c(CRAN = "https://cloud.r-project.org"))
pkgs <- c("Rcpp", "RcppArmadillo", "ggplot2", "patchwork", "scales", "rlang", "clue", "mgcv", "jsonlite")
miss <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
if (length(miss)) install.packages(miss)
install.packages("unde_0.13.0.tar.gz", repos = NULL, type = "source")
library(unde)
cat("\nunde", as.character(packageVersion("unde")), "installato.\n")
cat("Core disponibili:", parallel::detectCores(), "\n")
cat("Memoria fisica (GB):", round(as.numeric(system("sysctl -n hw.memsize", intern = TRUE)) / 1024^3), "\n")
