# unde with the uncertainties PMF5 actually used (recovered as residual / scaled residual)
suppressPackageStartupMessages(library(unde))
cores <- 2L
t0 <- Sys.time(); tick <- function(s) cat(sprintf("[%5.1f min] %s\n", as.numeric(difftime(Sys.time(), t0, units = "mins")), s))
f_con <- system.file("extdata", "Dataset-Baltimore_con.txt", package = "unde")
f_unc <- system.file("extdata", "Dataset-Baltimore_unc.txt", package = "unde")
d0 <- sa_data(f_con, f_unc, index_col = "Date")
p5 <- read_pmf5("pmf5", prefix = "confronto")
sp <- p5$species
X <- as.matrix(d0$conc[, sp]); U <- as.matrix(d0$unc[, sp])
R <- X - p5$G %*% t(p5$F); S <- p5$scaled_residuals[, sp]
U5 <- abs(R / S); bad <- !is.finite(U5) | abs(S) < 1e-3 | abs(R) < 1e-6
k <- apply(ifelse(bad, NA, U5 / U), 2, median, na.rm = TRUE)
U5[bad] <- (U %*% diag(k))[bad]
cat("cells filled from the median ratio:", sum(bad), "of", length(bad), "\n")
unc <- read.delim(f_unc, check.names = FALSE)
i <- match(rownames(d0$conc), as.character(unc$Date)); stopifnot(!anyNA(i))
unc[i, sp] <- U5
f2 <- "Baltimore_unc_pmf5.txt"; write.table(unc, f2, sep = "\t", row.names = FALSE, quote = FALSE)
d <- sa_data(f_con, f2, index_col = "Date")
b <- sa_batch(d, factors = 6, models = 20, seed = 42, cores = cores, robust_fit = TRUE); tick("base runs")
m <- best_model(b); saveRDS(m, "r_base.rds"); tick("polish")
cat("Q(true) unde:", m$Qtrue, " Q(robust):", m$Qrobust, "\n")
bs <- sa_bootstrap(m, n = 200, cores = cores, seed = 23); saveRDS(bs, "r_bs.rds"); tick("bootstrap")
dsp <- sa_disp(m, cores = cores); saveRDS(dsp, "r_disp.rds"); tick("DISP")
cmp <- compare_pmf5(p5, d, model = m, disp = dsp, bootstrap = bs); saveRDS(cmp, "cmp_r.rds"); print(cmp)
write.csv(cmp$profiles, "compare_robust_profiles.csv", row.names = FALSE)
write.csv(cmp$factors, "compare_robust_factors.csv", row.names = FALSE)
write.csv(cmp$summary, "compare_robust_summary.csv", row.names = FALSE)
