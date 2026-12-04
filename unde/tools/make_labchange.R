# Synthetic example dataset with a laboratory change (inst/extdata/LabChange_*.csv).
# Eight years of PM2.5 speciation, one sample every third day, seven sources. On 2015-11-20 the
# laboratory changes: MDLs of several elements rise 2-12 fold, those of the ions halve, and the
# reported relative uncertainties grow. The true concentrations are unaffected, so any step in
# the factors at that date is an artefact of the weights. Run from the package folder:
#   Rscript tools/make_labchange.R
set.seed(2015)
days <- seq(as.Date("2012-01-01"), as.Date("2019-12-31"), by = "3 days"); n <- length(days)
brk <- as.Date("2015-11-20"); after <- days >= brk
yr <- as.numeric(days - days[1]) / 365.25; doy <- as.numeric(format(days, "%j"))
seas <- function(peak, amp) exp(amp * cos(2 * pi * (doy - peak) / 365.25))
ar1 <- function(phi, sd) as.numeric(stats::filter(rnorm(n, 0, sd), phi, method = "recursive"))
G <- cbind(
  sulfate  = 2.6 * exp(-0.075 * yr) * seas(200, 0.45) * exp(ar1(0.5, 0.35)),
  nitrate  = 1.4 * exp(-0.035 * yr) * seas(15, 0.9) * exp(ar1(0.5, 0.45)),
  traffic  = 1.6 * exp(-0.03 * yr) * seas(20, 0.25) * exp(ar1(0.3, 0.40)),
  biomass  = 1.1 * seas(355, 0.8) * exp(ar1(0.4, 0.55)),
  dust     = 0.6 * seas(190, 0.5) * exp(ar1(0.3, 0.60)),
  seasalt  = 0.4 * seas(40, 0.3) * exp(ar1(0.3, 0.60)),
  oil      = 0.25 * exp(-0.12 * yr) * exp(ar1(0.3, 0.50)))
sp <- c("Sulfate", "Total Nitrate", "Ammonium Ion", "Organic Carbon", "Elemental Carbon", "Silicon",
        "Aluminum", "Calcium", "Iron", "Titanium", "Copper", "Zinc", "Potassium", "Sodium", "Chlorine",
        "Vanadium", "Nickel")
F <- matrix(0, 7, length(sp), dimnames = list(colnames(G), sp))
F["sulfate", c("Sulfate", "Ammonium Ion", "Organic Carbon")] <- c(0.68, 0.22, 0.06)
F["nitrate", c("Total Nitrate", "Ammonium Ion", "Sulfate")] <- c(0.72, 0.22, 0.02)
F["traffic", c("Organic Carbon", "Elemental Carbon", "Iron", "Copper", "Zinc", "Sulfate", "Calcium")] <-
  c(0.45, 0.30, 0.020, 0.0012, 0.004, 0.02, 0.006)
F["biomass", c("Organic Carbon", "Elemental Carbon", "Potassium", "Chlorine", "Sulfate")] <- c(0.62, 0.08, 0.03, 0.004, 0.02)
F["dust", c("Silicon", "Aluminum", "Calcium", "Iron", "Titanium", "Potassium")] <- c(0.28, 0.09, 0.07, 0.06, 0.006, 0.02)
F["seasalt", c("Sodium", "Chlorine", "Sulfate")] <- c(0.31, 0.40, 0.07)
F["oil", c("Vanadium", "Nickel", "Sulfate", "Organic Carbon")] <- c(0.012, 0.006, 0.30, 0.10)
X <- G %*% F
# MDLs (ug/m3) before the change and their factors after it
mdl0 <- c(Sulfate = 0.012, `Total Nitrate` = 0.012, `Ammonium Ion` = 0.010, `Organic Carbon` = 0.15,
          `Elemental Carbon` = 0.05, Silicon = 0.006, Aluminum = 0.012, Calcium = 0.002, Iron = 0.0015,
          Titanium = 0.002, Copper = 0.0006, Zinc = 0.0008, Potassium = 0.003, Sodium = 0.02,
          Chlorine = 0.004, Vanadium = 0.0008, Nickel = 0.0006)
fac <- c(Sulfate = 0.5, `Total Nitrate` = 0.5, `Ammonium Ion` = 0.5, Iron = 12, Calcium = 5, Copper = 4,
         Zinc = 3, Titanium = 3, Silicon = 2, Potassium = 2, Chlorine = 0.5, Vanadium = 2, Nickel = 2.5)
mdl1 <- mdl0; mdl1[names(fac)] <- mdl0[names(fac)] * fac
# reported relative uncertainty, larger after the change for the ions and carbon
r0 <- ifelse(sp %in% c("Sulfate", "Total Nitrate", "Ammonium Ion"), 0.05, ifelse(sp %in% c("Organic Carbon", "Elemental Carbon"), 0.10, 0.08))
r1 <- r0 * ifelse(sp %in% c("Sulfate", "Total Nitrate", "Ammonium Ion", "Organic Carbon", "Elemental Carbon"), 1.9, 1.3)
names(r0) <- names(r1) <- sp
MDL <- t(sapply(after, function(a) if (a) mdl1[sp] else mdl0[sp]))
R <- t(sapply(after, function(a) if (a) r1 else r0))
Xobs <- X * (1 + R * rnorm(length(X))) + MDL / 3 * rnorm(length(X))
Xobs <- round(pmax(Xobs, -MDL), 5)
U <- round(R * abs(Xobs) + MDL / 3, 5)
miss <- matrix(runif(length(X)) < 0.02, n); Xobs[miss] <- NA; U[miss] <- NA
w <- function(m, f) utils::write.csv(data.frame(Date = format(days), m, check.names = FALSE),
                                    file.path("inst", "extdata", f), row.names = FALSE, na = "")
w(Xobs, "LabChange_con.csv"); w(U, "LabChange_unc.csv"); w(round(MDL, 6), "LabChange_mdl.csv")
cat("Written", n, "samples x", length(sp), "species\n")
