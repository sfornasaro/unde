suppressPackageStartupMessages(library(unde))
d <- sa_data(system.file("extdata", "Dataset-Baltimore_con.txt", package = "unde"),
             system.file("extdata", "Dataset-Baltimore_unc.txt", package = "unde"), index_col = "Date")

p5 <- read_pmf5("pmf5", prefix = "confronto")


m <- readRDS("m_base.rds"); bs <- readRDS("m_bs.rds"); dsp <- readRDS("m_disp.rds")
cmp <- compare_pmf5(p5, d, model = m, disp = dsp, bootstrap = bs)
print(cmp)
saveRDS(cmp, "cmp.rds")
write.csv(cmp$profiles, "compare_profiles.csv", row.names = FALSE)
write.csv(cmp$factors, "compare_factors.csv", row.names = FALSE)
write.csv(cmp$summary, "compare_summary.csv", row.names = FALSE)
