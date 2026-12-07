# Shared settings for the figures of the article (sourced by the make_*.R scripts).
# Packages: ggplot2, patchwork, scales, ragg (PNG) and the cairo PDF device of base R.

suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

# Labels use Unicode (±, ², µ): make sure R reads and writes UTF-8 even in a "C" locale
if (!isTRUE(l10n_info()$`UTF-8`)) invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "C.UTF-8")))

# Font: Arial or an Arial-compatible font where available (Elsevier artwork guidelines), else the default sans
FONT <- local({
  fams <- tryCatch(unique(systemfonts::system_fonts()$family), error = function(e) character())
  c(intersect(c("Arial", "Liberation Sans", "Helvetica"), fams), "sans")[1]
})
update_geom_defaults("text", list(family = FONT))

# Colours: standard treatment = orange, corrected/harmonized = blue, measured = grey
C_STD  <- "#eb6834"
C_COR  <- "#2a78d6"
C_MEAS <- "#52514e"
INK    <- "#0b0b0b"
INK2   <- "#52514e"
GRID   <- "#e4e3df"
CAT    <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#8a5cd1", "#52514e", "#d14d8b", "#3fb8c9")

SITES <- c("360810124" = "Queens", "010730023" = "Birmingham", "060658001" = "Rubidoux",
           "482011039" = "Houston", "490353006" = "Salt Lake City", "550270001" = "Horicon")
BREAKS <- as.Date(c("2015-11-20", "2018-10-01"))
DASH <- "22"   # dash pattern of reference lines

theme_unde <- function(base_size = 8, grid = TRUE) {
  th <- theme_minimal(base_size = base_size, base_family = FONT) +
    theme(
      text = element_text(colour = INK),
      axis.text = element_text(colour = INK2, size = base_size),
      axis.title = element_text(colour = INK, size = base_size),
      axis.line = element_line(colour = INK2, linewidth = 0.4),
      axis.ticks = element_line(colour = INK2, linewidth = 0.4),
      axis.ticks.length = unit(2.5, "pt"),
      panel.grid.major = element_line(colour = GRID, linewidth = 0.35),
      panel.grid.minor = element_blank(),
      plot.title = element_text(size = base_size + 0.5, hjust = 0, margin = margin(b = 4)),
      plot.title.position = "panel",
      legend.title = element_blank(),
      legend.text = element_text(size = base_size),
      legend.background = element_blank(),
      legend.key = element_blank(),
      legend.key.size = unit(10, "pt"),
      plot.margin = margin(4, 6, 4, 4)
    )
  if (!grid) th <- th + theme(panel.grid.major = element_blank())
  th
}

# Write NAME.png (300 dpi) and NAME.pdf in OUT; width and height in inches.
save_fig <- function(p, out, name, width, height) {
  dir.create(out, showWarnings = FALSE, recursive = TRUE)
  ggsave(file.path(out, paste0(name, ".png")), p, width = width, height = height, dpi = 300,
         device = ragg::agg_png, bg = "white")
  ggsave(file.path(out, paste0(name, ".pdf")), p, width = width, height = height,
         device = grDevices::cairo_pdf, bg = "white")
  message("written ", name)
  invisible(p)
}

read_csv0 <- function(f) {
  d <- utils::read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  d[, !duplicated(names(d)), drop = FALSE]
}

# A table of the synthetic benchmark: BENCH is benchmark.rds (results of benchmark/run_benchmark.R)
# or a folder holding the tables as CSV files (index.csv, selection.csv, profiles.csv, contrib.csv)
bench_table <- function(bench, name) {
  if (grepl("\\.rds$", bench)) readRDS(bench)$results[[name]] else read_csv0(file.path(bench, paste0(name, ".csv")))
}

# Uniform jitter with a fixed seed (reproducible point clouds)
jitter_u <- function(n, w, seed) {
  set.seed(seed)
  stats::runif(n, -w, w)
}

# Numbers like 0.1, 1, 10 without trailing zeros, with a true minus sign
lab_g <- function(x) {
  out <- vapply(x, function(v) if (is.na(v)) NA_character_ else
    format(v, scientific = FALSE, drop0trailing = TRUE, trim = TRUE), character(1))
  sub("^-", "\u2212", out)
}
# Continuous scales label negative numbers with a minus sign, not a hyphen
scale_x_continuous <- function(..., labels = lab_g) ggplot2::scale_x_continuous(..., labels = labels)
scale_y_continuous <- function(..., labels = lab_g) ggplot2::scale_y_continuous(..., labels = labels)
# Date axis every two years, 2010-2020
scale_x_years <- function() ggplot2::scale_x_date(breaks = as.Date(sprintf("%d-01-01", seq(2010, 2020, 2))),
                                                  date_labels = "%Y", limits = as.Date(c("2009-10-01", "2020-03-01")))
