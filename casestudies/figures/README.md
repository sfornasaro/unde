# Figures of the article

Python 3 with numpy, pandas and matplotlib. Inputs are the CSV files written by
`casestudies/csn/export_paper.R` (folder `paper_data/`) and by the benchmark scripts.

    python3 make_fig1.py out                          # Figure 1 (workflow, symbols in the style of the logo)
    python3 make_figs.py paper_data out               # Figures 2-4 and S4 (fig5_other)
    python3 make_graphical_abstract.py paper_data out unde-logo-white.png   # graphical abstract
    python3 make_fig_benchmark.py BENCH_DIR out evls_coverage.csv steps_summary.csv   # S1, S2
    python3 make_figs_si.py paper_data out trendtests_summary.csv \
        results/steps_species.csv results_final/steps_species.csv                      # S3, S5-S13

The logo PNG used by the graphical abstract is rendered from `logo/unde-logo-white.svg` (white, without subtitle) with `rsvg-convert -w 1600`.
