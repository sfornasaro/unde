# Figures of the article

Figures from data are drawn in R with ggplot2, patchwork, ggrepel, scales and ragg:

    install.packages(c("ggplot2", "patchwork", "ggrepel", "scales", "ragg"))

Inputs are the CSV files written by `casestudies/csn/export_paper.R` (folder `paper_data/`),
the step checks of the CSN runs (`casestudies/csn/check_steps_species.R`) and the synthetic
benchmark (`benchmark/`). Each script writes a PNG (300 dpi) and a PDF of every figure in OUT;
the comment lines `# Methods:` above each `save_fig()` call say how the figure is made.

    Rscript make_fig2_validation.R ../../benchmark/results/full/benchmark.rds \
        ../../benchmark/results/evls/evls_coverage.csv ../../benchmark/results/steps_summary.csv out
                                                        # Figure 2
    Rscript make_figs.R paper_data out                  # Figures 3-5 (fig2_symptom, fig3_causes,
                                                        # fig4_check), S4, Table 1 (table1_sites.csv)
    Rscript make_figs_si.R paper_data out ../../benchmark/results/trendtests_summary.csv \
        ../csn/results/steps_species.csv ../csn/results_final/steps_species.csv
                                                        # Figures S3, S5-S13
    Rscript make_fig_benchmark.R ../../benchmark/results/full/benchmark.rds out \
        ../../benchmark/results/evls/evls_coverage.csv       # Figure S2

`fig_common.R` holds the shared colours, theme and output settings. The benchmark can be given
as `benchmark.rds` or as a folder with its tables (`index.csv`, `selection.csv`, `profiles.csv`,
`contrib.csv`).

## Figures that are not drawn from data

`static/` holds the finished files of the figures that are drawings or screenshots:

- `fig1_workflow.pdf`, `.png`: Figure 1, workflow of the application;
- `graphical_abstract.pdf`, `.png`: graphical abstract;
- `figS1_app.png`: Figure S1, screenshots of the application.

The logo files used in them are in `logo/`.
