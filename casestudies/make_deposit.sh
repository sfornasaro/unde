#!/bin/sh
# ==============================================================================
# Assemble the research-data deposit of the article (Zenodo), as required by
# Analytica Chimica Acta (Option C). Run from the casestudies/ folder after:
#   csn/:      run_csn.R (results, results_harmonized, results_final, Kaur runs),
#              check_mdl.R, check_steps_species.R, check_steps_factors.R,
#              export_paper.R, export_si_tables.R
#   ../benchmark/: run_full.sh (synthetic benchmark, EVLS, step calibration)
#   baltimore/: run_unde_robust.R, compare.R (with the EPA PMF 5.0 output in baltimore/pmf5)
# Writes unde_ACA_data/ and unde_ACA_data.zip
# ==============================================================================
set -e
D=unde_ACA_data
rm -rf "$D"; mkdir -p "$D/csn" "$D/benchmark" "$D/baltimore"

# CSN case study: everything the tables and figures use (CSV only)
cp csn/paper_data/*.csv "$D/csn/"
for r in results results_harmonized results_final results_kaur results_kaur_harm; do
  for f in steps_factors.csv steps_species.csv steps_species_2.csv mdl_check.csv mdl_steps.csv; do
    [ -f "csn/$r/$f" ] && cp "csn/$r/$f" "$D/csn/${r}__$f"
  done
done

# synthetic benchmark (summaries, not the per-job model files)
cp ../benchmark/results/*.csv "$D/benchmark/" 2>/dev/null || true
for d in ../benchmark/results/*/; do
  [ -d "$d" ] || continue
  n=$(basename "$d"); mkdir -p "$D/benchmark/$n"
  find "$d" -maxdepth 1 -name "*.csv" -exec cp {} "$D/benchmark/$n/" \;
done

# EPA PMF 5.0 comparison on the Baltimore dataset: inputs, PMF 5.0 output, unde results
cp baltimore/*.csv baltimore/*.txt "$D/baltimore/" 2>/dev/null || true
[ -d baltimore/pmf5 ] && cp -r baltimore/pmf5 "$D/baltimore/pmf5"

cat > "$D/README.md" <<'EOF'
# Data for: Step changes in detection limits and uncertainties bias positive matrix
# factorization of long-term monitoring data: diagnosis and correction via an open-source workbench

S. Fornasaro, S. Licen, P. Barbieri (University of Trieste). Licence: CC BY 4.0.
Software: unde 0.15.0 / undeapp 0.14.0, https://github.com/sfornasaro/unde (Apache-2.0).

## csn/ - six CSN sites, 2010-2019
- species_<site>.csv: daily values of the main measured species.
- contrib_standard_<site>.csv, contrib_final_<site>.csv: daily factor contributions (ug/m3),
  standard and final treatments; profiles_final_<site>.csv: profiles of the final solutions.
- trends_standard_<site>.csv, trends_final_<site>.csv: trends, steps at the known dates,
  trends net of steps and DN-PMF trends of every factor (data file D1).
- results*__steps_species.csv: steps of every measured species at 2015-11-20 and
  2018-10-01, standard and harmonized data (D2).
- results__mdl_check.csv, results__mdl_steps.csv: MDL by element, site and year, and MDL
  changes (D3).
- results*__shares.csv, results*__uncertainty_step.csv, results*__species_periods.csv:
  shares of the main species among factors and relative uncertainties before and after the
  changes (Fig. 4).
- results*__compare_runs.csv, *__steps_factors.csv: factors matched between treatments,
  steps of the factors at both dates (Table 3).
- Table_S5_species.csv, Table_S9_candidates.csv: Tables S5 and S9 of the Supplementary material.
- meteo_<site>.csv: ERA5 boundary-layer height and wind speed (Open-Meteo archive), daily
  ventilation coefficient.
Site codes: 360810124 Queens, 010730023 Birmingham, 060658001 Rubidoux, 482011039 Houston,
490353006 Salt Lake City, 550270001 Horicon. Source data: Federated Land Manager
Environmental Database (FED), https://views.cira.colostate.edu/fed/.

## benchmark/ - synthetic tests
Composite index, profile recovery (SID, PD), DN-PMF error, EVLS coverage, calibration of the
step test and false positives of trend tests (Fig. 2, Figs. S2-S3, Tables S3-S4).

## baltimore/ - unde against EPA PMF 5.0
Baltimore example dataset of the EPA PMF 5.0 user guide, uncertainties actually used by
PMF 5.0, PMF 5.0 output files and the comparison tables (Table 2).

Every file can be regenerated with the scripts in the casestudies/ and benchmark/ folders
of the repository.
EOF
cp csn/paper_data/Table_S5_species.csv csn/paper_data/Table_S9_candidates.csv "$D/csn/" 2>/dev/null || true
rm -f "$D.zip"; zip -qr "$D.zip" "$D"
echo "Written $D.zip"; du -sh "$D.zip"
