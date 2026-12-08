#!/bin/bash
#SBATCH --job-name=038_ConnectivityMatrixGrid
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:15:00
#SBATCH --partition=base

set -euo pipefail

# Lightweight: reads 028's row-normalised connectivity CSVs
# (Exports/028/connectivity_<regime>_<season>_<tag>_T<h>d_share.csv),
# no parquet. Draws one connectivity-matrix figure: columns = every regime of regimes_csv × the
# weightings `weighting` selects -- with_beaching (the 024g member, with the
# beached column), without_beaching (unweighted) or both (with | without) --
# rows age < 30 d | < 180 d. Run after 028 at that season for every regime
# and tag drawn.
# The paper figure (the defaults), and the per-regime with | without 2×2:
#   sbatch scripts/038_ConnectivityMatrixGrid_job.sh surface_stokes,bottom_ub49 ALL step_wc0p1_ts3_tcinf_tf1_tw0_b750 with_beaching
#   sbatch scripts/038_ConnectivityMatrixGrid_job.sh bottom ALL step_wc0p1_ts3_tcinf_tf1_tw0_b750 both
# season is one of DJF / MAM / JJA / SON / ALL.

regimes_csv="${1:-surface_stokes,bottom_ub49}"
season="${2:-ALL}"
member="${3:-step_wc0p1_ts3_tcinf_tf1_tw0_b750}"
weighting="${4:-with_beaching}"
output_root=/gxfs_work/geomar/smomw122/2025_fucus_dispersal_outputs

mkdir -p notebooks_executed/Visualisations/

pixi run papermill --cwd notebooks/ \
    notebooks/038_ConnectivityMatrixGrid.ipynb \
    notebooks_executed/Visualisations/038_ConnectivityMatrixGrid_${regimes_csv//,/_}_${weighting}_${season}.ipynb \
    -p output_root ${output_root} \
    -r regimes_csv ${regimes_csv} \
    -r weighting ${weighting} \
    -r season ${season} \
    -r horizons_csv "30,180" \
    -r member ${member} \
    -k python

# The job status must be papermill's, not the accounting tool's.
jobinfo || true
