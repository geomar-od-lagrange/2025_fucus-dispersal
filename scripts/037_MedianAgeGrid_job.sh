#!/bin/bash
#SBATCH --job-name=037_MedianAgeGrid
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:15:00
#SBATCH --partition=base

set -euo pipefail

# Lightweight: reads 026's median-age GeoJSONs
# (Exports/026/026_medianage_<regime>_<season>_<tag>.geojson), no parquet.
# Draws median-age maps, three figures of at most two maps across (one page):
#   both:     columns with | without stranding, one row per regime --
#             surface + Stokes drift and bottom; bottom with bed friction;
#   weighted: with stranding only, one row -- surface + Stokes drift beside
#             bottom with bed friction.
# Run after 026 at `member` and unweighted for every regime.
# Submit once per (season, hex_radius), e.g.:
#   sbatch scripts/037_MedianAgeGrid_job.sh ALL 6000 step_wc0p1_ts3_tcinf_tf1_tw0_b750
# season is one of DJF / MAM / JJA / SON / ALL. member is the 024f rate-model
# member of the "with stranding" column. hex_radius only labels the figure:
# the GeoJSON names carry none.

season="${1:-ALL}"
hex_radius="${2:-6000}"
member="${3:-step_wc0p1_ts3_tcinf_tf1_tw0_b750}"
output_root=/gxfs_work/geomar/smomw122/2025_fucus_dispersal_outputs
repo_root=/gxfs_work/geomar/smomw122/2025_fucus-dispersal

mkdir -p notebooks_executed/Visualisations/

# <regimes_csv>:<weightings> per figure.
for figure in "surface_stokes,bottom:both" "bottom_ub49:both" "surface_stokes,bottom_ub49:weighted"; do
    regimes="${figure%%:*}"
    weightings="${figure##*:}"
    pixi run papermill --cwd notebooks/ \
        notebooks/037_MedianAgeGrid.ipynb \
        notebooks_executed/Visualisations/037_MedianAgeGrid_${regimes//,/_}_${season}_r${hex_radius}m_${weightings}.ipynb \
        -p data_root ${repo_root}/data \
        -p output_root ${output_root} \
        -p hex_radius ${hex_radius} \
        -r regimes_csv ${regimes} \
        -r weightings ${weightings} \
        -r member ${member} \
        -r season ${season} \
        -k python
done

# The job status must be papermill's, not the accounting tool's.
jobinfo || true
