#!/bin/bash
#SBATCH --job-name=040_ChainGrid
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=1
#SBATCH --mem-per-cpu=4G
#SBATCH --time=00:15:00
#SBATCH --partition=base

set -euo pipefail

# Lightweight: reads 026's per-horizon exports
# (Exports/026/026_<regime>_<season>_<tag>_T<h>d.geojson), no parquet.
# Draws mean particle density at one horizon along two chains, one figure
# each: _friction (bottom unweighted -> bed friction unweighted -> bed
# friction with stranding) and _stranding (surface + Stokes drift
# unweighted -> with stranding).
# Run after 026 at `member` and unweighted for surface_stokes, bottom and
# bottom_ub49.
# Submit once per (season, horizon), e.g.:
#   sbatch scripts/040_ChainGrid_job.sh ALL 6000 step_wc0p1_ts3_tcinf_tf1_tw0_b750 180
# season is one of DJF / MAM / JJA / SON / ALL. member is the 024f rate-model
# member of the "with stranding" panels. hex_radius only labels the figure:
# the GeoJSON names carry none. horizon_days must be one 026 exported.

season="${1:-ALL}"
hex_radius="${2:-6000}"
member="${3:-step_wc0p1_ts3_tcinf_tf1_tw0_b750}"
horizon_days="${4:-180}"
output_root=/gxfs_work/geomar/smomw122/2025_fucus_dispersal_outputs
repo_root=/gxfs_work/geomar/smomw122/2025_fucus-dispersal

mkdir -p notebooks_executed/Visualisations/

pixi run papermill --cwd notebooks/ \
    notebooks/040_ChainGrid.ipynb \
    notebooks_executed/Visualisations/040_ChainGrid_${season}_T${horizon_days}d_r${hex_radius}m.ipynb \
    -p data_root ${repo_root}/data \
    -p output_root ${output_root} \
    -p hex_radius ${hex_radius} \
    -p horizon_days ${horizon_days} \
    -r member ${member} \
    -r season ${season} \
    -k python

# The job status must be papermill's, not the accounting tool's.
jobinfo || true
