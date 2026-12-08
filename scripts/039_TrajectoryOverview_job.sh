#!/bin/bash
#SBATCH --job-name=039_TrajectoryOverview
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem-per-cpu=8G
#SBATCH --time=01:00:00
#SBATCH --partition=base

set -euo pipefail

# Lightweight: reads n_tracks lon/lat columns of the trajectory zarrs and the
# w_on/dist/ff chunks of the matching 024d sidecars (each track cut at a
# sampled beaching time), no Dask cluster. One overlay map of matched tracks
# per regime set:
#   sbatch scripts/039_TrajectoryOverview_job.sh surface_stokes,bottom_ub49 3000
# release_years (2016-2024), max_age_days (180), line_lw (0.12), line_alpha
# (0.7), seed and the rate-model member (production) fall back to the
# notebook defaults.

regimes_csv="${1:-surface_stokes,bottom_ub49}"
n_tracks="${2:-3000}"
repo_root=/gxfs_work/geomar/smomw122/2025_fucus-dispersal
output_root=/gxfs_work/geomar/smomw122/2025_fucus_dispersal_outputs

mkdir -p notebooks_executed/Visualisations/

pixi run papermill --cwd notebooks/ \
    notebooks/039_TrajectoryOverview.ipynb \
    notebooks_executed/Visualisations/039_TrajectoryOverview_${regimes_csv//,/_}_n${n_tracks}.ipynb \
    -p data_root ${repo_root}/data \
    -p output_root ${output_root} \
    -r regimes_csv ${regimes_csv} \
    -p n_tracks ${n_tracks} \
    -k python

# The job status must be papermill's, not the accounting tool's.
jobinfo || true
