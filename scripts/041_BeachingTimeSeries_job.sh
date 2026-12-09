#!/bin/bash
#SBATCH --job-name=041_BeachingTimeSeries
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=8G
#SBATCH --time=00:30:00
#SBATCH --partition=base

set -euo pipefail

# Lightweight: reads w_on/dist/ff of the 024d sidecars of each (regime,
# release date) in `cases`, the matching 024e partitions for validation, the
# picked drifters' tracks from the 010 zarrs and the data twin's coastline
# and shore class; no Dask cluster. Two figures (time series, map) of the
# author-picked example drifters:
#   sbatch scripts/041_BeachingTimeSeries_job.sh [cases]
# cases = "label|regime|YYYYMMDD|trajectory;..."; empty falls back to the
# notebook default (the four picked drifters). The rate-model member
# (production) and the zoom inset fall back to the notebook defaults.

cases="${1:-}"
output_root=/gxfs_work/geomar/smomw122/2025_fucus_dispersal_outputs

mkdir -p notebooks_executed/Visualisations/

pixi run papermill --cwd notebooks/ \
    notebooks/041_BeachingTimeSeries.ipynb \
    notebooks_executed/Visualisations/041_BeachingTimeSeries.ipynb \
    -p output_root ${output_root} \
    ${cases:+-r cases "${cases}"} \
    -k python

# The job status must be papermill's, not the accounting tool's.
jobinfo || true
