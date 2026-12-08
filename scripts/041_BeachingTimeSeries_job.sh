#!/bin/bash
#SBATCH --job-name=041_BeachingTimeSeries
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=8G
#SBATCH --time=00:30:00
#SBATCH --partition=base

set -euo pipefail

# Lightweight: reads w_on/dist/ff of one release date's 024d sidecars (two
# regimes) and the matching 024e partitions, no Dask cluster. One figure of
# per-drifter beaching time series (fast / steps / offshore surface drifters
# and the fast one's bed twin):
#   sbatch scripts/041_BeachingTimeSeries_job.sh [seed] [release_date]
# An empty release_date draws one from release_years (2016-2024) with the
# seed; regimes (surface_stokes, bottom_ub49), the selection criteria and the
# rate-model member (production) fall back to the notebook defaults.

seed="${1:-20261208}"
release_date="${2:-}"
output_root=/gxfs_work/geomar/smomw122/2025_fucus_dispersal_outputs

mkdir -p notebooks_executed/Visualisations/

pixi run papermill --cwd notebooks/ \
    notebooks/041_BeachingTimeSeries.ipynb \
    notebooks_executed/Visualisations/041_BeachingTimeSeries_seed${seed}${release_date:+_${release_date}}.ipynb \
    -p output_root ${output_root} \
    -p seed ${seed} \
    -r release_date "${release_date}" \
    -k python

# The job status must be papermill's, not the accounting tool's.
jobinfo || true
