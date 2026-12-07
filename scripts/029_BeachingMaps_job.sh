#!/bin/bash
#SBATCH --job-name=029_BeachingMaps
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem-per-cpu=8G
#SBATCH --time=01:00:00
#SBATCH --partition=base

set -euo pipefail

# Lightweight: reads the 024e beaching parquet + the 024a key, no Dask cluster.
# One (regime, hex_radius, member, season) per submit; the notebook pools the
# season's monthly partitions across the notebook's release_years. E.g.:
#   sbatch scripts/029_BeachingMaps_job.sh surface_stokes 6000 step_wc0p1_ts3_tcinf_tf1_tw0_b750 ALL
# season is one of DJF / MAM / JJA / SON / ALL (release month).
# 024e_BuildBeaching_job.sh must have run first for the matching member (and
# for the notebook's contrast_member). age_bin_days / disp_bin_km fall back to
# the notebook defaults (10 d / 10 km) and are asserted against the
# partitions' attrs, as is one reduction window across the pooled partitions.
# Writes PNGs under Figures/029 and the per-horizon GeoJSON plus
# afloat_by_origin_<regime>_<season>_<member>.csv and the pooled and
# per-release-year stranded curves (stranded_curve{,_by_year}_*.csv) under
# Exports/029.

regime="${1:-surface_stokes}"
hex_radius="${2:-6000}"
member="${3:-step_wc0p1_ts3_tcinf_tf1_tw0_b750}"
season="${4:-ALL}"
output_root=/gxfs_work/geomar/smomw122/2025_fucus_dispersal_outputs

mkdir -p notebooks_executed/Visualisations/

pixi run papermill --cwd notebooks/ \
    notebooks/029_BeachingMaps.ipynb \
    notebooks_executed/Visualisations/029_BeachingMaps_${regime}_r${hex_radius}m_${season}_${member}.ipynb \
    -p output_root ${output_root} \
    -p regime ${regime} \
    -p hex_radius ${hex_radius} \
    -r member ${member} \
    -r season ${season} \
    -k python

# The job status must be papermill's, not the accounting tool's.
jobinfo || true
