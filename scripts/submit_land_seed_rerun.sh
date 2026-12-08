#!/bin/bash
# Queue the rerun that plans/drop_land_seeds.md calls for, as one SLURM
# dependency graph, and exit. Nothing here waits or polls.
#
#   scripts/submit_land_seed_rerun.sh
#   REGIMES="bottom_ub49" scripts/submit_land_seed_rerun.sh   # a subset
#
# The graph (stage letters as in scripts/submit_downstream_chain.sh):
#
#   A  024 counts per (regime, year), then 024c connectivity afterok its 024.
#      024 now drops land seeds before labelling; 024c has no logic change but
#      reduces the rebuilt counts. 024b is not rerun: its output does not
#      change (author decision, plan "Reruns").
#   B  024d sidecars, one job per regime over every zarr on disk
#      (scripts/submit_024d.sh); `hex` is now labelled at the exact position.
#      No dependency: B runs beside A.
#   C  024e/024f/024g reducers, one job per regime, afterok its B. The default
#      member table of scripts/024efg_ReduceAll_job.sh is the full set: the
#      production member, the 024e sweep that 031 draws (14 members + the
#      band-2000 member), the 024f/024g trap and wave members.
#   D  025-031 + 034 + 035 consumer matrix (scripts/025-031_ConsumersAll_job.sh),
#      every regime, afterok every A and C job.
#   E  the off-matrix figures that read D's exports or the 024e store, one
#      ConsumersAll job driven by a $WORK_LIST: 033 (024e beach_hex, five
#      seasons), 037 (026 median-age exports), 038 (028 CSVs), 040 (026/029
#      exports). afterok D.
#   O  the paper's 026a overviews at horizons 90,180 for surface_stokes and
#      bottom_ub49, survival-weighted, ALL. afterok D, so they do not race D's
#      026a units on the same per-origin PNGs.
#   T  039 trajectory overview and 041 beaching time series: they read the
#      024d sidecars and the 024e store, nothing from A or D. afterok every C.
#   H  032 headline report, afterok D and E.
#
# afterok throughout, with --kill-on-invalid-dep=yes: a figure pooling a store
# that failed to build is a wrong figure, not a partial one. Every job carries
# a stable name ("<tag>-<stage>-..."), and robust_sbatch (scripts/slurm_submit.sh)
# adopts a queued job of that name instead of queueing a second copy, so a
# rerun of the identical command after a partial failure only fills the gaps.
# A stage that already finished is no longer in the queue and is submitted
# again: resume while the chain is still pending.
#
# Environment:
#   REGIMES            regimes to rebuild (default: surface_stokes bottom bottom_ub49)
#   HEX_RADIUS         default 6000
#   PRODUCTION_MEMBER  default step_wc0p1_ts3_tcinf_tf1_tw0_b750
#   MAX_CONSUMER_TASKS stage D concurrency cap (default 12)
#   CHAIN_TAG          job-name prefix (default lsd-<short git sha>)
#   DRY_RUN=1          print the sbatch calls instead of submitting
set -euo pipefail
cd "$(dirname "$0")/.."
source "$(dirname "$0")/slurm_submit.sh"

if [ -n "${DRY_RUN:-}" ]; then
    # Fake ids (random: callers run this in a subshell, so a counter would
    # not advance), so the dependency strings in the printout read as a graph.
    robust_sbatch() {
        echo "sbatch $*" >&2
        echo "$(( RANDOM + 90000 )) dry-run"
    }
    export -f robust_sbatch
fi

output_root=/gxfs_work/geomar/smomw122/2025_fucus_dispersal_outputs
regimes=${REGIMES:-surface_stokes bottom bottom_ub49}
hex_radius=${HEX_RADIUS:-6000}
member=${PRODUCTION_MEMBER:-step_wc0p1_ts3_tcinf_tf1_tw0_b750}
max_consumer_tasks=${MAX_CONSUMER_TASKS:-12}
tag=${CHAIN_TAG:-lsd-$(git rev-parse --short HEAD)}
consumers_job=scripts/025-031_ConsumersAll_job.sh

logroot=${output_root}/logs
# SLURM opens --output before the job runs: pre-create every log dir.
mkdir -p "${logroot}/aggregates" "${logroot}/024d" "${logroot}/024efg" \
         "${logroot}/025-031" "${logroot}/032" "${logroot}/chain" \
         "${logroot}/land_seed_rerun"
chainlog=${logroot}/chain/land_seed_rerun_$(date +%Y%m%dT%H%M%S).log
exec > >(tee -a "${chainlog}") 2>&1

echo "land-seed rerun: git $(git rev-parse HEAD), tag ${tag}"
[ -z "$(git status --porcelain --untracked-files=no)" ] \
    || echo "WARNING: dirty working tree, this chain maps to no commit"
echo "regimes: ${regimes}; hex_radius=${hex_radius}; member=${member}"

[ -f "${output_root}/HexAggregates/HexAgg_key_r${hex_radius}m.parquet" ] || {
    echo "missing 024a key; run 024a_BuildHexKey_job.sh first" >&2; exit 1; }

exclude=$(sed 's/#.*//' scripts/node-blacklist.txt | tr -d '[:blank:]' \
          | grep -v '^$' | paste -sd,)
sb=(${exclude:+--exclude="${exclude}"})

graph=""   # "<stage>|<job id>|<how>|<what>|<dependency>" per line
add() { graph+="$1|$2|$3|$4|$5"$'\n'; }
summary() {
    echo
    printf '%-2s %-10s %-9s %-52s %s\n' stage job how what dependency
    printf '%s' "${graph}" \
        | awk -F'|' '{printf "%-2s %-10s %-9s %-52s %s\n", $1, $2, $3, $4, $5}'
    echo "chain log: ${chainlog}"
}
trap summary EXIT

# --- A: 024 -> 024c per (regime, year) -----------------------------------
a_ids=()
for regime in ${regimes}; do
    for d in "${output_root}/Trajectories/${regime}"/[0-9][0-9][0-9][0-9]; do
        [ -d "${d}" ] || continue
        year=$(basename "${d}")
        read -r counts how <<< "$(robust_sbatch "${sb[@]}" \
            --job-name="${tag}-${regime}-${year}-024" \
            scripts/024_BuildHexAggregates_job.sh "${regime}" "${year}" "${hex_radius}")"
        [ -n "${counts}" ] || { echo "024 ${regime} ${year}: not queued" >&2; exit 1; }
        add A "${counts}" "${how}" "024 counts ${regime} ${year}" "-"
        read -r conn how <<< "$(robust_sbatch "${sb[@]}" \
            --job-name="${tag}-${regime}-${year}-024c" \
            --dependency=afterok:"${counts}" --kill-on-invalid-dep=yes \
            scripts/024c_BuildHexConnectivity_job.sh "${regime}" "${year}" "${hex_radius}")"
        [ -n "${conn}" ] || { echo "024c ${regime} ${year}: not queued" >&2; exit 1; }
        add A "${conn}" "${how}" "024c connectivity ${regime} ${year}" "afterok:${counts}"
        a_ids+=("${counts}" "${conn}")
    done
done

# --- B: 024d, C: 024e/f/g, one each per regime ----------------------------
c_ids=()
for regime in ${regimes}; do
    if [ -n "${DRY_RUN:-}" ]; then
        b_id=$(robust_sbatch "--job-name=${tag}-${regime}-024d" scripts/submit_024d.sh "${regime}" | awk '{print $1}')
        b_how=dry-run
    else
        read -r b_id b_how <<< "$(scripts/submit_024d.sh "${regime}" \
            --job-name="${tag}-${regime}-024d" | tail -n1)"
    fi
    [ -n "${b_id}" ] || { echo "024d ${regime}: not queued" >&2; exit 1; }
    add B "${b_id}" "${b_how}" "024d sidecars ${regime}" "-"
    if [ -n "${DRY_RUN:-}" ]; then
        c_id=$(robust_sbatch "--job-name=${tag}-${regime}-024efg" --dependency=afterok:"${b_id}" scripts/submit_024efg.sh "${regime}" | awk '{print $1}')
        c_how=dry-run
    else
        read -r c_id c_how <<< "$(scripts/submit_024efg.sh "${regime}" \
            --job-name="${tag}-${regime}-024efg" \
            --dependency=afterok:"${b_id}" --kill-on-invalid-dep=yes | tail -n1)"
    fi
    [ -n "${c_id}" ] || { echo "024efg ${regime}: not queued" >&2; exit 1; }
    add C "${c_id}" "${c_how}" "024e/f/g ${regime}, every member" "afterok:${b_id}"
    c_ids+=("${c_id}")
done
c_dep=$(printf '%s\n' "${c_ids[@]}" | paste -sd:)

# --- D: the consumer matrix -----------------------------------------------
export REGIMES="${regimes}" PRODUCTION_MEMBER="${member}" HEX_RADIUS="${hex_radius}"
nunits=$(LIST_ONLY=1 bash "${consumers_job}" | wc -l)
ntasks=$(( nunits < max_consumer_tasks ? nunits : max_consumer_tasks ))
d_dep=$(printf '%s\n' "${a_ids[@]}" "${c_ids[@]}" | paste -sd:)
read -r d_id how <<< "$(robust_sbatch "${sb[@]}" --ntasks="${ntasks}" \
    --export=ALL,REGIMES,PRODUCTION_MEMBER,HEX_RADIUS \
    --job-name="${tag}-consumers" \
    --dependency=afterok:"${d_dep}" --kill-on-invalid-dep=yes \
    "${consumers_job}")"
add D "${d_id}" "${how}" "025-035 matrix, ${nunits} units, ${ntasks} tasks" "afterok: every A, C"

# --- E: off-matrix figures via a work list --------------------------------
# A file, not a variable: the job reads it when it starts, hours from now.
work_list=${logroot}/land_seed_rerun/${tag}_offmatrix.txt
{
    for season in ALL DJF MAM JJA SON; do
        echo "033 surface_stokes ${season} ${member}"
    done
    echo "037 - ALL ${member}"
    echo "038 surface_stokes,bottom_ub49 ALL ${member}"
    echo "040 - ALL ${member}"
} > "${work_list}"
read -r e_id how <<< "$(robust_sbatch "${sb[@]}" --ntasks=8 --cpus-per-task=4 \
    --mem-per-cpu=8G --time=02:00:00 \
    --export=ALL,WORK_LIST="${work_list}",PRODUCTION_MEMBER,HEX_RADIUS \
    --job-name="${tag}-offmatrix" \
    --dependency=afterok:"${d_id}" --kill-on-invalid-dep=yes \
    "${consumers_job}")"
add E "${e_id}" "${how}" "033 x5, 037, 038, 040 ($(basename "${work_list}"))" "afterok:${d_id}"

# --- O: paper 026a overviews at 90,180 ------------------------------------
o_ids=()
for regime in surface_stokes bottom_ub49; do
    [[ " ${regimes} " == *" ${regime} "* ]] || continue
    read -r o_id how <<< "$(robust_sbatch "${sb[@]}" \
        --job-name="${tag}-${regime}-026a-overview" \
        --output="${logroot}/land_seed_rerun/%x_%j.out" \
        --dependency=afterok:"${d_id}" --kill-on-invalid-dep=yes \
        scripts/026a_OriginSubbasinTimeHorizonMaps_job.sh \
            "${regime}" ALL "${hex_radius}" "${member}" "90,180")"
    add O "${o_id}" "${how}" "026a ${regime} ALL weighted, overview 90,180" "afterok:${d_id}"
    o_ids+=("${o_id}")
done

# --- T: sidecar-reading figures -------------------------------------------
read -r t39 how <<< "$(robust_sbatch "${sb[@]}" \
    --job-name="${tag}-039" --output="${logroot}/land_seed_rerun/%x_%j.out" \
    --dependency=afterok:"${c_dep}" --kill-on-invalid-dep=yes \
    scripts/039_TrajectoryOverview_job.sh surface_stokes,bottom_ub49)"
add T "${t39}" "${how}" "039 trajectory overview" "afterok:${c_dep}"
read -r t41 how <<< "$(robust_sbatch "${sb[@]}" \
    --job-name="${tag}-041" --output="${logroot}/land_seed_rerun/%x_%j.out" \
    --dependency=afterok:"${c_dep}" --kill-on-invalid-dep=yes \
    scripts/041_BeachingTimeSeries_job.sh)"
add T "${t41}" "${how}" "041 beaching time series" "afterok:${c_dep}"

# --- H: headline ----------------------------------------------------------
read -r h_id how <<< "$(robust_sbatch "${sb[@]}" \
    --job-name="${tag}-headline" \
    --dependency=afterok:"${d_id}:${e_id}" --kill-on-invalid-dep=yes \
    scripts/headline_report_job.sh "$(tr ' ' ',' <<< "${regimes}")" "${member}" "${hex_radius}")"
add H "${h_id}" "${how}" "032 headline" "afterok:${d_id}:${e_id}"
