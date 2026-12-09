#!/bin/bash
# Queue the rerun that plans/done/drop_land_seeds.md calls for, as one SLURM
# dependency graph, and exit. Nothing here waits or polls.
#
#   scripts/submit_land_seed_rerun.sh
#   DRY_RUN=1 scripts/submit_land_seed_rerun.sh               # rehearse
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
#      bottom_ub49, survival-weighted, ALL; bottom_ub49 panels zoomed to the
#      area reached (overview_zoom_margin_km 25). afterok D, so they do not
#      race D's 026a units on the same per-origin PNGs.
#   T  039 trajectory overview and 041 beaching time series: they read the
#      024d sidecars and the 024e store, nothing from A or D. afterok every C.
#   H  032 headline report, afterok D and E.
#
# afterok throughout, with --kill-on-invalid-dep=yes: a figure pooling a store
# that failed to build is a wrong figure, not a partial one. Every job carries
# a stable name ("<tag>-<stage>-..."), and robust_sbatch (scripts/slurm_submit.sh)
# adopts a queued job of that name instead of queueing a second copy, so a
# rerun of the identical command while the chain is pending only fills gaps.
#
# Resuming after a failure. A failed stage cancels everything downstream of it
# (--kill-on-invalid-dep), so the jobs that ran clean stay done and the rest
# must be queued again -- without resubmitting what already finished. SKIP
# names the stages not to submit; their job ids, if they are still queued or
# running, come from the environment, and a skipped stage with no ids counts
# as done (no dependency on it):
#
#   SKIP           stages to skip, e.g. "A B"
#   A_IDS          ids of still-pending A jobs (space- or colon-separated)
#   B_IDS          "<regime>:<id> ..." of still-pending B jobs
#   C_IDS          ids of still-pending C jobs of regimes not in BC_REGIMES
#   D_ID E_ID      ids of a still-pending D / E job
#   BC_REGIMES     regimes whose B and C are submitted (default: $REGIMES);
#                  D and the figures still cover every regime in $REGIMES
#
# Example: one 024d stem fails for bottom (B exits non-zero; bottom's C, D,
# E, O, T, H are cancelled; A and the other regimes' B/C finished):
#
#   tally=<output_root>/logs/024d/<job name>_<job id>.tally
#   grep '^FAIL ' "${tally}" | sed 's/^FAIL //' > /path/stems.txt
#   ONLY_STEMS_FILE=/path/stems.txt scripts/submit_024d.sh bottom \
#       --job-name=<tag>-bottom-024d-retry          # note the job id
#   SKIP="A B" B_IDS="bottom:<retry id>" BC_REGIMES=bottom \
#       scripts/submit_land_seed_rerun.sh
#
# That resubmits bottom's C (afterok the retry) and D, E, O, T, H. A stage
# still running at resume time goes into SKIP with its id in *_IDS.
#
# Environment (besides the resume variables above):
#   REGIMES            regimes to rebuild (default: surface_stokes bottom bottom_ub49)
#   HEX_RADIUS         default 6000
#   PRODUCTION_MEMBER  default step_wc0p1_ts3_tcinf_tf1_tw0_b750
#   MAX_CONSUMER_TASKS stage D concurrency cap (default 12)
#   CHAIN_TAG          job-name prefix (default lsd-<short git sha>)
#   DRY_RUN=1          rehearse: every sbatch, the sub-submitters' included,
#                      prints its call and returns a fake id
#                      (scripts/slurm_submit.sh); logs go to a temp dir
set -euo pipefail
cd "$(dirname "$0")/.."
source "$(dirname "$0")/slurm_submit.sh"

output_root=/gxfs_work/geomar/smomw122/2025_fucus_dispersal_outputs
regimes=${REGIMES:-surface_stokes bottom bottom_ub49}
bc_regimes=${BC_REGIMES:-${regimes}}
skip=" ${SKIP:-} "
hex_radius=${HEX_RADIUS:-6000}
member=${PRODUCTION_MEMBER:-step_wc0p1_ts3_tcinf_tf1_tw0_b750}
max_consumer_tasks=${MAX_CONSUMER_TASKS:-12}
tag=${CHAIN_TAG:-lsd-$(git rev-parse --short HEAD)}
consumers_job=scripts/025-031_ConsumersAll_job.sh
export DRY_RUN

logroot=${output_root}/logs
if [ -n "${DRY_RUN:-}" ]; then
    chaindir=$(mktemp -d)
else
    # SLURM opens --output before the job runs: pre-create every log dir.
    mkdir -p "${logroot}/aggregates" "${logroot}/024d" "${logroot}/024efg" \
             "${logroot}/025-031" "${logroot}/032" "${logroot}/chain" \
             "${logroot}/land_seed_rerun"
    chaindir=${logroot}/land_seed_rerun
fi
chainlog=${chaindir}/chain_$(date +%Y%m%dT%H%M%S).log
exec > >(tee -a "${chainlog}") 2>&1

echo "land-seed rerun: git $(git rev-parse HEAD), tag ${tag}${DRY_RUN:+ (DRY RUN)}"
[ -z "$(git status --porcelain --untracked-files=no)" ] \
    || echo "WARNING: dirty working tree, this chain maps to no commit"
echo "regimes: ${regimes}; B/C for: ${bc_regimes}; skip:${skip}"
echo "hex_radius=${hex_radius}; member=${member}"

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

skipped() { [[ "${skip}" == *" $1 "* ]]; }
# Abort on anything but a bare job id: an empty or garbled parse would
# otherwise turn into a dependency on nothing.
check_id() {
    [[ "$2" =~ ^[0-9]+$ ]] || { echo "$1: no job id (got '${2}')" >&2; exit 1; }
}
# Append the ids of a space/colon/comma list to array $1, validated here in
# the main shell (an exit in a $(...) or <(...) subshell would not stop us).
ids_into() {
    local -n arr=$1
    local id
    for id in $(tr ':,' '  ' <<< "$3"); do check_id "$2" "${id}"; arr+=("${id}"); done
}
# "--dependency=afterok:a:b --kill-on-invalid-dep=yes", or nothing when every
# upstream stage is done.
dep_on() {
    local d
    d=$(printf '%s\n' "$@" | grep -v '^$' | paste -sd: || true)
    [ -z "${d}" ] || echo "--dependency=afterok:${d} --kill-on-invalid-dep=yes"
}
# robust_sbatch's "<id> <how>" into $id/$how, validated.
submit() {
    local what=$1; shift
    read -r id how <<< "$(robust_sbatch "$@")"
    check_id "${what}" "${id}"
}

# --- A: 024 -> 024c per (regime, year) -----------------------------------
a_ids=()
if skipped A; then
    ids_into a_ids A_IDS "${A_IDS:-}"
    add A "${A_IDS:--}" skipped "024/024c" "-"
else
    for regime in ${regimes}; do
        for d in "${output_root}/Trajectories/${regime}"/[0-9][0-9][0-9][0-9]; do
            [ -d "${d}" ] || continue
            year=$(basename "${d}")
            submit "024 ${regime} ${year}" "${sb[@]}" \
                --job-name="${tag}-${regime}-${year}-024" \
                scripts/024_BuildHexAggregates_job.sh "${regime}" "${year}" "${hex_radius}"
            counts=${id}
            add A "${counts}" "${how}" "024 counts ${regime} ${year}" "-"
            submit "024c ${regime} ${year}" "${sb[@]}" \
                --job-name="${tag}-${regime}-${year}-024c" \
                $(dep_on "${counts}") \
                scripts/024c_BuildHexConnectivity_job.sh "${regime}" "${year}" "${hex_radius}"
            add A "${id}" "${how}" "024c connectivity ${regime} ${year}" "afterok:${counts}"
            a_ids+=("${counts}" "${id}")
        done
    done
fi

# --- B: 024d, C: 024e/f/g, one each per regime ----------------------------
declare -A b_ids=()
for p in ${B_IDS:-}; do
    check_id "B_IDS ${p%%:*}" "${p#*:}"
    b_ids[${p%%:*}]=${p#*:}
done
c_ids=()
ids_into c_ids C_IDS "${C_IDS:-}"
for regime in ${bc_regimes}; do
    if skipped B; then
        add B "${b_ids[${regime}]:--}" skipped "024d sidecars ${regime}" "-"
    else
        read -r id how <<< "$(scripts/submit_024d.sh "${regime}" \
            --job-name="${tag}-${regime}-024d" | tail -n1)"
        check_id "024d ${regime}" "${id}"
        b_ids[${regime}]=${id}
        add B "${id}" "${how}" "024d sidecars ${regime}" "-"
    fi
    skipped C && continue
    b_dep=${b_ids[${regime}]:-}
    read -r id how <<< "$(scripts/submit_024efg.sh "${regime}" \
        --job-name="${tag}-${regime}-024efg" $(dep_on "${b_dep}") | tail -n1)"
    check_id "024efg ${regime}" "${id}"
    add C "${id}" "${how}" "024e/f/g ${regime}, every member" "${b_dep:+afterok:${b_dep}}"
    c_ids+=("${id}")
done
skipped C && add C "${C_IDS:--}" skipped "024e/f/g" "-"
c_dep=$(printf '%s\n' "${c_ids[@]}" | grep -v '^$' | paste -sd: || true)

# --- D: the consumer matrix -----------------------------------------------
if skipped D; then
    d_id=${D_ID:-}
    [ -z "${d_id}" ] || check_id D_ID "${d_id}"
    add D "${d_id:--}" skipped "025-035 matrix" "-"
else
    export REGIMES="${regimes}" PRODUCTION_MEMBER="${member}" HEX_RADIUS="${hex_radius}"
    nunits=$(LIST_ONLY=1 bash "${consumers_job}" | wc -l)
    ntasks=$(( nunits < max_consumer_tasks ? nunits : max_consumer_tasks ))
    submit "D consumers" "${sb[@]}" --ntasks="${ntasks}" \
        --export=ALL,REGIMES,PRODUCTION_MEMBER,HEX_RADIUS \
        --job-name="${tag}-consumers" \
        $(dep_on "${a_ids[@]}" "${c_ids[@]}") \
        "${consumers_job}"
    d_id=${id}
    add D "${d_id}" "${how}" "025-035 matrix, ${nunits} units, ${ntasks} tasks" "afterok: A, C"
fi

# --- E: off-matrix figures via a work list --------------------------------
if skipped E; then
    e_id=${E_ID:-}
    [ -z "${e_id}" ] || check_id E_ID "${e_id}"
    add E "${e_id:--}" skipped "off-matrix figures" "-"
else
    # A file, not a variable: the job reads it when it starts, hours from now.
    work_list=${chaindir}/${tag}_offmatrix.txt
    {
        for season in ALL DJF MAM JJA SON; do
            echo "033 surface_stokes ${season} ${member}"
        done
        echo "037 - ALL ${member}"
        echo "038 surface_stokes,bottom_ub49 ALL ${member}"
        echo "040 - ALL ${member}"
    } > "${work_list}"
    submit "E off-matrix" "${sb[@]}" --ntasks=8 --cpus-per-task=4 \
        --mem-per-cpu=8G --time=02:00:00 \
        --export=ALL,WORK_LIST="${work_list}",PRODUCTION_MEMBER,HEX_RADIUS \
        --job-name="${tag}-offmatrix" \
        $(dep_on "${d_id}") \
        "${consumers_job}"
    e_id=${id}
    add E "${e_id}" "${how}" "033 x5, 037, 038, 040 ($(basename "${work_list}"))" "${d_id:+afterok:${d_id}}"
fi

# --- O: paper 026a overviews at 90,180 ------------------------------------
if ! skipped O; then
    for regime in surface_stokes bottom_ub49; do
        [[ " ${regimes} " == *" ${regime} "* ]] || continue
        # Bottom clouds stay near their origin: zoom each overview panel to
        # the area its particles reach (docs/visualisations.md, 026a).
        zoom_km=0
        [[ ${regime} == bottom* ]] && zoom_km=25
        submit "O 026a ${regime}" "${sb[@]}" \
            --job-name="${tag}-${regime}-026a-overview" \
            --output="${logroot}/land_seed_rerun/%x_%j.out" \
            $(dep_on "${d_id}") \
            scripts/026a_OriginSubbasinTimeHorizonMaps_job.sh \
                "${regime}" ALL "${hex_radius}" "${member}" "90,180" "${zoom_km}"
        add O "${id}" "${how}" "026a ${regime} ALL weighted, overview 90,180" "${d_id:+afterok:${d_id}}"
    done
fi

# --- T: sidecar-reading figures -------------------------------------------
if ! skipped T; then
    submit "T 039" "${sb[@]}" \
        --job-name="${tag}-039" --output="${logroot}/land_seed_rerun/%x_%j.out" \
        $(dep_on "${c_ids[@]}") \
        scripts/039_TrajectoryOverview_job.sh surface_stokes,bottom_ub49
    add T "${id}" "${how}" "039 trajectory overview" "${c_dep:+afterok:${c_dep}}"
    submit "T 041" "${sb[@]}" \
        --job-name="${tag}-041" --output="${logroot}/land_seed_rerun/%x_%j.out" \
        $(dep_on "${c_ids[@]}") \
        scripts/041_BeachingTimeSeries_job.sh
    add T "${id}" "${how}" "041 beaching time series" "${c_dep:+afterok:${c_dep}}"
fi

# --- H: headline ----------------------------------------------------------
if ! skipped H; then
    submit "H headline" "${sb[@]}" \
        --job-name="${tag}-headline" \
        $(dep_on "${d_id}" "${e_id}") \
        scripts/headline_report_job.sh "$(tr ' ' ',' <<< "${regimes}")" "${member}" "${hex_radius}"
    add H "${id}" "${how}" "032 headline" "afterok: D, E"
fi
