#!/bin/bash
#SBATCH --job-name=025-031_consumers
#SBATCH --partition=base
# Concurrency ceiling for a direct `sbatch`. scripts/submit_downstream_chain.sh
# sizes the allocation from the work list instead (capped at the same value).
#SBATCH --ntasks=12
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=16G
#SBATCH --time=08:00:00
#SBATCH --distribution=cyclic
# Do not abort the whole allocation when one node dies (see the 024d job
# script): the surviving steps run on and the lost units come back as FAIL.
#SBATCH --no-kill
#SBATCH --output=/gxfs_work/geomar/smomw122/2025_fucus_dispersal_outputs/logs/025-031/%x_%j.out

# Every parquet-only consumer figure of the study, in one job.
#
# Unit of work = one (stage, regime, season, member) run of an existing
# scripts/0NN_*_job.sh, launched as its own `srun` step. The per-stage scripts
# stay the single source of the papermill contract (notebook path, parameter
# names, `-r` vs `-p`, executed-notebook name); this driver only decides which
# combinations run. The alternative -- ~85 separate `sbatch` submissions --
# means 85 allocations queueing independently behind the same dependency, for
# units that are minutes long.
#
# The matrix, per regime of the default regimes (surface_stokes, bottom,
# bottom_ub49), x 5 seasons:
#
#   025, 026, 026a, 026b  production member (024f)        4 x 3 x 5     60
#   027                                                   1 x 3 x 5     15
#   028  unweighted (024c) and production member (024g)   2 x 3 x 5     30
#   029, 030  production member                           2 x 3 x 5     30
#   031  every 024e member of the regime on disk          1 x 3 x 5     15
#   034  bottom vs bottom_ub49, unweighted and weighted       2 x 5     10
#   035  surface_stokes and bottom_ub49 in one figure
#        (026's, 029's CSVs) + the season figure          1 x 5 + 1  6
#                                                                     ----
#                                                                      166
#
# Every stage honours $REGIMES: a regime-specific stage runs only for the
# regimes listed, 035 when surface_stokes or bottom_ub49 is (it draws both), 034
# when bottom_ub49 is, or bottom is and bottom_ub49 counts exist (it draws
# both). With the default regimes (REGIMES unset) a regime's unit is listed
# only where the store it reads is on disk, so a run before a regime's build
# reports no FAIL for it; an explicit REGIMES (the chain sets one) is taken as
# given, and a missing store then fails its unit.
#
# 035 draws the 026 area exports and the 029 beaching curves of both its
# regimes, so the 035 units run as a second wave after every other unit has
# finished; the first wave is one flat pool with no ordering between its
# units.
#
# `surface` (no Stokes) is not produced further (plans/analysis_wrapup.md §0).
# Every other regime has 024d sidecars and beaches under the same criterion
# (docs/beaching.md), so the heatmap family is survival-weighted (024f) for
# every regime, over the same max_age_days window.
#
# Nothing here names a release year: every consumer pools whatever release
# years the HexAggregates store holds, so the figures span the years that
# landed, and a release year that failed upstream is simply absent.
#
# Memory: 8 cpu x 16G = 128 GB/task, the shape 026/026a/026b ask for
# standalone. The counts-store consumers reduce one release-year partition at
# a time, with the season and the max_age_days window pushed into the parquet
# read, so their peak is one partition's read (~10^8 rows), not the pooled
# store. Measured process-tree peak RSS, ten release years, surface_stokes
# ALL unweighted (the heaviest units): 026 16.2 GiB, 026b 15.5 GiB, 025
# 12.2 GiB; a season or a 024f member read stays under 3.2 GiB. Earlier
# `sacct` MaxRSS of the pooled-in-memory readers over four years: 026 56.3,
# 026b 49.6, 026a 40.2, 025 32.8, 027 0.2, 028 <0.1 GiB. 128 GB/task is thus
# generous for the heatmap family; it is kept until 029/030/031 are measured
# at 180 d.
#
# Usage:
#   sbatch scripts/025-031_ConsumersAll_job.sh
#   LIST_ONLY=1 bash scripts/025-031_ConsumersAll_job.sh    # print the units
#   STAGES="028 031" sbatch scripts/025-031_ConsumersAll_job.sh  # subset
#   SEASONS="ALL SON" sbatch scripts/025-031_ConsumersAll_job.sh
#   WORK_LIST=units.txt sbatch scripts/025-031_ConsumersAll_job.sh
#
# 033, 036, 037, 038 and 040 are not in the matrix (037 / 040 / 038 read
# 026 / 028 exports, which the one-wave pool cannot order); a $WORK_LIST line
# runs them, e.g. "037 - ALL <member>", "040 - ALL <member>",
# "038 bottom ALL <member>" (that regime's with-beaching matrix only, the
# 038 job's default weighting), "036 - - -".
#
# $STAGES/$REGIMES/$SEASONS restrict the matrix to a rectangle of it. $WORK_LIST
# names a file of work-list lines instead, for the arbitrary subset a rerun
# needs -- the FAIL lines of a previous run's .tally are that subset:
#
#   grep "^FAIL " <tally> | sed "s/^FAIL //; s/ unweighted$/ -/" > units.txt
#
# The 024/024b/024c stores, the 024a key and (for 029/030/031 and the weighted
# 025/026/026a/026b/028) the 024e/024f/024g stores must exist for the matching
# hex_radius -- scripts/submit_downstream_chain.sh is what wires that ordering.

set -euo pipefail

cd "${SLURM_SUBMIT_DIR:-$PWD}"

output_root=/gxfs_work/geomar/smomw122/2025_fucus_dispersal_outputs
repo_root=/gxfs_work/geomar/smomw122/2025_fucus-dispersal
hex_radius=${HEX_RADIUS:-6000}
# The rate-model member the study reports (plans/analysis_wrapup.md §0); the
# other members only appear in the 031 sweep.
production_member=${PRODUCTION_MEMBER:-step_wc0p1_ts3_tcinf_tf1_tw0_b750}
stages=${STAGES:-025 026 026a 026b 027 028 029 030 031 034 035}
regimes=${REGIMES:-surface_stokes bottom bottom_ub49}
seasons=${SEASONS:-ALL DJF MAM JJA SON}
logdir=${output_root}/logs/025-031
mkdir -p "${logdir}"

# Drop any CPU-bind mask inherited from an outer allocation; otherwise the
# concurrent srun steps below fail with "CPU binding outside of job step
# allocation". --exact sets each step's own binding.
unset SLURM_CPU_BIND SLURM_CPU_BIND_LIST SLURM_CPU_BIND_TYPE SLURM_CPU_BIND_VERBOSE

# Blacklisted nodes (see scripts/node-blacklist.txt), for the provenance line.
# The exclusion itself is applied to the allocation by the submitter; repeating
# it as a step-level `srun --exclude` makes SLURM serialise the steps.
exclude=$(sed "s/#.*//" scripts/node-blacklist.txt | tr -d "[:blank:]" \
          | grep -v "^$" | paste -sd,)

export output_root repo_root hex_radius production_member logdir exclude

# Every 024e member of regime $1 on disk, as the comma-separated list 031
# sweeps over. Read at run time, not at submit time: the 024e/f/g reducers
# write these minutes before this job starts, so a hardcoded list would be
# stale by construction.
beaching_members_csv() {
    local f b
    for f in "${output_root}/HexAggregates"/HexAgg_beaching_r"${hex_radius}"m_"$1"_[0-9][0-9][0-9][0-9]_m[0-9][0-9]_*.parquet; do
        [ -e "${f}" ] || continue
        b=$(basename "${f}" .parquet)
        sed -E "s/^HexAgg_beaching_r[0-9]+m_$1_[0-9]{4}_m[0-9]{2}_//" <<< "${b}"
    done | sort -u | paste -sd,
}
export -f beaching_members_csv

run_one() {
    stage=$1 regime=$2 season=$3 member=$4
    t0=${SECONDS}
    # "-" is how the work list spells "no member": 025/026/026a/026b read the
    # unweighted 024 counts store and 028 the unweighted 024c store for it.
    [ "${member}" = "-" ] && member=""

    case "${stage}" in
        025)  job=scripts/025_HexHeatmaps_job.sh
              args=("${regime}" "${season}" "${hex_radius}" "${member}") ;;
        026)  job=scripts/026_TimeHorizonMaps_job.sh
              args=("${regime}" "${season}" "${hex_radius}" "${member}") ;;
        026a) job=scripts/026a_OriginSubbasinTimeHorizonMaps_job.sh
              args=("${regime}" "${season}" "${hex_radius}" "${member}") ;;
        026b) job=scripts/026b_OriginSubbasinYearTimeHorizonMaps_job.sh
              args=("${regime}" "${season}" "${hex_radius}" "${member}") ;;
        027)  job=scripts/027_HexDistanceQuantiles_job.sh
              args=("${regime}" "${hex_radius}" "${season}") ;;
        028)  job=scripts/028_SubbasinConnectivityMatrix_job.sh
              args=("${regime}" "${hex_radius}" "${season}" "${member}") ;;
        029)  job=scripts/029_BeachingMaps_job.sh
              args=("${regime}" "${hex_radius}" "${member}" "${season}") ;;
        030)  job=scripts/030_SurvivalHeatmaps_job.sh
              args=("${regime}" "${hex_radius}" "${member}" "${season}") ;;
        031)  job=scripts/031_BeachingSweep_job.sh
              args=("${regime}" "${hex_radius}" "$(beaching_members_csv "${regime}")" "" \
                    "${production_member}" "${season}") ;;
        034)  job=scripts/034_BottomFriction_job.sh
              # member column = the 034 weighting: "-" (unweighted) or a 024f tag.
              args=("${season}" "${hex_radius}" "${production_member}" "${member:-unweighted}") ;;
        035)  job=scripts/035_AreaTimeSeries_job.sh
              # The regime column carries the 035 layout: "seasons" draws the
              # season figure, anything else ("all") the per-season one.
              layout=regimes
              [ "${regime}" = seasons ] && layout=seasons
              args=("${season}" "${hex_radius}" "${member}" "${layout}") ;;
        # Off the matrix, for $WORK_LIST reruns of the map figures: 033 and 036
        # read finished stores, 037 / 040 / 038 the 026 / 028 exports, so a matrix
        # wave could not order them.
        033)  job=scripts/033_ShorelineTypeMap_job.sh
              args=("${regime}" "${hex_radius}" "${member}" "${season}") ;;
        036)  job=scripts/036_SeedingMap_job.sh
              args=("${hex_radius}") ;;
        037)  job=scripts/037_MedianAgeGrid_job.sh
              args=("${season}" "${hex_radius}" "${member}") ;;
        038)  job=scripts/038_ConnectivityMatrixGrid_job.sh
              args=("${regime}" "${season}" "${member}") ;;
        040)  job=scripts/040_ChainGrid_job.sh
              args=("${season}" "${hex_radius}" "${member}") ;;
        *)    echo "FAIL ${stage} ${regime} ${season} ${member:-unweighted} (unknown stage)"
              return 0 ;;
    esac

    unit="${stage}_${regime}_${season}_${member:-unweighted}"
    # Per-task Jupyter runtime dir. jupyter_client reserves five ZMQ ports by
    # binding to port 0 and closing them; the kernel re-binds moments later and
    # a concurrent kernel on the same host can steal one in that window. The
    # private dir keeps connection files off GPFS; the 3-attempt retry below is
    # what actually covers the race (port names carry UUIDs).
    rt="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/jupyter-runtime-${unit}"
    mkdir -p "${rt}"
    rc=1
    for attempt in 1 2 3; do
        srun -n1 -N1 --exact --no-kill \
            --cpus-per-task="${SLURM_CPUS_PER_TASK}" \
            --mem-per-cpu="${SLURM_MEM_PER_CPU}M" \
            --job-name="${unit}" \
            env OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}" \
                MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}" \
                OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}" \
                NUMEXPR_NUM_THREADS="${SLURM_CPUS_PER_TASK}" \
                JUPYTER_RUNTIME_DIR="${rt}" \
            bash "${job}" "${args[@]}" && { rc=0; break; }
        rc=$?
        echo "attempt ${attempt} failed (rc=${rc}) ${unit}" >&2
        # Minutes, not seconds: the two failure modes the retry covers have
        # very different timescales. A stolen ZMQ port is gone the instant the
        # kernel dies, but a SLURM controller blip ("Unable to confirm
        # allocation") lasts minutes, and a 1-10 s backoff burns all three
        # attempts inside one outage.
        sleep $(( attempt * 60 + RANDOM % 30 ))
    done
    if [ ${rc} -eq 0 ]; then
        echo "OK ${stage} ${regime} ${season} ${member:-unweighted} $(( SECONDS - t0 ))"
    else
        echo "FAIL ${stage} ${regime} ${season} ${member:-unweighted}"
    fi
    return 0
}
export -f run_one

# "<stage> <regime> <season> <member>" per line, "-" where a stage takes no
# member. $STAGES / $REGIMES / $SEASONS restrict the matrix; $WORK_LIST
# replaces it wholesale.
list_work() {
    local stage regime season member
    # Whether $1 is one of the listed regimes.
    has_regime() { [[ " ${regimes} " == *" $1 "* ]]; }
    # Whether regime $1's unit is dropped: default regimes, and no partition
    # of its store $2 on disk -- `counts`/`distance`/`connectivity` per year,
    # or `<store>_m*_<member>` (`beaching`, `survocc`, `survconn`) per month.
    store_missing() {
        [ -z "${REGIMES:-}" ] && ! compgen -G \
            "${output_root}/HexAggregates/HexAgg_${2%%_*}_r${hex_radius}m_$1_[0-9][0-9][0-9][0-9]${2#"${2%%_*}"}.parquet" \
            > /dev/null
    }
    if [ -n "${WORK_LIST:-}" ]; then
        grep -v "^[[:blank:]]*\(#\|$\)" "${WORK_LIST}"
        return
    fi
    for stage in ${stages}; do
        case "${stage}" in
            025|026|026a|026b)
                for regime in ${regimes}; do
                    store_missing "${regime}" "survocc_m[0-9][0-9]_${production_member}" && continue
                    for season in ${seasons}; do
                        echo "${stage} ${regime} ${season} ${production_member}"
                    done
                done ;;
            027)
                for regime in ${regimes}; do
                    store_missing "${regime}" distance && continue
                    for season in ${seasons}; do
                        echo "${stage} ${regime} ${season} -"
                    done
                done ;;
            028)
                for regime in ${regimes}; do
                    store_missing "${regime}" connectivity && continue
                    for season in ${seasons}; do
                        # Twice: the unweighted 024c matrix and the
                        # survival-weighted 024g one, on one population.
                        echo "028 ${regime} ${season} -"
                        store_missing "${regime}" "survconn_m[0-9][0-9]_${production_member}" \
                            || echo "028 ${regime} ${season} ${production_member}"
                    done
                done ;;
            029|030)
                for regime in ${regimes}; do
                    store_missing "${regime}" "beaching_m[0-9][0-9]_${production_member}" && continue
                    for season in ${seasons}; do
                        echo "${stage} ${regime} ${season} ${production_member}"
                    done
                done ;;
            031)
                for regime in ${regimes}; do
                    store_missing "${regime}" "beaching_m[0-9][0-9]_${production_member}" && continue
                    for season in ${seasons}; do
                        echo "031 ${regime} ${season} -"
                    done
                done ;;
            034)
                # bottom_ub49 against bottom in one figure (both fixed in the
                # job script): redrawn when either side changes. An explicit
                # bottom_ub49 is taken as given; with the default regimes or a
                # bottom-only run it waits for bottom_ub49 counts on disk.
                { has_regime bottom_ub49 || has_regime bottom; } || continue
                if [ -z "${REGIMES:-}" ] || ! has_regime bottom_ub49; then
                    compgen -G \
                        "${output_root}/HexAggregates/HexAgg_counts_r${hex_radius}m_bottom_ub49_[0-9][0-9][0-9][0-9].parquet" \
                        > /dev/null || continue
                fi
                for season in ${seasons}; do
                    # Unweighted (transport only) and survival-weighted.
                    echo "034 bottom_ub49 ${season} -"
                    echo "034 bottom_ub49 ${season} ${production_member}"
                done ;;
            035)
                # surface_stokes and bottom_ub49 in one figure, each at the production member's
                # 026 tag and 029 beaching curve (fixed in the job script).
                has_regime surface_stokes || has_regime bottom_ub49 || continue
                for season in ${seasons}; do
                    echo "035 all ${season} ${production_member}"
                done
                # The season figure reads every season's CSVs; one unit.
                echo "035 seasons ALL ${production_member}" ;;
            *)  echo "${stage} ? ? -" ;;
        esac
    done
}

# Work-list preview, for sizing the allocation
# (scripts/submit_downstream_chain.sh) or eyeballing a $STAGES selection.
if [ -n "${LIST_ONLY:-}" ]; then
    list_work
    exit 0
fi

njobs=$(list_work | wc -l)
# Provenance header: the figures and exports carry no job id of their own, so
# this .out is what pins a PNG to a commit and a dependency.
echo "025-031 provenance: git $(git rev-parse HEAD)"
if [ -n "$(git status --porcelain --untracked-files=no)" ]; then
    echo "025-031 WARNING: dirty working tree, this run maps to no commit"
fi
echo "025-031 slurm: job ${SLURM_JOB_ID}, ntasks ${SLURM_NTASKS}, cpus-per-task"\
     "${SLURM_CPUS_PER_TASK}, mem-per-cpu ${SLURM_MEM_PER_CPU}M, exclude ${exclude:-<none>}"
echo "025-031 dependency: $(scontrol show job "${SLURM_JOB_ID}" 2>/dev/null \
      | sed -n 's/.*Dependency=\([^ ]*\).*/\1/p' | head -1)"
echo "025-031: ${njobs} units, ${SLURM_NTASKS} concurrent, hex_radius=${hex_radius},"\
     "production member ${production_member}, logs -> ${logdir}"
for regime in ${regimes}; do
    echo "025-031 031 sweep members ${regime}: $(beaching_members_csv "${regime}")"
    ls "${output_root}/HexAggregates"/HexAgg_beaching_r"${hex_radius}"m_"${regime}"_*_"${production_member}".parquet \
        >/dev/null 2>&1 \
        || echo "025-031 WARNING: no 024e ${regime} store for production member ${production_member}"
done

tally=${logdir}/${SLURM_JOB_NAME}_${SLURM_JOB_ID}.tally
# `set -e` must not kill the driver when a unit exhausts its retries (or when
# a wave's grep selects nothing); run_one already swallows its own status and
# reports FAIL, and the tally below is the authoritative exit code.
# Two waves: 035 reads what 026 and 029 write for every regime.
set +e
list_work | grep -v "^035 " | xargs -r -P "${SLURM_NTASKS}" -L1 bash -c 'run_one "$@"' _ \
    | tee "${tally}"
list_work | grep "^035 " | xargs -r -P "${SLURM_NTASKS}" -L1 bash -c 'run_one "$@"' _ \
    | tee -a "${tally}"
set -e

nok=$(grep -c '^OK ' "${tally}" || true)
nfail=$(grep -c '^FAIL ' "${tally}" || true)
echo "025-031 done: ${nok} OK, ${nfail} FAIL of ${njobs}"
grep '^FAIL ' "${tally}" | sed 's/^FAIL //' || true

jobinfo || true
[ "${nfail}" -eq 0 ]
