#!/bin/bash
#SBATCH --job-name=024efg_reduce
#SBATCH --partition=base
# Concurrency ceiling for a direct `sbatch`. scripts/submit_024efg.sh sizes the
# allocation from the discovered work list instead (capped at the same value),
# so a small grid books a small allocation.
#SBATCH --ntasks=292
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=8G
#SBATCH --time=12:00:00
#SBATCH --distribution=cyclic
# Do not abort the whole allocation when one node dies (see 024d job script):
# the surviving steps run on and the lost cells come back as FAIL.
#SBATCH --no-kill
#SBATCH --output=/gxfs_work/geomar/smomw122/2025_fucus_dispersal_outputs/logs/024efg/%x_%j.out

# Re-reduce every beaching store from the rebuilt 024d sidecars, in one job.
#
# Unit of work = one (reducer, member, year, month) cell: the member table
# below crossed with every (release year, month) that has a BeachingForcing
# sidecar on disk (12 per full release year). Each cell is a seconds-per-zarr
# numpy pass over ~6 sidecar zarrs plus the 024a key, so a cell is 1-2 min and
# the grid drains in a handful of rounds. Concurrency is whatever --ntasks the
# scheduler grants
# (`xargs -P ${SLURM_NTASKS}`), independent of the work-list length, so the
# same script can be resubmitted throttled.
#
# Memory: 8G x 2 cpu = 16 GB/task, ~45 % over the measured peak. These reducers touch only the compact
# sidecar and the key parquet, but each decompresses one sidecar's
# (trajectory, obs) arrays over the whole window (~57 k drifters x 4320 h at
# max_age_days=180). Measured peak RSS for a 2019-01 cell at 180 d: 8.6 GB
# (024e), 11.1 GB (024f), 10.9 GB (024g).
#
# Submit through scripts/submit_024efg.sh: it expands
# scripts/node-blacklist.txt into `sbatch --exclude=` (an #SBATCH directive
# cannot read a file) and passes extra args through, e.g.
#
#   scripts/submit_024efg.sh <regime> --dependency=afterok:<024d job id>
#   YEARS="2020 2021" scripts/submit_024efg.sh bottom  # restrict the year set
#   MEMBERS="024e 0.1 3 0 0 1.0 0.0 750" scripts/submit_024efg.sh bottom
#                                    # an ad-hoc member table instead of the default
#   LIST_ONLY=1 bash scripts/024efg_ReduceAll_job.sh bottom  # print the cells
#
# regime: surface_stokes, bottom or bottom_ub49, one job per regime.
#
# The allocation-level exclusion is deliberately NOT repeated as a step-level
# `srun --exclude`: that made SLURM serialise the steps ("step creation
# temporarily disabled ... Requested nodes are busy").
#
# 024a_BuildHexKey_job.sh and 024d_BuildBeachingForcing_job.sh must have run
# first for the matching hex_radius / (regime, year) — the reducers refuse a
# sidecar whose sampling parameters (incl. the shoreclass hash) are stale.

set -euo pipefail

cd "${SLURM_SUBMIT_DIR:-$PWD}"

output_root=/gxfs_work/geomar/smomw122/2025_fucus_dispersal_outputs
regime=${1:?usage: 024efg_ReduceAll_job.sh <regime>}
hex_radius=6000
# Reduction window (d) over the sidecar obs axis, one value for all three
# reducers; must be <= the sidecars' window_days (220).
max_age_days=180
logdir=${output_root}/logs/024efg
mkdir -p "${logdir}/executed"

# Drop any CPU-bind mask inherited from an outer allocation; otherwise the
# concurrent srun steps below fail with "CPU binding outside of job step
# allocation". --exact sets each step's own binding.
unset SLURM_CPU_BIND SLURM_CPU_BIND_LIST SLURM_CPU_BIND_TYPE SLURM_CPU_BIND_VERBOSE

# --- the rate-model members, spelled out ---------------------------------
#
# One line per (reducer, member): "reducer w_c tau_strong_h tau_calm_d delta
# trap_flat trap_wall band_m". tau_calm 0 means "no background rate" and tags as
# `tcinf` — that is how the notebooks spell an infinite calm timescale, there
# is no inf sentinel. The member tag is rebuilt below exactly as the notebooks
# build it, so an executed notebook and the parquet it wrote match by eye.
#
# Every member sits on the production band, band_m 750 (the first 500 m
# raster ring, docs/beaching.md), for every regime:
# 024e: the production point (step, w_c 0.10, tau_strong 3 h, tau_calm inf,
# trap 1.0/0.0), the substrate-inert point and 2 intermediate trap members,
# and 10 wave-axis members at the inert trap weights.
# 024f: the production point, the same 3 trap members and 3 wave members.
# 024g: the production point and the same 3 trap members.
# Plus, per reducer, the production point at band_m 2000: the one band
# sensitivity member (tag without `_b`).
# $MEMBERS in the environment replaces the whole table (same columns).
DEFAULT_MEMBERS=$(cat <<'TABLE'
024e 0.1   3  0   0    1.0 0.0  750
024e 0.1   3  0   0    1.0 0.25 750
024e 0.1   3  0   0    1.0 0.5  750
024e 0.1   3  0   0    1.0 1.0  750
024e 0.05  3  365 0    1.0 1.0  750
024e 0.05  3  0   0    1.0 1.0  750
024e 0.075 3  365 0    1.0 1.0  750
024e 0.075 3  0   0    1.0 1.0  750
024e 0.15  3  365 0    1.0 1.0  750
024e 0.15  3  0   0    1.0 1.0  750
024e 0.1   12 0   0    1.0 1.0  750
024e 0.1   1  0   0    1.0 1.0  750
024e 0.1   3  365 0    1.0 1.0  750
024e 0.1   3  0   0.02 1.0 1.0  750
024e 0.1   3  0   0    1.0 0.0  2000
024f 0.1   3  0   0    1.0 0.0  750
024f 0.1   3  0   0    1.0 0.25 750
024f 0.1   3  0   0    1.0 0.5  750
024f 0.1   3  0   0    1.0 1.0  750
024f 0.075 3  0   0    1.0 1.0  750
024f 0.15  3  0   0    1.0 1.0  750
024f 0.1   3  365 0    1.0 1.0  750
024f 0.1   3  0   0    1.0 0.0  2000
024g 0.1   3  0   0    1.0 0.0  750
024g 0.1   3  0   0    1.0 0.25 750
024g 0.1   3  0   0    1.0 0.5  750
024g 0.1   3  0   0    1.0 1.0  750
024g 0.1   3  0   0    1.0 0.0  2000
TABLE
)
MEMBERS=${MEMBERS:-${DEFAULT_MEMBERS}}

# Blacklisted nodes (see scripts/node-blacklist.txt), for the provenance line.
exclude=$(sed "s/#.*//" scripts/node-blacklist.txt | tr -d "[:blank:]" \
          | grep -v "^$" | paste -sd,)

export output_root regime hex_radius logdir exclude
export max_age_days

# awk's %g is printf's %g is Python's :g, so this reproduces the notebook's
# member tag character for character.
fmt_g() { awk -v x="$1" 'BEGIN { printf "%g", x }'; }
export -f fmt_g

member_tag() {
    local w_c=$1 ts=$2 tc=$3 delta=$4 tf=$5 tw=$6 band=$7 m
    m="step_wc$(fmt_g "${w_c}")_ts$(fmt_g "${ts}")"
    m="${m}_tc$(awk -v x="${tc}" 'BEGIN { if (x > 0) printf "%g", x; else printf "inf" }')"
    awk -v x="${delta}" 'BEGIN { exit !(x > 0) }' && m="${m}_d$(fmt_g "${delta}")"
    # Only a shore-type-sensitive member carries the trap weights.
    if awk -v a="${tf}" -v b="${tw}" 'BEGIN { exit !(a != 1.0 || b != 1.0) }'; then
        m="${m}_tf$(fmt_g "${tf}")_tw$(fmt_g "${tw}")"
    fi
    # Only a non-default band carries its width.
    awk -v x="${band}" 'BEGIN { exit !(x != 2000) }' && m="${m}_b$(fmt_g "${band}")"
    echo "${m//./p}"
}
export -f member_tag

run_one() {
    reducer=$1 w_c=$2 ts=$3 tc=$4 delta=$5 tf=$6 tw=$7 band_m=$8 year=$9 month=${10}
    t0=${SECONDS}
    tag=$(member_tag "${w_c}" "${ts}" "${tc}" "${delta}" "${tf}" "${tw}" "${band_m}")
    ms=$(printf "m%02d" "${month}")

    case "${reducer}" in
        024e) nb=notebooks/024e_BuildBeaching.ipynb ;;
        024f) nb=notebooks/024f_BuildSurvivalOccupancy.ipynb ;;
        024g) nb=notebooks/024g_BuildSurvivalConnectivity.ipynb ;;
        *)    echo "FAIL ${reducer} ? ${year} ${month} (unknown reducer)"; return 0 ;;
    esac

    # Per-task Jupyter runtime dir. jupyter_client reserves five ZMQ ports by
    # binding to port 0 and closing them; the kernel re-binds moments later and
    # a concurrent kernel on the same host can steal one in that window. The
    # private dir keeps connection files off GPFS; the 3-attempt retry below is
    # what actually covers the race (port names carry UUIDs).
    rt="${SLURM_TMPDIR:-${TMPDIR:-/tmp}}/jupyter-runtime-${reducer}-${tag}-${year}-${ms}"
    mkdir -p "${rt}"
    rc=1
    for attempt in 1 2 3; do
        srun -n1 -N1 --exact --no-kill \
            --cpus-per-task="${SLURM_CPUS_PER_TASK}" \
            --mem-per-cpu="${SLURM_MEM_PER_CPU}M" \
            --job-name="${reducer}_${tag}" \
            env OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK}" \
                MKL_NUM_THREADS="${SLURM_CPUS_PER_TASK}" \
                OPENBLAS_NUM_THREADS="${SLURM_CPUS_PER_TASK}" \
                NUMEXPR_NUM_THREADS="${SLURM_CPUS_PER_TASK}" \
                JUPYTER_RUNTIME_DIR="${rt}" \
            pixi run papermill --cwd notebooks/ \
                "${nb}" \
                "${logdir}/executed/${reducer}_${regime}_${year}_${ms}_${tag}_r${hex_radius}m.ipynb" \
                -p output_root "${output_root}" \
                -r regime "${regime}" \
                -p release_year "${year}" \
                -p release_month "${month}" \
                -p hex_radius "${hex_radius}" \
                -p w_c "${w_c}" \
                -p tau_strong_hours "${ts}" \
                -p tau_calm_days "${tc}" \
                -p delta "${delta}" \
                -p trap_flat "${tf}" \
                -p trap_wall "${tw}" \
                -p band_m "${band_m}" \
                -p max_age_days "${max_age_days}" \
                -k python && { rc=0; break; }
        rc=$?
        echo "attempt ${attempt} failed (rc=${rc}) ${reducer} ${tag} ${year} ${month}" >&2
        sleep $(( RANDOM % 10 + 1 ))
    done
    if [ ${rc} -eq 0 ]; then
        echo "OK ${reducer} ${tag} ${year} ${month} $(( SECONDS - t0 ))"
    else
        echo "FAIL ${reducer} ${tag} ${year} ${month}"
    fi
    return 0
}
export -f run_one

# "<year> <month>" per cell: the distinct release months that have a
# BeachingForcing sidecar on disk for this regime. The year set is not a
# literal -- it is whatever 024d has written, so a release year joins the grid
# as soon as its sidecars land, and a partial year contributes only the months
# it actually has. $YEARS (space-separated) restricts it; unset takes all.
list_cells() {
    for p in "${output_root}/BeachingForcing/${regime}"/*/*.zarr; do
        [ -d "${p}" ] || continue
        year=$(basename "$(dirname "${p}")")
        [ -z "${YEARS:-}" ] || [[ " ${YEARS} " == *" ${year} "* ]] || continue
        stamp=$(basename "${p}")
        stamp=${stamp#*_BSH_}
        month=${stamp:4:2}
        echo "${year} ${month#0}"
    done | sort -u -k1,1n -k2,2n
}

# "reducer w_c ts tc delta tf tw band_m year month" per line.
list_work() {
    local cells
    cells=$(list_cells)
    while read -r reducer w_c ts tc delta tf tw band; do
        [ -n "${reducer}" ] || continue
        while read -r year month; do
            [ -n "${year}" ] || continue
            echo "${reducer} ${w_c} ${ts} ${tc} ${delta} ${tf} ${tw} ${band} ${year} ${month}"
        done <<< "${cells}"
    done <<< "${MEMBERS}"
}

# Work-list preview, for sizing the allocation (scripts/submit_024efg.sh) or
# eyeballing what a $YEARS selection resolves to.
if [ -n "${LIST_ONLY:-}" ]; then
    list_work
    exit 0
fi

ncells=$(list_cells | wc -l)
njobs=$(list_work | wc -l)
# Provenance header: the store parquets carry git_sha + slurm_job_id (and the
# window, binning and rate-model point) as attrs, and this pins what that job
# was, in the .out next to the OK/FAIL tally.
echo "024efg provenance: git $(git rev-parse HEAD)"
if [ -n "$(git status --porcelain --untracked-files=no)" ]; then
    echo "024efg WARNING: dirty working tree, this run maps to no commit"
fi
echo "024efg slurm: job ${SLURM_JOB_ID}, ntasks ${SLURM_NTASKS}, cpus-per-task"\
     "${SLURM_CPUS_PER_TASK}, mem-per-cpu ${SLURM_MEM_PER_CPU}M, exclude ${exclude:-<none>}"
echo "024efg members:"
echo "${MEMBERS}" | while read -r reducer w_c ts tc delta tf tw band; do
    [ -n "${reducer}" ] && echo "  ${reducer} $(member_tag "${w_c}" "${ts}" "${tc}" "${delta}" "${tf}" "${tw}" "${band}")"
done
echo "024efg: ${njobs} cells (${ncells} (year, month) cells per member)," \
     "${SLURM_NTASKS} concurrent, regime=${regime}, hex_radius=${hex_radius},"\
     "max_age_days=${max_age_days},"\
     "years $(list_cells | cut -d' ' -f1 | uniq | paste -sd,), logs -> ${logdir}"

# `set -e` must not kill the driver when a task exhausts its retries; run_one
# already swallows its own status and reports FAIL, and the tally below is the
# authoritative exit code.
set +e
list_work | xargs -P "${SLURM_NTASKS}" -L1 bash -c 'run_one "$@"' _ \
    | tee "${logdir}/${SLURM_JOB_NAME}_${SLURM_JOB_ID}.tally"
set -e

tally=${logdir}/${SLURM_JOB_NAME}_${SLURM_JOB_ID}.tally
nok=$(grep -c '^OK ' "${tally}" || true)
nfail=$(grep -c '^FAIL ' "${tally}" || true)
echo "024efg done: ${nok} OK, ${nfail} FAIL of ${njobs}"
grep '^FAIL ' "${tally}" | sed 's/^FAIL //' || true

jobinfo || true
[ "${nfail}" -eq 0 ]
