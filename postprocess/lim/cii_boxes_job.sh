#!/bin/bash
#PBS -N EOS26_cii_boxes
#PBS -q hugemem
#PBS -l ncpus=16
#PBS -l mem=400gb
#PBS -l walltime=48:00:00
#PBS -l storage=scratch/qp00+gdata/qp00
#PBS -P qp00

# [CII] surface-brightness boxes at the node redshifts (postprocess/lim/cii_boxes.py), for the
# [CII] lightcones; then the lightcones as for any quantity (postprocess/lightcone/README.md).
# Needs tuesday with #139 (main since 14 Dec 2026) in the v4.3_post venv.
#
#   qsub -v ZMIN=7.2,ZMAX=7.2,MODELS=Vallini15 postprocess/lim/cii_boxes_job.sh   # one node (z = 7.24) first
#   qsub postprocess/lim/cii_boxes_job.sh                                         # EOS26, z = 5-15
#   qsub -v ZMAX=10 postprocess/lim/cii_boxes_job.sh          # split the nodes between jobs: up to
#   qsub -v ZMIN=10.1 postprocess/lim/cii_boxes_job.sh        #   z = 10.09 (the first node above 10), then above
#   qsub -v EOS26_TEMPLATE=EOS26_earlyEoR postprocess/lim/cii_boxes_job.sh
#   qsub -v TEST=1 -q normal -l ncpus=4,mem=16gb,walltime=02:00:00 postprocess/lim/cii_boxes_job.sh
#
# Resubmit the same job to resume: complete boxes are skipped.
# Memory (estimate at z = 5, not measured): the initial conditions read by tuesday for each box
# ~100 GB, the previous TsBox and IonizedBox 40 GB, the halos ~120 GB, the sub-sampler grids
# ~0.1 TB at their peak: ~0.3 TB. Time (estimate from a 86^3 box, not measured at 1500^3):
# 1-2 h per box, two boxes (models) per node redshift, 51 node redshifts up to z = 15.
# Output: 13.5 GB per box, ~1.4 TB for two models, in eos_lightcones.boxes_dir (scratch).
# Env: EOS26_TEMPLATE (EOS26; the run), TEST (0), MODELS (cii_boxes.MODELS; separated by +),
#      ZMIN, ZMAX (cii_boxes.ZMAX), CLOBBER (0), EOS26_BOXES_DIR (output root),
#      EOS26_VERSION (v4.3_post), EOS26_RUN_THREADS (default: ncpus; does not change the result).

export PATH="$HOME/.local/bin:$PATH"
cd "$PBS_O_WORKDIR"
set -euo pipefail
ROOT="$(cd "$PBS_O_WORKDIR" && pwd)"
cd "$ROOT"

EOS26_VERSION="${EOS26_VERSION:-v4.3_post}"
source "$ROOT/envs/use.sh" "$EOS26_VERSION"
set -euo pipefail

RUN="${EOS26_TEMPLATE:-EOS26}"
export EOS26_TEMPLATE="$RUN"
JID="${PBS_JOBID%%.*}"
# N_THREADS = 16 is in the cache hash: the threads are changed at run time only
# (run_scripts/sim_steps.py), as for the coevals
RUN_THREADS="${EOS26_RUN_THREADS:-${PBS_NCPUS:-16}}"
export EOS26_RUN_THREADS="$RUN_THREADS" OMP_NUM_THREADS="$RUN_THREADS" OMP_DYNAMIC=FALSE
unset OMP_PROC_BIND OMP_PLACES

ARGS=()
# shellcheck disable=SC2206  # model names have no spaces
[[ -n "${MODELS:-}" ]] && ARGS+=(--models ${MODELS//+/ })
[[ -n "${ZMIN:-}" ]] && ARGS+=(--zmin "$ZMIN")
[[ -n "${ZMAX:-}" ]] && ARGS+=(--zmax "$ZMAX")
[[ "${CLOBBER:-0}" == 1 ]] && ARGS+=(--clobber)
LOGDIR="$ROOT/logs"; [[ "$RUN" != EOS26 ]] && LOGDIR="$ROOT/logs/$RUN"
TAG="${RUN}_cii_boxes"
if [[ "${TEST:-0}" == 1 ]]; then
  ARGS+=(--test); TAG="${RUN}_test_cii_boxes"; LOGDIR="$ROOT/logs/HII_DIM200_reference"
fi
mkdir -p "$LOGDIR"

uv run --no-sync --active --project "$ROOT" postprocess/lim/cii_boxes.py \
    ${ARGS[@]+"${ARGS[@]}"} --log-file "$LOGDIR/${TAG}_${JID}.log"
