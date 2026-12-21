#!/bin/bash
#PBS -N EOS26_compress
#PBS -q normal
#PBS -l ncpus=24
#PBS -l mem=96gb
#PBS -l walltime=24:00:00
#PBS -l storage=scratch/qp00+gdata/qp00
#PBS -P qp00

# Compress the coeval files of a run in its cache, losslessly (run_scripts/compress_coevals.py):
# ~18.6 -> ~11.1 TB per run (expected). Run it once all products that read the coevals are
# made: they read the compressed files too, about twice as slowly.
#
#   qsub -v EOS26_TEMPLATE=EOS26_earlyEoR,DRY_RUN=1 -l walltime=01:00:00 pbs_scripts/compress_coevals_job.sh
#   qsub -v EOS26_TEMPLATE=EOS26_earlyEoR pbs_scripts/compress_coevals_job.sh
#   qsub -v TEST=1 pbs_scripts/compress_coevals_job.sh          # the HII_DIM=200 test cache
#
# Resubmit the same job to resume: compressed files are skipped.
# Env: EOS26_TEMPLATE (EOS26; the run), TEST (0), DRY_RUN (0), EOS26_VERSION (v4.3_post).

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
export OMP_NUM_THREADS=1

ARGS=(--workers "${PBS_NCPUS:-1}")
[[ "${DRY_RUN:-0}" == 1 ]] && ARGS+=(--dry-run)
LOGDIR="$ROOT/logs"; [[ "$RUN" != EOS26 ]] && LOGDIR="$ROOT/logs/$RUN"
TAG="${RUN}_compress"
if [[ "${TEST:-0}" == 1 ]]; then
  ARGS+=(--test); TAG="${RUN}_test_compress"; LOGDIR="$ROOT/logs/HII_DIM200_reference"
fi
mkdir -p "$LOGDIR"

uv run --no-sync --active --project "$ROOT" run_scripts/compress_coevals.py \
    "${ARGS[@]}" --log-file "$LOGDIR/${TAG}_${JID}.log"
