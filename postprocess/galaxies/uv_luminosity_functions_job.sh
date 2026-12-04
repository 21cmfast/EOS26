#!/bin/bash
#PBS -N EOS26_uvlf
#PBS -q hugemem
#PBS -l ncpus=12
#PBS -l mem=300gb
#PBS -l walltime=2:00:00
#PBS -l storage=scratch/qp00+gdata/qp00
#PBS -P qp00

# UV luminosity functions of the whole box and of survey-sized fields
# (postprocess/galaxies/uv_luminosity_functions.py), from the PerturbedHaloCatalogs of galaxy_properties.py.
#
#   qsub postprocess/galaxies/uv_luminosity_functions_job.sh                                   # EOS26
#   qsub -v EOS26_TEMPLATE=EOS26_earlyEoR postprocess/galaxies/uv_luminosity_functions_job.sh
#   qsub -v TEST=1 -q normal -l ncpus=4,mem=32gb,walltime=00:30:00 \
#        postprocess/galaxies/uv_luminosity_functions_job.sh                                   # HII_DIM=200 test
# Output: <cache>/uv_luminosity_functions.npz and <cache>/uv_lf_fields.npz. The last run without the
# fields took 14 min and 164 GB (z = 6, 1.1e9 galaxies); the fields add an estimated ~50 GB.
# Env: EOS26_TEMPLATE (EOS26; the run), TEST (0), EOS26_VERSION (v4.3_post).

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
ARGS=()
LOGDIR="$ROOT/logs"; [[ "$RUN" != EOS26 ]] && LOGDIR="$ROOT/logs/$RUN"
if [[ "${TEST:-0}" == 1 ]]; then
  ARGS+=(--test); LOGDIR="$ROOT/logs/HII_DIM200_reference"
fi
mkdir -p "$LOGDIR"

uv run --no-sync --active --project "$ROOT" postprocess/galaxies/uv_luminosity_functions.py \
    ${ARGS[@]+"${ARGS[@]}"} 2>&1 | tee "$LOGDIR/uv_luminosity_functions_${PBS_JOBID%%.*}.log"
