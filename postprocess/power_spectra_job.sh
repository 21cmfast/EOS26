#!/bin/bash
#PBS -N EOS26_power_spectra
#PBS -q normal
#PBS -l ncpus=12
#PBS -l mem=96gb
#PBS -l walltime=8:00:00
#PBS -l storage=scratch/qp00+gdata/qp00
#PBS -P qp00

# Power spectra of the 21-cm signal of an EOS26 run (postprocess/power_spectra.py, tuesday's calculate_ps).
#
#   qsub postprocess/power_spectra_job.sh                                         # lightcone, T_b with dv/dr and RSDs
#   qsub -v ARGS="--quantities brightness_temp" postprocess/power_spectra_job.sh  # lightcone, T_b without them
#   qsub -q hugemem -l ncpus=48,mem=1470gb,walltime=12:00:00 \
#        -v ARGS="--coeval --workers 5" postprocess/power_spectra_job.sh         # snapshot boxes, ~230 GB each
# The lightcone runs need ~40 GB (a 382.5 cMpc chunk is 2.3 GB). The snapshot run is resumable.
# Env: ARGS, EOS26_TEMPLATE (EOS26), EOS26_VERSION (v4.3_post).

export PATH="$HOME/.local/bin:$PATH"
cd "$PBS_O_WORKDIR"
set -euo pipefail
ROOT="$(cd "$PBS_O_WORKDIR" && pwd)"
cd "$ROOT"

EOS26_VERSION="${EOS26_VERSION:-v4.3_post}"
source "$ROOT/envs/use.sh" "$EOS26_VERSION"
set -euo pipefail

JID="${PBS_JOBID%%.*}"
mkdir -p logs
# shellcheck disable=SC2086  # ARGS is a list of words
uv run --no-sync --active --project "$ROOT" postprocess/power_spectra.py ${ARGS:-} 2>&1 \
  | tee "logs/power_spectra_${JID}.log"
