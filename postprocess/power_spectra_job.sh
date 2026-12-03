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
#   qsub -v ARGS="--depth-mhz 10" postprocess/power_spectra_job.sh          # lightcone in 10 MHz bands (released)
#   qsub -v ARGS="--quantities brightness_temp --depth-mhz 10" postprocess/power_spectra_job.sh   # no velocity terms
#   qsub postprocess/power_spectra_job.sh                                    # lightcone in 382.5 cMpc chunks
#   qsub -v ARGS="--raw-lightcone plots/EOS21/Lightcones --box 1500 --depth-mhz 10" postprocess/power_spectra_job.sh
#   qsub -q hugemem -l ncpus=48,mem=1470gb,walltime=16:00:00 \
#        -v ARGS="--coeval --workers 4" postprocess/power_spectra_job.sh    # snapshots with dv/dr (released)
# Add EOS26_TEMPLATE=EOS26_earlyEoR to -v for the early-EoR model. The lightcone runs need ~40 GB; the snapshot
# run ~250 GB per worker and is resumable.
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
