#!/bin/bash
#PBS -N EOS26_sam_handoff
#PBS -q normal
#PBS -l ncpus=12
#PBS -l mem=48gb
#PBS -l walltime=6:00:00
#PBS -l storage=scratch/qp00+gdata/qp00
#PBS -P qp00

# Lightcone sets for Sam (postprocess/sam_handoff/make_sets.py): density, x_HI and the galaxies with
# M_UV < -16 in columns of 300 cMpc at z = 5-9, cut from the rect lightcones and the PerturbedHaloCatalogs.
#
#   qsub -v ARGS="--sets 0 24 48" postprocess/sam_handoff/make_sets_job.sh
#   qsub -v ARGS="--sets 0 24 48",EOS26_TEMPLATE=EOS26_earlyEoR postprocess/sam_handoff/make_sets_job.sh
# Output: <lightcone dir>/sam_handoff/ (/scratch/qp00/$USER/lightcones/<cache>/sam_handoff/), ~0.5 GB per set.
# Memory ~3 GB + 0.3 GB per set. Env: ARGS, EOS26_TEMPLATE (EOS26), EOS26_VERSION (v4.3_post).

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
uv run --no-sync --active --project "$ROOT" postprocess/sam_handoff/make_sets.py ${ARGS:-} 2>&1 \
  | tee "logs/${EOS26_TEMPLATE:-EOS26}_sam_handoff_${JID}.log"
