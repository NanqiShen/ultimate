#!/usr/bin/env bash
#SBATCH --job-name=ult_nonrna_bulk
#SBATCH --account=xielab
#SBATCH --partition=compute_pro
#SBATCH --qos=normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=12G
#SBATCH --time=00:25:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
set -euo pipefail

root="${ULTIMATE_ROOT:-${SLURM_SUBMIT_DIR:?Submit from the Ultimate checkout}}"
export ULTIMATE_RUNTIME_ROOT="${ULTIMATE_RUNTIME_ROOT:-$(dirname "$root")/ultimate_runtime}"
export ULTIMATE_ENV_ROOT="${ULTIMATE_ENV_ROOT:-$ULTIMATE_RUNTIME_ROOT/envs}"
export PYTHONPATH="$root/src${PYTHONPATH:+:$PYTHONPATH}"
export MPLBACKEND=Agg PYTHONOPTIMIZE=0
case_name="${1:?Pass proteomics, methylation, wgcna or negative}"
out="$ULTIMATE_RUNTIME_ROOT/validations/nonrna_${case_name}_$SLURM_JOB_ID"
echo "$out"
exec "$ULTIMATE_ENV_ROOT/ultimate-core/bin/python" "$root/scripts/xielab_nonrna_bulk.py" "$out" --case "$case_name"
