#!/usr/bin/env bash
#SBATCH --job-name=ult_scrna_activity
#SBATCH --account=xielab
#SBATCH --partition=compute_pro
#SBATCH --qos=normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=01:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err

set -euo pipefail
root="${ULTIMATE_ROOT:-${SLURM_SUBMIT_DIR:?Submit from the Ultimate checkout}}"
export ULTIMATE_RUNTIME_ROOT="${ULTIMATE_RUNTIME_ROOT:-$(dirname "$root")/ultimate_runtime}"
export ULTIMATE_ENV_ROOT="${ULTIMATE_ENV_ROOT:-$ULTIMATE_RUNTIME_ROOT/envs}"
export PYTHONPATH="$root/src${PYTHONPATH:+:$PYTHONPATH}"
export MPLBACKEND=Agg PYTHONOPTIMIZE=0
out="$ULTIMATE_RUNTIME_ROOT/validations/scrna_comm_activity_$(date -u +%Y%m%dT%H%M%SZ)_${SLURM_JOB_ID:?Use Slurm}"
echo "$out"
"$ULTIMATE_ENV_ROOT/ultimate-scrna/bin/python" "$root/scripts/xielab_scrna_comm_activity.py" "$out" "$@"
