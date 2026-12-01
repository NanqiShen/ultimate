#!/usr/bin/env bash
#SBATCH --job-name=ult_order_rehearsal
#SBATCH --account=xielab
#SBATCH --partition=compute_pro
#SBATCH --qos=normal
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err

set -euo pipefail
ROOT="${ULTIMATE_ROOT:-${SLURM_SUBMIT_DIR:?Submit from the Ultimate checkout}}"
export ULTIMATE_RUNTIME_ROOT="${ULTIMATE_RUNTIME_ROOT:-$(dirname "$ROOT")/ultimate_runtime}"
export ULTIMATE_ENV_ROOT="${ULTIMATE_ENV_ROOT:-$ULTIMATE_RUNTIME_ROOT/envs}"
export PYTHONPATH="$ROOT/src${PYTHONPATH:+:$PYTHONPATH}"
export MPLBACKEND=Agg PYTHONOPTIMIZE=0
OUT="$ULTIMATE_RUNTIME_ROOT/validations/order_rehearsal_$(date -u +%Y%m%dT%H%M%SZ)_${SLURM_JOB_ID:?Use Slurm}"
mkdir "$OUT"
echo "$OUT"
"$ULTIMATE_ENV_ROOT/ultimate-scrna/bin/python" "$ROOT/scripts/xielab_order_rehearsal.py" "$OUT" "$@"
