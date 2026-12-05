#!/usr/bin/env bash
#SBATCH --job-name=ult_cache_multiomics
#SBATCH --account=xielab
#SBATCH --partition=compute_pro
#SBATCH --qos=normal
#SBATCH --nodelist=node70
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=00:30:00
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
set -euo pipefail
root="${ULTIMATE_ROOT:-${SLURM_SUBMIT_DIR:?Submit from the Ultimate checkout}}"
runtime="${ULTIMATE_RUNTIME_ROOT:-$(dirname "$root")/ultimate_runtime}"
envs="${ULTIMATE_ENV_ROOT:-$runtime/envs}"
exec "$envs/ultimate-scrna/bin/python" "$root/scripts/cache_public_multiomics.py" "$runtime/cache/public_data" "$@"
