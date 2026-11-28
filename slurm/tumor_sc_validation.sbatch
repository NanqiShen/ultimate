#!/usr/bin/env bash
#SBATCH --job-name=ult_tumor_sc
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=04:00:00

set -euo pipefail

PROJECT_ROOT="${ULTIMATE_ROOT:-${SLURM_SUBMIT_DIR:-$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)}}"
if [[ ! -f "$PROJECT_ROOT/pyproject.toml" || ! -d "$PROJECT_ROOT/src/ultimate" ]]; then
  echo "Set ULTIMATE_ROOT to the Ultimate checkout, or submit from its root." >&2
  exit 2
fi
export ULTIMATE_ROOT="$PROJECT_ROOT"
SCRNA_ENV="${ULTIMATE_SCRNA_ENV:-$PROJECT_ROOT/.conda/envs/ultimate-scrna}"
SCRNA_FALLBACK_ENV="${ULTIMATE_SCRNA_FALLBACK_ENV:-${ULTIMATE_EXTERNAL_ROOT:-$PROJECT_ROOT/external}/singlecell_workbench/.conda/envs/scw-py311}"
# Runtime artefacts live beside the code root on shared deployments; fall back to
# an in-checkout environment only when no runtime environment exists.
RUNTIME_ROOT="${ULTIMATE_RUNTIME_ROOT:-$(dirname -- "$PROJECT_ROOT")/ultimate_runtime}"
export ULTIMATE_RUNTIME_ROOT="$RUNTIME_ROOT"
if [[ -n "${ULTIMATE_CORE_ENV:-}" ]]; then
  CORE_ENV="$ULTIMATE_CORE_ENV"
else
  CORE_ENV=""
  for candidate in \
    "$RUNTIME_ROOT/envs/ultimate-core" \
    "$PROJECT_ROOT/.venv" \
    "$PROJECT_ROOT/.conda/envs/ultimate-core"
  do
    if [[ -x "$candidate/bin/python" ]]; then
      CORE_ENV="$candidate"
      break
    fi
  done
  if [[ -z "$CORE_ENV" ]]; then
    echo "No Ultimate core environment found. Build it with: sbatch slurm/xielab_setup_runtime_envs.sbatch" >&2
    exit 2
  fi
fi
INPUT_H5AD="${ULTIMATE_TUMOR_SC_INPUT:-$PROJECT_ROOT/validations/slurm_scrna_nsclc_lambrechts/objects/nsclc_scrna_validated.h5ad}"
RAW_INPUT_H5AD="${ULTIMATE_TUMOR_SC_RAW_INPUT:-${ULTIMATE_EXTERNAL_ROOT:-$PROJECT_ROOT/external}/nsclc_virtual_sc/02_processed_scRNA/Lambrechts_all_harmonized.h5ad}"
OUT_DIR="${ULTIMATE_TUMOR_SC_OUT:-$PROJECT_ROOT/validations/slurm_tumor_sc_nsclc}"
RSCRIPT="${ULTIMATE_TUMOR_SC_RSCRIPT:-}"
if [[ -z "$RSCRIPT" ]]; then
  ENV_ROOT="${ULTIMATE_ENV_ROOT:-$RUNTIME_ROOT/envs}"
  for candidate in \
    "$ENV_ROOT/ultimate-scrna-r/bin/Rscript" \
    "$PROJECT_ROOT/.conda/envs/ultimate-scrna-r/bin/Rscript" \
    "$ENV_ROOT/ultimate-bio-r/bin/Rscript"
  do
    if [[ -x "$candidate" ]]; then
      RSCRIPT="$candidate"
      break
    fi
  done
fi
RSCRIPT="${RSCRIPT:-$RUNTIME_ROOT/envs/ultimate-scrna-r/bin/Rscript}"
RUN_COPYKAT="${ULTIMATE_TUMOR_SC_RUN_COPYKAT:-1}"
RUN_INFERCNV="${ULTIMATE_TUMOR_SC_RUN_INFERCNV:-1}"
APPROVE_FULL_CNV="${ULTIMATE_TUMOR_SC_APPROVE_FULL_CNV:-0}"
COPYKAT_MAX_CELLS="${ULTIMATE_TUMOR_SC_COPYKAT_MAX_CELLS:-500}"
COPYKAT_MAX_GENES="${ULTIMATE_TUMOR_SC_COPYKAT_MAX_GENES:-6000}"
GENE_ORDER_REF="${ULTIMATE_TUMOR_SC_GENE_ORDER_REF:-${ULTIMATE_EXTERNAL_ROOT:-$PROJECT_ROOT/external}/nsclc_virtual_sc/02_processed_scRNA/Lambrechts_all_harmonized.h5ad}"

mkdir -p "$PROJECT_ROOT/logs" "$PROJECT_ROOT/validations" "$PROJECT_ROOT/audits" "$PROJECT_ROOT/reports/validation_index"

if [[ -x "$SCRNA_ENV/bin/python" ]]; then
  PYTHON_BIN="$SCRNA_ENV/bin/python"
elif [[ -x "$SCRNA_FALLBACK_ENV/bin/python" ]]; then
  PYTHON_BIN="$SCRNA_FALLBACK_ENV/bin/python"
else
  PYTHON_BIN=""
fi

if [[ -z "$PYTHON_BIN" ]]; then
  mkdir -p "$OUT_DIR/reports"
  "$CORE_ENV/bin/python" - "$OUT_DIR" <<'PY'
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

out = Path(sys.argv[1])
manifest = {
    "generated_at": datetime.now(timezone.utc).isoformat(),
    "output_dir": str(out),
    "status": "partial:dependency_required",
    "skip_reason": "未找到 ultimate-scrna 或 singlecell_workbench scRNA Python 环境。",
    "analysis_level": "smoke_backend",
    "is_demo": False,
    "is_stub": True,
    "delivery_allowed": False,
    "validation_evidence_allowed": False,
    "non_delivery_reason": "validation_status_not_ready:dependency_required",
}
(out / "run_manifest.json").write_text(json.dumps(manifest, indent=2, ensure_ascii=False), encoding="utf-8")
(out / "reports" / "report.md").write_text("# tumor_sc 验证跳过\n\n未找到可用 scRNA Python 环境。\n", encoding="utf-8")
PY
  exit 0
fi

if [[ ! -s "$INPUT_H5AD" ]]; then
  INPUT_H5AD="$RAW_INPUT_H5AD"
fi

COPYKAT_ARG=()
INFERCNV_ARG=()
APPROVAL_ARG=()
GENE_ORDER_ARG=()
if [[ "$RUN_COPYKAT" == "1" || "$RUN_COPYKAT" == "true" ]]; then
  COPYKAT_ARG=(--run-copykat)
fi
if [[ "$RUN_INFERCNV" == "1" || "$RUN_INFERCNV" == "true" ]]; then
  INFERCNV_ARG=(--run-infercnv)
fi
if [[ "$APPROVE_FULL_CNV" == "1" || "$APPROVE_FULL_CNV" == "true" ]]; then
  APPROVAL_ARG=(--approve-full-cnv-backend)
fi
if [[ -s "$GENE_ORDER_REF" ]]; then
  GENE_ORDER_ARG=(--gene-order-reference-h5ad "$GENE_ORDER_REF")
fi

"$PYTHON_BIN" "$PROJECT_ROOT/01_tools/validate_tumor_sc_nsclc.py" \
  --input-h5ad "$INPUT_H5AD" \
  --output-dir "$OUT_DIR" \
  --max-cells "${ULTIMATE_TUMOR_SC_MAX_CELLS:-6000}" \
  --rscript "$RSCRIPT" \
  --copykat-max-cells "$COPYKAT_MAX_CELLS" \
  --copykat-max-genes "$COPYKAT_MAX_GENES" \
  --infercnv-max-cells "${ULTIMATE_TUMOR_SC_INFERCNV_MAX_CELLS:-$COPYKAT_MAX_CELLS}" \
  --infercnv-max-genes "${ULTIMATE_TUMOR_SC_INFERCNV_MAX_GENES:-$COPYKAT_MAX_GENES}" \
  --ncores "${SLURM_CPUS_PER_TASK:-1}" \
  "${COPYKAT_ARG[@]}" \
  "${INFERCNV_ARG[@]}" \
  "${APPROVAL_ARG[@]}" \
  "${GENE_ORDER_ARG[@]}"

PYTHONPATH="$PROJECT_ROOT/src" "$CORE_ENV/bin/python" -m ultimate.cli validation-index \
  --root "$PROJECT_ROOT" \
  --output-dir "$PROJECT_ROOT/reports/validation_index"

PYTHONPATH="$PROJECT_ROOT/src" "$CORE_ENV/bin/python" -m ultimate.cli audit-production \
  --root "$PROJECT_ROOT" \
  --output-dir "$PROJECT_ROOT/audits/production_readiness_latest"
