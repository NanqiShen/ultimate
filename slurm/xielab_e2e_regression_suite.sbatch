#!/usr/bin/env bash
#SBATCH --job-name=ult_xielab_e2e
#SBATCH --output=%x_%j.out
#SBATCH --error=%x_%j.err
#SBATCH --account=xielab
#SBATCH --partition=compute_pro
#SBATCH --qos=normal
#SBATCH --cpus-per-task=16
#SBATCH --mem=96G
#SBATCH --time=24:00:00

# XieLab end-to-end regression suite (public data, real engines).
#
# Runs entirely under $ULTIMATE_RUNTIME_ROOT/validations/xielab_e2e_<timestamp>/
# and produces a Chinese acceptance report. This script is NEVER auto-submitted;
# an operator reviews it and runs `sbatch` manually.
#
# Stages:
#   1. ultimate doctor (core + per-modality diagnostics)
#   2. bulk RNA-seq : real count matrix -> R DESeq2/edgeR -> local GMT enrichment
#                     -> customer-package -> delivery-check
#   3. scRNA-seq    : healthy donor PBMC cache or synthetic fallback -> full-gene retention -> CellTypist
#                     -> multi-sample/paired edgeR pseudobulk DE -> batch correction smoke
#   4. proteomics / clinical survival : real limma + real KM/Cox + report.html render check
#   5. refresh validation-index and audit-production
#   6. Salmon quant -> tximport -> DESeq2_tximport -> fgsea
#   7. CopyKAT + inferCNV -> heatmap and fractional-count rejection
#   8. Visium H&E, ATAC fragments QC, and paired Multiome cis linkage
#   9. Synthetic clinical prognosis, single-gene reporting and independent cohort validation
#
# Raw FASTQ/data under /dshare/xielab/rawdata is strictly read-only; nothing here
# ever writes there, and no proxy or network download is configured.

set -euo pipefail

PROJECT_ROOT="${ULTIMATE_ROOT:-${SLURM_SUBMIT_DIR:-$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)}}"
if [[ ! -f "$PROJECT_ROOT/pyproject.toml" ]]; then
  echo "Set ULTIMATE_ROOT to the Ultimate checkout, or submit from its root." >&2
  exit 2
fi
RUNTIME_ROOT="${ULTIMATE_RUNTIME_ROOT:-$(dirname -- "$PROJECT_ROOT")/ultimate_runtime}"
export ULTIMATE_RUNTIME_ROOT="$RUNTIME_ROOT"
ENV_ROOT="${ULTIMATE_ENV_ROOT:-$RUNTIME_ROOT/envs}"
export ULTIMATE_ENV_ROOT="$ENV_ROOT"
CORE_ENV="${ULTIMATE_CORE_ENV:-$ENV_ROOT/ultimate-core}"
BIO_R_ENV="${ULTIMATE_BIO_R_ENV:-$ENV_ROOT/ultimate-bio-r}"
SCRN_ENV="${ULTIMATE_SCRNA_ENV:-$ENV_ROOT/ultimate-scrna}"
REFERENCE_ROOT="${ULTIMATE_REFERENCE_ROOT:-$RUNTIME_ROOT/cache}"

THREADS="${SLURM_CPUS_PER_TASK:-16}"
export ULTIMATE_THREADS="$THREADS"
export OMP_NUM_THREADS="$THREADS"
export MKL_NUM_THREADS="$THREADS"
export PYTHONOPTIMIZE=0

STAMP="${ULTIMATE_E2E_STAMP:-$(date -u +%Y%m%dT%H%M%SZ)}"
E2E_DIR="$RUNTIME_ROOT/validations/xielab_e2e_${STAMP}"
WORK="$E2E_DIR/work"
LOGS="$E2E_DIR/logs"
REPORT="$E2E_DIR/xielab_e2e_report.md"
mkdir -p "$E2E_DIR" "$WORK" "$LOGS"

echo "[xielab_e2e] project_root=$PROJECT_ROOT"
echo "[xielab_e2e] runtime_root=$RUNTIME_ROOT"
echo "[xielab_e2e] e2e_dir=$E2E_DIR threads=$THREADS"

if [[ ! -x "$CORE_ENV/bin/python" ]]; then
  echo "[xielab_e2e] core env missing: $CORE_ENV" >&2
  echo "Build it first: sbatch slurm/xielab_setup_runtime_envs.sbatch core scrna bio-r" >&2
  exit 2
fi
export PYTHONPATH="$PROJECT_ROOT/src${PYTHONPATH:+:$PYTHONPATH}"
export PATH="$CORE_ENV/bin:$PATH"
PY="$CORE_ENV/bin/python"
ULTIMATE_BIN="$CORE_ENV/bin/ultimate"
[[ -x "$ULTIMATE_BIN" ]] || ULTIMATE_BIN="$($PY -c 'import sys;print(sys.executable.replace("python","ultimate"))' 2>/dev/null || echo ultimate)"

RESULTS="$E2E_DIR/stage_results.tsv"
printf 'stage\tstatus\tlog\tdetail\n' > "$RESULTS"
record() { printf '%s\t%s\t%s\t%s\n' "$1" "$2" "$3" "${4:-}" >> "$RESULTS"; }

# ---------------------------------------------------------------- stage 1
echo "[xielab_e2e] stage 1: doctor"
if "$ULTIMATE_BIN" doctor > "$LOGS/01_doctor.json" 2>&1; then
  record "01_doctor" "ready" "$LOGS/01_doctor.json" ""
else
  record "01_doctor" "failed" "$LOGS/01_doctor.json" "doctor returned non-zero"
fi
for modality in rnaseq scrna proteomics clinical_assoc; do
  if "$ULTIMATE_BIN" doctor --module "$modality" > "$LOGS/01_doctor_${modality}.json" 2>&1; then
    record "01_doctor_${modality}" "ready" "$LOGS/01_doctor_${modality}.json" ""
  else
    record "01_doctor_${modality}" "failed" "$LOGS/01_doctor_${modality}.json" "module doctor non-zero"
  fi
done

# ---------------------------------------------------------------- stage 2
echo "[xielab_e2e] stage 2: bulk RNA-seq (DESeq2/edgeR + local GMT + customer delivery)"
BULK_DIR="$WORK/bulk_rnaseq"
mkdir -p "$BULK_DIR/config"
# Real public count matrix: prefer an operator-provided GEO airway/SEQC matrix.
PUBLIC_BULK="${ULTIMATE_E2E_BULK_MATRIX:-$REFERENCE_ROOT/public_data/rnaseq_airway/counts.tsv}"
BULK_SHEET="${ULTIMATE_E2E_BULK_SAMPLESHEET:-$WORK/bulk_rnaseq/samplesheet.tsv}"
if [[ ! -f "$BULK_SHEET" && -f "$(dirname -- "$PUBLIC_BULK")/samplesheet.tsv" ]]; then
  BULK_SHEET="$(dirname -- "$PUBLIC_BULK")/samplesheet.tsv"
fi
DEFAULT_GMT="$REFERENCE_ROOT/msigdb/h.all.v7.5.1.symbols.gmt"
if [[ ! -f "$DEFAULT_GMT" && -f "$REFERENCE_ROOT/public_data/msigdb/h.all.v7.5.1.symbols.gmt" ]]; then
  DEFAULT_GMT="$REFERENCE_ROOT/public_data/msigdb/h.all.v7.5.1.symbols.gmt"
fi
GMT_PATH="${ULTIMATE_E2E_GMT:-$DEFAULT_GMT}"
if [[ -f "$PUBLIC_BULK" ]]; then
  cat > "$BULK_DIR/config/project.yaml" <<YAML
project:
  name: xielab_e2e_bulk
  organism: human
  output_dir: $BULK_DIR/runs/bulk
  run_mode: interactive
  is_demo: false
samples:
  samplesheet: $BULK_SHEET
design:
  condition_column: condition
  control: control
  case: treated
resources:
  msigdb: $GMT_PATH
modules:
  rnaseq:
    enabled: true
    preset: publication
    analysis_level: validated_backend
    input_matrix: $PUBLIC_BULK
    samplesheet: $BULK_SHEET
    backends: {de: deseq2_edger}
YAML
  if [[ ! -f "$BULK_SHEET" ]]; then
    echo "[xielab_e2e] samplesheet missing: $BULK_SHEET (column: sample_id, condition)" >&2
    record "02_bulk_rnaseq" "blocked" "$LOGS/02_bulk.log" "missing_samplesheet"
  fi
  if [[ -f "$BULK_SHEET" ]]; then
    if "$ULTIMATE_BIN" run --config "$BULK_DIR/config/project.yaml" --threads "$THREADS" > "$LOGS/02_bulk.log" 2>&1; then
      RUN_DIR="$BULK_DIR/runs/bulk"
      record "02_bulk_run" "ready" "$LOGS/02_bulk.log" "$RUN_DIR"
      "$ULTIMATE_BIN" customer-package --run-dir "$RUN_DIR" > "$LOGS/02_bulk_customer.log" 2>&1 \
        && record "02_bulk_customer_package" "ready" "$LOGS/02_bulk_customer.log" "" \
        || record "02_bulk_customer_package" "failed" "$LOGS/02_bulk_customer.log" "customer-package non-zero"
      if "$ULTIMATE_BIN" delivery-check --run-dir "$RUN_DIR" > "$LOGS/02_bulk_delivery.json" 2> "$LOGS/02_bulk_delivery.err"; then
        record "02_bulk_delivery_check" "ready" "$LOGS/02_bulk_delivery.json" ""
      elif "$PY" - "$LOGS/02_bulk_delivery.json" <<'PY' 2>/dev/null
import json, sys
from pathlib import Path
d = json.loads(Path(sys.argv[1]).read_text(encoding="utf-8"))
assert d.get("delivery_allowed") is False
PY
      then
        record "02_bulk_delivery_check" "ready" "$LOGS/02_bulk_delivery.json" "gate_blocked_as_expected_for_validated_backend"
      else
        record "02_bulk_delivery_check" "blocked" "$LOGS/02_bulk_delivery.json" "delivery-check blocked unexpectedly"
      fi
      "$PY" - "$RUN_DIR" <<'PY' && record "02_bulk_enrichment" "ready" "$LOGS/02_bulk.log" "" || record "02_bulk_enrichment" "skipped" "$LOGS/02_bulk.log" "no_enrichment_results"
import json, sys
from pathlib import Path
run = Path(sys.argv[1])
enrich = run / "results" / "tables" / "rnaseq" / "enrichment_results.tsv"
status = run / "results" / "tables" / "rnaseq" / "enrichment_backend_status.tsv"
if not status.is_file():
    raise SystemExit(1)
row = status.read_text(encoding="utf-8").splitlines()[-1].split("\t")
if row[1] != "ready":
    raise SystemExit(1)
print("enrichment ready:", enrich)
PY
    else
      record "02_bulk_rnaseq" "failed" "$LOGS/02_bulk.log" "ultimate run non-zero"
    fi
  fi
else
  record "02_bulk_rnaseq" "skipped" "$LOGS/02_bulk.log" "public_bulk_matrix_not_found:$PUBLIC_BULK"
fi

# ---------------------------------------------------------------- stage 3
echo "[xielab_e2e] stage 3: scRNA-seq (CellTypist + Harmony + LIANA + activity + paired edgeR)"
SCRNA_DIR="$WORK/scrna"
mkdir -p "$SCRNA_DIR"
SCRNA_INPUT="${ULTIMATE_E2E_SCRNA_INPUT:-$REFERENCE_ROOT/public_data/scrna/healthy_pbmc_10x.h5ad}"
if [[ -z "${ULTIMATE_E2E_SCRNA_INPUT:-}" && ! -s "$SCRNA_INPUT" && -x "$SCRN_ENV/bin/python" ]]; then
  SCRNA_INPUT="$SCRNA_DIR/synthetic_integer.h5ad"
  "$SCRN_ENV/bin/python" - "$PROJECT_ROOT/scripts" "$SCRNA_DIR" "$ENV_ROOT/ultimate-scrna-r/bin/Rscript" <<'PYGEN' > "$LOGS/03_fixture.log" 2>&1 || true
import sys
from pathlib import Path
sys.path.insert(0, sys.argv[1])
from xielab_order_rehearsal import tumor_fixture
tumor_fixture(Path(sys.argv[2]), Path(sys.argv[3]))
PYGEN
fi
CT_MODEL="${ULTIMATE_E2E_CELLTYPIST_MODEL:-$REFERENCE_ROOT/public_data/scrna/Immune_All_Low.pkl}"
if [[ -f "$SCRNA_INPUT" && -f "$CT_MODEL" && -x "$SCRN_ENV/bin/python" ]]; then
  if "$SCRN_ENV/bin/python" - "$SCRNA_INPUT" "$SCRNA_DIR/run" "$THREADS" "$CT_MODEL" "$PROJECT_ROOT/scripts" <<'PY' > "$LOGS/03_scrna.log" 2>&1
import json, sys
from pathlib import Path
from ultimate.runtime import apply_thread_budget, thread_budget
from ultimate.scrna_smoke import run_scrna_validation
sys.path.insert(0, sys.argv[5])
from xielab_scrna_comm_activity import check_downstream

inp = Path(sys.argv[1])
out = Path(sys.argv[2])
th = int(sys.argv[3])
ct_model = Path(sys.argv[4]) if sys.argv[4] else None
with apply_thread_budget(thread_budget({}, th)):
    manifest = run_scrna_validation(
        input_path=inp,
        input_type="h5ad",
        output_dir=out,
        max_cells=2300,
        random_seed=7,
        analysis_level="smoke_backend" if inp.name == "synthetic_integer.h5ad" else "validated_backend",
        public_dataset=inp.name != "synthetic_integer.h5ad",
        dataset_label=inp.stem,
        celltypist_model=ct_model,
        config={"modules": {"scrna": {"batch_correction": "harmony"}}},
    )
print(json.dumps(manifest, indent=2, ensure_ascii=False))
if manifest.get("status") != "ready":
    raise SystemExit(1)
ready = {row["backend_id"] for row in manifest["backend_status"] if row["status"] == "ready"}
required = {"scrna.annotation.celltypist", "scrna.integration.harmony",
            "scrna.communication.liana", "scrna.functional.decoupler_gseapy"}
if not required.issubset(ready):
    raise SystemExit(f"single-cell backends not ready: {sorted(required - ready)}")
check_downstream(out)
PY
  then
    record "03_scrna_mvp" "ready" "$LOGS/03_scrna.log" "$SCRNA_DIR/run"
  else
    record "03_scrna_mvp" "failed" "$LOGS/03_scrna.log" "validate-scrna non-zero"
  fi
else
  record "03_scrna_mvp" "skipped" "$LOGS/03_scrna.log" "scRNA input, CellTypist model, or environment missing"
fi
SCRNA_R_ENV="${ULTIMATE_SCRNA_R_ENV:-$ENV_ROOT/ultimate-scrna-r}"
if PATH="$SCRNA_R_ENV/bin:$PATH" "$SCRNA_R_ENV/bin/Rscript" \
    "$PROJECT_ROOT/tests/R/test_scrna_paired_pseudobulk_edger.R" > "$LOGS/03_paired_edger.log" 2>&1; then
  record "03_paired_edger" "ready" "$LOGS/03_paired_edger.log" "paired edgeR positive and negative controls"
else
  record "03_paired_edger" "failed" "$LOGS/03_paired_edger.log" "paired edgeR regression failed"
fi

# ---------------------------------------------------------------- stage 4
echo "[xielab_e2e] stage 4: proteomics limma + clinical survival + report render"
PROT_DIR="$WORK/proteomics"
mkdir -p "$PROT_DIR/config"
PROT_MATRIX="${ULTIMATE_E2E_PROTEOMICS_MATRIX:-$REFERENCE_ROOT/public_data/proteomics/counts.tsv}"
PROT_SHEET="${ULTIMATE_E2E_PROTEOMICS_SAMPLESHEET:-$PROT_DIR/samplesheet.tsv}"
if [[ ! -f "$PROT_SHEET" && -f "$(dirname -- "$PROT_MATRIX")/samplesheet.tsv" ]]; then
  PROT_SHEET="$(dirname -- "$PROT_MATRIX")/samplesheet.tsv"
fi
# Stage 4 is also restricted to generated non-patient follow-up.
CLIN_TABLE="$WORK/synthetic_survival.tsv"
"$PY" - "$CLIN_TABLE" <<'PYGEN'
import csv
import random
import sys

rng = random.Random(42)
with open(sys.argv[1], "w", newline="") as stream:
    writer = csv.writer(stream, delimiter="\t")
    writer.writerow(["sample_id", "survival_time", "event"])
    for i in range(80):
        writer.writerow([f"synthetic_{i:03}", rng.randrange(1, 1000), int(rng.random() < 0.7)])
PYGEN
if [[ -n "$PROT_MATRIX" && -f "$PROT_MATRIX" && -f "$PROT_SHEET" ]]; then
  cat > "$PROT_DIR/config/project.yaml" <<YAML
project:
  name: xielab_e2e_proteomics
  organism: human
  output_dir: $PROT_DIR/runs/proteomics
  run_mode: interactive
  is_demo: false
samples:
  samplesheet: $PROT_SHEET
design:
  condition_column: condition
  control: control
  case: treated
modules:
  proteomics:
    enabled: true
    preset: publication
    analysis_level: validated_backend
    input_matrix: $PROT_MATRIX
    samplesheet: $PROT_SHEET
YAML
  if "$ULTIMATE_BIN" run --config "$PROT_DIR/config/project.yaml" --threads "$THREADS" > "$LOGS/04_proteomics.log" 2>&1; then
    if "$PY" - "$PROT_DIR/runs/proteomics/results/tables/proteomics/limma_de_results.tsv" <<'PY' >> "$LOGS/04_proteomics.log" 2>&1
import sys
from pathlib import Path
import pandas as pd

limma_tsv = Path(sys.argv[1])
if not limma_tsv.is_file():
    raise SystemExit("missing limma_de_results.tsv")
df = pd.read_csv(limma_tsv, sep="\t")
methods = set(df.get("method", pd.Series(dtype=str)).astype(str))
print("proteomics methods:", sorted(methods))
if "limma::lmFit+eBayes (R)" not in methods:
    raise SystemExit(f"expected R limma backend, got {sorted(methods)}")
PY
    then
      record "04_proteomics_limma" "ready" "$LOGS/04_proteomics.log" ""
    else
      record "04_proteomics_limma" "failed" "$LOGS/04_proteomics.log" "proteomics_limma_not_r_engine"
    fi
  else
    record "04_proteomics_limma" "failed" "$LOGS/04_proteomics.log" "run non-zero"
  fi
else
  record "04_proteomics_limma" "skipped" "$LOGS/04_proteomics.log" "proteomics_matrix_or_samplesheet_not_provided"
fi
if [[ -n "$CLIN_TABLE" && -f "$CLIN_TABLE" ]]; then
  SURV_DIR="$WORK/survival"
  mkdir -p "$SURV_DIR"
  "$PY" - "$SURV_DIR" "$CLIN_TABLE" <<'PY' > "$LOGS/04_survival.log" 2>&1 && record "04_survival" "ready" "$LOGS/04_survival.log" "" || record "04_survival" "failed" "$LOGS/04_survival.log" "survival backend failed"
import sys
from pathlib import Path
import pandas as pd
out = Path(sys.argv[1]); clin = Path(sys.argv[2])
frame = pd.read_csv(clin, sep=None, engine="python")
top = frame["sample_id"].astype(str).to_numpy()
expr = pd.Series(range(len(top)), index=top, dtype=float)
from ultimate.survival_backend import run_survival_analysis
result = run_survival_analysis(frame, expr, figures_dir=out/"figures", tables_dir=out/"tables", label="e2e_survival")
print("status:", result.status, "engine:", result.engine, "logrank_p:", result.logrank_p)
if result.status != "ready":
    raise SystemExit(f"survival skipped: {result.reason}")
PY
else
  record "04_survival" "skipped" "$LOGS/04_survival.log" "clinical_table_not_provided"
fi
# Report readability gate: every run must render <img> grids when figures exist.
for candidate in "$BULK_DIR/runs/bulk/reports/report.html" "$PROT_DIR/runs/proteomics/reports/report.html"; do
  if [[ -f "$candidate" ]]; then
    if grep -q "<img" "$candidate"; then
      record "04_report_render" "ready" "$candidate" ""
    else
      record "04_report_render" "failed" "$candidate" "no_img_tag"
    fi
  fi
done

# ---------------------------------------------------------------- stage 5
echo "[xielab_e2e] stage 5: validation-index + audit-production"
"$ULTIMATE_BIN" validation-index --root "$PROJECT_ROOT" --output-dir "$E2E_DIR/validation_index" \
  > "$LOGS/05_validation_index.json" 2>&1 \
  && record "05_validation_index" "ready" "$LOGS/05_validation_index.json" "" \
  || record "05_validation_index" "failed" "$LOGS/05_validation_index.json" "non-zero"
"$ULTIMATE_BIN" audit-production --root "$PROJECT_ROOT" --output-dir "$E2E_DIR/audit_production" \
  > "$LOGS/05_audit_production.json" 2>&1 \
  && record "05_audit_production" "ready" "$LOGS/05_audit_production.json" "" \
  || record "05_audit_production" "failed" "$LOGS/05_audit_production.json" "non-zero"

# ---------------------------------------------------------------- stages 6 and 7
for module in rnaseq tumor_sc; do
  if [[ "$module" == rnaseq ]]; then
    stage=06_salmon_tximport
    python="$PY"
  else
    stage=07_tumor_cnv
    python="$SCRN_ENV/bin/python"
  fi
  if "$python" "$PROJECT_ROOT/scripts/xielab_order_rehearsal.py" "$WORK/$stage" \
      --regression "$module" > "$LOGS/$stage.log" 2>&1; then
    record "$stage" ready "$LOGS/$stage.log" "$WORK/$stage"
  else
    record "$stage" failed "$LOGS/$stage.log" "backend or artifact verification failed"
  fi
done

# ---------------------------------------------------------------- stage 8
for module in spatial scatac multiome; do
  stage="08_$module"
  if "$SCRN_ENV/bin/python" "$PROJECT_ROOT/scripts/xielab_multiomics_real.py" "$WORK/$stage" \
      --case "$module" --allow-fixture > "$LOGS/$stage.log" 2>&1; then
    input_mode=$(awk -F= '/^validation_input=/ {print $2; exit}' "$LOGS/$stage.log")
    record "$stage" ready "$LOGS/$stage.log" "$input_mode"
  else
    record "$stage" failed "$LOGS/$stage.log" "multiomics backend or artifact verification failed"
  fi
done

# ---------------------------------------------------------------- stage 9
for module in clinical_assoc single_gene publicdb; do
  stage="09_$module"
  if "$PY" "$PROJECT_ROOT/scripts/xielab_prognosis.py" "$WORK/$stage" \
      --case "$module" > "$LOGS/$stage.log" 2>&1; then
    record "$stage" ready "$LOGS/$stage.log" "synthetic_benchmark"
  else
    record "$stage" failed "$LOGS/$stage.log" "prognosis or delivery verification failed"
  fi
done

"$PY" - "$RESULTS" "$REPORT" "$E2E_DIR" <<'PY'
import sys
from datetime import datetime, timezone
from pathlib import Path

results, report, e2e_dir = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
rows = [line.split("\t") for line in results.read_text(encoding="utf-8").splitlines()[1:] if line.strip()]
counts = {"ready": 0, "skipped": 0, "blocked": 0, "failed": 0}
for row in rows:
    counts[row[1]] = counts.get(row[1], 0) + 1
lines = [
    "# XieLab 端到端回归验收报告",
    "",
    f"- 生成时间：{datetime.now(timezone.utc).isoformat()}",
    f"- 输出目录：`{e2e_dir}`",
    f"- 阶段统计：ready={counts['ready']} skipped={counts['skipped']} blocked={counts['blocked']} failed={counts['failed']}",
    "",
    "## 结论",
    "",
    " - 有 `failed` 阶段时，不得声称回归通过；请按日志逐项排查。",
    " - `skipped` 表示缺少公开数据/依赖或环境缺失，必须在报告中保留原因，不得视为通过。",
    "",
    "## 阶段明细",
    "",
    "| 阶段 | 状态 | 日志 | 说明 |",
    "| --- | --- | --- | --- |",
]
for row in rows:
    detail = (row[3] if len(row) > 3 else "").replace("|", "\\|")
    lines.append(f"| {row[0]} | {row[1]} | `{row[2]}` | {detail} |")
report.write_text("\n".join(lines) + "\n", encoding="utf-8")
print(f"report written: {report}")
print(f"counts: {counts}")
PY

echo "[xielab_e2e] done. Report: $REPORT"

# Strict exit contract (M6):
#   This nine-stage suite is an *auxiliary* regression. It fails whenever any
#   stage is not `ready`: a skipped or blocked stage means the evidence the suite
#   claims to produce was never actually produced, so exiting 0 would report a
#   false pass. Set ULTIMATE_E2E_ALLOW_SKIP=1 only for a deliberate dry run.
not_ready=$(awk -F'\t' 'NR>1 && $2!="ready" {printf "%s(%s) ", $1, $2}' "$RESULTS")
if [[ -n "$not_ready" ]]; then
  if [[ "${ULTIMATE_E2E_ALLOW_SKIP:-0}" == "1" ]]; then
    echo "[xielab_e2e] WARNING non-ready stages (allowed by ULTIMATE_E2E_ALLOW_SKIP=1): $not_ready" >&2
  else
    echo "[xielab_e2e] FAILED: non-ready stages: $not_ready" >&2
    echo "[xielab_e2e] see $RESULTS; this suite is auxiliary - the M6 acceptance" >&2
    echo "[xielab_e2e] checker (ultimate check-upstream-acceptance) is the final gate." >&2
    exit 1
  fi
fi
