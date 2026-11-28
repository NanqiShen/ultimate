from __future__ import annotations

import json
import subprocess
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

from ultimate.env_router import resolve_packaged_asset, resolve_rscript


SALMON_TXIMPORT_BACKEND_ID = "rnaseq.upstream.salmon_tximport"


def run_salmon_tximport(
    *,
    output_dir: Path,
    quant_dir: Path | None = None,
    quant_files: Path | None = None,
    tx2gene: Path | None = None,
    gtf: Path | None = None,
    counts_from_abundance: str = "no",
    prefer_symbol: bool = True,
    analysis_level: str = "validated_backend",
    module_cfg: dict[str, Any] | None = None,
    rscript: Path | str | None = None,
) -> dict[str, Any]:
    """Run R ``tximport`` on Salmon ``quant.sf`` outputs to emit gene-level counts and RDS."""
    output_dir = Path(output_dir).expanduser().resolve()
    output_dir.mkdir(parents=True, exist_ok=True)
    manifest_path = output_dir / "tximport_manifest.json"
    log_path = output_dir / "tximport.log"

    quant_dir_path = Path(quant_dir).expanduser().resolve() if quant_dir else None
    quant_files_path = Path(quant_files).expanduser().resolve() if quant_files else None
    tx2gene_path = Path(tx2gene).expanduser().resolve() if tx2gene else None
    gtf_path = Path(gtf).expanduser().resolve() if gtf else None

    status = "skipped"
    reason = ""
    if quant_files_path is not None:
        if not quant_files_path.is_file():
            reason = f"missing_quant_files:{quant_files_path}"
    elif quant_dir_path is not None:
        if not quant_dir_path.is_dir():
            reason = f"missing_quant_dir:{quant_dir_path}"
        elif not list(quant_dir_path.glob("*/quant.sf")) and not (quant_dir_path / "quant.sf").is_file():
            reason = f"no_quant_sf_found:{quant_dir_path}"
    else:
        reason = "missing_quant_dir_or_quant_files"

    if not reason:
        if tx2gene_path is not None and not tx2gene_path.is_file():
            reason = f"missing_tx2gene:{tx2gene_path}"
        elif gtf_path is not None and not gtf_path.is_file():
            reason = f"missing_gtf:{gtf_path}"
        elif tx2gene_path is None and gtf_path is None:
            reason = "missing_tx2gene_or_gtf"

    resolved_rscript = ""
    if not reason:
        try:
            if rscript is not None:
                candidate = Path(str(rscript)).expanduser()
                resolved_rscript = str(candidate.resolve()) if candidate.is_file() else ""
            else:
                found = resolve_rscript("rnaseq", module_cfg)
                resolved_rscript = str(found) if found is not None else ""
        except ValueError as exc:
            reason = f"invalid_rscript_config:{exc}"
        if not reason and not resolved_rscript:
            reason = "dependency_missing:Rscript"

    if not reason:
        probe = subprocess.run(
            [resolved_rscript, "-e", 'for (p in c("tximport", "jsonlite")) if (!requireNamespace(p, quietly=TRUE)) quit(status=2)'],
            check=False,
            capture_output=True,
            text=True,
            timeout=120,
        )
        if probe.returncode != 0:
            reason = "dependency_missing:tximport_or_jsonlite"

    if not reason:
        try:
            script_path = resolve_packaged_asset("scripts", "R", "salmon_tximport.R")
        except FileNotFoundError:
            script_path = Path(__file__).resolve().parents[2] / "scripts" / "R" / "salmon_tximport.R"
        command = [
            resolved_rscript,
            str(script_path),
            "--output-dir", str(output_dir),
            "--counts-from-abundance", counts_from_abundance,
            "--prefer-symbol", "1" if prefer_symbol else "0",
        ]
        if quant_files_path is not None:
            command.extend(["--quant-files", str(quant_files_path)])
        elif quant_dir_path is not None:
            command.extend(["--quant-dir", str(quant_dir_path)])
        if tx2gene_path is not None:
            command.extend(["--tx2gene", str(tx2gene_path)])
        elif gtf_path is not None:
            command.extend(["--gtf", str(gtf_path)])
        try:
            completed = subprocess.run(command, check=True, capture_output=True, text=True, timeout=600)
            log_path.write_text(
                "COMMAND\t" + " ".join(command) + "\n\nSTDOUT\n" + (completed.stdout or "") + "\n\nSTDERR\n" + (completed.stderr or ""),
                encoding="utf-8",
            )
            status = "ready"
        except (OSError, subprocess.CalledProcessError, subprocess.TimeoutExpired) as exc:
            status = "failed"
            reason = f"tximport_failed:{type(exc).__name__}"
            log_path.write_text(
                "COMMAND\t" + " ".join(command)
                + f"\n\nERROR\t{exc}\n\nSTDOUT\n{getattr(exc, 'stdout', '') or ''}\n\nSTDERR\n{getattr(exc, 'stderr', '') or ''}",
                encoding="utf-8",
            )

    if status == "ready" and manifest_path.is_file():
        payload = json.loads(manifest_path.read_text(encoding="utf-8"))
        payload["analysis_level"] = analysis_level
        payload["generated_at"] = datetime.now(timezone.utc).isoformat()
        payload["log"] = str(log_path)
        payload["manifest_path"] = str(manifest_path)
        manifest_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
        return payload

    payload = {
        "backend_id": SALMON_TXIMPORT_BACKEND_ID,
        "status": status,
        "skip_reason": reason,
        "analysis_level": analysis_level,
        "generated_at": datetime.now(timezone.utc).isoformat(),
        "output_dir": str(output_dir),
        "log": str(log_path) if log_path.exists() else "",
        "manifest_path": str(manifest_path),
    }
    manifest_path.write_text(json.dumps(payload, indent=2, ensure_ascii=False), encoding="utf-8")
    return payload
