from __future__ import annotations

import json
import subprocess
from pathlib import Path

from click.testing import CliRunner

from ultimate.cli import main
from ultimate.config import dump_yaml, load_config


def _write_real_matrix(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        "\n".join(
            [
                "feature_id\tCTRL_1\tCTRL_2\tTRT_1\tTRT_2",
                "GENE_A\t10\t12\t30\t32",
                "GENE_B\t20\t21\t18\t17",
                "GENE_C\t5\t4\t14\t15",
                "GENE_D\t40\t42\t38\t37",
            ]
        )
        + "\n",
        encoding="utf-8",
    )


def test_cli_init_preflight_run(tmp_path: Path) -> None:
    runner = CliRunner()
    project_dir = tmp_path / "cli_demo"
    result = runner.invoke(main, ["init-project", "--type", "rnaseq", "--output-dir", str(project_dir), "--demo-data"])
    assert result.exit_code == 0, result.output
    config_path = project_dir / "config" / "project.yaml"
    config_path.write_text(config_path.read_text().replace("report:\n", "report:\n  embed_images: true\n"))
    result = runner.invoke(main, ["preflight", "--config", str(config_path)])
    assert result.exit_code == 0, result.output
    result = runner.invoke(main, ["run", "--config", str(config_path)])
    assert result.exit_code == 0, result.output
    run_dir = project_dir / "runs" / "cli_demo"
    assert json.loads((run_dir / "run_manifest.json").read_text())["report"]["embed_images"] is True
    report = run_dir / "reports/report.html"
    assert 'src="data:image/png;base64,' in report.read_text()
    result = runner.invoke(main, ["export-repro", "--run-dir", str(run_dir)])
    assert result.exit_code == 0, result.output
    assert (run_dir / "reproducible_code" / "README.md").exists()
    completed = subprocess.run(
        [str(run_dir / "reproducible_code" / "rerun.sh"), "report"],
        check=False,
        text=True,
        capture_output=True,
        timeout=60,
    )
    assert completed.returncode == 0, completed.stderr
    assert 'src="data:image/png;base64,' in report.read_text()


def test_cli_prepare_intake(tmp_path: Path) -> None:
    runner = CliRunner()
    root = tmp_path / "ultimate_root"
    output_dir = tmp_path / "intake_package"
    (root / ".conda" / "envs" / "ultimate-core").mkdir(parents=True)
    result = runner.invoke(main, ["prepare-intake", "--root", str(root), "--output-dir", str(output_dir), "--refresh-audit"])
    assert result.exit_code == 0, result.output
    manifest = json.loads((output_dir / "intake_package_manifest.json").read_text(encoding="utf-8"))
    assert manifest["template_status"]["status"] == "ready"
    assert (output_dir / "module_input_catalog.tsv").exists()
    assert (output_dir / "figure_style_catalog.tsv").exists()
    assert (output_dir / "quote_preflight_checklist.md").exists()


def test_cli_styles_supports_review_presets(tmp_path: Path) -> None:
    runner = CliRunner()
    minimal_dir = tmp_path / "style_minimal"
    result = runner.invoke(main, ["styles", "--style", "morandi_clinical", "--minimal", "--output-dir", str(minimal_dir)])
    assert result.exit_code == 0, result.output
    payload = json.loads(result.output)
    assert payload["selected"] == "morandi_clinical"
    assert payload["options_preset"] == "minimal"
    assert Path(payload["contact_sheet"]).exists()
    assert Path(payload["layout_qc"]).exists()

    publication_dir = tmp_path / "style_publication"
    result = runner.invoke(main, ["styles", "--style", "nature_modern", "--publication", "--output-dir", str(publication_dir)])
    assert result.exit_code == 0, result.output
    payload = json.loads(result.output)
    assert payload["selected"] == "nature_modern"
    assert payload["options_preset"] == "publication"
    assert Path(payload["contact_sheet"]).exists()

    result = runner.invoke(main, ["styles", "--list"])
    assert result.exit_code == 0, result.output
    assert "morandi_clinical" in json.loads(result.output)

    with runner.isolated_filesystem(temp_dir=tmp_path):
        result = runner.invoke(main, ["styles", "--style", "morandi_clinical", "--minimal"])
        assert result.exit_code == 0, result.output
        payload = json.loads(result.output)
        assert payload["options_preset"] == "minimal"
        assert Path("style_reviews/v3_6/morandi_clinical/style_review_contact_sheet.png").exists()


def test_cli_run_requires_approval_for_production_backend(tmp_path: Path) -> None:
    runner = CliRunner()
    project_dir = tmp_path / "cli_production_gate"
    result = runner.invoke(main, ["init-project", "--type", "rnaseq", "--output-dir", str(project_dir), "--demo-data"])
    assert result.exit_code == 0, result.output
    config_path = project_dir / "config" / "project.yaml"
    loaded = load_config(config_path)
    config = loaded.raw
    config["modules"]["rnaseq"]["analysis_level"] = "production_backend"
    dump_yaml(config, config_path)

    result = runner.invoke(main, ["run", "--config", str(config_path)])

    assert result.exit_code != 0
    assert "production_backend requires --production-approval" in result.output


def test_cli_config_errors_are_reported_without_traceback(tmp_path: Path) -> None:
    runner = CliRunner()
    config_path = tmp_path / "bad_project.yaml"
    config_path.write_text(
        "\n".join(
            [
                "project:",
                "  name: bad_project",
                "  organism: unsupported_organism",
                "modules: {}",
                "",
            ]
        ),
        encoding="utf-8",
    )

    preflight = runner.invoke(main, ["preflight", "--config", str(config_path)])
    run = runner.invoke(main, ["run", "--config", str(config_path)])

    for result in (preflight, run):
        assert result.exit_code != 0
        assert "Unsupported organism" in result.output
        assert "Traceback" not in result.output


def test_cli_run_accepts_production_approval(tmp_path: Path) -> None:
    runner = CliRunner()
    project_dir = tmp_path / "cli_approved_order"
    result = runner.invoke(main, ["init-project", "--type", "rnaseq", "--output-dir", str(project_dir)])
    assert result.exit_code == 0, result.output
    config_path = project_dir / "config" / "project.yaml"
    loaded = load_config(config_path)
    config = loaded.raw
    _write_real_matrix(Path(config["modules"]["rnaseq"]["input_matrix"]))
    config["modules"]["rnaseq"]["analysis_level"] = "production_backend"
    config["modules"]["rnaseq"]["is_demo"] = False
    config["modules"]["rnaseq"].setdefault("raw", {})["enabled"] = False
    dump_yaml(config, config_path)
    output_dir = Path(load_config(config_path).raw["project"]["output_dir"])
    approval_path = tmp_path / "approval.json"
    approval_path.write_text(
        json.dumps(
            {
                "approved": True,
                "approved_by": "pytest",
                "approved_at": "2026-06-04T00:00:00Z",
                "project_id": "cli_approved_order",
                "input_path": str(config_path.resolve()),
                "output_dir": str(output_dir.resolve()),
                "delivery_scope": "internal_rehearsal",
                "reason": "pytest CLI unified run production gate",
            }
        ),
        encoding="utf-8",
    )

    result = runner.invoke(main, ["run", "--config", str(config_path), "--production-approval", str(approval_path)])

    assert result.exit_code == 0, result.output
    payload = json.loads(result.output)
    assert payload["production_approval"]["approved"] is True


def test_production_repro_rerun_keeps_approval_bound_to_config(tmp_path: Path) -> None:
    from ultimate.reproducibility import _write_rerun_script

    config = tmp_path / "config_snapshot.yaml"
    config.touch()
    script = _write_rerun_script(
        tmp_path / "rerun.sh", run_dir=tmp_path, config_path=config, requires_approval=True,
    )
    env = {"PATH": "/usr/bin:/bin", "SLURM_JOB_ID": "test", "ULTIMATE_ALLOW_OVERWRITE": "1"}
    blocked = subprocess.run([str(script), "full"], env=env, capture_output=True, text=True)
    assert blocked.returncode == 5
    assert "approval JSON bound to the config snapshot" in blocked.stderr

    python = tmp_path / "bin" / "python"
    python.parent.mkdir()
    python.write_text('#!/bin/bash\nfor arg; do printf "%s\\n" "$arg"; done\n')
    python.chmod(0o700)
    approval = tmp_path / "rerun approval.json"
    rerun = subprocess.run(
        [str(script), "full"], cwd=tmp_path.parent, capture_output=True, text=True,
        env={**env, "ULTIMATE_ENV": str(tmp_path), "ULTIMATE_RERUN_APPROVAL": str(approval)},
        check=True,
    )
    assert rerun.stdout.splitlines() == [
        "-m", "ultimate.cli", "run", "--config", str(config), "--production-approval", str(approval),
    ]
