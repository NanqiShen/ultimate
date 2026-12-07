#!/usr/bin/env python3
"""Generate independent non-patient cohorts with known proportional hazards."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

TARGET = "SYNTH_RISK"
HORIZONS = [12, 30, 54]
BETA = 1.3


def generate(root: Path):
    root.mkdir(parents=True, exist_ok=True)
    cohorts = []
    hashes = {}
    names = ["discovery", "external_a", "external_b"]
    positive = [f"SYNTH_POS_{i:02d}" for i in range(14)]
    negative = [f"SYNTH_NEG_{i:02d}" for i in range(14)]
    noise = [f"SYNTH_NULL_{i:02d}" for i in range(17)]
    genes = ["FIRST_ROW", TARGET, *positive, *negative, *noise]
    for j, (name, seed) in enumerate(zip(names, (316309, 611033, 812832))):
        rng = np.random.default_rng(seed)
        n = 760
        ids = [f"{name}_{i:04d}" for i in range(n)]
        target = rng.normal(size=n)
        age = rng.normal(58, 8, n)
        stage = rng.choice(["early", "late"], size=n, p=[0.63, 0.37])
        treatment = rng.choice(["control", "treated"], size=n)
        condition = np.where(target + rng.normal(size=n) > 0, "high_signal", "low_signal")
        hazard = BETA * target + 0.045 * (age - 58) + 0.53 * (stage == "late") - 0.45 * (treatment == "treated")
        fail = rng.exponential((32 + 5 * j) * np.exp(-hazard))
        censor = rng.uniform(8, 110 + 10 * j, n)
        clinical = pd.DataFrame(dict(sample_id=ids, condition=condition, survival_time=np.minimum(fail, censor),
                                     event=(fail <= censor).astype(int), age=age, stage=stage, treatment=treatment))
        clinical = clinical.sample(frac=1.0, random_state=seed)
        expression = np.vstack([rng.normal(size=n), target,
                                target + rng.normal(0, 0.45, size=(len(positive), n)),
                                -target + rng.normal(0, 0.45, size=(len(negative), n)),
                                rng.normal(size=(len(noise), n))])
        matrix = pd.DataFrame(expression + 8, index=genes, columns=ids).rename_axis("feature_id")
        expr_path, clinical_path = root / f"{name}_expression.tsv", root / f"{name}_clinical.tsv"
        matrix.to_csv(expr_path, sep="\t", float_format="%.9g")
        clinical.to_csv(clinical_path, sep="\t", index=False, float_format="%.9g")
        cohorts.append(dict(cohort_id=name, role="discovery" if j == 0 else "external",
                            expression=str(expr_path.resolve()), clinical=str(clinical_path.resolve())))
    gmt = root / "synthetic_pathways.gmt"
    gmt.write_text("SYNTHETIC_POSITIVE\treproducible\t" + "\t".join(positive) + "\n"
                   "SYNTHETIC_NEGATIVE\treproducible\t" + "\t".join(negative) + "\n"
                   "SYNTHETIC_NULL\treproducible\t" + "\t".join(noise) + "\n")
    for file in [gmt, *(Path(row[key]) for row in cohorts for key in ("expression", "clinical"))]:
        hashes[str(file.resolve())] = hashlib.sha256(file.read_bytes()).hexdigest()
    metadata = dict(dataset_type="synthetic_benchmark", patient_data=False, target=TARGET,
                    known_log_hr={"expression_raw_unit": BETA, "age_year": 0.045,
                                  "stage_late": 0.53, "treatment_treated": -0.45},
                    seeds=[316309, 611033, 812832], time_unit="months", time_horizons=HORIZONS,
                    cohorts=cohorts, gmt=str(gmt.resolve()), sha256=hashes)
    (root / "fixture_manifest.json").write_text(json.dumps(metadata, indent=2))
    return metadata


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    print(json.dumps(generate(parser.parse_args().out), indent=2))
