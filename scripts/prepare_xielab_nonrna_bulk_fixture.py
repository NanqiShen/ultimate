#!/usr/bin/env python3
"""Generate fixed-seed molecular measurements and independently defined ground truth."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd


SEED = 3107
DATASET = "synthetic_benchmark"


def generate(root: Path):
    root.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(SEED)
    n = 36
    case = np.arange(n) % 2
    batch = (np.arange(n) // 2 + (np.arange(n) % 6 == 1)) % 2
    trait = 2.8 * (case - 0.5) + rng.normal(0, 0.35, n)
    samples = pd.DataFrame({
        "sample_id": [f"S{i:02d}" for i in range(n)], "condition": np.where(case, "treated", "control"),
        "batch": np.where(batch, "B", "A"), "subject_id": [f"pair_{i // 2}" for i in range(n)],
        "continuous_score": trait, "ordinal_grade": np.where(trait < -1.4, "low", np.where(trait > 1.4, "high", "middle")),
        "dataset_type": DATASET,
    })
    sample_path = root / "samples.tsv"
    samples.to_csv(sample_path, sep="\t", index=False)

    def write_matrix(name, values, names):
        path = root / f"{name}.tsv"
        pd.DataFrame(values, index=names, columns=samples["sample_id"]).rename_axis("feature_id").to_csv(path, sep="\t")
        return str(path)

    def write_gmt(name, pathways):
        path = root / f"{name}.gmt"
        path.write_text("".join("\t".join((term, DATASET, *genes)) + "\n" for term, genes in pathways.items()))
        return str(path)

    protein = [f"P{i:03d}" for i in range(160)]
    protein_truth = dict.fromkeys(protein[:14], 1) | dict.fromkeys(protein[14:28], -1)
    baseline = np.r_[rng.uniform(19, 23, 45), rng.uniform(15, 23, 115)]
    vals = baseline[:, None] + rng.normal(0, 0.26, (160, n))
    vals += rng.normal(0.65, 0.45, (160, 1)) * batch
    vals += np.repeat(rng.normal(0, 0.38, (160, n // 2)), 2, axis=1)
    vals[:14] += 1.75 * case
    vals[14:28] -= 1.75 * case
    vals += rng.normal(0, 0.6, n)
    censor = rng.uniform(size=vals.shape) < 0.62 / (1 + np.exp(1.7 * (vals - 17.5)))
    vals[censor | (rng.uniform(size=vals.shape) < 0.025)] = np.nan
    intensity = np.exp2(vals)
    intensity[:, 0] = np.where(np.isnan(intensity[:, 0]), 0, intensity[:, 0])

    probes = [f"cg{i:06d}" for i in range(120)]
    genes = [f"CGGENE{i:03d}" for i in range(120)]
    beta = rng.choice([.16, .79], (120, 1)) + rng.normal(0, .026, (120, n)) + rng.normal(.025, .02, (120, 1)) * batch
    beta[:12] = .21 + rng.normal(0, .025, (12, n)) + .025 * batch + .45 * case
    beta[12:24] = .80 + rng.normal(0, .025, (12, n)) + .038 * batch - .46 * case
    beta[rng.uniform(size=beta.shape) < .07] = np.nan
    beta[0, 0] = np.nan
    beta[35, 3] = 0.0
    beta[36, 4] = 1.0
    positions = [50_000 * (i // 6 + 1) + 150 * (i % 6) for i in range(120)]
    chromosomes = ["chr1" if i < 60 else "chr2" for i in range(120)]
    annotation = root / "manifest.tsv"
    pd.DataFrame({"probe_id": probes, "chr": chromosomes, "pos": positions, "gene": genes,
                  "relation_to_island": ["Island" if i < 12 else ("Shore" if i % 3 else "Open sea") for i in range(120)],
                  "feature_group": ["Promoter" if i < 12 else ("Gene body" if i % 2 else "Intergenic") for i in range(120)],
                  }).to_csv(annotation, sep="\t", index=False)

    features = [f"G{i:03d}" for i in range(160)]
    network = rng.normal(7, 0.9, (160, n))
    latent = [trait, rng.normal(size=n), rng.normal(size=n)]
    for i, pattern in enumerate(latent):
        start = i * 40
        network[start:start + 40] = 7 + pattern + rng.normal(0, 0.30, (40, n))
        network[start:start + 3] = 7 + pattern + rng.normal(0, 0.015, (3, n))
    network[4, 3] = np.nan
    counts = rng.negative_binomial(22, 0.43, (160, n))
    counts[:20, case == 1] *= 3
    rna = [f"RNA{i:03d}" for i in range(160)]
    fixture = {
        "dataset_type": DATASET, "seed": SEED, "patient_data": False, "samplesheet": str(sample_path),
        "proteomics": {"matrix": write_matrix("protein", intensity, protein),
                       "gmt": write_gmt("protein", {"PROTEIN_UP": protein[:14], "PROTEIN_DOWN": protein[14:28], "REFERENCE": protein[90:110]}),
                       "true_effects": protein_truth},
        "methylation": {"matrix": write_matrix("beta", beta, probes),
                        "gmt": write_gmt("methylation", {"METHYLATION_SIGNAL": genes[:24], "REFERENCE": genes[90:110]}),
                        "annotation": str(annotation),
                        "true_effects": dict.fromkeys(probes[:12], 1) | dict.fromkeys(probes[12:24], -1),
                        "true_regions": {f"chr1:{positions[i]}-{positions[i+5]}": 1 if i < 12 else -1 for i in (0, 6, 12, 18)}},
        "wgcna": {"matrix": write_matrix("network", network, features),
                  "gmt": write_gmt("network", {"TRAIT_MODULE": features[:40], "MODULE_B": features[40:80], "MODULE_C": features[80:120]}),
                  "trait_module": features[:40], "hubs": features[:3]},
        "rnaseq": {"matrix": write_matrix("counts", counts, rna),
                   "gmt": write_gmt("rnaseq", {"RNA_SIGNAL": rna[:20], "REFERENCE": rna[85:110]})},
    }
    (root / "fixture.json").write_text(json.dumps(fixture, indent=2))
    return fixture


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    print(json.dumps(generate(parser.parse_args().output.resolve()), indent=2))
