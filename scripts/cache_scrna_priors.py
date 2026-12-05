"""Fetch scRNA activity priors explicitly in a network-enabled setup job."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import signal
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path
from tempfile import TemporaryDirectory

import decoupler as dc


def timed_out(*_args):
    raise TimeoutError("upstream resource exceeded download time limit")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--mouse", action="store_true", help="Also attempt the mouse orthology downloads")
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    manifest = {
        "decoupler_version": version("decoupler"),
        "slurm_job_id": os.environ.get("SLURM_JOB_ID"),
        "resources": {},
    }
    signal.signal(signal.SIGALRM, timed_out)
    with TemporaryDirectory(dir=args.output) as stage:
        for organism in ("human", "mouse") if args.mouse else ("human",):
            for kind in ("progeny", "collectri"):
                suffix = "_top500" if kind == "progeny" else ""
                name = f"{kind}_{organism}{suffix}.tsv"
                row = manifest["resources"][name] = {
                    "organism": organism,
                    "source": "https://omnipathdb.org/queries/annotations" if suffix else
                    "https://zenodo.org/records/8192729/files/CollecTRI_regulons.csv",
                }
                try:
                    signal.alarm(90)
                    if kind == "progeny":
                        frame = dc.op.progeny(organism=organism, top=500).rename(columns={"padj": "p_value"})
                        columns = ["source", "target", "weight", "p_value"]
                        if frame.source.nunique() != 14:
                            raise ValueError("PROGENy must include all 14 pathways")
                    else:
                        frame = dc.op.collectri(organism=organism)
                        columns = ["source", "target", "weight"]
                        if frame.source.nunique() < 100:
                            raise ValueError("CollecTRI contains too few regulators")
                    path = Path(stage) / name
                    frame[columns].sort_values(["source", "target"]).to_csv(path, sep="\t", index=False)
                    row.update(status="ready", timestamp=datetime.now(timezone.utc).isoformat(),
                               rows=len(frame), columns=columns, sources=int(frame.source.nunique()),
                               sha256=hashlib.sha256(path.read_bytes()).hexdigest())
                    path.replace(args.output / name)
                except Exception as exc:
                    row.update(status="failed", reason=f"{type(exc).__name__}: {exc}")
                finally:
                    signal.alarm(0)
                print(name, row, flush=True)
        path = Path(stage) / "priors_manifest.json"
        path.write_text(json.dumps(manifest, indent=2) + "\n")
        path.replace(args.output / path.name)
    if any(row["status"] != "ready" for row in manifest["resources"].values() if row["organism"] == "human"):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
