#!/usr/bin/env python3
"""Extract registered representative frames from persisted aligned DCDs."""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
from pathlib import Path

import mdtraj as md
import numpy as np
from openmm import XmlSerializer, unit
from openmm.app import PDBFile


SOLVENT_NAMES = {"HOH", "WAT", "TIP3", "NA", "CL", "Na+", "Cl-"}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser()
    parser.add_argument("--selection", type=Path, required=True)
    parser.add_argument("--production-root", type=Path, required=True)
    parser.add_argument("--analysis-root", type=Path, required=True)
    parser.add_argument("--output-root", type=Path, required=True)
    return parser.parse_args()


def topology(path: Path) -> md.Topology:
    with gzip.open(path, "rt", encoding="ascii") as handle:
        pdb = PDBFile(handle)
    solute = [atom.index for atom in pdb.topology.atoms() if atom.residue.name not in SOLVENT_NAMES]
    return md.Topology.from_openmm(pdb.topology).subset(solute)


def main() -> None:
    args = parse_args()
    with args.selection.open(encoding="utf-8") as handle:
        selections = list(csv.DictReader(handle, delimiter="\t"))
    if len(selections) != 12:
        raise RuntimeError("selection manifest must contain 12 receptor-pose cells")
    args.output_root.mkdir(parents=True, exist_ok=True)
    records = []
    for row in selections:
        run_id = row["selected_run_id"]
        run_root = args.production_root / run_id
        dcd = args.analysis_root / "per_run" / run_id / "whole_unwrapped_backbone_aligned_50ps_v01.dcd"
        topology_path = run_root / "build/formal_solute_topology_v01.pdb.gz"
        frame_index = int(row["selected_frame_index_0based"])
        if not dcd.is_file() or not topology_path.is_file():
            raise FileNotFoundError(f"missing input for {run_id}")
        frame = md.load_frame(str(dcd), frame_index, top=topology(topology_path))
        if frame.n_frames != 1 or not np.isfinite(frame.xyz).all():
            raise RuntimeError(f"{run_id}: extracted frame is invalid")
        stem = f"{row['receptor_id']}_{row['pose_id']}_representative_100ns_v01"
        plain = args.output_root / f"{stem}.pdb"
        zipped = args.output_root / f"{stem}.pdb.gz"
        frame.save_pdb(str(plain))
        with plain.open("rb") as source, gzip.open(zipped, "wb", compresslevel=9) as target:
            target.write(source.read())
        plain.unlink()
        records.append(
            {
                **row,
                "aligned_DCD_sha256": sha256(dcd),
                "topology_sha256": sha256(topology_path),
                "snapshot_file": zipped.name,
                "snapshot_bytes": zipped.stat().st_size,
                "snapshot_sha256": sha256(zipped),
                "coordinates_finite": True,
            }
        )
    manifest = args.output_root / "formal_MD_structure_snapshot_extraction_manifest_v01.tsv"
    with manifest.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(records[0]), delimiter="\t")
        writer.writeheader()
        writer.writerows(records)
    summary = {
        "schema_version": "formal-MD-structure-snapshot-extraction-v01",
        "status": "PASS",
        "snapshots": len(records),
        "selection_manifest_sha256": sha256(args.selection),
        "extraction_manifest_sha256": sha256(manifest),
    }
    (args.output_root / "formal_MD_structure_snapshot_extraction_audit_v01.json").write_text(
        json.dumps(summary, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
