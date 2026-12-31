# -*- coding: utf-8 -*-
"""Freeze the node labels and aliases used by the ClinicalTrials.gov mapper."""

from __future__ import annotations

import csv
import hashlib
import json
import re
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parent
BIOCYPHER_DIR = ROOT / "biocypher-out"
OUTPUT = ROOT / "kge_eval" / "ctgov_mapping_catalog_v3.tsv"
METADATA = ROOT / "kge_eval" / "ctgov_mapping_catalog_v3.meta.json"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def source_paths(base: str) -> list[Path]:
    header = BIOCYPHER_DIR / f"{base}-header.csv"
    parts = sorted(BIOCYPHER_DIR.glob(f"{base}-part*.csv"))
    if not header.exists() or not parts:
        raise FileNotFoundError(f"Missing BioCypher files for {base}")
    return [header, *parts]


def source_rows(base: str):
    paths = source_paths(base)
    with paths[0].open(encoding="utf-8", newline="") as handle:
        columns = next(csv.reader(handle, delimiter=";"))
    index = {column: position for position, column in enumerate(columns)}
    for path in paths[1:]:
        with path.open(encoding="utf-8", newline="") as handle:
            for fields in csv.reader(handle, delimiter=";"):
                if fields:
                    yield index, fields


def main() -> None:
    records = {}
    source_files = []
    for base, node_type in (
        ("SupplementIngredient", "supplement"),
        ("Chemical", "chemical"),
        ("Disease", "disease"),
    ):
        source_files.extend(source_paths(base))
        for index, fields in source_rows(base):
            required = [index[":ID"], index["name"]]
            if len(fields) <= max(required):
                continue
            node_id = fields[index[":ID"]]
            aliases = []
            if base == "SupplementIngredient" and "terms" in index and index["terms"] < len(fields):
                aliases = sorted(
                    {
                        alias.strip()
                        for alias in fields[index["terms"]].split("|")
                        if alias.strip()
                    }
                )
            mesh_match = re.search(r"mesh/(C?D\d+)$", node_id)
            record = {
                "id": node_id,
                "name": fields[index["name"]],
                "node_type": node_type,
                "aliases": "|".join(aliases),
                "mesh_id": mesh_match.group(1) if mesh_match else "",
            }
            existing = records.get(node_id)
            if existing is not None and existing != record:
                raise AssertionError(f"Conflicting mapping-catalog record for {node_id}")
            records[node_id] = record

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = ["id", "name", "node_type", "aliases", "mesh_id"]
    with OUTPUT.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(records[node_id] for node_id in sorted(records))

    metadata = {
        "schema": "CIH-KG-ctgov-mapping-catalog-v3",
        "created_at_utc": datetime.now(timezone.utc)
        .replace(microsecond=0)
        .isoformat(),
        "output": str(OUTPUT.relative_to(ROOT)).replace("\\", "/"),
        "output_sha256": sha256(OUTPUT),
        "record_count": len(records),
        "node_type_counts": dict(
            sorted(Counter(record["node_type"] for record in records.values()).items())
        ),
        "source_artifacts": [
            {
                "path": str(path.relative_to(ROOT)).replace("\\", "/"),
                "bytes": path.stat().st_size,
                "sha256": sha256(path),
            }
            for path in sorted(set(source_files))
        ],
    }
    with METADATA.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(metadata, handle, indent=2, ensure_ascii=False, sort_keys=True)
        handle.write("\n")
    print(
        f"Wrote {len(records):,} mapping records to {OUTPUT} "
        f"(SHA-256 {metadata['output_sha256']})"
    )


if __name__ == "__main__":
    main()
