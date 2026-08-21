# -*- coding: utf-8 -*-
"""Build a data-free CIH-KG code bundle with a SHA-256 manifest."""

from __future__ import annotations

import csv
import hashlib
import json
import shutil
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parent
BUNDLE = ROOT / "CIH-KG-code-v1.0"
ARCHIVE = ROOT / "CIH-KG-code-v1.0.zip"

FILES = {
    "README.md": "CODE_RELEASE_README.md",
    "build_code_bundle.py": "build_code_bundle.py",
    "extract_cam_subset.py": "extract_cam_subset.py",
    "extract_chebi_subset.py": "extract_chebi_subset.py",
    "extract_gmrepo_subset.py": "extract_gmrepo_subset.py",
    "extract_disbiome_subset.py": "extract_disbiome_subset.py",
    "extract_ctd_drugbank_crosskg.py": "extract_ctd_drugbank_crosskg.py",
    "extract_acukg_subset.py": "extract_acukg_subset.py",
    "extract_suppkg_subset.py": "extract_suppkg_subset.py",
    "extract_napdi_subset.py": "extract_napdi_subset.py",
    "fetch_kampodb_snapshot.py": "fetch_kampodb_snapshot.py",
    "extract_kampodb_subset.py": "extract_kampodb_subset.py",
    "extract_psych_intervention_subset.py": "extract_psych_intervention_subset.py",
    "extract_psych_semmed_subset.py": "extract_psych_semmed_subset.py",
    "extract_idisk2_subset.py": "extract_idisk2_subset.py",
    "extract_ncbi_subset.py": "extract_ncbi_subset.py",
    "extract_hgnc_subset.py": "extract_hgnc_subset.py",
    "build_cam_kg.py": "build_cam_kg.py",
    "build_cih_kg_v1.py": "build_cih_kg_v1.py",
    "export_cimkg_to_kgx.py": "export_cimkg_to_kgx.py",
    "schema_config.yaml": "schema_config.yaml",
    "biolink_relation_mapping_active.csv": "biolink_relation_mapping_active.csv",
    "kge_common.py": "kge_common.py",
    "kge_benchmark_v2.py": "kge_benchmark_v2.py",
    "kge_ablation_v2.py": "kge_ablation_v2.py",
    "ctgov_benchmark.py": "ctgov_benchmark.py",
    "ctgov_benchmark_eval.py": "ctgov_benchmark_eval.py",
    "freeze_ctgov_mapping_catalog.py": "freeze_ctgov_mapping_catalog.py",
    "prepare_ctgov_mapping_review.py": "prepare_ctgov_mapping_review.py",
    "freeze_reproducibility_manifest.py": "freeze_reproducibility_manifest.py",
    "kge_eval/README.md": "kge_eval/README.md",
    "kge_eval/RESULTS_SUMMARY.md": "kge_eval/RESULTS_SUMMARY.md",
    "kge_eval/REPRODUCIBILITY_MANIFEST.json": "kge_eval/REPRODUCIBILITY_MANIFEST.json",
    "kge_eval/requirements.txt": "kge_eval/requirements.txt",
    "tests/test_ctgov_benchmark.py": "tests/test_ctgov_benchmark.py",
    "tests/test_kge_v2.py": "tests/test_kge_v2.py",
    "CAM_KG_PIPELINE.md": "CAM_KG_PIPELINE.md",
    "load_cih_kg.py": "CIH-KG-v1.0/load_cih_kg.py",
    "CIH-KG-v1.0/SOURCE_LICENSE_STATUS.md": "CIH-KG-v1.0/SOURCE_LICENSE_STATUS.md",
}

SANITIZED_RELATION_MAPPING_COLUMNS = (
    "original_relation_type",
    "subject_entity_type",
    "object_entity_type",
    "mapped_biolink_relation_type",
    "refined_biolink_relation_type",
    "confidence",
    "original_source",
    "Note",
)
REMOVED_RELATION_MAPPING_COLUMNS = (
    "example_subject",
    "example_relation",
    "example_object",
    "example_triple",
)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def main() -> None:
    if BUNDLE.exists() or ARCHIVE.exists():
        raise FileExistsError(
            "Code bundle already exists; remove or archive it intentionally before rebuilding."
        )
    missing = [source for source in FILES.values() if not (ROOT / source).exists()]
    if missing:
        raise FileNotFoundError(f"Bundle inputs are missing: {missing}")

    records = []
    for destination, source in sorted(FILES.items()):
        source_path = ROOT / source
        destination_path = BUNDLE / destination
        destination_path.parent.mkdir(parents=True, exist_ok=True)
        if destination == "biolink_relation_mapping_active.csv":
            with source_path.open(encoding="utf-8-sig", newline="") as input_handle:
                reader = csv.DictReader(input_handle)
                expected_columns = set(SANITIZED_RELATION_MAPPING_COLUMNS) | set(
                    REMOVED_RELATION_MAPPING_COLUMNS
                )
                missing_columns = expected_columns - set(reader.fieldnames or ())
                if missing_columns:
                    raise ValueError(
                        "Relation mapping is missing required columns: "
                        f"{sorted(missing_columns)}"
                    )
                with destination_path.open(
                    "w", encoding="utf-8", newline=""
                ) as output_handle:
                    writer = csv.DictWriter(
                        output_handle,
                        fieldnames=SANITIZED_RELATION_MAPPING_COLUMNS,
                    )
                    writer.writeheader()
                    for row in reader:
                        writer.writerow(
                            {
                                column: row.get(column, "")
                                for column in SANITIZED_RELATION_MAPPING_COLUMNS
                            }
                        )
        else:
            shutil.copy2(source_path, destination_path)
        records.append(
            {
                "path": destination.replace("\\", "/"),
                "bytes": destination_path.stat().st_size,
                "sha256": sha256(destination_path),
            }
        )

    manifest = {
        "schema": "CIH-KG-code-bundle-v1",
        "created_at_utc": datetime.now(timezone.utc)
        .replace(microsecond=0)
        .isoformat(),
        "release_status": (
            "Local submission-preparation artifact; no public URL or code licence "
            "has been assigned."
        ),
        "contains_source_derived_data": False,
        "sanitized_artifacts": {
            "biolink_relation_mapping_active.csv": {
                "removed_columns": list(REMOVED_RELATION_MAPPING_COLUMNS),
                "reason": "Remove illustrative graph records from the data-free bundle.",
            }
        },
        "files": records,
    }
    manifest_path = BUNDLE / "CODE_MANIFEST.json"
    with manifest_path.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(manifest, handle, indent=2, ensure_ascii=False, sort_keys=True)
        handle.write("\n")

    shutil.make_archive(str(ARCHIVE.with_suffix("")), "zip", ROOT, BUNDLE.name)
    print(
        f"Built {BUNDLE} and {ARCHIVE} with {len(records)} code/documentation files."
    )


if __name__ == "__main__":
    main()
