# -*- coding: utf-8 -*-
"""Create a deterministic, stratified author-review sheet for CT.gov mappings."""

from __future__ import annotations

import csv
import hashlib
from collections import defaultdict
from pathlib import Path

from ctgov_benchmark import normalize


ROOT = Path(__file__).resolve().parent
AUDIT = ROOT / "kge_eval" / "ctgov_mapping_audit_v3.tsv"
CATALOG = ROOT / "kge_eval" / "ctgov_mapping_catalog_v3.tsv"
OUTPUT = ROOT / "kge_eval" / "ctgov_mapping_review_sample_v3.tsv"
SAMPLE_SEED = "CIH-KG-ctgov-manual-review-v3-seed-42"
QUOTAS = {
    "alias_unique_supplement": 30,
    "preferred_unique_chebi": 30,
    "preferred_unique_chemical": 10,
    "preferred_unique_supplement": 50,
}


def stable_key(value: str) -> str:
    return hashlib.sha256(f"{SAMPLE_SEED}|{value}".encode("utf-8")).hexdigest()


def main() -> None:
    with CATALOG.open(encoding="utf-8", newline="") as handle:
        catalog = {
            row["id"]: row for row in csv.DictReader(handle, delimiter="\t")
        }

    unique = {}
    with AUDIT.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["mapping_rule"] not in QUOTAS or not row["mapped_id"]:
                continue
            key = (
                row["normalized_name"],
                row["mapped_id"],
                row["mapping_rule"],
            )
            record = unique.setdefault(
                key,
                {
                    "mapping_rule": row["mapping_rule"],
                    "normalized_intervention": row["normalized_name"],
                    "mapped_id": row["mapped_id"],
                    "intervention_labels": set(),
                    "example_nct_ids": set(),
                },
            )
            record["intervention_labels"].add(row["intervention_name"])
            record["example_nct_ids"].add(row["nct_id"])

    by_rule = defaultdict(list)
    for record in unique.values():
        by_rule[record["mapping_rule"]].append(record)

    selected = []
    for rule, quota in QUOTAS.items():
        ranked = sorted(
            by_rule[rule],
            key=lambda record: stable_key(
                "|".join(
                    (
                        record["normalized_intervention"],
                        record["mapped_id"],
                        record["mapping_rule"],
                    )
                )
            ),
        )
        selected.extend(ranked[:quota])

    fieldnames = [
        "sample_id",
        "mapping_rule",
        "intervention_labels",
        "normalized_intervention",
        "mapped_id",
        "mapped_name",
        "mapped_aliases",
        "example_nct_ids",
        "automated_lexical_check",
        "reviewer_decision",
        "reviewer",
        "review_notes",
    ]
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for index, record in enumerate(
            sorted(
                selected,
                key=lambda item: (
                    item["mapping_rule"],
                    stable_key(item["normalized_intervention"] + "|" + item["mapped_id"]),
                ),
            ),
            1,
        ):
            target = catalog[record["mapped_id"]]
            lexical_targets = {normalize(target["name"])}
            lexical_targets.update(
                normalize(alias) for alias in target["aliases"].split("|") if alias
            )
            writer.writerow(
                {
                    "sample_id": f"MAP-{index:03d}",
                    "mapping_rule": record["mapping_rule"],
                    "intervention_labels": " | ".join(
                        sorted(record["intervention_labels"])
                    ),
                    "normalized_intervention": record["normalized_intervention"],
                    "mapped_id": record["mapped_id"],
                    "mapped_name": target["name"],
                    "mapped_aliases": target["aliases"],
                    "example_nct_ids": "|".join(
                        sorted(record["example_nct_ids"])[:5]
                    ),
                    "automated_lexical_check": (
                        "pass"
                        if record["normalized_intervention"] in lexical_targets
                        else "fail"
                    ),
                    "reviewer_decision": "",
                    "reviewer": "",
                    "review_notes": "",
                }
            )

    print(
        f"Wrote {len(selected)} deterministic mapping-review rows to {OUTPUT}. "
        "Human review columns remain intentionally blank."
    )


if __name__ == "__main__":
    main()
