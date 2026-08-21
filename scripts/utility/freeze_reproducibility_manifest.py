# -*- coding: utf-8 -*-
"""Validate CIH-KG release/evaluation consistency and write a frozen manifest."""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import platform
import re
import statistics
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parent
DEFAULT_OUTPUT = ROOT / "kge_eval" / "REPRODUCIBILITY_MANIFEST.json"
BIOCYPHER_OUTPUT = ROOT / "biocypher-out"

REQUIRED_ARTIFACTS = {
    "release_nodes": ROOT / "CIH-KG-v1.0" / "cih_kg_nodes.tsv",
    "release_edges": ROOT / "CIH-KG-v1.0" / "cih_kg_edges.tsv",
    "release_loader": ROOT / "CIH-KG-v1.0" / "load_cih_kg.py",
    "release_readme": ROOT / "CIH-KG-v1.0" / "README.md",
    "source_license_status": ROOT
    / "CIH-KG-v1.0"
    / "SOURCE_LICENSE_STATUS.md",
    "evaluation_triples": ROOT / "kge_eval" / "all_triples.tsv",
    "evaluation_readme": ROOT / "kge_eval" / "README.md",
    "results_summary": ROOT / "kge_eval" / "RESULTS_SUMMARY.md",
    "ctgov_raw_snapshot": ROOT / "kge_eval" / "ctgov_raw_v3.json",
    "ctgov_mapping_catalog": ROOT / "kge_eval" / "ctgov_mapping_catalog_v3.tsv",
    "ctgov_mapping_catalog_metadata": ROOT
    / "kge_eval"
    / "ctgov_mapping_catalog_v3.meta.json",
    "ctgov_mapping_audit": ROOT / "kge_eval" / "ctgov_mapping_audit_v3.tsv",
    "ctgov_mapping_review_template": ROOT
    / "kge_eval"
    / "ctgov_mapping_review_sample_v3.tsv",
    "disbiome_intermediate": ROOT / "disbiome_edges.csv",
    "provenance_spot_check": ROOT
    / "kge_eval"
    / "provenance_spot_check_v1.tsv",
    "provenance_spot_check_report": ROOT
    / "kge_eval"
    / "PROVENANCE_SPOT_CHECK.md",
    "ctgov_benchmark": ROOT / "kge_eval" / "ctgov_benchmark_v3.json",
    "ctgov_results": ROOT / "kge_eval" / "ctgov_results_v3.json",
    "ctgov_embedding_checkpoint": ROOT / "kge_eval" / "rotate_entity_emb_v3.pt",
    "release_builder": ROOT / "build_cih_kg_v1.py",
    "code_bundle_builder": ROOT / "build_code_bundle.py",
    "code_release_readme": ROOT / "CODE_RELEASE_README.md",
    "pipeline_documentation": ROOT / "CAM_KG_PIPELINE.md",
    "integration_builder": ROOT / "build_cam_kg.py",
    "schema_configuration": ROOT / "schema_config.yaml",
    "biolink_relation_mapping": ROOT / "biolink_relation_mapping_active.csv",
    "kgx_exporter": ROOT / "export_cimkg_to_kgx.py",
    "ctgov_mapping_catalog_builder": ROOT / "freeze_ctgov_mapping_catalog.py",
    "ctgov_mapping_review_builder": ROOT / "prepare_ctgov_mapping_review.py",
    "ctgov_builder": ROOT / "ctgov_benchmark.py",
    "ctgov_evaluator": ROOT / "ctgov_benchmark_eval.py",
    "kge_common": ROOT / "kge_common.py",
    "kge_multiseed_script": ROOT / "kge_benchmark_v2.py",
    "integration_ablation_script": ROOT / "kge_ablation_v2.py",
    "kge_requirements": ROOT / "kge_eval" / "requirements.txt",
    "ctgov_tests": ROOT / "tests" / "test_ctgov_benchmark.py",
    "kge_v2_tests": ROOT / "tests" / "test_kge_v2.py",
}

REQUIRED_RESULT_ARTIFACTS = {
    "kge_comparator_results": ROOT
    / "kge_eval"
    / "kge_benchmark_v2_comparator_results.json",
    "kge_multiseed_results": ROOT / "kge_eval" / "kge_benchmark_v2_results.json",
    "integration_ablation_results": ROOT / "kge_eval" / "kge_ablation_v2_results.json",
}


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    return parser.parse_args()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def artifact_record(path: Path):
    return {
        "path": str(path.relative_to(ROOT)).replace("\\", "/"),
        "bytes": path.stat().st_size,
        "sha256": sha256(path),
    }


def load_integration_source_attribution(directory: Path):
    if not directory.is_dir():
        raise FileNotFoundError(f"BioCypher output directory is missing: {directory}")
    edge_rows = 0
    source_native_rows = 0
    rows_without_native_source = 0
    microbe_source_counts = Counter()
    for header_path in sorted(directory.glob("*-header.csv")):
        base = header_path.name[: -len("-header.csv")]
        part_paths = sorted(directory.glob(f"{base}-part*.csv"))
        if not part_paths:
            continue
        header_line = header_path.read_text(encoding="utf-8-sig").splitlines()[0]
        columns = next(csv.reader([header_line], delimiter=";"))
        if ":START_ID" not in columns:
            continue
        clean_columns = [
            column if column.startswith(":") else column.split(":", 1)[0]
            for column in columns
        ]
        source_indices = [
            clean_columns.index(name)
            for name in ("source_name", "source")
            if name in clean_columns
        ]
        for part_path in part_paths:
            with part_path.open(
                encoding="utf-8-sig", errors="replace", newline=""
            ) as handle:
                for row in csv.reader(handle, delimiter=";", quotechar="'"):
                    edge_rows += 1
                    source = ""
                    for index in source_indices:
                        if index < len(row) and row[index].strip():
                            source = row[index].strip()
                            break
                    if source:
                        source_native_rows += 1
                    else:
                        rows_without_native_source += 1
                    if base == "Microbe_disease_association":
                        microbe_source_counts[source] += 1
    if (
        edge_rows != 963_789
        or source_native_rows != 962_329
        or rows_without_native_source != 1_460
    ):
        raise AssertionError(
            "Integration-stage source-attribution counts do not reconcile: "
            f"edges={edge_rows}, native={source_native_rows}, "
            f"without_native_source={rows_without_native_source}"
        )
    expected_microbe_sources = Counter({"GMrepo_v3": 13_770, "Disbiome": 10_717})
    if microbe_source_counts != expected_microbe_sources:
        raise AssertionError(
            "Integration-stage microbe source counts do not reconcile: "
            f"{microbe_source_counts}"
        )
    return {
        "edge_record_count": edge_rows,
        "source_native_edge_count": source_native_rows,
        "edge_count_without_native_source": rows_without_native_source,
        "microbe_disease_source_counts": dict(microbe_source_counts),
    }


def load_release_nodes(path: Path):
    node_ids = set()
    type_counts = Counter()
    blank_names = 0
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            node_id = row["id"]
            if node_id in node_ids:
                raise AssertionError(f"Duplicate release node identifier: {node_id}")
            node_ids.add(node_id)
            type_counts[row["node_type"]] += 1
            if not row["name"].strip():
                blank_names += 1
    if blank_names:
        raise AssertionError(f"{blank_names} release nodes have an empty name")
    return node_ids, type_counts


def load_release_edges(path: Path, node_ids):
    edge_rows = 0
    unique_triples = set()
    relation_counts = Counter()
    source_counts = Counter()
    blank_sources = 0
    nonblank_pubmed_rows = 0
    dangling = []
    with path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            edge_rows += 1
            subject = row["subject"]
            object_ = row["object"]
            if subject not in node_ids or object_ not in node_ids:
                if len(dangling) < 10:
                    dangling.append([subject, row["relation"], object_])
            triple = (subject, row["relation"], object_)
            unique_triples.add(triple)
            relation_counts[row["relation"]] += 1
            source = row["source"].strip()
            if source:
                source_counts[source] += 1
            else:
                blank_sources += 1
            if row["pubmed_ids"].strip():
                nonblank_pubmed_rows += 1
    if dangling:
        raise AssertionError(f"Dangling release edges found: {dangling}")
    if blank_sources:
        raise AssertionError(f"{blank_sources} release edges have a blank source")
    return (
        edge_rows,
        unique_triples,
        relation_counts,
        source_counts,
        nonblank_pubmed_rows,
    )


def load_evaluation_triples(path: Path):
    triples = set()
    duplicate_rows = 0
    with path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            fields = tuple(line.rstrip("\n").split("\t"))
            if len(fields) != 3:
                raise AssertionError(
                    f"Malformed triple at {path}:{line_number}: {fields}"
                )
            if fields in triples:
                duplicate_rows += 1
            triples.add(fields)
    if duplicate_rows:
        raise AssertionError(
            f"Evaluation triple file contains {duplicate_rows} duplicate rows"
        )
    return triples


def validate_provenance_spot_check(
    path: Path, release_edges_path: Path, disbiome_intermediate_path: Path
):
    hash_fields = (
        "subject",
        "predicate",
        "relation",
        "object",
        "source",
        "pubmed_ids",
    )
    quotas = {
        "SuppKG_disease": 3,
        "SuppKG_gene": 3,
        "SuppKG_physiology": 3,
        "SuppKG_organism": 1,
        "CTD_chemical_gene": 5,
        "CTD_chemical_disease": 5,
    }
    expected_classes = Counter(
        {
            "no_blatant_mismatch": 12,
            "blatant_mismatch": 4,
            "unresolved_suspect": 4,
        }
    )
    with path.open(encoding="utf-8", newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    required_columns = {
        "sample_index",
        "stratum",
        "deterministic_order_hash",
        "classification",
        *hash_fields,
    }
    missing_columns = required_columns - set(rows[0] if rows else ())
    if missing_columns:
        raise AssertionError(
            f"Provenance spot check is missing columns: {sorted(missing_columns)}"
        )
    if len(rows) != sum(quotas.values()):
        raise AssertionError(
            f"Provenance spot check has {len(rows)} rows, expected {sum(quotas.values())}"
        )
    indices = [int(row["sample_index"]) for row in rows]
    if indices != list(range(1, len(rows) + 1)):
        raise AssertionError("Provenance spot-check indices are not contiguous")
    stratum_counts = Counter(row["stratum"] for row in rows)
    if stratum_counts != Counter(quotas):
        raise AssertionError(
            f"Provenance spot-check strata do not reconcile: {stratum_counts}"
        )
    classification_counts = Counter(row["classification"] for row in rows)
    if classification_counts != expected_classes:
        raise AssertionError(
            "Provenance spot-check classifications do not reconcile: "
            f"{classification_counts}"
        )

    sampled_hashes = {}
    sampled_exact_rows = Counter()
    distinct_pmids = set()
    for row in rows:
        payload = "\t".join(row[field] for field in hash_fields).encode("utf-8")
        computed_hash = hashlib.sha256(payload).hexdigest()
        if computed_hash != row["deterministic_order_hash"]:
            raise AssertionError(
                "Provenance ordering hash does not reconcile for sample "
                f"{row['sample_index']}"
            )
        sampled_hashes.setdefault(row["stratum"], []).append(computed_hash)
        sampled_exact_rows[tuple(row[field] for field in hash_fields)] += 1
        for pmid in row["pubmed_ids"].split("|"):
            if not re.fullmatch(r"\d+", pmid):
                raise AssertionError(
                    f"Malformed PMID in provenance sample {row['sample_index']}: {pmid}"
                )
            distinct_pmids.add(pmid)
    if len(distinct_pmids) != 34:
        raise AssertionError(
            f"Provenance spot check has {len(distinct_pmids)} distinct PMIDs, expected 34"
        )

    relation_to_stratum = {
        ("SuppKG", "Supplement_disease_association"): "SuppKG_disease",
        ("SuppKG", "Supplement_gene_association"): "SuppKG_gene",
        ("SuppKG", "Supplement_physiology_association"): "SuppKG_physiology",
        ("SuppKG", "Supplement_organism_association"): "SuppKG_organism",
        ("CTD_chem_gene_ixns", "Chemical_gene_association"): "CTD_chemical_gene",
        (
            "CTD_curated_chemicals_diseases",
            "Chemical_disease_association",
        ): "CTD_chemical_disease",
    }
    eligible_hashes = {stratum: [] for stratum in quotas}
    release_sample_matches = Counter()
    release_disbiome_source_rows = 0
    release_microbe_disease_rows = 0
    release_microbe_disease_gmrepo_rows = 0
    with release_edges_path.open(encoding="utf-8", newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row["source"] == "Disbiome":
                release_disbiome_source_rows += 1
            if row["relation"] == "Microbe_disease_association":
                release_microbe_disease_rows += 1
                if row["source"] == "GMRepo":
                    release_microbe_disease_gmrepo_rows += 1
            if not row["pubmed_ids"].strip():
                continue
            stratum = relation_to_stratum.get((row["source"], row["relation"]))
            if stratum is None:
                continue
            exact_row = tuple(row[field] for field in hash_fields)
            payload = "\t".join(exact_row).encode("utf-8")
            eligible_hashes[stratum].append(hashlib.sha256(payload).hexdigest())
            if exact_row in sampled_exact_rows:
                release_sample_matches[exact_row] += 1
    missing_release_rows = [
        exact_row
        for exact_row in sampled_exact_rows
        if release_sample_matches[exact_row] < sampled_exact_rows[exact_row]
    ]
    if missing_release_rows:
        raise AssertionError(
            "Provenance spot-check rows are absent from the frozen release: "
            f"{missing_release_rows[:3]}"
        )
    for stratum, quota in quotas.items():
        expected_hashes = sorted(eligible_hashes[stratum])[:quota]
        if sampled_hashes[stratum] != expected_hashes:
            raise AssertionError(
                f"Deterministic provenance selection does not reconcile for {stratum}"
            )
    # The v1.0 export-schema field-name mismatch was corrected: the exporter now
    # accepts both 'source'/'pmid' and 'source_name'/'sample_pubmed_ids'. The
    # microbe-disease relation must therefore carry its true per-row attribution
    # rather than a uniform GMRepo fallback. These assertions guard the corrected
    # state, so a regression back to the fallback labelling fails loudly.
    if release_disbiome_source_rows != 10_717:
        raise AssertionError(
            "Frozen release must carry 10,717 rows labelled source=Disbiome after "
            f"the export correction; found {release_disbiome_source_rows}"
        )
    if release_microbe_disease_rows != 24_487:
        raise AssertionError(
            "Frozen release microbe-disease row count does not match the "
            f"documented total; found {release_microbe_disease_rows}"
        )
    if release_microbe_disease_gmrepo_rows:
        raise AssertionError(
            "Frozen release still contains microbe-disease rows labelled with the "
            "GMRepo fallback token; the export correction has regressed"
        )
    with disbiome_intermediate_path.open(encoding="utf-8", newline="") as handle:
        disbiome_rows = list(csv.DictReader(handle))
    disbiome_rows_with_pmid = sum(
        bool(row.get("pmid", "").strip()) for row in disbiome_rows
    )
    if len(disbiome_rows) != 10_717 or disbiome_rows_with_pmid != 10_474:
        raise AssertionError(
            "Disbiome intermediate counts do not match the documented export "
            f"limitation: rows={len(disbiome_rows)}, "
            f"rows_with_pmid={disbiome_rows_with_pmid}"
        )
    return {
        "sample_rows": len(rows),
        "distinct_pmids": len(distinct_pmids),
        "stratum_counts": dict(stratum_counts),
        "classification_counts": dict(classification_counts),
        "known_release_metadata_limitation": {
            "release_rows_labelled_source_disbiome": release_disbiome_source_rows,
            "release_microbe_disease_rows": release_microbe_disease_rows,
            "release_microbe_disease_rows_labelled_gmrepo": (
                release_microbe_disease_gmrepo_rows
            ),
            "local_disbiome_rows": len(disbiome_rows),
            "local_disbiome_rows_with_pmid": disbiome_rows_with_pmid,
            "cause": (
                "The combined microbe-disease relation stores source/pmid, "
                "whereas the simplified v1.0 TSV exporter reads "
                "source_name/sample_pubmed_ids."
            ),
            "topology_affected": False,
        },
        "sampling_interpretation": (
            "Deterministic stratified single-auditor quality-control yields; "
            "not prevalence estimates, expert validation, or representative sampling."
        ),
    }


def validate_ctgov(raw_path: Path, catalog_path: Path, benchmark_path: Path, triples):
    raw = json.loads(raw_path.read_text(encoding="utf-8"))
    benchmark = json.loads(benchmark_path.read_text(encoding="utf-8"))
    nct_ids = [trial["nct_id"] for trial in raw["trials"]]
    if len(nct_ids) != len(set(nct_ids)):
        raise AssertionError("ClinicalTrials.gov snapshot contains duplicate NCT IDs")
    if not all(re.fullmatch(r"NCT\d{8}", nct_id) for nct_id in nct_ids):
        raise AssertionError("ClinicalTrials.gov snapshot contains malformed NCT IDs")
    held_out = {tuple(pair) for pair in benchmark["held_out"]}
    direct_overlap = {
        (head, tail)
        for head, _relation, tail in triples
        if (head, tail) in held_out
    }
    direct_overlap |= {
        (tail, head)
        for head, _relation, tail in triples
        if (tail, head) in held_out
    }
    if direct_overlap:
        raise AssertionError(
            f"ClinicalTrials.gov held-out pairs overlap graph edges: "
            f"{sorted(direct_overlap)[:10]}"
        )
    if benchmark["_meta"]["raw_sha256"] != sha256(raw_path):
        raise AssertionError("ClinicalTrials.gov raw snapshot hash does not reconcile")
    if benchmark["_meta"]["mapping_catalog_sha256"] != sha256(catalog_path):
        raise AssertionError("ClinicalTrials.gov mapping-catalog hash does not reconcile")
    if benchmark["_meta"]["builder_sha256"] != sha256(
        REQUIRED_ARTIFACTS["ctgov_builder"]
    ):
        raise AssertionError("ClinicalTrials.gov builder hash does not reconcile")
    return raw, benchmark


def validate_numeric_summary(summary, values, context):
    values = [float(value) for value in values]
    expected = {
        "n": len(values),
        "mean": statistics.fmean(values),
        "sd": statistics.stdev(values) if len(values) > 1 else None,
        "min": min(values),
        "max": max(values),
    }
    for key, expected_value in expected.items():
        recorded = summary.get(key)
        if expected_value is None:
            if recorded is not None:
                raise AssertionError(f"{context}.{key} should be null")
        elif not math.isclose(
            float(recorded), float(expected_value), rel_tol=1e-12, abs_tol=1e-12
        ):
            raise AssertionError(
                f"{context}.{key} does not reconcile: "
                f"recorded={recorded}, expected={expected_value}"
            )


def validate_benchmark_aggregate(result, path):
    runs = result.get("runs", [])
    if (
        result.get("completed_runs") != result.get("expected_runs")
        or len(runs) != result.get("expected_runs")
    ):
        raise AssertionError(f"{path.name} run counts do not reconcile")
    run_keys = [
        (run.get("model"), int(run.get("training_seed"))) for run in runs
    ]
    if len(run_keys) != len(set(run_keys)):
        raise AssertionError(f"{path.name} contains duplicate model/seed runs")
    aggregate = result.get("aggregate", {})
    models = sorted({model for model, _seed in run_keys})
    if sorted(aggregate) != models:
        raise AssertionError(f"{path.name} aggregate model keys do not reconcile")
    for model in models:
        model_runs = sorted(
            (run for run in runs if run["model"] == model),
            key=lambda run: int(run["training_seed"]),
        )
        model_aggregate = aggregate[model]
        expected_seeds = [int(run["training_seed"]) for run in model_runs]
        if model_aggregate.get("training_seeds") != expected_seeds:
            raise AssertionError(
                f"{path.name} {model} training-seed aggregate does not reconcile"
            )
        metric_names = sorted(model_runs[0]["metrics"])
        for metric in metric_names:
            values = [run["metrics"][metric] for run in model_runs]
            if not all(0.0 <= float(value) <= 1.0 for value in values):
                raise AssertionError(
                    f"{path.name} {model} {metric} is outside [0, 1]"
                )
            validate_numeric_summary(
                model_aggregate["overall"][metric],
                values,
                f"{path.name}.{model}.overall.{metric}",
            )
        validate_numeric_summary(
            model_aggregate["runtime_seconds"],
            [run["runtime_seconds"] for run in model_runs],
            f"{path.name}.{model}.runtime_seconds",
        )
        relation_names = sorted(
            set().union(
                *(set(run.get("per_relation", {})) for run in model_runs)
            )
        )
        if sorted(model_aggregate.get("per_relation", {})) != relation_names:
            raise AssertionError(
                f"{path.name} {model} per-relation keys do not reconcile"
            )
        for relation in relation_names:
            available = [
                run["per_relation"][relation]
                for run in model_runs
                if relation in run.get("per_relation", {})
            ]
            relation_aggregate = model_aggregate["per_relation"][relation]
            expected_counts = sorted(
                {int(item["test_triples"]) for item in available}
            )
            if relation_aggregate.get("test_triples") != expected_counts:
                raise AssertionError(
                    f"{path.name} {model} {relation} test counts do not reconcile"
                )
            for metric in metric_names:
                values = [item["metrics"][metric] for item in available]
                if not all(0.0 <= float(value) <= 1.0 for value in values):
                    raise AssertionError(
                        f"{path.name} {model} {relation} {metric} is outside [0, 1]"
                    )
                validate_numeric_summary(
                    relation_aggregate["metrics"][metric],
                    values,
                    f"{path.name}.{model}.{relation}.{metric}",
                )


def validate_ablation_aggregate(result, path):
    pairs = result.get("pairs", [])
    if (
        result.get("completed_settings") != result.get("expected_settings")
        or len(pairs) * 2 != result.get("expected_settings")
    ):
        raise AssertionError(f"{path.name} setting counts do not reconcile")
    pair_keys = [
        (pair.get("model"), int(pair.get("training_seed"))) for pair in pairs
    ]
    if len(pair_keys) != len(set(pair_keys)):
        raise AssertionError(f"{path.name} contains duplicate model/seed pairs")
    aggregate = result.get("aggregate", {})
    models = sorted({model for model, _seed in pair_keys})
    if sorted(aggregate) != models:
        raise AssertionError(f"{path.name} aggregate model keys do not reconcile")
    setting_names = ("full_graph", "microbe_disease_only")
    for pair in pairs:
        if set(pair.get("settings", {})) != set(setting_names):
            raise AssertionError(f"{path.name} has incomplete paired settings")
        for setting in setting_names:
            record = pair["settings"][setting]
            if (
                record.get("actual_optimizer_updates")
                != record.get("planned_optimizer_updates")
                or record.get("actual_optimizer_updates") != 10_600
            ):
                raise AssertionError(
                    f"{path.name} optimiser updates do not reconcile for "
                    f"{pair['model']} seed {pair['training_seed']} {setting}"
                )
            for metric, value in record["metrics"].items():
                if not 0.0 <= float(value) <= 1.0:
                    raise AssertionError(
                        f"{path.name} {pair['model']} {setting} {metric} "
                        "is outside [0, 1]"
                    )
        for metric, difference in pair["paired_difference"].items():
            full = float(pair["settings"]["full_graph"]["metrics"][metric])
            relation_only = float(
                pair["settings"]["microbe_disease_only"]["metrics"][metric]
            )
            expected_absolute = full - relation_only
            if not math.isclose(
                float(difference["absolute"]),
                expected_absolute,
                rel_tol=1e-12,
                abs_tol=1e-12,
            ):
                raise AssertionError(
                    f"{path.name} paired difference does not reconcile for "
                    f"{pair['model']} seed {pair['training_seed']} {metric}"
                )
    for model in models:
        model_pairs = sorted(
            (pair for pair in pairs if pair["model"] == model),
            key=lambda pair: int(pair["training_seed"]),
        )
        model_aggregate = aggregate[model]
        expected_seeds = [int(pair["training_seed"]) for pair in model_pairs]
        if model_aggregate.get("training_seeds") != expected_seeds:
            raise AssertionError(
                f"{path.name} {model} training-seed aggregate does not reconcile"
            )
        for setting in setting_names:
            setting_aggregate = model_aggregate["settings"][setting]
            update_counts = sorted(
                {
                    int(
                        pair["settings"][setting]["actual_optimizer_updates"]
                    )
                    for pair in model_pairs
                }
            )
            if setting_aggregate.get("optimizer_updates") != update_counts:
                raise AssertionError(
                    f"{path.name} {model} {setting} update counts do not reconcile"
                )
            for metric in model_pairs[0]["settings"][setting]["metrics"]:
                validate_numeric_summary(
                    setting_aggregate["metrics"][metric],
                    [
                        pair["settings"][setting]["metrics"][metric]
                        for pair in model_pairs
                    ],
                    f"{path.name}.{model}.{setting}.{metric}",
                )
            validate_numeric_summary(
                setting_aggregate["runtime_seconds"],
                [
                    pair["settings"][setting]["runtime_seconds"]
                    for pair in model_pairs
                ],
                f"{path.name}.{model}.{setting}.runtime_seconds",
            )
        for metric in model_pairs[0]["paired_difference"]:
            for component in ("absolute", "relative_percent"):
                validate_numeric_summary(
                    model_aggregate[
                        "paired_full_minus_microbe_disease_only"
                    ][metric][component],
                    [
                        pair["paired_difference"][metric][component]
                        for pair in model_pairs
                    ],
                    f"{path.name}.{model}.paired.{metric}.{component}",
                )


def validate_v2_result_aggregate(result, path):
    if "runs" in result:
        validate_benchmark_aggregate(result, path)
    elif "pairs" in result:
        validate_ablation_aggregate(result, path)
    else:
        raise AssertionError(f"{path.name} has an unrecognised v2 result layout")


def validate_result_metadata(
    path: Path,
    triples_hash: str,
    expected_script=None,
    expected_helper=None,
):
    result = json.loads(path.read_text(encoding="utf-8"))
    meta = result.get("_meta", {})
    recorded_hash = meta.get("triples_sha256") or result.get("input", {}).get("sha256")
    if recorded_hash and recorded_hash.lower() != triples_hash.lower():
        raise AssertionError(
            f"{path.name} references triples hash {recorded_hash}, expected {triples_hash}"
        )
    if result.get("schema_version") == "2.0" and result.get("status") != "complete":
        raise AssertionError(f"{path.name} is not a complete v2 result artifact")
    if result.get("schema_version") == "2.0":
        validate_v2_result_aggregate(result, path)
    if expected_script is not None:
        recorded_script_hash = result.get("script", {}).get("sha256")
        if recorded_script_hash != sha256(expected_script):
            raise AssertionError(f"{path.name} script hash does not reconcile")
    if expected_helper is not None:
        recorded_helper_hash = result.get("script", {}).get("helper_sha256")
        if recorded_helper_hash != sha256(expected_helper):
            raise AssertionError(f"{path.name} helper hash does not reconcile")
    if meta:
        return meta
    return {
        "schema_version": result.get("schema_version"),
        "status": result.get("status"),
        "input_sha256": recorded_hash,
        "completed_utc": result.get("completed_utc"),
        "completed_runs": result.get("completed_runs"),
        "expected_runs": result.get("expected_runs"),
        "completed_settings": result.get("completed_settings"),
        "expected_settings": result.get("expected_settings"),
    }


def validate_ctgov_result_metadata(
    path: Path, triples_hash: str, benchmark_hash: str, nodes_hash: str
):
    result = json.loads(path.read_text(encoding="utf-8"))
    meta = result.get("_meta", {})
    expected = {
        "triples_sha256": triples_hash,
        "benchmark_sha256": benchmark_hash,
        "nodes_sha256": nodes_hash,
        "evaluator_sha256": sha256(REQUIRED_ARTIFACTS["ctgov_evaluator"]),
        "kge_common_sha256": sha256(REQUIRED_ARTIFACTS["kge_common"]),
    }
    mismatches = {
        key: {"recorded": meta.get(key), "expected": value}
        for key, value in expected.items()
        if meta.get(key, "").lower() != value.lower()
    }
    if mismatches:
        raise AssertionError(
            f"{path.name} dependency hashes do not reconcile: {mismatches}"
        )
    return meta


def main():
    args = parse_args()
    required_paths = {
        **REQUIRED_ARTIFACTS,
        **REQUIRED_RESULT_ARTIFACTS,
    }
    missing = [str(path) for path in required_paths.values() if not path.exists()]
    if missing:
        raise FileNotFoundError(f"Required artifacts are missing: {missing}")

    node_ids, node_type_counts = load_release_nodes(
        REQUIRED_ARTIFACTS["release_nodes"]
    )
    integration_source_attribution = load_integration_source_attribution(
        BIOCYPHER_OUTPUT
    )
    (
        edge_rows,
        release_triples,
        relation_counts,
        source_counts,
        nonblank_pubmed_rows,
    ) = load_release_edges(REQUIRED_ARTIFACTS["release_edges"], node_ids)
    evaluation_triples = load_evaluation_triples(
        REQUIRED_ARTIFACTS["evaluation_triples"]
    )
    if release_triples != evaluation_triples:
        raise AssertionError(
            "Evaluation triples are not exactly the de-duplicated release edge triples: "
            f"release-only={len(release_triples - evaluation_triples)}, "
            f"evaluation-only={len(evaluation_triples - release_triples)}"
        )

    raw, ctgov = validate_ctgov(
        REQUIRED_ARTIFACTS["ctgov_raw_snapshot"],
        REQUIRED_ARTIFACTS["ctgov_mapping_catalog"],
        REQUIRED_ARTIFACTS["ctgov_benchmark"],
        evaluation_triples,
    )
    provenance_spot_check = validate_provenance_spot_check(
        REQUIRED_ARTIFACTS["provenance_spot_check"],
        REQUIRED_ARTIFACTS["release_edges"],
        REQUIRED_ARTIFACTS["disbiome_intermediate"],
    )
    catalog_metadata = json.loads(
        REQUIRED_ARTIFACTS["ctgov_mapping_catalog_metadata"].read_text(
            encoding="utf-8"
        )
    )
    catalog_hash = sha256(REQUIRED_ARTIFACTS["ctgov_mapping_catalog"])
    if catalog_metadata.get("output_sha256") != catalog_hash:
        raise AssertionError("ClinicalTrials.gov mapping-catalog metadata is stale")
    triples_hash = sha256(REQUIRED_ARTIFACTS["evaluation_triples"])
    result_metadata = {
        "ctgov_results": validate_ctgov_result_metadata(
            REQUIRED_ARTIFACTS["ctgov_results"],
            triples_hash,
            sha256(REQUIRED_ARTIFACTS["ctgov_benchmark"]),
            sha256(REQUIRED_ARTIFACTS["release_nodes"]),
        )
    }
    result_scripts = {
        "kge_comparator_results": (
            REQUIRED_ARTIFACTS["kge_multiseed_script"],
            None,
        ),
        "kge_multiseed_results": (
            REQUIRED_ARTIFACTS["kge_multiseed_script"],
            None,
        ),
        "integration_ablation_results": (
            REQUIRED_ARTIFACTS["integration_ablation_script"],
            REQUIRED_ARTIFACTS["kge_multiseed_script"],
        ),
    }
    for name, (script_path, helper_path) in result_scripts.items():
        path = REQUIRED_RESULT_ARTIFACTS[name]
        result_metadata[name] = validate_result_metadata(
            path,
            triples_hash,
            expected_script=script_path,
            expected_helper=helper_path,
        )

    artifacts = {
        name: artifact_record(path) for name, path in REQUIRED_ARTIFACTS.items()
    }
    artifacts.update(
        {
            name: artifact_record(path)
            for name, path in REQUIRED_RESULT_ARTIFACTS.items()
        }
    )
    output = {
        "manifest_schema": "CIH-KG-reproducibility-manifest-v1",
        "created_at_utc": datetime.now(timezone.utc)
        .replace(microsecond=0)
        .isoformat(),
        "release_status": (
            "Internal collaboration-only research snapshot; this manifest does not "
            "grant redistribution permission."
        ),
        "graph": {
            "node_count": len(node_ids),
            "edge_record_count": edge_rows,
            "unique_triple_count": len(release_triples),
            "entity_count_in_triples": len(
                {value for head, _relation, tail in release_triples for value in (head, tail)}
            ),
            "relationship_type_count": len(relation_counts),
            "duplicate_edge_record_count": edge_rows - len(release_triples),
            "dangling_endpoint_count": 0,
            "blank_node_name_count": 0,
            "node_type_counts": dict(node_type_counts.most_common()),
            "relationship_type_counts": dict(relation_counts.most_common()),
            "release_source_counts": dict(source_counts.most_common()),
            "release_rows_with_nonblank_pubmed_ids": nonblank_pubmed_rows,
        },
        "integration_stage_source_attribution": integration_source_attribution,
        "ctgov_benchmark": {
            "retrieved_at_utc": raw["_meta"]["retrieved_at_utc"],
            "api_total_count": raw["_meta"]["api_total_count"],
            "studies_fetched": len(raw["trials"]),
            "mapped_pair_count": ctgov["_meta"]["mapped_pair_count"],
            "direct_pairs_excluded": ctgov["_meta"]["in_graph_pair_count"],
            "held_out_pair_count": ctgov["_meta"]["held_out_pair_count"],
            "mapping_catalog_record_count": catalog_metadata["record_count"],
            "mapping_catalog_sha256": catalog_hash,
            "mapping_policy": ctgov["_meta"]["mapping_policy"],
            "pair_semantics": ctgov["_meta"]["pair_semantics"],
        },
        "provenance_spot_check": provenance_spot_check,
        "result_metadata": result_metadata,
        "runtime": {
            "python": platform.python_version(),
            "platform": platform.platform(),
        },
        "artifacts": artifacts,
        "validation": {
            "release_node_ids_unique": True,
            "release_node_names_nonempty": True,
            "release_edges_have_resolved_endpoints": True,
            "release_edge_sources_nonempty": True,
            "integration_stage_source_attribution_counts_reconcile": True,
            "evaluation_triples_unique": True,
            "evaluation_triples_equal_deduplicated_release_edges": True,
            "ctgov_nct_ids_unique_and_well_formed": True,
            "ctgov_held_out_pairs_absent_as_direct_graph_edges": True,
            "ctgov_mapping_catalog_hash_reconciles": True,
            "provenance_spot_check_rows_match_release": True,
            "provenance_spot_check_hashes_and_selection_reconcile": True,
            "disbiome_export_metadata_limitation_reconciles": True,
            "recorded_input_hashes_reconcile": True,
        },
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(output, handle, indent=2, ensure_ascii=False, sort_keys=True)
        handle.write("\n")
    print(f"Wrote {args.output}")
    print(
        f"Validated {len(node_ids):,} nodes, {edge_rows:,} edge records, "
        f"{len(release_triples):,} unique triples, and "
        f"{ctgov['_meta']['held_out_pair_count']:,} graph-absent registry pairs."
    )


if __name__ == "__main__":
    main()
