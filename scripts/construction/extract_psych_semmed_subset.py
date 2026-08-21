import csv
import re
from collections import defaultdict
from pathlib import Path


INPUT_CANDIDATES = [
    Path(".dr-claw/chat-attachments/1776440258103/mesh_therapy_neighborhoods.tsv"),
    Path("mesh_therapy_neighborhoods.tsv"),
]

MERGEABLE_OUTPUT = Path("psych_intervention_semmed_mergeable.csv")
REVIEW_OUTPUT = Path("psych_intervention_semmed_review.csv")
DISEASE_EDGE_OUTPUT = Path("psych_intervention_disease_edges.csv")
PHYSIOLOGY_EDGE_OUTPUT = Path("psych_intervention_physiology_edges.csv")

SOURCE_NAME = "SemMedDB_psych_subset"
MIN_EDGE_WEIGHT = 2
ALLOWED_PREDICATES = {"TREATS", "PREVENTS", "AFFECTS", "STIMULATES", "CAUSES", "PREDISPOSES"}
DISEASE_TYPES = {"biolink:Disease"}
PHYSIOLOGY_TYPES = {"biolink:PhenotypicFeature", "biolink:BiologicalProcess"}
EXCLUDED_TARGET_NAMES = {
    "disease",
    "syndrome",
    "disorder",
    "complaint",
    "decreasing",
    "advanced disease",
    "females",
    "smoker",
    "shift worker",
}


def normalize_text(text):
    text = (text or "").lower().strip()
    text = re.sub(r"[^a-z0-9]+", " ", text)
    return re.sub(r"\s+", " ", text).strip()


def choose_preferred_id(identifier_set):
    return sorted(identifier_set, key=lambda value: (len(value), value))[0]


def load_psych_interventions():
    mapping = {}
    with Path("psych_intervention_nodes.csv").open(encoding="utf-8", newline="") as input_file:
        for row in csv.DictReader(input_file):
            mesh_id = (row.get("mesh_id") or "").strip()
            if mesh_id:
                mapping[f"MESH:{mesh_id}"] = {
                    "id": row["id"],
                    "label": row["label"],
                }
    return mapping


def load_disease_lookup():
    lookup = defaultdict(set)
    for file_name in ("gmrepo_disease_nodes.csv", "acukg_disease_nodes.csv"):
        with Path(file_name).open(encoding="utf-8", newline="") as input_file:
            for row in csv.DictReader(input_file):
                node_id = (row.get("id") or "").strip()
                label = (row.get("label") or "").strip()
                mesh_id = (row.get("mesh_id") or "").strip()
                if node_id and label:
                    lookup[normalize_text(label)].add(node_id)
                if node_id and mesh_id:
                    lookup[mesh_id.lower()].add(node_id)
    return lookup


def load_physiology_lookup():
    lookup = defaultdict(set)
    with Path("suppkg_physiology_nodes.csv").open(encoding="utf-8", newline="") as input_file:
        for row in csv.DictReader(input_file):
            node_id = (row.get("id") or "").strip()
            label = (row.get("label") or "").strip()
            terms = (row.get("terms") or "").strip()
            umls_cui = (row.get("umls_cui") or "").strip()

            if node_id and label:
                lookup[normalize_text(label)].add(node_id)
            if node_id and umls_cui:
                lookup[umls_cui.lower()].add(node_id)
            if node_id and terms:
                for term in terms.split("|"):
                    cleaned = normalize_text(term)
                    if cleaned:
                        lookup[cleaned].add(node_id)
    return lookup


def resolve_target(row, disease_lookup, physiology_lookup):
    neighbor_type = row["neighbor_type"]
    neighbor_name = (row["neighbor_name"] or "").strip()
    neighbor_id = (row["neighbor_id"] or "").strip().lower()
    normalized_name = normalize_text(neighbor_name)

    if normalized_name in EXCLUDED_TARGET_NAMES:
        return None, None, None

    if neighbor_type in DISEASE_TYPES:
        ids = disease_lookup.get(normalized_name) or disease_lookup.get(neighbor_id)
        if ids:
            return "Disease", choose_preferred_id(ids), "name_exact" if disease_lookup.get(normalized_name) else "mesh_or_id"
    elif neighbor_type in PHYSIOLOGY_TYPES:
        ids = physiology_lookup.get(normalized_name) or physiology_lookup.get(neighbor_id)
        if ids:
            return "Physiology", choose_preferred_id(ids), "name_or_umls_exact"
    return None, None, None


def input_path():
    for candidate in INPUT_CANDIDATES:
        if candidate.exists():
            return candidate
    raise FileNotFoundError("Could not find mesh_therapy_neighborhoods.tsv in expected locations.")


def filtered_rows():
    psych_lookup = load_psych_interventions()
    disease_lookup = load_disease_lookup()
    physiology_lookup = load_physiology_lookup()

    mergeable_rows = []
    review_rows = []

    with input_path().open(encoding="utf-8", newline="") as input_file:
        reader = csv.DictReader(input_file, delimiter="\t")
        for row in reader:
            try:
                edge_weight = int(float((row.get("edge_weight") or "0").strip()))
            except ValueError:
                edge_weight = 0

            if row.get("predicate") not in ALLOWED_PREDICATES:
                continue
            if row.get("direction") != "outgoing":
                continue
            if edge_weight < MIN_EDGE_WEIGHT:
                continue

            source_info = psych_lookup.get((row.get("mesh_id") or "").strip())
            if not source_info:
                review_rows.append({
                    "mesh_id": row.get("mesh_id", ""),
                    "mesh_label": row.get("mesh_label", ""),
                    "neighbor_source": row.get("neighbor_source", ""),
                    "neighbor_id": row.get("neighbor_id", ""),
                    "neighbor_name": row.get("neighbor_name", ""),
                    "neighbor_type": row.get("neighbor_type", ""),
                    "predicate": row.get("predicate", ""),
                    "direction": row.get("direction", ""),
                    "edge_weight": edge_weight,
                    "review_reason": "missing_psych_intervention_mapping",
                })
                continue

            target_label, target_id, mapping_method = resolve_target(row, disease_lookup, physiology_lookup)
            if not target_id:
                review_rows.append({
                    "mesh_id": row.get("mesh_id", ""),
                    "mesh_label": row.get("mesh_label", ""),
                    "neighbor_source": row.get("neighbor_source", ""),
                    "neighbor_id": row.get("neighbor_id", ""),
                    "neighbor_name": row.get("neighbor_name", ""),
                    "neighbor_type": row.get("neighbor_type", ""),
                    "predicate": row.get("predicate", ""),
                    "direction": row.get("direction", ""),
                    "edge_weight": edge_weight,
                    "review_reason": "unmapped_target",
                })
                continue

            relationship = (
                "psychological_intervention_disease_association"
                if target_label == "Disease"
                else "psychological_intervention_physiology_association"
            )

            mergeable_rows.append({
                "source": source_info["id"],
                "source_label": source_info["label"],
                "relationship": relationship,
                "target": target_id,
                "target_node_label": target_label,
                "target_label_input": row.get("neighbor_name", ""),
                "predicate": row.get("predicate", ""),
                "edge_weight": edge_weight,
                "neighbor_type": row.get("neighbor_type", ""),
                "neighbor_id": row.get("neighbor_id", ""),
                "neighbor_source": row.get("neighbor_source", ""),
                "mapping_method": mapping_method,
            })

    return mergeable_rows, review_rows


def aggregate_edges(mergeable_rows, target_label):
    relationship = (
        "psychological_intervention_disease_association"
        if target_label == "Disease"
        else "psychological_intervention_physiology_association"
    )
    grouped = {}

    for row in mergeable_rows:
        if row["target_node_label"] != target_label:
            continue
        key = (row["source"], row["target"], relationship)
        bucket = grouped.setdefault(key, {
            "source": row["source"],
            "relationship": relationship,
            "target": row["target"],
            "semmed_predicates": set(),
            "evidence_count": 0,
            "edge_weight_sum": 0,
            "edge_weight_max": 0,
            "source_name": SOURCE_NAME,
            "mapping_method": set(),
        })
        bucket["semmed_predicates"].add(row["predicate"])
        bucket["mapping_method"].add(row["mapping_method"])
        bucket["evidence_count"] += 1
        bucket["edge_weight_sum"] += int(row["edge_weight"])
        bucket["edge_weight_max"] = max(bucket["edge_weight_max"], int(row["edge_weight"]))

    output_rows = []
    for bucket in grouped.values():
        output_rows.append({
            "source": bucket["source"],
            "relationship": bucket["relationship"],
            "target": bucket["target"],
            "semmed_predicates": "|".join(sorted(bucket["semmed_predicates"])),
            "evidence_count": bucket["evidence_count"],
            "edge_weight_sum": bucket["edge_weight_sum"],
            "edge_weight_max": bucket["edge_weight_max"],
            "source_name": bucket["source_name"],
            "mapping_method": "|".join(sorted(bucket["mapping_method"])),
        })
    return sorted(output_rows, key=lambda row: (row["source"], row["target"]))


def write_csv(path, rows, fieldnames):
    with path.open("w", encoding="utf-8", newline="") as output_file:
        writer = csv.DictWriter(output_file, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def main():
    mergeable_rows, review_rows = filtered_rows()
    disease_rows = aggregate_edges(mergeable_rows, "Disease")
    physiology_rows = aggregate_edges(mergeable_rows, "Physiology")

    write_csv(
        MERGEABLE_OUTPUT,
        mergeable_rows,
        [
            "source",
            "source_label",
            "relationship",
            "target",
            "target_node_label",
            "target_label_input",
            "predicate",
            "edge_weight",
            "neighbor_type",
            "neighbor_id",
            "neighbor_source",
            "mapping_method",
        ],
    )
    write_csv(
        REVIEW_OUTPUT,
        review_rows,
        [
            "mesh_id",
            "mesh_label",
            "neighbor_source",
            "neighbor_id",
            "neighbor_name",
            "neighbor_type",
            "predicate",
            "direction",
            "edge_weight",
            "review_reason",
        ],
    )
    edge_fields = [
        "source",
        "relationship",
        "target",
        "semmed_predicates",
        "evidence_count",
        "edge_weight_sum",
        "edge_weight_max",
        "source_name",
        "mapping_method",
    ]
    write_csv(DISEASE_EDGE_OUTPUT, disease_rows, edge_fields)
    write_csv(PHYSIOLOGY_EDGE_OUTPUT, physiology_rows, edge_fields)

    print(f"Input: {input_path()}")
    print(f"Mergeable raw rows: {len(mergeable_rows)} -> {MERGEABLE_OUTPUT}")
    print(f"Disease edges: {len(disease_rows)} -> {DISEASE_EDGE_OUTPUT}")
    print(f"Physiology edges: {len(physiology_rows)} -> {PHYSIOLOGY_EDGE_OUTPUT}")
    print(f"Review rows: {len(review_rows)} -> {REVIEW_OUTPUT}")
    print("Only outgoing SemMedDB rows with predicate in TREATS/PREVENTS/AFFECTS/STIMULATES/CAUSES/PREDISPOSES and edge_weight >= 2 are included.")


if __name__ == "__main__":
    main()
