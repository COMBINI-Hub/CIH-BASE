import csv
import re
from collections import defaultdict
from pathlib import Path


NAPDI_EXPERIMENTS = "napdi/experiment-filtered-data.csv"
SUPPKG_SUPPLEMENT_NODES = "suppkg_supplement_nodes.csv"
CHEBI_CAM_NODES = "chebi_cam_nodes.csv"
HGNC_GENE_NODES = "hgnc_gene_nodes.csv"

OUT_NAPDI_SUPPLEMENT_NODES = "napdi_supplement_nodes.csv"
OUT_NAPDI_CHEMICAL_NODES = "napdi_chemical_nodes.csv"
OUT_NAPDI_SUPPLEMENT_CHEMICAL_EDGES = "napdi_supplement_chemical_edges.csv"
OUT_NAPDI_SUPPLEMENT_GENE_EDGES = "napdi_supplement_gene_edges.csv"

SOURCE_NAME = "NAPDI"
MAX_SAMPLES = 12


def clean_text(value):
    if value is None:
        return ""
    return " ".join(str(value).split()).strip()


def normalize_text(value):
    value = clean_text(value).lower()
    value = value.replace("&", " and ")
    value = re.sub(r"[^a-z0-9]+", " ", value)
    return re.sub(r"\s+", " ", value).strip()


def normalize_symbol(value):
    value = clean_text(value).upper()
    return re.sub(r"[^A-Z0-9]+", "", value)


def candidate_name_forms(value):
    value = clean_text(value)
    if not value:
        return set()

    variants = {value}
    lower = value.lower()

    for suffix in [
        " extract",
        " extracts",
        " leaf extract",
        " root extract",
        " seed extract",
        " bark extract",
    ]:
        if lower.endswith(suffix):
            variants.add(value[: -len(suffix)].strip(" ,-"))

    if " (" in value and value.endswith(")"):
        variants.add(value.split(" (", 1)[0].strip())

    forms = set()
    for variant in variants:
        normalized = normalize_text(variant)
        if normalized:
            forms.add(normalized)
    return forms


def split_pipe(value):
    value = clean_text(value)
    if not value:
        return []
    return [piece.strip() for piece in value.split("|") if piece.strip()]


def sanitize_identifier(value):
    value = clean_text(value)
    if not value:
        return ""
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", value)


def join_sorted(values):
    cleaned_values = sorted(value for value in values if clean_text(value))
    if not cleaned_values:
        return ""
    return "|".join(cleaned_values)


def join_in_order(values):
    if not values:
        return ""
    return "|".join(values)


def add_limited_unique(values, seen, value, limit=MAX_SAMPLES):
    cleaned = clean_text(value)
    if not cleaned or cleaned in seen or len(values) >= limit:
        return
    seen.add(cleaned)
    values.append(cleaned)


def finalise_unique_map(values_by_key):
    unique_map = {}
    for key, values in values_by_key.items():
        if len(values) == 1:
            unique_map[key] = next(iter(values))
    return unique_map


def read_csv_rows(path):
    if not Path(path).exists():
        return []
    with open(path, "r", encoding="utf-8-sig", newline="") as input_file:
        return list(csv.DictReader(input_file))


def load_existing_supplement_map():
    names_to_ids = defaultdict(set)
    for row in read_csv_rows(SUPPKG_SUPPLEMENT_NODES):
        supplement_id = clean_text(row.get("id", ""))
        if not supplement_id:
            continue

        values = [row.get("label", "")]
        values.extend(split_pipe(row.get("terms", "")))
        for value in values:
            for form in candidate_name_forms(value):
                names_to_ids[form].add(supplement_id)

    return finalise_unique_map(names_to_ids)


def load_existing_chemical_map():
    names_to_ids = defaultdict(set)
    for row in read_csv_rows(CHEBI_CAM_NODES):
        chemical_id = clean_text(row.get("id", ""))
        label = clean_text(row.get("label", ""))
        if not chemical_id or not label:
            continue
        for form in candidate_name_forms(label):
            names_to_ids[form].add(chemical_id)
    return finalise_unique_map(names_to_ids)


def load_gene_maps():
    symbol_to_ids = defaultdict(set)
    alias_to_ids = defaultdict(set)
    name_to_ids = defaultdict(set)

    for row in read_csv_rows(HGNC_GENE_NODES):
        gene_id = clean_text(row.get("id", ""))
        if not gene_id:
            continue

        symbol = normalize_symbol(row.get("symbol", ""))
        if symbol:
            symbol_to_ids[symbol].add(gene_id)

        for alias in split_pipe(row.get("alias_symbol", "")):
            alias_symbol = normalize_symbol(alias)
            if alias_symbol:
                alias_to_ids[alias_symbol].add(gene_id)

        for form in candidate_name_forms(row.get("name", "")):
            name_to_ids[form].add(gene_id)

    return (
        finalise_unique_map(symbol_to_ids),
        finalise_unique_map(alias_to_ids),
        finalise_unique_map(name_to_ids),
    )


def init_edge_record():
    return {
        "evidence_count": 0,
        "sample_pubmed_ids": [],
        "sample_pubmed_seen": set(),
        "sample_study_names": [],
        "sample_study_seen": set(),
        "experiment_types": set(),
        "overall_effects": set(),
        "measurement_types": set(),
        "measurement_values": [],
        "measurement_value_seen": set(),
        "measurement_units": set(),
        "source_name": SOURCE_NAME,
    }


def update_common_record(record, row):
    record["evidence_count"] += 1
    for key, field_name in [
        ("experiment_types", "experiment_type_name"),
        ("overall_effects", "overall_effect"),
        ("measurement_types", "measurements_measurement_type.name"),
        ("measurement_units", "measurements_unit.name"),
    ]:
        value = clean_text(row.get(field_name, ""))
        if value:
            record[key].add(value)

    add_limited_unique(record["sample_pubmed_ids"], record["sample_pubmed_seen"], row.get("study_pubmed_id", ""))
    add_limited_unique(record["sample_study_names"], record["sample_study_seen"], row.get("study_name", ""))
    add_limited_unique(record["measurement_values"], record["measurement_value_seen"], row.get("measurements_value_string", ""))


def resolve_supplement(row, existing_supplement_map, created_supplement_nodes):
    source_uid = clean_text(row.get("study_natural_product.uid", ""))
    source_name = clean_text(row.get("study_natural_product.name", ""))
    binomial = clean_text(row.get("study_natural_product.binomial", ""))

    values = [source_name, binomial]
    for value in values:
        for form in candidate_name_forms(value):
            existing_id = existing_supplement_map.get(form, "")
            if existing_id:
                return existing_id, "existing_exact_name"

    if source_uid:
        supplement_id = f"NAPDI:SUPPLEMENT:{sanitize_identifier(source_uid)}"
    elif source_name:
        supplement_id = f"NAPDI:SUPPLEMENT:{sanitize_identifier(normalize_text(source_name))}"
    else:
        return "", ""

    if supplement_id not in created_supplement_nodes:
        terms = []
        seen_terms = set()
        for term in [source_name, binomial]:
            term = clean_text(term)
            if not term:
                continue
            lowered = term.lower()
            if lowered in seen_terms:
                continue
            seen_terms.add(lowered)
            terms.append(term)

        created_supplement_nodes[supplement_id] = {
            "id": supplement_id,
            "label": source_name or binomial or supplement_id,
            "umls_cui": "",
            "semantic_types": "",
            "terms": join_in_order(terms),
            "source": SOURCE_NAME,
        }

    return supplement_id, "new_napdi_id"


def resolve_chemical(chemical_name, chemical_id, chemical_name_map, created_chemical_nodes, reason):
    chemical_name = clean_text(chemical_name)
    chemical_id = clean_text(chemical_id)
    if not chemical_name:
        return "", ""

    for form in candidate_name_forms(chemical_name):
        existing_id = chemical_name_map.get(form, "")
        if existing_id:
            return existing_id, "existing_exact_name"

    if chemical_id:
        node_id = f"NAPDI:CHEMICAL:{sanitize_identifier(chemical_id)}"
    else:
        node_id = f"NAPDI:CHEMICAL:{sanitize_identifier(normalize_text(chemical_name))}"

    if node_id not in created_chemical_nodes:
        created_chemical_nodes[node_id] = {
            "id": node_id,
            "label": chemical_name,
            "reason": reason,
        }

    return node_id, "new_napdi_id"


def resolve_gene(gene_text, symbol_map, alias_map, name_map):
    gene_text = clean_text(gene_text)
    if not gene_text:
        return "", ""

    candidates = []
    if "(" in gene_text and gene_text.endswith(")"):
        inner = gene_text.rsplit("(", 1)[1][:-1]
        candidates.append(("symbol", normalize_symbol(inner)))

    candidates.append(("symbol", normalize_symbol(gene_text)))

    for mapping_method, candidate in candidates:
        if not candidate:
            continue
        gene_id = symbol_map.get(candidate, "")
        if gene_id:
            return gene_id, mapping_method
        gene_id = alias_map.get(candidate, "")
        if gene_id:
            return gene_id, "alias_symbol"

    for form in candidate_name_forms(gene_text):
        gene_id = name_map.get(form, "")
        if gene_id:
            return gene_id, "name"

    return "", ""


def split_gene_targets(value):
    value = clean_text(value)
    if not value:
        return []
    parts = re.split(r"[|;]", value)
    return [piece.strip() for piece in parts if piece.strip()]


def write_supplement_nodes(rows):
    with open(OUT_NAPDI_SUPPLEMENT_NODES, "w", newline="", encoding="utf-8") as output_file:
        writer = csv.writer(output_file)
        writer.writerow(["id", "label", "umls_cui", "semantic_types", "terms", "source"])
        for row in rows:
            writer.writerow([
                row["id"],
                row["label"],
                row["umls_cui"],
                row["semantic_types"],
                row["terms"],
                row["source"],
            ])


def write_chemical_nodes(rows):
    with open(OUT_NAPDI_CHEMICAL_NODES, "w", newline="", encoding="utf-8") as output_file:
        writer = csv.writer(output_file)
        writer.writerow(["id", "label", "reason"])
        for row in rows:
            writer.writerow([row["id"], row["label"], row["reason"]])


def write_supplement_chemical_edges(rows):
    with open(OUT_NAPDI_SUPPLEMENT_CHEMICAL_EDGES, "w", newline="", encoding="utf-8") as output_file:
        writer = csv.writer(output_file)
        writer.writerow([
            "source",
            "relationship",
            "target",
            "evidence_count",
            "sample_pubmed_ids",
            "sample_study_names",
            "experiment_types",
            "overall_effects",
            "measurement_types",
            "measurement_values",
            "measurement_units",
            "precipitant_compounds",
            "object_metabolites",
            "source_name",
            "supplement_mapping_method",
            "chemical_mapping_method",
        ])
        for source_id, target_id, record in rows:
            writer.writerow([
                source_id,
                "supplement_chemical_association",
                target_id,
                record["evidence_count"],
                join_in_order(record["sample_pubmed_ids"]),
                join_in_order(record["sample_study_names"]),
                join_sorted(record["experiment_types"]),
                join_sorted(record["overall_effects"]),
                join_sorted(record["measurement_types"]),
                join_in_order(record["measurement_values"]),
                join_sorted(record["measurement_units"]),
                join_sorted(record["precipitant_compounds"]),
                join_sorted(record["object_metabolites"]),
                SOURCE_NAME,
                record["supplement_mapping_method"],
                record["chemical_mapping_method"],
            ])


def write_supplement_gene_edges(rows):
    with open(OUT_NAPDI_SUPPLEMENT_GENE_EDGES, "w", newline="", encoding="utf-8") as output_file:
        writer = csv.writer(output_file)
        writer.writerow([
            "source",
            "relationship",
            "target",
            "target_roles",
            "evidence_count",
            "sample_pubmed_ids",
            "sample_study_names",
            "object_compounds",
            "experiment_types",
            "overall_effects",
            "measurement_types",
            "measurement_values",
            "measurement_units",
            "source_name",
            "supplement_mapping_method",
            "gene_mapping_method",
        ])
        for source_id, target_id, record in rows:
            writer.writerow([
                source_id,
                "supplement_gene_association",
                target_id,
                join_sorted(record["target_roles"]),
                record["evidence_count"],
                join_in_order(record["sample_pubmed_ids"]),
                join_in_order(record["sample_study_names"]),
                join_sorted(record["object_compounds"]),
                join_sorted(record["experiment_types"]),
                join_sorted(record["overall_effects"]),
                join_sorted(record["measurement_types"]),
                join_in_order(record["measurement_values"]),
                join_sorted(record["measurement_units"]),
                SOURCE_NAME,
                record["supplement_mapping_method"],
                record["gene_mapping_method"],
            ])


def main():
    print("--- NAPDI Extractor ---")
    rows = read_csv_rows(NAPDI_EXPERIMENTS)
    print(f"Loaded {len(rows)} experiment rows from {NAPDI_EXPERIMENTS}.")

    existing_supplement_map = load_existing_supplement_map()
    chemical_name_map = load_existing_chemical_map()
    gene_symbol_map, gene_alias_map, gene_name_map = load_gene_maps()

    created_supplement_nodes = {}
    created_chemical_nodes = {}
    supplement_chemical_edges = {}
    supplement_gene_edges = {}

    for row in rows:
        supplement_id, supplement_mapping_method = resolve_supplement(
            row=row,
            existing_supplement_map=existing_supplement_map,
            created_supplement_nodes=created_supplement_nodes,
        )
        if not supplement_id:
            continue

        object_chemical_id, chemical_mapping_method = resolve_chemical(
            chemical_name=row.get("object_compound_name", ""),
            chemical_id=row.get("object_compound_id", ""),
            chemical_name_map=chemical_name_map,
            created_chemical_nodes=created_chemical_nodes,
            reason="NAPDI object compound",
        )

        if object_chemical_id:
            edge_key = (supplement_id, object_chemical_id)
            if edge_key not in supplement_chemical_edges:
                supplement_chemical_edges[edge_key] = init_edge_record()
                supplement_chemical_edges[edge_key]["precipitant_compounds"] = set()
                supplement_chemical_edges[edge_key]["object_metabolites"] = set()
                supplement_chemical_edges[edge_key]["supplement_mapping_method"] = supplement_mapping_method
                supplement_chemical_edges[edge_key]["chemical_mapping_method"] = chemical_mapping_method

            record = supplement_chemical_edges[edge_key]
            update_common_record(record, row)
            record["precipitant_compounds"].add(clean_text(row.get("precipitant_compound_name", "")))
            record["object_metabolites"].add(clean_text(row.get("object_metabolite_compound_name", "")))

        for gene_field, role_name in [
            ("enzymes_name", "enzyme"),
            ("transporters_name", "transporter"),
        ]:
            for gene_text in split_gene_targets(row.get(gene_field, "")):
                gene_id, gene_mapping_method = resolve_gene(
                    gene_text,
                    symbol_map=gene_symbol_map,
                    alias_map=gene_alias_map,
                    name_map=gene_name_map,
                )
                if not gene_id:
                    continue

                edge_key = (supplement_id, gene_id)
                if edge_key not in supplement_gene_edges:
                    supplement_gene_edges[edge_key] = init_edge_record()
                    supplement_gene_edges[edge_key]["target_roles"] = set()
                    supplement_gene_edges[edge_key]["object_compounds"] = set()
                    supplement_gene_edges[edge_key]["supplement_mapping_method"] = supplement_mapping_method
                    supplement_gene_edges[edge_key]["gene_mapping_method"] = gene_mapping_method

                record = supplement_gene_edges[edge_key]
                update_common_record(record, row)
                record["target_roles"].add(role_name)
                object_compound = clean_text(row.get("object_compound_name", ""))
                if object_compound:
                    record["object_compounds"].add(object_compound)

    print(f"New NAPDI supplement nodes: {len(created_supplement_nodes)}")
    print(f"New NAPDI chemical nodes: {len(created_chemical_nodes)}")
    print(f"Supplement->Chemical edges: {len(supplement_chemical_edges)}")
    print(f"Supplement->Gene edges: {len(supplement_gene_edges)}")

    write_supplement_nodes(sorted(created_supplement_nodes.values(), key=lambda row: row["id"]))
    write_chemical_nodes(sorted(created_chemical_nodes.values(), key=lambda row: row["id"]))
    write_supplement_chemical_edges(
        sorted((source, target, record) for (source, target), record in supplement_chemical_edges.items())
    )
    write_supplement_gene_edges(
        sorted((source, target, record) for (source, target), record in supplement_gene_edges.items())
    )
    print("Done.")


if __name__ == "__main__":
    main()
