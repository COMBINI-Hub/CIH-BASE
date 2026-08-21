import csv
import shutil
from pathlib import Path


BIOCYPHER_DIR = Path("biocypher-out")
KGX_DIR = Path("kgx-out")
RELATION_MAPPING_FILE = Path("biolink_relation_mapping_active.csv")


NODE_CATEGORY_MAP = {
    "ActionTarget": "biolink:NamedThing",
    "Acupoint": "biolink:NamedThing",
    "Anatomy": "biolink:AnatomicalEntity",
    "Chemical": "biolink:ChemicalEntity",
    "MedicinalHerb": "biolink:NamedThing",
    "Disease": "biolink:Disease",
    "Food": "biolink:Food",
    "Gene": "biolink:Gene",
    "KampoMedicine": "biolink:NamedThing",
    "Organism": "biolink:OrganismTaxon",
    "Physiology": "biolink:BiologicalProcess",
    "PsychologicalIntervention": "biolink:Procedure",
    "Supplement": "biolink:NamedThing",
    "SupplementProduct": "biolink:NamedThing",
    "Symptom": "biolink:PhenotypicFeature",
}


def clean_header(column):
    if column.startswith(":") or column in {":ID", ":LABEL", ":START_ID", ":END_ID", ":TYPE"}:
        return column
    return column.split(":", 1)[0]


def clean_value(value):
    return "" if value is None else str(value).replace("\r", " ").replace("\n", " ").strip()


def load_relation_mapping():
    mapping = {}
    with RELATION_MAPPING_FILE.open("r", encoding="utf-8-sig", newline="") as input_file:
        reader = csv.DictReader(input_file)
        for row in reader:
            relation_type = clean_value(row["original_relation_type"])
            mapping[relation_type] = {
                "predicate": clean_value(row["mapped_biolink_relation_type"]),
                "confidence": clean_value(row["confidence"]),
                "provided_by": clean_value(row["original_source"]),
                "subject_category": clean_value(row["subject_entity_type"]),
                "object_category": clean_value(row["object_entity_type"]),
            }
    return mapping


def split_biocypher_files():
    node_files = []
    edge_files = []

    for header_file in sorted(BIOCYPHER_DIR.glob("*-header.csv")):
        relation_or_label = header_file.name[: -len("-header.csv")]
        part_files = sorted(BIOCYPHER_DIR.glob(f"{relation_or_label}-part*.csv"))
        if not part_files:
            continue

        header = header_file.read_text(encoding="utf-8-sig").splitlines()[0]
        columns = next(csv.reader([header], delimiter=";"))
        if ":START_ID" in columns and ":END_ID" in columns:
            edge_files.append((relation_or_label, columns, part_files))
        else:
            node_files.append((relation_or_label, columns, part_files))

    return node_files, edge_files


def read_part_rows(part_files):
    for part_file in part_files:
        with part_file.open("r", encoding="utf-8-sig", errors="replace", newline="") as input_file:
            reader = csv.reader(input_file, delimiter=";", quotechar="'")
            yield from reader


def collect_node_rows(node_files):
    node_rows = []
    property_columns = set()
    node_category_by_id = {}

    for node_label, columns, part_files in node_files:
        id_index = columns.index(":ID")
        label_index = columns.index(":LABEL") if ":LABEL" in columns else None
        normalized_columns = [clean_header(column) for column in columns]

        for row in read_part_rows(part_files):
            if len(row) <= id_index:
                continue

            node_id = clean_value(row[id_index])
            category = NODE_CATEGORY_MAP.get(node_label, "biolink:NamedThing")
            node_category_by_id[node_id] = category

            properties = {}
            for index, column in enumerate(normalized_columns):
                if index >= len(row) or column in {":ID", ":LABEL", "id", "preferred_id"}:
                    continue
                value = clean_value(row[index])
                if value:
                    properties[column] = value
                    property_columns.add(column)

            if "name" not in properties:
                for fallback in ("symbol", "code", "english_name", "label"):
                    if fallback in properties:
                        properties["name"] = properties[fallback]
                        property_columns.add("name")
                        break

            source = properties.get("source") or properties.get("source_name") or ""
            node_rows.append({
                "id": node_id,
                "name": properties.get("name", ""),
                "category": category,
                "provided_by": source,
                "source_node_label": node_label if label_index is None else node_label,
                **properties,
            })
            property_columns.add("source_node_label")

    return node_rows, sorted(property_columns), node_category_by_id


def collect_edge_rows(edge_files, relation_mapping, node_category_by_id):
    edge_rows = []
    property_columns = set()

    for relation_type, columns, part_files in edge_files:
        start_index = columns.index(":START_ID")
        end_index = columns.index(":END_ID")
        normalized_columns = [clean_header(column) for column in columns]
        mapping = relation_mapping.get(relation_type, {})

        for row_index, row in enumerate(read_part_rows(part_files), start=1):
            if len(row) <= max(start_index, end_index):
                continue

            properties = {}
            edge_id = ""
            for index, column in enumerate(normalized_columns):
                if index >= len(row) or column in {":START_ID", ":END_ID", ":TYPE"}:
                    continue
                value = clean_value(row[index])
                if not value:
                    continue
                if column == "id":
                    edge_id = value
                else:
                    properties[column] = value
                    property_columns.add(column)

            subject = clean_value(row[start_index])
            object_id = clean_value(row[end_index])
            edge_id = edge_id or f"{relation_type}:{row_index}"
            provided_by = (
                properties.get("source")
                or properties.get("source_name")
                or mapping.get("provided_by", "")
            )

            edge_rows.append({
                "id": edge_id,
                "subject": subject,
                "predicate": mapping.get("predicate", "biolink:related_to"),
                "object": object_id,
                "relation": relation_type,
                "provided_by": provided_by,
                "source_relation_type": relation_type,
                "mapping_confidence": mapping.get("confidence", ""),
                "subject_category": node_category_by_id.get(subject, mapping.get("subject_category", "")),
                "object_category": node_category_by_id.get(object_id, mapping.get("object_category", "")),
                **properties,
            })
            property_columns.update({
                "source_relation_type",
                "mapping_confidence",
                "subject_category",
                "object_category",
            })

    return edge_rows, sorted(property_columns)


def write_tsv(path, fieldnames, rows):
    with path.open("w", encoding="utf-8", newline="") as output_file:
        writer = csv.DictWriter(output_file, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def main():
    if not BIOCYPHER_DIR.exists():
        raise FileNotFoundError(f"Missing BioCypher output directory: {BIOCYPHER_DIR}")
    if not RELATION_MAPPING_FILE.exists():
        raise FileNotFoundError(f"Missing relation mapping file: {RELATION_MAPPING_FILE}")

    if KGX_DIR.exists():
        shutil.rmtree(KGX_DIR)
    KGX_DIR.mkdir(parents=True)

    relation_mapping = load_relation_mapping()
    node_files, edge_files = split_biocypher_files()
    node_rows, node_property_columns, node_category_by_id = collect_node_rows(node_files)
    edge_rows, edge_property_columns = collect_edge_rows(edge_files, relation_mapping, node_category_by_id)

    node_fields = [
        "id",
        "name",
        "category",
        "provided_by",
    ] + [column for column in node_property_columns if column not in {"name", "source"}]

    edge_fields = [
        "id",
        "subject",
        "predicate",
        "object",
        "relation",
        "provided_by",
    ] + [column for column in edge_property_columns if column not in {"source", "source_name"}]

    write_tsv(KGX_DIR / "nodes.tsv", node_fields, node_rows)
    write_tsv(KGX_DIR / "edges.tsv", edge_fields, edge_rows)

    print(f"Wrote {KGX_DIR / 'nodes.tsv'} ({len(node_rows)} nodes)")
    print(f"Wrote {KGX_DIR / 'edges.tsv'} ({len(edge_rows)} edges)")


if __name__ == "__main__":
    main()
