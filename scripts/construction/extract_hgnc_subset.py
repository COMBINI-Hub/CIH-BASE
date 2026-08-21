import csv
import json
import re

# File Paths
hgnc_file = "hgnc/hgnc_complete_set.json"
out_nodes = "hgnc_gene_nodes.csv"
out_group_nodes = "hgnc_gene_group_nodes.csv"
out_group_edges = "hgnc_gene_group_edges.csv"

print("--- HGNC Gene Extractor ---")
print(f"Reading {hgnc_file} ...")

with open(hgnc_file, "r", encoding="utf-8") as input_file:
    payload = json.load(input_file)

docs = payload.get("response", {}).get("docs", [])
print(f"Loaded {len(docs)} HGNC records.")


def join_list(value):
    if isinstance(value, list):
        return "|".join(str(item) for item in value)
    if value is None:
        return ""
    return str(value)


def as_list(value):
    if isinstance(value, list):
        return value
    if value is None:
        return []
    return [value]


def normalize_group_name(group_name):
    normalized = group_name.strip().lower()
    normalized = re.sub(r"[^a-z0-9]+", "_", normalized)
    return normalized.strip("_")


selected = []
group_nodes = {}
group_edges = set()
for doc in docs:
    hgnc_id = str(doc.get("hgnc_id", "")).strip()
    symbol = str(doc.get("symbol", "")).strip()
    if not hgnc_id or not symbol:
        continue

    selected.append({
        "id": hgnc_id,
        "symbol": symbol,
        "name": str(doc.get("name", "")).strip(),
        "status": str(doc.get("status", "")).strip(),
        "locus_group": str(doc.get("locus_group", "")).strip(),
        "locus_type": str(doc.get("locus_type", "")).strip(),
        "entrez_id": str(doc.get("entrez_id", "")).strip(),
        "ensembl_gene_id": str(doc.get("ensembl_gene_id", "")).strip(),
        "uniprot_ids": join_list(doc.get("uniprot_ids", [])),
        "alias_symbol": join_list(doc.get("alias_symbol", [])),
        "source": "HGNC",
    })

    gene_groups = [str(value).strip() for value in as_list(doc.get("gene_group"))]
    gene_group_ids = [str(value).strip() for value in as_list(doc.get("gene_group_id"))]

    for index, group_name in enumerate(gene_groups):
        if not group_name:
            continue
        group_id_value = gene_group_ids[index] if index < len(gene_group_ids) else ""
        if group_id_value:
            group_node_id = f"HGNC_GROUP:{group_id_value}"
        else:
            normalized_name = normalize_group_name(group_name)
            if not normalized_name:
                continue
            group_node_id = f"HGNC_GROUP_NAME:{normalized_name}"

        if group_node_id not in group_nodes:
            group_nodes[group_node_id] = {
                "id": group_node_id,
                "label": group_name,
                "source": "HGNC",
            }

        group_edges.add((hgnc_id, "in_gene_group", group_node_id))

print(f"Selected {len(selected)} HGNC genes with valid id+symbol.")
print(f"Extracted {len(group_nodes)} gene groups.")
print(f"Extracted {len(group_edges)} gene-to-group edges.")

print(f"Writing {out_nodes} ...")
with open(out_nodes, "w", newline="", encoding="utf-8") as output_file:
    writer = csv.writer(output_file)
    writer.writerow([
        "id",
        "symbol",
        "name",
        "status",
        "locus_group",
        "locus_type",
        "entrez_id",
        "ensembl_gene_id",
        "uniprot_ids",
        "alias_symbol",
        "source",
    ])
    for row in selected:
        writer.writerow([
            row["id"],
            row["symbol"],
            row["name"],
            row["status"],
            row["locus_group"],
            row["locus_type"],
            row["entrez_id"],
            row["ensembl_gene_id"],
            row["uniprot_ids"],
            row["alias_symbol"],
            row["source"],
        ])

print(f"Writing {out_group_nodes} ...")
with open(out_group_nodes, "w", newline="", encoding="utf-8") as output_file:
    writer = csv.writer(output_file)
    writer.writerow(["id", "label", "source"])
    for group_id in sorted(group_nodes):
        group_row = group_nodes[group_id]
        writer.writerow([group_row["id"], group_row["label"], group_row["source"]])

print(f"Writing {out_group_edges} ...")
with open(out_group_edges, "w", newline="", encoding="utf-8") as output_file:
    writer = csv.writer(output_file)
    writer.writerow(["source", "relationship", "target"])
    for source_id, relationship, target_id in sorted(group_edges):
        writer.writerow([source_id, relationship, target_id])

print("Done.")
