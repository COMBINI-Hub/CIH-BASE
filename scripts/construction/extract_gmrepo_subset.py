import csv
from collections import Counter

# File Paths
gmrepo_edges_file = "gmrepo/marker_edges_project_level.tsv"
out_disease_nodes = "gmrepo_disease_nodes.csv"
out_project_edges = "gmrepo_project_edges.csv"
out_required_taxa = "gmrepo_required_taxa.csv"

# IRI prefixes
NCBI_PREFIX = "http://purl.obolibrary.org/obo/NCBITaxon_"
MESH_PREFIX = "http://id.nlm.nih.gov/mesh/"

DEFAULT_SOURCE = "GMrepo_v3"
RELATIONSHIP = "microbe_disease_association"

print("--- GMRepo Project-Level Subset Extractor ---")
print("Reading GMRepo project-level marker edges...")

disease_nodes = {}
project_edges = []
required_taxa = {}
direction_counter = Counter()

with open(gmrepo_edges_file, "r", encoding="utf-8") as input_file:
    reader = csv.DictReader(input_file, delimiter="\t")
    for row in reader:
        taxon_id = row["microbe_ncbi_taxon_id"].strip()
        disease_mesh_id = row["disease_mesh_id"].strip()
        disease_name = row["disease_name"].strip()
        direction = row["direction"].strip()

        if not taxon_id or not disease_mesh_id:
            continue

        organism_id = f"{NCBI_PREFIX}{taxon_id}"
        disease_id = f"{MESH_PREFIX}{disease_mesh_id}"
        source_name = row.get("source", "").strip() or DEFAULT_SOURCE
        evidence_type = row.get("evidence_type", "").strip() or "marker_taxa_lefse"

        if organism_id not in required_taxa:
            required_taxa[organism_id] = {
                "label": row.get("microbe_name", "").strip(),
                "rank": row.get("microbe_rank", "").strip(),
                "superkingdom": row.get("microbe_superkingdom", "").strip(),
            }
        direction_counter[direction] += 1

        if disease_mesh_id not in disease_nodes:
            disease_nodes[disease_mesh_id] = {
                "id": disease_id,
                "label": disease_name,
                "mesh_id": disease_mesh_id,
                "source": source_name,
            }

        project_edges.append({
            "source": organism_id,
            "relationship": RELATIONSHIP,
            "target": disease_id,
            "direction": direction,
            "effect_size_lda": row["effect_size_lda"].strip(),
            "p_value": row["p_value"].strip(),
            "project_id": row["project_id"].strip(),
            "experiment_type": row["experiment_type"].strip(),
            "mci_healthy_ratio": row["mci_healthy_ratio"].strip(),
            "source_name": source_name,
            "evidence_type": evidence_type,
        })

print(f"Loaded {len(project_edges)} project-level marker edges.")
print(f"Unique disease nodes: {len(disease_nodes)}")
print(f"Unique required NCBI taxa: {len(required_taxa)}")

print("Writing disease nodes...")
with open(out_disease_nodes, "w", newline="", encoding="utf-8") as output_file:
    writer = csv.writer(output_file)
    writer.writerow(["id", "label", "mesh_id", "source"])
    for disease_mesh_id in sorted(disease_nodes):
        node = disease_nodes[disease_mesh_id]
        writer.writerow([node["id"], node["label"], node["mesh_id"], node["source"]])

print("Writing project-level microbe-disease edges...")
with open(out_project_edges, "w", newline="", encoding="utf-8") as output_file:
    writer = csv.writer(output_file)
    writer.writerow([
        "source",
        "relationship",
        "target",
        "direction",
        "effect_size_lda",
        "p_value",
        "project_id",
        "experiment_type",
        "mci_healthy_ratio",
        "source_name",
        "evidence_type",
    ])
    for edge in project_edges:
        writer.writerow([
            edge["source"],
            edge["relationship"],
            edge["target"],
            edge["direction"],
            edge["effect_size_lda"],
            edge["p_value"],
            edge["project_id"],
            edge["experiment_type"],
            edge["mci_healthy_ratio"],
            edge["source_name"],
            edge["evidence_type"],
        ])

print("Writing required NCBI taxa for closure...")
with open(out_required_taxa, "w", newline="", encoding="utf-8") as output_file:
    writer = csv.writer(output_file)
    writer.writerow(["id", "label", "rank", "superkingdom"])
    for taxon_id in sorted(required_taxa):
        metadata = required_taxa[taxon_id]
        writer.writerow([taxon_id, metadata["label"], metadata["rank"], metadata["superkingdom"]])

print("Direction counts:")
for direction, count in direction_counter.most_common():
    print(f"  {direction}: {count}")

print("Done.")
