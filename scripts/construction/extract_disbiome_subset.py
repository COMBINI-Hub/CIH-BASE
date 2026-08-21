"""Extract the CIH-relevant subset of Disbiome (human microbe-disease associations).

Disbiome is a curated database of microbial composition changes in disease,
parallel in structure to GMRepo. Each experiment reports a microbe whose
abundance is Elevated or Reduced in a disease vs. control.

Outputs (mirroring the GMRepo extractor so the build can reuse the same pattern):
  - disbiome_disease_nodes.csv : NEW Disease nodes only (MedDRA-keyed). Diseases
        whose name matches an existing MeSH/UMLS Disease node are reused by URI
        and are NOT re-emitted here.
  - disbiome_edges.csv         : microbe_disease_association edges
        (Organism NCBITaxon URI -> Disease URI), with direction, PMID, body site,
        and detection method retained as edge provenance.
  - disbiome_required_taxa.csv : NCBI taxa required by these edges, fed into the
        NCBI Taxonomy closure step.

Scope: human host only; organism must carry an NCBI taxonomy id.
"""

import csv
import json
import os
import re
from collections import Counter

DISBIOME_DIR = "disbiome"
EXPERIMENT_FILE = f"{DISBIOME_DIR}/experiment.txt"
DISEASE_FILE = f"{DISBIOME_DIR}/disease.txt"
PUBLICATION_FILE = f"{DISBIOME_DIR}/publication.txt"

OUT_DISEASE_NODES = "disbiome_disease_nodes.csv"
OUT_EDGES = "disbiome_edges.csv"
OUT_REQUIRED_TAXA = "disbiome_required_taxa.csv"

NCBI_PREFIX = "http://purl.obolibrary.org/obo/NCBITaxon_"
DISBIOME_DISEASE_PREFIX = "http://example.org/disbiome/disease/"
SOURCE_NAME = "Disbiome"
RELATIONSHIP = "microbe_disease_association"

# Existing Disease node tables to reuse by normalized name match.
EXISTING_DISEASE_NODE_FILES = [
    "gmrepo_disease_nodes.csv",
    "acukg_disease_nodes.csv",
    "idisk2_disease_nodes.csv",
]

# Disbiome qualitative outcome -> GMRepo-consistent direction vocabulary.
DIRECTION_MAP = {
    "Elevated": "enriched_in_disease",
    "Reduced": "enriched_in_control",
}


def norm_name(value):
    return "".join(ch.lower() for ch in (value or "") if ch.isalnum())


def load_json(path):
    with open(path, "r", encoding="utf-8") as input_file:
        return json.load(input_file)


def load_existing_disease_names():
    name_to_uri = {}
    for file_name in EXISTING_DISEASE_NODE_FILES:
        if not os.path.exists(file_name):
            continue
        with open(file_name, "r", encoding="utf-8", newline="") as input_file:
            reader = csv.DictReader(input_file)
            for row in reader:
                label = row.get("label", "")
                uri = row.get("id", "")
                key = norm_name(label)
                if key and uri:
                    name_to_uri.setdefault(key, uri)
    return name_to_uri


def pmid_from_url(url):
    if not url:
        return ""
    match = re.search(r"(\d{6,9})", url)
    return match.group(1) if match else ""


def main():
    print("--- Disbiome CIH subset extractor ---")
    diseases = {d["disease_id"]: d for d in load_json(DISEASE_FILE)}
    publications = {p["publication_id"]: p for p in load_json(PUBLICATION_FILE)}
    experiments = load_json(EXPERIMENT_FILE)
    existing_disease_names = load_existing_disease_names()
    print(f"Loaded {len(experiments)} experiments, {len(diseases)} diseases, "
          f"{len(publications)} publications.")
    print(f"Existing disease names available for reuse: {len(existing_disease_names)}")

    # Resolve each Disbiome disease to a graph URI (reuse existing, else new).
    disease_uri = {}
    new_disease_nodes = {}
    reused = 0
    created = 0
    for disease_id, disease in diseases.items():
        name = (disease.get("name") or "").strip()
        if not name:
            continue
        key = norm_name(name)
        if key in existing_disease_names:
            disease_uri[disease_id] = existing_disease_names[key]
            reused += 1
        else:
            meddra_id = disease.get("meddra_id")
            node_key = str(meddra_id) if meddra_id else f"DID{disease_id}"
            uri = f"{DISBIOME_DISEASE_PREFIX}{node_key}"
            disease_uri[disease_id] = uri
            new_disease_nodes[uri] = {
                "id": uri,
                "label": name,
                "mesh_id": "",
                "umls_cui": "",
                "terms": name,
                "source": SOURCE_NAME,
                "external_id": f"MedDRA:{meddra_id}" if meddra_id else "",
            }
            created += 1

    # Build edges (human host, organism must have NCBI id).
    edges = []
    required_taxa = {}
    outcome_counter = Counter()
    skipped = Counter()
    used_disease_uris = set()
    for experiment in experiments:
        if experiment.get("host_type") != "Human":
            skipped["non_human"] += 1
            continue
        ncbi_id = experiment.get("organism_ncbi_id")
        if not ncbi_id:
            skipped["no_ncbi_id"] += 1
            continue
        disease_id = experiment.get("disease_id")
        if disease_id not in disease_uri:
            skipped["no_disease"] += 1
            continue

        outcome = experiment.get("qualitative_outcome")
        direction = DIRECTION_MAP.get(outcome, "")
        if not direction:
            skipped["unknown_outcome"] += 1
            continue

        organism_uri = f"{NCBI_PREFIX}{ncbi_id}"
        target_uri = disease_uri[disease_id]
        publication = publications.get(experiment.get("publication_id"), {})
        pmid = pmid_from_url(publication.get("pubmed_url"))
        ratio = experiment.get("ratio")

        edges.append({
            "source": organism_uri,
            "relationship": RELATIONSHIP,
            "target": target_uri,
            "direction": direction,
            "effect_size_lda": "",
            "p_value": "",
            "project_id": f"DISBIOME_PUB_{experiment.get('publication_id')}",
            "experiment_type": "disbiome_experiment",
            "mci_healthy_ratio": ratio if ratio not in (None, "") else "",
            "source_name": SOURCE_NAME,
            "evidence_type": "disbiome_curated",
            "pmid": pmid,
            "body_site": (experiment.get("sample_name") or "").strip(),
            "detection_method": (experiment.get("method_name") or "").strip(),
        })
        required_taxa[organism_uri] = (experiment.get("organism_name") or "").strip()
        used_disease_uris.add(target_uri)
        outcome_counter[outcome] += 1

    # Only emit NEW disease nodes that are actually referenced by an edge.
    emitted_disease_nodes = {
        uri: node for uri, node in new_disease_nodes.items()
        if uri in used_disease_uris
    }
    reused_used = len({u for u in used_disease_uris if u not in emitted_disease_nodes})

    # Write NEW disease nodes.
    with open(OUT_DISEASE_NODES, "w", encoding="utf-8", newline="") as output_file:
        writer = csv.writer(output_file)
        writer.writerow(
            ["id", "label", "mesh_id", "umls_cui", "terms", "source", "external_id"]
        )
        for uri in sorted(emitted_disease_nodes):
            node = emitted_disease_nodes[uri]
            writer.writerow([
                node["id"], node["label"], node["mesh_id"], node["umls_cui"],
                node["terms"], node["source"], node["external_id"],
            ])

    # Write edges.
    edge_fields = [
        "source", "relationship", "target", "direction", "effect_size_lda",
        "p_value", "project_id", "experiment_type", "mci_healthy_ratio",
        "source_name", "evidence_type", "pmid", "body_site", "detection_method",
    ]
    with open(OUT_EDGES, "w", encoding="utf-8", newline="") as output_file:
        writer = csv.DictWriter(output_file, fieldnames=edge_fields)
        writer.writeheader()
        for edge in edges:
            writer.writerow(edge)

    # Write required taxa for the NCBI closure step.
    with open(OUT_REQUIRED_TAXA, "w", encoding="utf-8", newline="") as output_file:
        writer = csv.writer(output_file)
        writer.writerow(["id", "label", "rank", "superkingdom"])
        for uri in sorted(required_taxa):
            writer.writerow([uri, required_taxa[uri], "", ""])

    print(f"\nDisease resolution: {reused} reused existing, {created} new MedDRA nodes "
          f"(created total). Emitted {len(emitted_disease_nodes)} new disease nodes "
          f"actually used by edges; {reused_used} reused existing nodes used by edges.")
    print(f"Edges written: {len(edges)}")
    print(f"Unique required NCBI taxa: {len(required_taxa)}")
    print(f"Outcome counts: {dict(outcome_counter)}")
    print(f"Skipped: {dict(skipped)}")
    print(f"Wrote {OUT_DISEASE_NODES}, {OUT_EDGES}, {OUT_REQUIRED_TAXA}")
    print("Done.")


if __name__ == "__main__":
    main()
