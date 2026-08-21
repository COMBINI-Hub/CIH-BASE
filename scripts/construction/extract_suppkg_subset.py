import csv
import json
import re
import tarfile
from collections import defaultdict
from pathlib import Path


SUPPKG_JSON_TAR = "SemRep_DS-main/SuppKG/supp_kg.json.tar.bz2"

HGNC_GENE_NODES = "hgnc_gene_nodes.csv"
NCBI_CAM_NODES = "ncbi_cam_nodes.csv"
GMREPO_DISEASE_NODES = "gmrepo_disease_nodes.csv"
ACUKG_DISEASE_NODES = "acukg_disease_nodes.csv"

OUT_SUPPLEMENT_NODES = "suppkg_supplement_nodes.csv"
OUT_PHYSIOLOGY_NODES = "suppkg_physiology_nodes.csv"
OUT_SUPPLEMENT_DISEASE_EDGES = "suppkg_supplement_disease_edges.csv"
OUT_SUPPLEMENT_GENE_EDGES = "suppkg_supplement_gene_edges.csv"
OUT_SUPPLEMENT_ORGANISM_EDGES = "suppkg_supplement_organism_edges.csv"
OUT_SUPPLEMENT_PHYSIOLOGY_EDGES = "suppkg_supplement_physiology_edges.csv"

SOURCE_NAME = "SuppKG"

SUPPLEMENT_SEMTYPES = {"dsp", "food", "plnt", "vita"}
PHYSIOLOGY_SEMTYPES = {"biof", "celf", "genf", "menp", "moft", "orgf", "ortf", "phsf"}
DISEASE_SEMTYPES = {"acab", "anab", "cgab", "comd", "dsyn", "emod", "mobd", "neop", "patf", "sosy"}
GENE_SEMTYPES = {"gngm"}
ORGANISM_SEMTYPES = {"anim", "arch", "bact", "bird", "euka", "fish", "fngs", "mamm", "orgm", "plnt", "rept", "virs"}

SUPPLEMENT_BLOCKLIST = {
    "aerial part",
    "analysis",
    "assay",
    "child",
    "control group",
    "dietary supplementation",
    "disease",
    "drug",
    "flower",
    "fruit",
    "group",
    "human general",
    "leaf",
    "patient",
    "randomized controlled trial",
    "release",
    "root",
    "seed",
    "study",
    "supplementation",
}

PROPOSAL_FAMILY_BY_PREDICATE = {
    "AFFECTS": "AAD",
    "AUGMENTS": "AAD",
    "CAUSES": "PTPC",
    "DISRUPTS": "AAD",
    "INHIBITS": "IDI",
    "INTERACTS_WITH": "IDI",
    "PREDISPOSES": "PTPC",
    "PREVENTS": "PTPC",
    "STIMULATES": "IDI",
    "TREATS": "PTPC",
}

DISEASE_EDGE_PREDICATES = set(PROPOSAL_FAMILY_BY_PREDICATE)
BIOMED_EDGE_PREDICATES = {"AFFECTS", "AUGMENTS", "DISRUPTS", "INHIBITS", "INTERACTS_WITH", "STIMULATES"}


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


def join_sorted(values):
    if not values:
        return ""
    return "|".join(sorted(values))


def join_in_order(values):
    if not values:
        return ""
    return "|".join(values)


def unique_term_list(values):
    seen = set()
    output = []
    for value in values:
        cleaned = clean_text(value)
        if not cleaned:
            continue
        lowered = cleaned.lower()
        if lowered in seen:
            continue
        seen.add(lowered)
        output.append(cleaned)
    return output


def candidate_name_forms(value):
    value = clean_text(value)
    if not value:
        return set()

    variants = {value}
    lower = value.lower()
    if " - " in value:
        variants.update(piece.strip() for piece in value.split(" - ") if piece.strip())
    for suffix in [", nos", " nos", ", not otherwise specified", " not otherwise specified"]:
        if lower.endswith(suffix):
            variants.add(value[: -len(suffix)].strip(" ,"))

    forms = set()
    for variant in variants:
        normalized = normalize_text(variant)
        if normalized:
            forms.add(normalized)
    return forms


def candidate_gene_forms(value):
    value = clean_text(value)
    if not value:
        return set(), set()

    variants = {value}
    lower = value.lower()
    for suffix in [" gene", " protein"]:
        if lower.endswith(suffix):
            variants.add(value[: -len(suffix)].strip())

    symbol_forms = {normalize_symbol(variant) for variant in variants if normalize_symbol(variant)}
    name_forms = set()
    for variant in variants:
        normalized = normalize_text(variant)
        if normalized:
            name_forms.add(normalized)
    return symbol_forms, name_forms


def finalise_unique_map(values_by_key):
    unique_map = {}
    for key, values in values_by_key.items():
        if len(values) == 1:
            unique_map[key] = next(iter(values))
    return unique_map


def read_csv_rows(path):
    if not Path(path).exists():
        return []
    with open(path, "r", encoding="utf-8-sig") as input_file:
        return list(csv.DictReader(input_file))


def load_disease_name_map():
    names_to_ids = defaultdict(set)

    for path in [GMREPO_DISEASE_NODES, ACUKG_DISEASE_NODES]:
        for row in read_csv_rows(path):
            disease_id = clean_text(row.get("id", ""))
            label = clean_text(row.get("label", ""))
            if not disease_id or not label:
                continue
            for form in candidate_name_forms(label):
                names_to_ids[form].add(disease_id)

    return finalise_unique_map(names_to_ids)


def load_gene_maps():
    symbol_to_ids = defaultdict(set)
    name_to_ids = defaultdict(set)

    for row in read_csv_rows(HGNC_GENE_NODES):
        gene_id = clean_text(row.get("id", ""))
        if not gene_id:
            continue

        symbol = clean_text(row.get("symbol", ""))
        if symbol:
            symbol_to_ids[normalize_symbol(symbol)].add(gene_id)

        for alias_symbol in clean_text(row.get("alias_symbol", "")).split("|"):
            alias_symbol = clean_text(alias_symbol)
            if alias_symbol:
                symbol_to_ids[normalize_symbol(alias_symbol)].add(gene_id)

        for name_value in [row.get("name", "")]:
            for form in candidate_name_forms(name_value):
                name_to_ids[form].add(gene_id)

    return finalise_unique_map(symbol_to_ids), finalise_unique_map(name_to_ids)


def load_organism_name_map():
    names_to_ids = defaultdict(set)
    for row in read_csv_rows(NCBI_CAM_NODES):
        organism_id = clean_text(row.get("id", ""))
        label = clean_text(row.get("label", ""))
        if not organism_id or not label:
            continue
        for form in candidate_name_forms(label):
            names_to_ids[form].add(organism_id)
    return finalise_unique_map(names_to_ids)


def make_concept_id(cui):
    cui = clean_text(cui)
    if cui.startswith("DC"):
        return f"IDISK:{cui}"
    return f"UMLS:{cui}"


def preferred_label(node):
    terms = unique_term_list(node.get("terms", []))
    return terms[0] if terms else clean_text(node.get("id", ""))


def is_supplement_node(node):
    node_id = clean_text(node.get("id", ""))
    semtypes = set(node.get("semtypes", []))
    if not (node_id.startswith("DC") or semtypes & SUPPLEMENT_SEMTYPES):
        return False

    label_key = normalize_text(preferred_label(node))
    if label_key in SUPPLEMENT_BLOCKLIST:
        return False

    return True


def is_physiology_node(node):
    semtypes = set(node.get("semtypes", []))
    return bool(semtypes & PHYSIOLOGY_SEMTYPES)


def resolve_disease_id(node, disease_name_map):
    if not set(node.get("semtypes", [])) & DISEASE_SEMTYPES:
        return ""

    for term in node.get("terms", []):
        for form in candidate_name_forms(term):
            disease_id = disease_name_map.get(form, "")
            if disease_id:
                return disease_id
    return ""


def resolve_gene_id(node, gene_symbol_map, gene_name_map):
    if not set(node.get("semtypes", [])) & GENE_SEMTYPES:
        return ""

    for term in node.get("terms", []):
        symbol_forms, _ = candidate_gene_forms(term)
        for form in symbol_forms:
            gene_id = gene_symbol_map.get(form, "")
            if gene_id:
                return gene_id

    for term in node.get("terms", []):
        _, name_forms = candidate_gene_forms(term)
        for form in name_forms:
            gene_id = gene_name_map.get(form, "")
            if gene_id:
                return gene_id

    return ""


def resolve_organism_id(node, organism_name_map):
    if not set(node.get("semtypes", [])) & ORGANISM_SEMTYPES:
        return ""

    for term in node.get("terms", []):
        for form in candidate_name_forms(term):
            organism_id = organism_name_map.get(form, "")
            if organism_id:
                return organism_id
    return ""


def init_edge_record(mapping_method):
    return {
        "semrep_predicates": set(),
        "proposal_relation_families": set(),
        "evidence_count": 0,
        "sample_pubmed_ids": [],
        "sample_pubmed_seen": set(),
        "sample_sentences": [],
        "sample_sentence_seen": set(),
        "confidence_max": None,
        "mapping_method": mapping_method,
    }


def add_limited_unique(values, seen, value, limit):
    cleaned = clean_text(value)
    if not cleaned or cleaned in seen or len(values) >= limit:
        return
    seen.add(cleaned)
    values.append(cleaned)


def update_edge_record(record, predicate, relations):
    record["semrep_predicates"].add(predicate)
    proposal_family = PROPOSAL_FAMILY_BY_PREDICATE.get(predicate)
    if proposal_family:
        record["proposal_relation_families"].add(proposal_family)

    if not relations:
        record["evidence_count"] += 1
        return

    record["evidence_count"] += len(relations)
    for relation in relations:
        pmid = relation.get("pmid")
        if pmid is not None:
            add_limited_unique(record["sample_pubmed_ids"], record["sample_pubmed_seen"], str(pmid), 10)

        sentence = relation.get("sentence")
        add_limited_unique(record["sample_sentences"], record["sample_sentence_seen"], sentence, 3)

        confidence = relation.get("conf")
        if confidence is None:
            continue
        try:
            confidence_value = float(confidence)
        except (TypeError, ValueError):
            continue
        if record["confidence_max"] is None or confidence_value > record["confidence_max"]:
            record["confidence_max"] = confidence_value


def write_node_csv(path, rows):
    with open(path, "w", newline="", encoding="utf-8") as output_file:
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


def write_edge_csv(path, relationship_name, rows):
    with open(path, "w", newline="", encoding="utf-8") as output_file:
        writer = csv.writer(output_file)
        writer.writerow([
            "source",
            "relationship",
            "target",
            "semrep_predicates",
            "proposal_relation_families",
            "evidence_count",
            "sample_pubmed_ids",
            "sample_sentences",
            "confidence_max",
            "source_name",
            "mapping_method",
        ])

        for source_id, target_id, record in rows:
            writer.writerow([
                source_id,
                relationship_name,
                target_id,
                join_sorted(record["semrep_predicates"]),
                join_sorted(record["proposal_relation_families"]),
                record["evidence_count"],
                join_in_order(record["sample_pubmed_ids"]),
                join_in_order(record["sample_sentences"]),
                "" if record["confidence_max"] is None else f"{record['confidence_max']:.6f}",
                SOURCE_NAME,
                record["mapping_method"],
            ])


def main():
    print("--- SuppKG Extractor ---")
    print(f"Reading {SUPPKG_JSON_TAR} ...")

    with tarfile.open(SUPPKG_JSON_TAR, "r:bz2") as archive:
        payload = json.load(archive.extractfile("supp_kg.json"))

    nodes = payload.get("nodes", [])
    links = payload.get("links", [])
    print(f"Loaded {len(nodes)} nodes and {len(links)} links from SuppKG.")

    disease_name_map = load_disease_name_map()
    gene_symbol_map, gene_name_map = load_gene_maps()
    organism_name_map = load_organism_name_map()
    print(f"Mapped disease names available: {len(disease_name_map)}")
    print(f"Mapped gene symbols: {len(gene_symbol_map)}; gene names: {len(gene_name_map)}")
    print(f"Mapped organism names available: {len(organism_name_map)}")

    node_lookup = {}
    for node in nodes:
        node_lookup[clean_text(node.get("id", ""))] = {
            "id": clean_text(node.get("id", "")),
            "terms": unique_term_list(node.get("terms", [])),
            "semtypes": sorted(set(node.get("semtypes", []))),
        }

    supplement_nodes = {}
    physiology_nodes = {}
    supplement_disease_edges = {}
    supplement_gene_edges = {}
    supplement_organism_edges = {}
    supplement_physiology_edges = {}

    for link in links:
        predicate = clean_text(link.get("key", "")).upper()
        if predicate not in PROPOSAL_FAMILY_BY_PREDICATE:
            continue

        source_cui = clean_text(link.get("source", ""))
        target_cui = clean_text(link.get("target", ""))
        source_node = node_lookup.get(source_cui)
        target_node = node_lookup.get(target_cui)
        if not source_node or not target_node:
            continue

        if not is_supplement_node(source_node):
            continue

        supplement_id = make_concept_id(source_cui)
        if supplement_id not in supplement_nodes:
            supplement_nodes[supplement_id] = {
                "id": supplement_id,
                "label": preferred_label(source_node),
                "umls_cui": source_cui,
                "semantic_types": join_sorted(source_node["semtypes"]),
                "terms": join_in_order(source_node["terms"]),
                "source": SOURCE_NAME,
            }

        relations = link.get("relations", [])

        disease_id = resolve_disease_id(target_node, disease_name_map)
        if disease_id and predicate in DISEASE_EDGE_PREDICATES:
            edge_key = (supplement_id, disease_id)
            if edge_key not in supplement_disease_edges:
                supplement_disease_edges[edge_key] = init_edge_record("exact_name")
            update_edge_record(supplement_disease_edges[edge_key], predicate, relations)

        gene_id = resolve_gene_id(target_node, gene_symbol_map, gene_name_map)
        if gene_id and predicate in BIOMED_EDGE_PREDICATES:
            edge_key = (supplement_id, gene_id)
            if edge_key not in supplement_gene_edges:
                supplement_gene_edges[edge_key] = init_edge_record("exact_name")
            update_edge_record(supplement_gene_edges[edge_key], predicate, relations)

        organism_id = resolve_organism_id(target_node, organism_name_map)
        if organism_id and predicate in BIOMED_EDGE_PREDICATES:
            edge_key = (supplement_id, organism_id)
            if edge_key not in supplement_organism_edges:
                supplement_organism_edges[edge_key] = init_edge_record("exact_name")
            update_edge_record(supplement_organism_edges[edge_key], predicate, relations)

        if is_physiology_node(target_node) and predicate in BIOMED_EDGE_PREDICATES:
            physiology_id = make_concept_id(target_cui)
            if physiology_id not in physiology_nodes:
                physiology_nodes[physiology_id] = {
                    "id": physiology_id,
                    "label": preferred_label(target_node),
                    "umls_cui": target_cui,
                    "semantic_types": join_sorted(target_node["semtypes"]),
                    "terms": join_in_order(target_node["terms"]),
                    "source": SOURCE_NAME,
                }

            edge_key = (supplement_id, physiology_id)
            if edge_key not in supplement_physiology_edges:
                supplement_physiology_edges[edge_key] = init_edge_record("suppkg_cui")
            update_edge_record(supplement_physiology_edges[edge_key], predicate, relations)

    print(f"Retained supplement nodes: {len(supplement_nodes)}")
    print(f"Retained physiology nodes: {len(physiology_nodes)}")
    print(f"Retained Supplement->Disease edges: {len(supplement_disease_edges)}")
    print(f"Retained Supplement->Gene edges: {len(supplement_gene_edges)}")
    print(f"Retained Supplement->Organism edges: {len(supplement_organism_edges)}")
    print(f"Retained Supplement->Physiology edges: {len(supplement_physiology_edges)}")

    write_node_csv(OUT_SUPPLEMENT_NODES, sorted(supplement_nodes.values(), key=lambda row: row["id"]))
    write_node_csv(OUT_PHYSIOLOGY_NODES, sorted(physiology_nodes.values(), key=lambda row: row["id"]))
    write_edge_csv(OUT_SUPPLEMENT_DISEASE_EDGES, "supplement_disease_association", sorted((source, target, record) for (source, target), record in supplement_disease_edges.items()))
    write_edge_csv(OUT_SUPPLEMENT_GENE_EDGES, "supplement_gene_association", sorted((source, target, record) for (source, target), record in supplement_gene_edges.items()))
    write_edge_csv(OUT_SUPPLEMENT_ORGANISM_EDGES, "supplement_organism_association", sorted((source, target, record) for (source, target), record in supplement_organism_edges.items()))
    write_edge_csv(OUT_SUPPLEMENT_PHYSIOLOGY_EDGES, "supplement_physiology_association", sorted((source, target, record) for (source, target), record in supplement_physiology_edges.items()))

    print("Done.")


if __name__ == "__main__":
    main()
