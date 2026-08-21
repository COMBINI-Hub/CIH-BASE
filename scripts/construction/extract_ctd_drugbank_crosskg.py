import csv
import gzip
import xml.etree.ElementTree as ET
from collections import defaultdict


# Inputs
CTD_CURATED_CHEMICAL_DISEASES = "ctd/CTD_curated_chemicals_diseases.csv.gz"
CTD_CHEM_GENE = "ctd/CTD_chem_gene_ixns.csv.gz"
CTD_CURATED_GENE_DISEASES = "ctd/CTD_curated_genes_diseases.csv.gz"
DRUGBANK_XML = "drugbank/full database.xml"

HGNC_GENE_NODES = "hgnc_gene_nodes.csv"
CHEBI_CAM_NODES = "chebi_cam_nodes.csv"
GMREPO_DISEASE_NODES = "gmrepo_disease_nodes.csv"

# Outputs
OUT_CTD_CHEMICAL_DISEASE = "ctd_chemical_disease_edges.csv"
OUT_CTD_CHEMICAL_GENE = "ctd_chemical_gene_edges.csv"
OUT_CTD_GENE_DISEASE = "ctd_gene_disease_edges.csv"
OUT_DRUGBANK_CHEMICAL_GENE = "drugbank_chemical_gene_edges.csv"

CHEBI_PREFIX = "http://purl.obolibrary.org/obo/CHEBI_"


def clean_text(value):
    if value is None:
        return ""
    return str(value).strip()


def mesh_id_from_value(value):
    value = clean_text(value)
    if not value:
        return ""
    if value.startswith("MESH:"):
        return value.split(":", 1)[1].strip()
    return ""


def split_pipe(value):
    value = clean_text(value)
    if not value:
        return []
    return [piece.strip() for piece in value.split("|") if piece.strip()]


def add_limited_values(target_set, values, limit=10):
    for value in values:
        if len(target_set) >= limit:
            break
        target_set.add(value)


def join_sorted(values):
    if not values:
        return ""
    return "|".join(sorted(values))


def read_existing_gene_maps():
    entrez_to_gene = {}
    symbol_to_gene = {}
    uniprot_to_gene = {}

    with open(HGNC_GENE_NODES, "r", encoding="utf-8") as input_file:
        reader = csv.DictReader(input_file)
        for row in reader:
            gene_id = clean_text(row.get("id"))
            if not gene_id:
                continue

            entrez_id = clean_text(row.get("entrez_id"))
            if entrez_id:
                entrez_to_gene[entrez_id] = gene_id

            symbol = clean_text(row.get("symbol")).upper()
            if symbol:
                symbol_to_gene[symbol] = gene_id

            for uniprot_id in split_pipe(row.get("uniprot_ids")):
                uniprot_to_gene[uniprot_id] = gene_id

    return entrez_to_gene, symbol_to_gene, uniprot_to_gene


def read_existing_chemical_ids():
    chemical_ids = set()
    with open(CHEBI_CAM_NODES, "r", encoding="utf-8") as input_file:
        reader = csv.DictReader(input_file)
        for row in reader:
            node_id = clean_text(row.get("id"))
            if node_id:
                chemical_ids.add(node_id)
    return chemical_ids


def read_existing_disease_map():
    mesh_to_disease_id = {}
    with open(GMREPO_DISEASE_NODES, "r", encoding="utf-8") as input_file:
        reader = csv.DictReader(input_file)
        for row in reader:
            mesh_id = clean_text(row.get("mesh_id"))
            disease_id = clean_text(row.get("id"))
            if mesh_id and disease_id:
                mesh_to_disease_id[mesh_id] = disease_id
    return mesh_to_disease_id


def parse_drugbank(chemical_ids, symbol_to_gene, uniprot_to_gene):
    cas_to_chebi_ids = defaultdict(set)
    drugbank_edges = {}

    drug_count = 0

    for _event, elem in ET.iterparse(DRUGBANK_XML, events=("end",)):
        if elem.tag.split("}")[-1] != "drug":
            continue

        drug_count += 1
        primary_id = ""
        drug_name = ""
        cas_number = ""
        chebi_uris = set()
        targets_block = None

        for child in elem:
            child_tag = child.tag.split("}")[-1]
            if child_tag == "drugbank-id" and child.attrib.get("primary") == "true":
                primary_id = clean_text(child.text)
            elif child_tag == "name":
                drug_name = clean_text(child.text)
            elif child_tag == "cas-number":
                cas_number = clean_text(child.text)
            elif child_tag == "external-identifiers":
                for ext_identifier in child:
                    if ext_identifier.tag.split("}")[-1] != "external-identifier":
                        continue

                    resource = ""
                    identifier = ""
                    for sub in ext_identifier:
                        sub_tag = sub.tag.split("}")[-1]
                        if sub_tag == "resource":
                            resource = clean_text(sub.text)
                        elif sub_tag == "identifier":
                            identifier = clean_text(sub.text)

                    if resource != "ChEBI" or not identifier:
                        continue

                    chebi_id = identifier.replace("CHEBI:", "").strip()
                    if not chebi_id:
                        continue
                    chebi_uri = f"{CHEBI_PREFIX}{chebi_id}"
                    if chebi_uri in chemical_ids:
                        chebi_uris.add(chebi_uri)

            elif child_tag == "targets":
                targets_block = child

        if cas_number and chebi_uris:
            for chebi_uri in chebi_uris:
                cas_to_chebi_ids[cas_number].add(chebi_uri)

        if targets_block is not None and chebi_uris:
            for target in targets_block:
                if target.tag.split("}")[-1] != "target":
                    continue

                organism = ""
                actions = set()
                known_action = ""
                gene_symbol = ""
                uniprot_id = ""

                for target_child in target:
                    target_tag = target_child.tag.split("}")[-1]
                    if target_tag == "organism":
                        organism = clean_text(target_child.text)
                    elif target_tag == "actions":
                        for action in target_child:
                            if action.tag.split("}")[-1] == "action":
                                action_value = clean_text(action.text)
                                if action_value:
                                    actions.add(action_value)
                    elif target_tag == "known-action":
                        known_action = clean_text(target_child.text)
                    elif target_tag == "polypeptide":
                        for poly_child in target_child:
                            poly_tag = poly_child.tag.split("}")[-1]
                            if poly_tag == "gene-name":
                                gene_symbol = clean_text(poly_child.text)
                            elif poly_tag == "external-identifiers":
                                for ext_identifier in poly_child:
                                    if ext_identifier.tag.split("}")[-1] != "external-identifier":
                                        continue
                                    resource = ""
                                    identifier = ""
                                    for sub in ext_identifier:
                                        sub_tag = sub.tag.split("}")[-1]
                                        if sub_tag == "resource":
                                            resource = clean_text(sub.text)
                                        elif sub_tag == "identifier":
                                            identifier = clean_text(sub.text)
                                    if resource == "UniProtKB" and identifier:
                                        uniprot_id = identifier

                if organism != "Humans":
                    continue

                gene_id = ""
                mapping_method = ""
                if gene_symbol:
                    gene_id = symbol_to_gene.get(gene_symbol.upper(), "")
                    if gene_id:
                        mapping_method = "symbol"
                if not gene_id and uniprot_id:
                    gene_id = uniprot_to_gene.get(uniprot_id, "")
                    if gene_id:
                        mapping_method = "uniprot"

                if not gene_id:
                    continue

                if not actions:
                    actions = {"unspecified"}

                for chebi_uri in chebi_uris:
                    edge_key = (chebi_uri, gene_id)
                    if edge_key not in drugbank_edges:
                        drugbank_edges[edge_key] = {
                            "action_types": set(),
                            "known_action_values": set(),
                            "evidence_count": 0,
                            "drugbank_ids": set(),
                            "mapping_methods": set(),
                        }

                    edge = drugbank_edges[edge_key]
                    edge["action_types"].update(actions)
                    if known_action:
                        edge["known_action_values"].add(known_action)
                    edge["evidence_count"] += 1
                    if primary_id:
                        add_limited_values(edge["drugbank_ids"], [primary_id], limit=10)
                    if mapping_method:
                        edge["mapping_methods"].add(mapping_method)

        elem.clear()

    print(f"Parsed DrugBank drugs: {drug_count}")
    print(f"DrugBank CAS->ChEBI mappings retained: {len(cas_to_chebi_ids)}")
    print(f"DrugBank Chemical->Gene mapped pairs: {len(drugbank_edges)}")

    return cas_to_chebi_ids, drugbank_edges


def parse_ctd_chemical_disease(cas_to_chebi_ids, disease_map):
    edges = {}
    total_rows = 0
    mapped_rows = 0

    field_names = [
        "ChemicalName",
        "ChemicalID",
        "CasRN",
        "DiseaseName",
        "DiseaseID",
        "DirectEvidence",
        "PubMedIDs",
    ]

    with gzip.open(CTD_CURATED_CHEMICAL_DISEASES, "rt", encoding="utf-8", errors="ignore") as input_file:
        reader = csv.DictReader(
            (line for line in input_file if not line.startswith("#")),
            fieldnames=field_names,
        )
        for row in reader:
            total_rows += 1

            cas_number = clean_text(row.get("CasRN"))
            disease_mesh_id = mesh_id_from_value(row.get("DiseaseID"))
            disease_id = disease_map.get(disease_mesh_id, "")
            if not cas_number or not disease_id:
                continue

            chebi_uris = cas_to_chebi_ids.get(cas_number)
            if not chebi_uris:
                continue

            mapped_rows += 1
            direct_evidence = clean_text(row.get("DirectEvidence")) or "unspecified"
            pubmed_ids = split_pipe(row.get("PubMedIDs"))

            for chebi_uri in chebi_uris:
                edge_key = (chebi_uri, disease_id)
                if edge_key not in edges:
                    edges[edge_key] = {
                        "direct_evidence": set(),
                        "evidence_count": 0,
                        "sample_pubmed_ids": set(),
                    }

                edge = edges[edge_key]
                edge["direct_evidence"].add(direct_evidence)
                edge["evidence_count"] += 1
                add_limited_values(edge["sample_pubmed_ids"], pubmed_ids, limit=10)

    print(f"CTD curated chemical-disease rows: {total_rows}")
    print(f"CTD curated chemical-disease mapped rows: {mapped_rows}")
    print(f"CTD Chemical->Disease mapped pairs: {len(edges)}")
    return edges


def parse_ctd_chemical_gene(cas_to_chebi_ids, entrez_to_gene):
    edges = {}
    total_rows = 0
    mapped_rows = 0

    field_names = [
        "ChemicalName",
        "ChemicalID",
        "CasRN",
        "GeneSymbol",
        "GeneID",
        "GeneForms",
        "Organism",
        "OrganismID",
        "Interaction",
        "InteractionActions",
        "PubMedIDs",
    ]

    with gzip.open(CTD_CHEM_GENE, "rt", encoding="utf-8", errors="ignore") as input_file:
        reader = csv.DictReader(
            (line for line in input_file if not line.startswith("#")),
            fieldnames=field_names,
        )
        for row in reader:
            total_rows += 1

            if clean_text(row.get("OrganismID")) != "9606":
                continue

            cas_number = clean_text(row.get("CasRN"))
            chebi_uris = cas_to_chebi_ids.get(cas_number)
            if not chebi_uris:
                continue

            gene_id = entrez_to_gene.get(clean_text(row.get("GeneID")), "")
            if not gene_id:
                continue

            mapped_rows += 1
            interaction_actions = split_pipe(row.get("InteractionActions"))
            if not interaction_actions:
                interaction_actions = ["unspecified"]
            pubmed_ids = split_pipe(row.get("PubMedIDs"))

            for chebi_uri in chebi_uris:
                edge_key = (chebi_uri, gene_id)
                if edge_key not in edges:
                    edges[edge_key] = {
                        "interaction_actions": set(),
                        "evidence_count": 0,
                        "sample_pubmed_ids": set(),
                    }

                edge = edges[edge_key]
                edge["interaction_actions"].update(interaction_actions)
                edge["evidence_count"] += 1
                add_limited_values(edge["sample_pubmed_ids"], pubmed_ids, limit=10)

    print(f"CTD chemical-gene rows: {total_rows}")
    print(f"CTD chemical-gene mapped rows: {mapped_rows}")
    print(f"CTD Chemical->Gene mapped pairs: {len(edges)}")
    return edges


def parse_ctd_gene_disease(entrez_to_gene, disease_map):
    edges = {}
    total_rows = 0
    mapped_rows = 0

    field_names = [
        "GeneSymbol",
        "GeneID",
        "DiseaseName",
        "DiseaseID",
        "DirectEvidence",
        "InferenceChemicalName",
        "InferenceScore",
        "OmimIDs",
        "PubMedIDs",
    ]

    with gzip.open(CTD_CURATED_GENE_DISEASES, "rt", encoding="utf-8", errors="ignore") as input_file:
        reader = csv.DictReader(
            (line for line in input_file if not line.startswith("#")),
            fieldnames=field_names,
        )
        for row in reader:
            total_rows += 1

            gene_id = entrez_to_gene.get(clean_text(row.get("GeneID")), "")
            disease_mesh_id = mesh_id_from_value(row.get("DiseaseID"))
            disease_id = disease_map.get(disease_mesh_id, "")
            if not gene_id or not disease_id:
                continue

            mapped_rows += 1
            direct_evidence = clean_text(row.get("DirectEvidence")) or "unspecified"
            pubmed_ids = split_pipe(row.get("PubMedIDs"))

            inference_score_raw = clean_text(row.get("InferenceScore"))
            inference_score = None
            if inference_score_raw:
                try:
                    inference_score = float(inference_score_raw)
                except ValueError:
                    inference_score = None

            edge_key = (gene_id, disease_id)
            if edge_key not in edges:
                edges[edge_key] = {
                    "direct_evidence": set(),
                    "evidence_count": 0,
                    "sample_pubmed_ids": set(),
                    "inference_score_max": None,
                }

            edge = edges[edge_key]
            edge["direct_evidence"].add(direct_evidence)
            edge["evidence_count"] += 1
            add_limited_values(edge["sample_pubmed_ids"], pubmed_ids, limit=10)
            if inference_score is not None:
                if edge["inference_score_max"] is None or inference_score > edge["inference_score_max"]:
                    edge["inference_score_max"] = inference_score

    print(f"CTD curated gene-disease rows: {total_rows}")
    print(f"CTD curated gene-disease mapped rows: {mapped_rows}")
    print(f"CTD Gene->Disease mapped pairs: {len(edges)}")
    return edges


def write_output_csvs(
    ctd_chemical_disease_edges,
    ctd_chemical_gene_edges,
    ctd_gene_disease_edges,
    drugbank_chemical_gene_edges,
):
    with open(OUT_CTD_CHEMICAL_DISEASE, "w", newline="", encoding="utf-8") as output_file:
        writer = csv.writer(output_file)
        writer.writerow([
            "source",
            "relationship",
            "target",
            "direct_evidence",
            "evidence_count",
            "sample_pubmed_ids",
            "source_name",
            "mapping_via",
        ])
        for (source_id, target_id), payload in sorted(ctd_chemical_disease_edges.items()):
            writer.writerow([
                source_id,
                "chemical_disease_association",
                target_id,
                join_sorted(payload["direct_evidence"]),
                payload["evidence_count"],
                join_sorted(payload["sample_pubmed_ids"]),
                "CTD_curated_chemicals_diseases",
                "DrugBank_CAS_to_ChEBI",
            ])

    with open(OUT_CTD_CHEMICAL_GENE, "w", newline="", encoding="utf-8") as output_file:
        writer = csv.writer(output_file)
        writer.writerow([
            "source",
            "relationship",
            "target",
            "interaction_actions",
            "evidence_count",
            "sample_pubmed_ids",
            "source_name",
            "mapping_via",
        ])
        for (source_id, target_id), payload in sorted(ctd_chemical_gene_edges.items()):
            writer.writerow([
                source_id,
                "chemical_gene_association",
                target_id,
                join_sorted(payload["interaction_actions"]),
                payload["evidence_count"],
                join_sorted(payload["sample_pubmed_ids"]),
                "CTD_chem_gene_ixns",
                "DrugBank_CAS_to_ChEBI",
            ])

    with open(OUT_CTD_GENE_DISEASE, "w", newline="", encoding="utf-8") as output_file:
        writer = csv.writer(output_file)
        writer.writerow([
            "source",
            "relationship",
            "target",
            "direct_evidence",
            "evidence_count",
            "sample_pubmed_ids",
            "inference_score_max",
            "source_name",
        ])
        for (source_id, target_id), payload in sorted(ctd_gene_disease_edges.items()):
            writer.writerow([
                source_id,
                "gene_disease_association",
                target_id,
                join_sorted(payload["direct_evidence"]),
                payload["evidence_count"],
                join_sorted(payload["sample_pubmed_ids"]),
                payload["inference_score_max"] if payload["inference_score_max"] is not None else "",
                "CTD_curated_genes_diseases",
            ])

    with open(OUT_DRUGBANK_CHEMICAL_GENE, "w", newline="", encoding="utf-8") as output_file:
        writer = csv.writer(output_file)
        writer.writerow([
            "source",
            "relationship",
            "target",
            "action_types",
            "known_action_values",
            "evidence_count",
            "drugbank_ids",
            "mapping_methods",
            "source_name",
        ])
        for (source_id, target_id), payload in sorted(drugbank_chemical_gene_edges.items()):
            writer.writerow([
                source_id,
                "chemical_targets_gene",
                target_id,
                join_sorted(payload["action_types"]),
                join_sorted(payload["known_action_values"]),
                payload["evidence_count"],
                join_sorted(payload["drugbank_ids"]),
                join_sorted(payload["mapping_methods"]),
                "DrugBank_v5.1",
            ])


def main():
    print("--- CTD + DrugBank Cross-KG Extractor ---")

    entrez_to_gene, symbol_to_gene, uniprot_to_gene = read_existing_gene_maps()
    chemical_ids = read_existing_chemical_ids()
    disease_map = read_existing_disease_map()

    print(f"HGNC genes with Entrez IDs: {len(entrez_to_gene)}")
    print(f"ChEBI nodes available for linking: {len(chemical_ids)}")
    print(f"Disease nodes available for linking: {len(disease_map)}")

    cas_to_chebi_ids, drugbank_chemical_gene_edges = parse_drugbank(
        chemical_ids=chemical_ids,
        symbol_to_gene=symbol_to_gene,
        uniprot_to_gene=uniprot_to_gene,
    )

    ctd_chemical_disease_edges = parse_ctd_chemical_disease(
        cas_to_chebi_ids=cas_to_chebi_ids,
        disease_map=disease_map,
    )

    ctd_chemical_gene_edges = parse_ctd_chemical_gene(
        cas_to_chebi_ids=cas_to_chebi_ids,
        entrez_to_gene=entrez_to_gene,
    )

    ctd_gene_disease_edges = parse_ctd_gene_disease(
        entrez_to_gene=entrez_to_gene,
        disease_map=disease_map,
    )

    write_output_csvs(
        ctd_chemical_disease_edges=ctd_chemical_disease_edges,
        ctd_chemical_gene_edges=ctd_chemical_gene_edges,
        ctd_gene_disease_edges=ctd_gene_disease_edges,
        drugbank_chemical_gene_edges=drugbank_chemical_gene_edges,
    )

    print("Wrote output files:")
    print(f"  - {OUT_CTD_CHEMICAL_DISEASE}")
    print(f"  - {OUT_CTD_CHEMICAL_GENE}")
    print(f"  - {OUT_CTD_GENE_DISEASE}")
    print(f"  - {OUT_DRUGBANK_CHEMICAL_GENE}")
    print("Done.")


if __name__ == "__main__":
    main()
