import csv
import json
import re
import xml.etree.ElementTree as ET
from collections import defaultdict
from pathlib import Path


RAW_ROOT = Path("kampodb/raw")
LATEST_POINTER = RAW_ROOT / "LATEST"
CHEBI_OWL = Path("chebi/chebi.owl")

CHEBI_CAM_NODES = "chebi_cam_nodes.csv"
NAPDI_CHEMICAL_NODES = "napdi_chemical_nodes.csv"
HGNC_GENE_NODES = "hgnc_gene_nodes.csv"

OUT_FORMULA_NODES = "kampodb_formula_nodes.csv"
OUT_CRUDE_DRUG_NODES = "kampodb_crude_drug_nodes.csv"
OUT_CHEMICAL_NODES = "kampodb_chemical_nodes.csv"
OUT_FORMULA_CRUDE_EDGES = "kampodb_formula_crude_edges.csv"
OUT_FORMULA_CHEMICAL_EDGES = "kampodb_formula_chemical_edges.csv"
OUT_FORMULA_GENE_EDGES = "kampodb_formula_gene_edges.csv"
OUT_CRUDE_CHEMICAL_EDGES = "kampodb_crude_chemical_edges.csv"
OUT_CRUDE_GENE_EDGES = "kampodb_crude_gene_edges.csv"
OUT_MISSING_GENE_MAPPINGS = "kampodb_missing_gene_mappings.csv"

SOURCE_NAME = "KampoDB"
NS = {
    "rdf": "http://www.w3.org/1999/02/22-rdf-syntax-ns#",
    "oboInOwl": "http://www.geneontology.org/formats/oboInOwl#",
}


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
    if " (" in value and value.endswith(")"):
        variants.add(value.split(" (", 1)[0].strip())

    forms = set()
    for variant in variants:
        normalized = normalize_text(variant)
        if normalized:
            forms.add(normalized)
    return forms


def read_csv_rows(path):
    path_obj = Path(path)
    if not path_obj.exists():
        return []
    with open(path_obj, "r", encoding="utf-8-sig", newline="") as input_file:
        return list(csv.DictReader(input_file))


def read_json(path):
    with open(path, "r", encoding="utf-8") as input_file:
        return json.load(input_file)


def extract_value_list(payload):
    if isinstance(payload, dict):
        return payload.get("value", [])
    if isinstance(payload, list):
        if payload and isinstance(payload[0], dict) and "value" in payload[0]:
            return payload[0].get("value", [])
        return payload
    return []


def resolve_snapshot_dir():
    if LATEST_POINTER.exists():
        snapshot_name = LATEST_POINTER.read_text(encoding="utf-8").strip()
        if snapshot_name:
            snapshot_dir = RAW_ROOT / snapshot_name
            if snapshot_dir.exists():
                return snapshot_dir

    candidates = sorted(
        [path for path in RAW_ROOT.iterdir() if path.is_dir()],
        key=lambda path: path.name,
        reverse=True,
    )
    if candidates:
        return candidates[0]

    raise FileNotFoundError("No KampoDB raw snapshot found. Run fetch_kampodb_snapshot.py first.")


def finalise_unique_map(values_by_key):
    output = {}
    for key, values in values_by_key.items():
        if len(values) == 1:
            output[key] = next(iter(values))
    return output


def add_candidate_forms(values_by_key, value, node_id):
    for form in candidate_name_forms(value):
        values_by_key[form].add(node_id)


def collect_kampo_compound_targets(snapshot_dir, formula_index, crude_index):
    target_pubchem_ids = set()
    target_name_forms = set()

    for entry in formula_index:
        formula_code = clean_text(entry.get("id", ""))
        if not formula_code:
            continue
        compound_list = extract_value_list(read_json(snapshot_dir / "formula" / formula_code / "compound.json"))
        for compound_entry in compound_list:
            compound_id = clean_text(compound_entry.get("id", ""))
            if compound_id:
                target_pubchem_ids.add(compound_id)
            compound_info = load_compound_info(snapshot_dir, compound_id)
            for compound_name in extract_compound_names(compound_entry, compound_info):
                target_name_forms.update(candidate_name_forms(compound_name))

    for entry in crude_index:
        crude_id = clean_text(entry.get("id", ""))
        if not crude_id:
            continue
        compound_list = extract_value_list(read_json(snapshot_dir / "crude" / crude_id / "compound.json"))
        for compound_entry in compound_list:
            compound_id = clean_text(compound_entry.get("id", ""))
            if compound_id:
                target_pubchem_ids.add(compound_id)
            compound_info = load_compound_info(snapshot_dir, compound_id)
            for compound_name in extract_compound_names(compound_entry, compound_info):
                target_name_forms.update(candidate_name_forms(compound_name))

    return target_pubchem_ids, target_name_forms


def load_chebi_kampo_maps(target_pubchem_ids, target_name_forms, existing_chemical_ids):
    if (not target_pubchem_ids and not target_name_forms) or not CHEBI_OWL.exists():
        return {}, {}, {}

    pubchem_to_ids = defaultdict(set)
    synonym_to_ids = defaultdict(set)
    extra_chebi_nodes = {}

    context = ET.iterparse(CHEBI_OWL, events=("start", "end"))
    context = iter(context)
    _, root = next(context)

    current_class = None
    current_label = ""
    current_synonyms = set()
    current_xrefs = set()

    for event, elem in context:
        if event == "start" and elem.tag.endswith("Class"):
            current_class = clean_text(elem.get(f"{{{NS['rdf']}}}about", ""))
            current_label = ""
            current_synonyms = set()
            current_xrefs = set()
            continue

        if event == "end" and current_class:
            text = clean_text(elem.text)
            if elem.tag.endswith("label") and text:
                current_label = text
            elif (
                elem.tag.endswith("hasExactSynonym")
                or elem.tag.endswith("hasRelatedSynonym")
            ) and text:
                current_synonyms.add(text)
            elif elem.tag.endswith("hasDbXref") and text:
                current_xrefs.add(text)

            if elem.tag.endswith("Class"):
                if current_class.startswith("http://purl.obolibrary.org/obo/CHEBI_"):
                    matched_pubchem_ids = set()
                    for xref in current_xrefs:
                        lower_xref = xref.lower()
                        if lower_xref.startswith("pubchem.compound:"):
                            pubchem_id = xref.split(":", 1)[1].strip()
                            if pubchem_id and pubchem_id in target_pubchem_ids:
                                matched_pubchem_ids.add(pubchem_id)

                    matched_name_forms = set()
                    for name_value in [current_label, *sorted(current_synonyms)]:
                        for form in candidate_name_forms(name_value):
                            if form in target_name_forms:
                                matched_name_forms.add(form)

                    if matched_pubchem_ids or matched_name_forms:
                        for pubchem_id in matched_pubchem_ids:
                            pubchem_to_ids[pubchem_id].add(current_class)
                        for name_form in matched_name_forms:
                            synonym_to_ids[name_form].add(current_class)

                        if current_class not in existing_chemical_ids:
                            extra_chebi_nodes[current_class] = {
                                "id": current_class,
                                "label": current_label,
                                "reason": "KampoDB-linked ChEBI match",
                            }

                current_class = None
                current_label = ""
                current_synonyms = set()
                current_xrefs = set()
                root.clear()

    return (
        finalise_unique_map(pubchem_to_ids),
        finalise_unique_map(synonym_to_ids),
        extra_chebi_nodes,
    )


def load_chemical_maps(snapshot_dir, formula_index, crude_index):
    name_to_ids = defaultdict(set)
    existing_chemical_ids = set()

    for path in [CHEBI_CAM_NODES, NAPDI_CHEMICAL_NODES]:
        for row in read_csv_rows(path):
            node_id = clean_text(row.get("id", ""))
            label = clean_text(row.get("label", row.get("name", "")))
            if not node_id or not label:
                continue
            existing_chemical_ids.add(node_id)
            add_candidate_forms(name_to_ids, label, node_id)

    target_pubchem_ids, target_name_forms = collect_kampo_compound_targets(
        snapshot_dir,
        formula_index,
        crude_index,
    )
    pubchem_to_chebi, chebi_synonym_map, extra_chebi_nodes = load_chebi_kampo_maps(
        target_pubchem_ids,
        target_name_forms,
        existing_chemical_ids,
    )
    for row in extra_chebi_nodes.values():
        add_candidate_forms(name_to_ids, row.get("label", ""), row["id"])

    return (
        finalise_unique_map(name_to_ids),
        chebi_synonym_map,
        pubchem_to_chebi,
        extra_chebi_nodes,
    )


def load_gene_maps():
    symbol_to_ids = defaultdict(set)
    entrez_to_ids = defaultdict(set)

    for row in read_csv_rows(HGNC_GENE_NODES):
        gene_id = clean_text(row.get("id", ""))
        if not gene_id:
            continue

        symbol = normalize_symbol(row.get("symbol", ""))
        if symbol:
            symbol_to_ids[symbol].add(gene_id)

        entrez_id = clean_text(row.get("entrez_id", ""))
        if entrez_id:
            entrez_to_ids[entrez_id].add(gene_id)

    return finalise_unique_map(symbol_to_ids), finalise_unique_map(entrez_to_ids)


def join_sorted(values):
    cleaned_values = sorted(value for value in values if clean_text(value))
    if not cleaned_values:
        return ""
    return "|".join(cleaned_values)


def listify(value):
    if value is None:
        return []
    if isinstance(value, list):
        return value
    if isinstance(value, str):
        cleaned = clean_text(value)
        return [cleaned] if cleaned else []
    return [value]


def make_formula_id(formula_code):
    return f"KAMPODB:FORMULA:{clean_text(formula_code)}"


def make_crude_id(crude_id):
    return f"KAMPODB:CRUDE:{clean_text(crude_id)}"


def make_compound_id(compound_id):
    return f"KAMPODB:CHEMICAL:{clean_text(compound_id)}"


def extract_compound_names(compound_entry, compound_info):
    names = []
    for key in ["name", "iupac_name", "formula_name"]:
        names.extend(listify(compound_entry.get(key)))
        names.extend(listify(compound_info.get(key)))
    for key in ["synonym", "synonyms", "alias", "aliases"]:
        names.extend(listify(compound_info.get(key)))

    output = []
    seen = set()
    for name in names:
        cleaned_name = clean_text(name)
        if cleaned_name and cleaned_name not in seen:
            seen.add(cleaned_name)
            output.append(cleaned_name)
    return output


def load_compound_info(snapshot_dir, compound_id):
    if not compound_id:
        return {}
    path = snapshot_dir / "compound" / str(compound_id) / "info.json"
    if path.exists():
        return read_json(path)
    return {}


def ensure_kampo_chemical(compound_entry, compound_info, created_chemical_nodes):
    compound_id = clean_text(compound_entry.get("id", ""))
    compound_name = clean_text(compound_entry.get("name", ""))
    if not compound_id or not compound_name:
        return ""

    node_id = make_compound_id(compound_id)
    if node_id not in created_chemical_nodes:
        formula = clean_text(compound_info.get("formula", ""))
        reason = f"KampoDB compound (PubChem CID {compound_id})"
        if formula:
            reason += f"; formula {formula}"
        created_chemical_nodes[node_id] = {
            "id": node_id,
            "label": compound_name,
            "reason": reason,
        }
    return node_id


def resolve_chemical_id(
    compound_entry,
    compound_info,
    chemical_name_map,
    chebi_synonym_map,
    pubchem_to_chebi,
    created_chemical_nodes,
):
    compound_id = clean_text(compound_entry.get("id", ""))
    if compound_id:
        chemical_id = pubchem_to_chebi.get(compound_id, "")
        if chemical_id:
            return chemical_id, "chebi_pubchem"

    candidate_names = extract_compound_names(compound_entry, compound_info)
    if not candidate_names:
        return "", ""

    for candidate_name in candidate_names:
        for form in candidate_name_forms(candidate_name):
            chemical_id = chemical_name_map.get(form, "")
            if chemical_id:
                return chemical_id, "exact_name"

    for candidate_name in candidate_names:
        for form in candidate_name_forms(candidate_name):
            chemical_id = chebi_synonym_map.get(form, "")
            if chemical_id:
                return chemical_id, "chebi_synonym"

    return ensure_kampo_chemical(compound_entry, compound_info, created_chemical_nodes), "kampodb_pubchem"


def resolve_gene_id(protein_entry, symbol_to_gene, entrez_to_gene):
    protein_id = clean_text(protein_entry.get("id", ""))
    protein_name = clean_text(protein_entry.get("name", ""))

    if protein_id:
        gene_id = entrez_to_gene.get(protein_id, "")
        if gene_id:
            return gene_id, "entrez"

    symbol = normalize_symbol(protein_name)
    if symbol:
        gene_id = symbol_to_gene.get(symbol, "")
        if gene_id:
            return gene_id, "symbol"

    return "", ""


def write_node_csv(path, header, rows):
    with open(path, "w", newline="", encoding="utf-8") as output_file:
        writer = csv.writer(output_file)
        writer.writerow(header)
        for row in rows:
            writer.writerow([row.get(column, "") for column in header])


def write_edge_csv(path, header, rows):
    with open(path, "w", newline="", encoding="utf-8") as output_file:
        writer = csv.writer(output_file)
        writer.writerow(header)
        for row in rows:
            writer.writerow([row.get(column, "") for column in header])


def main():
    snapshot_dir = resolve_snapshot_dir()
    print("--- KampoDB Extractor ---")
    print(f"Using snapshot: {snapshot_dir}")

    formula_index = extract_value_list(read_json(snapshot_dir / "formula_index.json"))
    crude_index = extract_value_list(read_json(snapshot_dir / "crude_index.json"))
    chemical_name_map, chebi_synonym_map, pubchem_to_chebi, extra_chebi_nodes = load_chemical_maps(
        snapshot_dir,
        formula_index,
        crude_index,
    )
    symbol_to_gene, entrez_to_gene = load_gene_maps()

    formula_nodes = {}
    crude_nodes = {}
    created_chemical_nodes = dict(extra_chebi_nodes)

    formula_crude_edges = {}
    formula_chemical_edges = {}
    formula_gene_edges = {}
    crude_chemical_edges = {}
    crude_gene_edges = {}
    missing_gene_mappings = []
    chemical_mapping_methods = defaultdict(int)

    for entry in formula_index:
        formula_code = clean_text(entry.get("id", ""))
        if not formula_code:
            continue

        info = read_json(snapshot_dir / "formula" / formula_code / "info.json")
        crude_list = extract_value_list(read_json(snapshot_dir / "formula" / formula_code / "crude.json"))
        compound_list = extract_value_list(read_json(snapshot_dir / "formula" / formula_code / "compound.json"))
        protein_list = extract_value_list(read_json(snapshot_dir / "formula" / formula_code / "protein.json"))

        formula_id = make_formula_id(formula_code)
        formula_nodes[formula_id] = {
            "id": formula_id,
            "name": clean_text(info.get("name", "")),
            "name_jp": clean_text(info.get("name_jp", "")),
            "kana": clean_text(info.get("kana", "")),
            "formula_id": formula_code,
            "source": SOURCE_NAME,
        }

        for crude_entry in crude_list:
            crude_id_value = clean_text(crude_entry.get("id", ""))
            if not crude_id_value:
                continue
            crude_id = make_crude_id(crude_id_value)
            formula_crude_edges[(formula_id, crude_id)] = {
                "source": formula_id,
                "relationship": "kampo_medicine_has_medicinal_herb",
                "target": crude_id,
                "source_name": SOURCE_NAME,
            }

        for compound_entry in compound_list:
            compound_info = load_compound_info(snapshot_dir, clean_text(compound_entry.get("id", "")))
            chemical_id, mapping_method = resolve_chemical_id(
                compound_entry,
                compound_info,
                chemical_name_map,
                chebi_synonym_map,
                pubchem_to_chebi,
                created_chemical_nodes,
            )
            if not chemical_id:
                continue
            chemical_mapping_methods[mapping_method] += 1
            formula_chemical_edges[(formula_id, chemical_id)] = {
                "source": formula_id,
                "relationship": "kampo_medicine_has_chemical",
                "target": chemical_id,
                "source_name": SOURCE_NAME,
                "mapping_method": mapping_method,
            }

        for protein_entry in protein_list:
            gene_id, mapping_method = resolve_gene_id(protein_entry, symbol_to_gene, entrez_to_gene)
            if gene_id:
                formula_gene_edges[(formula_id, gene_id)] = {
                    "source": formula_id,
                    "relationship": "kampo_medicine_targets_gene",
                    "target": gene_id,
                    "source_name": SOURCE_NAME,
                    "mapping_method": mapping_method,
                }
            else:
                missing_gene_mappings.append({
                    "source_type": "formula",
                    "source_id": formula_code,
                    "source_name": clean_text(info.get("name", "")),
                    "protein_id": clean_text(protein_entry.get("id", "")),
                    "protein_name": clean_text(protein_entry.get("name", "")),
                })

    for entry in crude_index:
        crude_id_value = clean_text(entry.get("id", ""))
        if not crude_id_value:
            continue

        info = read_json(snapshot_dir / "crude" / crude_id_value / "info.json")
        compound_list = extract_value_list(read_json(snapshot_dir / "crude" / crude_id_value / "compound.json"))
        protein_list = extract_value_list(read_json(snapshot_dir / "crude" / crude_id_value / "protein.json"))

        crude_id = make_crude_id(crude_id_value)
        crude_nodes[crude_id] = {
            "id": crude_id,
            "name": clean_text(info.get("name", "")),
            "name_jp": clean_text(info.get("name_jp", "")),
            "kana": clean_text(info.get("kana", "")),
            "origin_species": clean_text(info.get("orgn", "")),
            "crude_id": crude_id_value,
            "source": SOURCE_NAME,
        }

        for compound_entry in compound_list:
            compound_info = load_compound_info(snapshot_dir, clean_text(compound_entry.get("id", "")))
            chemical_id, mapping_method = resolve_chemical_id(
                compound_entry,
                compound_info,
                chemical_name_map,
                chebi_synonym_map,
                pubchem_to_chebi,
                created_chemical_nodes,
            )
            if not chemical_id:
                continue
            chemical_mapping_methods[mapping_method] += 1
            crude_chemical_edges[(crude_id, chemical_id)] = {
                "source": crude_id,
                "relationship": "medicinal_herb_has_chemical",
                "target": chemical_id,
                "source_name": SOURCE_NAME,
                "mapping_method": mapping_method,
            }

        for protein_entry in protein_list:
            gene_id, mapping_method = resolve_gene_id(protein_entry, symbol_to_gene, entrez_to_gene)
            if gene_id:
                crude_gene_edges[(crude_id, gene_id)] = {
                    "source": crude_id,
                    "relationship": "medicinal_herb_targets_gene",
                    "target": gene_id,
                    "source_name": SOURCE_NAME,
                    "mapping_method": mapping_method,
                }
            else:
                missing_gene_mappings.append({
                    "source_type": "crude",
                    "source_id": crude_id_value,
                    "source_name": clean_text(info.get("name", "")),
                    "protein_id": clean_text(protein_entry.get("id", "")),
                    "protein_name": clean_text(protein_entry.get("name", "")),
                })

    write_node_csv(
        OUT_FORMULA_NODES,
        ["id", "name", "name_jp", "kana", "formula_id", "source"],
        sorted(formula_nodes.values(), key=lambda row: row["id"]),
    )
    write_node_csv(
        OUT_CRUDE_DRUG_NODES,
        ["id", "name", "name_jp", "kana", "origin_species", "crude_id", "source"],
        sorted(crude_nodes.values(), key=lambda row: row["id"]),
    )
    write_node_csv(
        OUT_CHEMICAL_NODES,
        ["id", "label", "reason"],
        sorted(created_chemical_nodes.values(), key=lambda row: row["id"]),
    )

    write_edge_csv(
        OUT_FORMULA_CRUDE_EDGES,
        ["source", "relationship", "target", "source_name"],
        sorted(formula_crude_edges.values(), key=lambda row: (row["source"], row["target"])),
    )
    write_edge_csv(
        OUT_FORMULA_CHEMICAL_EDGES,
        ["source", "relationship", "target", "source_name", "mapping_method"],
        sorted(formula_chemical_edges.values(), key=lambda row: (row["source"], row["target"])),
    )
    write_edge_csv(
        OUT_FORMULA_GENE_EDGES,
        ["source", "relationship", "target", "source_name", "mapping_method"],
        sorted(formula_gene_edges.values(), key=lambda row: (row["source"], row["target"])),
    )
    write_edge_csv(
        OUT_CRUDE_CHEMICAL_EDGES,
        ["source", "relationship", "target", "source_name", "mapping_method"],
        sorted(crude_chemical_edges.values(), key=lambda row: (row["source"], row["target"])),
    )
    write_edge_csv(
        OUT_CRUDE_GENE_EDGES,
        ["source", "relationship", "target", "source_name", "mapping_method"],
        sorted(crude_gene_edges.values(), key=lambda row: (row["source"], row["target"])),
    )
    write_edge_csv(
        OUT_MISSING_GENE_MAPPINGS,
        ["source_type", "source_id", "source_name", "protein_id", "protein_name"],
        missing_gene_mappings,
    )

    print(f"Kampo medicine nodes: {len(formula_nodes)}")
    print(f"Medicinal herb nodes: {len(crude_nodes)}")
    print(f"Supplementary ChEBI nodes: {len(extra_chebi_nodes)}")
    print(f"New chemical nodes: {len(created_chemical_nodes)}")
    print(f"KampoMedicine->MedicinalHerb edges: {len(formula_crude_edges)}")
    print(f"KampoMedicine->Chemical edges: {len(formula_chemical_edges)}")
    print(f"KampoMedicine->Gene edges: {len(formula_gene_edges)}")
    print(f"MedicinalHerb->Chemical edges: {len(crude_chemical_edges)}")
    print(f"MedicinalHerb->Gene edges: {len(crude_gene_edges)}")
    print(f"Missing gene mappings: {len(missing_gene_mappings)}")
    print(f"Chemical mapping methods: {dict(sorted(chemical_mapping_methods.items()))}")


if __name__ == "__main__":
    main()
