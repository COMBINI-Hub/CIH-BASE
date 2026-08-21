import csv


IDISK_DIR = "iDISK2.0-main/Data"
ENTITY_DIR = f"{IDISK_DIR}/Entity"
RELATION_DIR = f"{IDISK_DIR}/Relation"

SOURCE_NAME = "iDISK2.0"

SUPPLEMENT_PREFIX = "IDISK2:DSI:"
PRODUCT_PREFIX = "IDISK2:DSP:"
DISEASE_PREFIX = "IDISK2:DISEASE:"
SYMPTOM_PREFIX = "IDISK2:SYMPTOM:"

OUT_SUPPLEMENT_NODES = "idisk2_supplement_nodes.csv"
OUT_PRODUCT_NODES = "idisk2_supplement_product_nodes.csv"
OUT_DISEASE_NODES = "idisk2_disease_nodes.csv"
OUT_SYMPTOM_NODES = "idisk2_symptom_nodes.csv"

OUT_PRODUCT_INGREDIENT_EDGES = "idisk2_product_ingredient_edges.csv"
OUT_SUPPLEMENT_DISEASE_EDGES = "idisk2_supplement_disease_edges.csv"
OUT_SUPPLEMENT_SYMPTOM_EDGES = "idisk2_supplement_symptom_edges.csv"


def clean_text(value):
    if value is None:
        return ""
    return " ".join(str(value).replace("\u3000", " ").split()).strip()


def join_source_names(*values):
    parts = []
    for value in values:
        text = clean_text(value)
        if text:
            parts.append(text)
    return "|".join(parts)


def make_supplement_id(idisk_id):
    return f"{SUPPLEMENT_PREFIX}{idisk_id}"


def make_product_id(idisk_id):
    return f"{PRODUCT_PREFIX}{idisk_id}"


def make_disease_id(idisk_id):
    return f"{DISEASE_PREFIX}{idisk_id}"


def make_symptom_id(idisk_id):
    return f"{SYMPTOM_PREFIX}{idisk_id}"


def read_rows(path):
    with open(path, "r", encoding="utf-8-sig", newline="") as input_file:
        return list(csv.DictReader(input_file))


def write_nodes(path, fieldnames, rows):
    with open(path, "w", encoding="utf-8", newline="") as output_file:
        writer = csv.DictWriter(output_file, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def main():
    print("--- iDISK2 subset extractor ---")

    dsi_rows = read_rows(f"{ENTITY_DIR}/DSI.csv")
    dsp_rows = read_rows(f"{ENTITY_DIR}/DSP.csv")
    disease_rows = read_rows(f"{ENTITY_DIR}/Dis.csv")
    symptom_rows = read_rows(f"{ENTITY_DIR}/SS.csv")

    product_ingredient_rows = read_rows(f"{RELATION_DIR}/dsp_dsi.csv")
    supplement_disease_rows = read_rows(f"{RELATION_DIR}/dsi_dis.csv")
    supplement_symptom_rows = read_rows(f"{RELATION_DIR}/dsi_ss.csv")

    supplement_nodes = []
    for row in dsi_rows:
        idisk_id = clean_text(row.get("iDISK_ID", ""))
        if not idisk_id:
            continue
        supplement_nodes.append({
            "id": make_supplement_id(idisk_id),
            "label": clean_text(row.get("Name", "")),
            "umls_cui": clean_text(row.get("CUI", "")),
            "semantic_types": "",
            "terms": join_source_names(
                row.get("Common Names", ""),
                row.get("NHP_Name", ""),
                row.get("DSLD_Name", ""),
                row.get("MSKCC_Name", ""),
                row.get("NM_Name", ""),
            ),
            "background": clean_text(row.get("Background", "")),
            "safety": clean_text(row.get("Safety", "")),
            "mechanism_of_action": clean_text(row.get("Mechanism of action", "")),
            "source_material": clean_text(row.get("Source Material", "")),
            "source": SOURCE_NAME,
            "external_id": idisk_id,
        })

    product_nodes = []
    for row in dsp_rows:
        idisk_id = clean_text(row.get("iDISK_ID", ""))
        if not idisk_id:
            continue
        product_nodes.append({
            "id": make_product_id(idisk_id),
            "name": clean_text(row.get("Name", "")),
            "company_name": clean_text(row.get("Company_Name", "")),
            "company_address": clean_text(row.get("Company_Address", "")),
            "status": clean_text(row.get("Status", "")),
            "nhp_id": clean_text(row.get("NHP_ID", "")),
            "dsld_id": clean_text(row.get("DSLD_ID", "")),
            "purpose": clean_text(row.get("Purpose", "")),
            "risk": clean_text(row.get("Risk", "")),
            "source": SOURCE_NAME,
            "external_id": idisk_id,
        })

    disease_nodes = []
    for row in disease_rows:
        idisk_id = clean_text(row.get("iDISK_ID", ""))
        if not idisk_id:
            continue
        disease_nodes.append({
            "id": make_disease_id(idisk_id),
            "label": clean_text(row.get("Name", "")),
            "mesh_id": "",
            "umls_cui": clean_text(row.get("CUI", "")),
            "terms": join_source_names(row.get("MSKCC_Name", ""), row.get("NM_Name", "")),
            "source": SOURCE_NAME,
            "external_id": idisk_id,
        })

    symptom_nodes = []
    for row in symptom_rows:
        idisk_id = clean_text(row.get("iDISK_ID", ""))
        if not idisk_id:
            continue
        symptom_nodes.append({
            "id": make_symptom_id(idisk_id),
            "name": clean_text(row.get("Name", "")),
            "umls_cui": clean_text(row.get("CUI", "")),
            "terms": clean_text(row.get("MSKCC_Name", "")),
            "source": SOURCE_NAME,
            "external_id": idisk_id,
        })

    write_nodes(
        OUT_SUPPLEMENT_NODES,
        [
            "id", "label", "umls_cui", "semantic_types", "terms", "background", "safety",
            "mechanism_of_action", "source_material", "source", "external_id",
        ],
        supplement_nodes,
    )
    write_nodes(
        OUT_PRODUCT_NODES,
        [
            "id", "name", "company_name", "company_address", "status", "nhp_id", "dsld_id",
            "purpose", "risk", "source", "external_id",
        ],
        product_nodes,
    )
    write_nodes(
        OUT_DISEASE_NODES,
        ["id", "label", "mesh_id", "umls_cui", "terms", "source", "external_id"],
        disease_nodes,
    )
    write_nodes(
        OUT_SYMPTOM_NODES,
        ["id", "name", "umls_cui", "terms", "source", "external_id"],
        symptom_nodes,
    )

    with open(OUT_PRODUCT_INGREDIENT_EDGES, "w", encoding="utf-8", newline="") as output_file:
        writer = csv.writer(output_file)
        writer.writerow(["source", "relationship", "target", "source_name"])
        for row in product_ingredient_rows:
            writer.writerow([
                make_product_id(clean_text(row.get("DSP", ""))),
                "supplement_product_has_ingredient",
                make_supplement_id(clean_text(row.get("DSI", ""))),
                clean_text(row.get("Source", "")),
            ])

    with open(OUT_SUPPLEMENT_DISEASE_EDGES, "w", encoding="utf-8", newline="") as output_file:
        writer = csv.writer(output_file)
        writer.writerow([
            "source", "relationship", "target", "source_name", "effectiveness_rating",
            "source_description",
        ])
        for row in supplement_disease_rows:
            writer.writerow([
                make_supplement_id(clean_text(row.get("DSI", ""))),
                "supplement_disease_effectiveness",
                make_disease_id(clean_text(row.get("Dis", ""))),
                clean_text(row.get("Source", "")),
                clean_text(row.get("Effectiveness Rating", "")),
                clean_text(row.get("Source_Description", "")),
            ])

    with open(OUT_SUPPLEMENT_SYMPTOM_EDGES, "w", encoding="utf-8", newline="") as output_file:
        writer = csv.writer(output_file)
        writer.writerow(["source", "relationship", "target", "source_name"])
        for row in supplement_symptom_rows:
            writer.writerow([
                make_supplement_id(clean_text(row.get("DSI", ""))),
                "supplement_adverse_reaction",
                make_symptom_id(clean_text(row.get("SS", ""))),
                clean_text(row.get("Source", "")),
            ])

    print(f"Supplement nodes: {len(supplement_nodes)}")
    print(f"SupplementProduct nodes: {len(product_nodes)}")
    print(f"Disease nodes: {len(disease_nodes)}")
    print(f"Symptom nodes: {len(symptom_nodes)}")
    print(f"Product ingredient edges: {len(product_ingredient_rows)}")
    print(f"Supplement-disease effectiveness edges: {len(supplement_disease_rows)}")
    print(f"Supplement adverse reaction edges: {len(supplement_symptom_rows)}")
    print("Done.")


if __name__ == "__main__":
    main()
