import pandas as pd
import os
import shutil
import csv
from pathlib import Path
from biocypher import BioCypher

# Configuration
OUTPUT_DIR = "biocypher-out"
PRUNE_INTERNAL_ISA_ONLY_NODES = True
ALWAYS_KEEP_NODE_LABELS = {"Acupoint", "PsychologicalIntervention"}


def optional_float(value):
    if pd.isna(value):
        return None
    value_text = str(value).strip()
    if not value_text or value_text.lower() == "nan":
        return None
    try:
        return float(value_text)
    except ValueError:
        return None


def optional_int(value):
    if pd.isna(value):
        return None
    value_text = str(value).strip()
    if not value_text or value_text.lower() == "nan":
        return None
    try:
        return int(float(value_text))
    except ValueError:
        return None


def clean_text(value):
    if pd.isna(value):
        return ""
    value_text = str(value).strip()
    if value_text.lower() == "nan":
        return ""
    return value_text


def write_windows_import_call(output_dir):
    header_files = sorted(
        file_name for file_name in os.listdir(output_dir)
        if file_name.endswith("-header.csv")
    )

    node_args = []
    relationship_args = []

    for header_file in header_files:
        header_path = os.path.join(output_dir, header_file)
        base_name = header_file[:-len("-header.csv")]

        with open(header_path, "r", encoding="utf-8") as input_file:
            first_column = input_file.readline().split(";")[0].strip()

        argument = f"$outDir\\{header_file},$outDir\\{base_name}-part.*"
        if first_column == ":ID":
            node_args.append(argument)
        elif first_column == ":START_ID":
            relationship_args.append(argument)

    script_path = os.path.join(output_dir, "neo4j-admin-import-call.ps1")
    script_lines = [
        "param(",
        '    [string]$Database = "neo4j",',
        "    [string]$DbmsPath,",
        "    [switch]$StartAfterImport",
        ")",
        "",
        '$ErrorActionPreference = "Stop"',
        "",
        "function Get-LatestDirectory([string]$Path) {",
        "    if (-not (Test-Path $Path)) {",
        "        return $null",
        "    }",
        "    return Get-ChildItem -Path $Path -Directory | Sort-Object LastWriteTime -Descending | Select-Object -First 1",
        "}",
        "",
        "function Get-DbmsJavaProcesses([string]$TargetDbmsPath) {",
        "    $normalised = $TargetDbmsPath.ToLowerInvariant()",
        "    $escaped = $normalised -replace '\\\\', '\\\\\\\\'",
        "    return Get-CimInstance Win32_Process -Filter \"Name = 'java.exe'\" | Where-Object {",
        "        $_.CommandLine -and (",
        "            $_.CommandLine.ToLowerInvariant().Contains($normalised) -or",
        "            $_.CommandLine.ToLowerInvariant().Contains($escaped)",
        "        )",
        "    }",
        "}",
        "",
        "if (-not $DbmsPath) {",
        '    $defaultDbmsRoot = Join-Path $env:USERPROFILE ".Neo4jDesktop2\\Data\\dbmss"',
        "    $latestDbms = Get-LatestDirectory -Path $defaultDbmsRoot",
        "    if (-not $latestDbms) {",
        '        throw "Could not find a Neo4j DBMS directory under $defaultDbmsRoot. Pass -DbmsPath explicitly."',
        "    }",
        "    $DbmsPath = $latestDbms.FullName",
        "}",
        "",
        'if (-not (Test-Path (Join-Path $DbmsPath "bin\\neo4j-admin.ps1"))) {',
        '    throw "Invalid DbmsPath: $DbmsPath"',
        "}",
        "",
        "if (-not $env:JAVA_HOME) {",
        "    $javaHomeCandidates = @(",
        '        (Get-LatestDirectory -Path (Join-Path $env:USERPROFILE ".Neo4jDesktop2\\Cache\\runtime")),',
        '        (Get-LatestDirectory -Path (Join-Path $env:ProgramFiles "Neo4j Desktop 2\\resources\\offline\\runtime"))',
        "    ) | Where-Object { $_ -ne $null }",
        "",
        "    if ($javaHomeCandidates.Count -gt 0) {",
        "        $env:JAVA_HOME = $javaHomeCandidates[0].FullName",
        "    }",
        "}",
        "",
        '$javaExe = if ($env:JAVA_HOME) { Join-Path $env:JAVA_HOME "bin\\java.exe" } else { $null }',
        "if (-not $javaExe -or -not (Test-Path $javaExe)) {",
        '    throw "java.exe not found. Set JAVA_HOME, then rerun this script."',
        "}",
        "",
        'if ($env:Path -notlike "*$($env:JAVA_HOME)\\bin*") {',
        '    $env:Path = "$($env:JAVA_HOME)\\bin;$env:Path"',
        "}",
        "",
        "$outDir = (Resolve-Path $PSScriptRoot).Path",
        "",
        "$importArgs = @(",
    ]

    import_arg_values = [
        '"database"',
        '"import"',
        '"full"',
        "$Database",
        '"--delimiter=;"',
        '"--array-delimiter=|"',
        "\"--quote='\"",
        '"--overwrite-destination=true"',
    ]
    import_arg_values.extend([f'"--nodes={argument}"' for argument in node_args])
    import_arg_values.extend([f'"--relationships={argument}"' for argument in relationship_args])

    for index, import_arg in enumerate(import_arg_values):
        suffix = "," if index < len(import_arg_values) - 1 else ""
        script_lines.append(f"    {import_arg}{suffix}")

    script_lines.extend([
        ")",
        "",
        "Push-Location $DbmsPath",
        "try {",
        "    try {",
        "        & .\\bin\\neo4j.ps1 stop | Out-Host",
        "    }",
        "    catch {",
        '        Write-Host "Skipping neo4j stop command: $($_.Exception.Message)"',
        "    }",
        "",
        "    $dbmsJavaProcesses = @(Get-DbmsJavaProcesses -TargetDbmsPath $DbmsPath)",
        "    if ($dbmsJavaProcesses.Count -gt 0) {",
        '        Write-Host "Stopping Neo4j Java process(es) that hold $DbmsPath ..."',
        "        $dbmsJavaProcesses | ForEach-Object {",
        "            Stop-Process -Id $_.ProcessId -Force",
        "        }",
        "        Start-Sleep -Seconds 2",
        "    }",
        "",
        "    $remaining = @(Get-DbmsJavaProcesses -TargetDbmsPath $DbmsPath)",
        "    if ($remaining.Count -gt 0) {",
        '        $ids = ($remaining | Select-Object -ExpandProperty ProcessId) -join ", "',
        '        throw "Database files are still locked by process id(s): $ids"',
        "    }",
        "",
        "    & .\\bin\\neo4j-admin.ps1 @importArgs",
        "",
        "    if ($StartAfterImport) {",
        "        & .\\bin\\neo4j.ps1 start",
        "    }",
        "    else {",
        '        Write-Host "Import complete. Start the DBMS from Neo4j Desktop."',
        "    }",
        "}",
        "finally {",
        "    Pop-Location",
        "}",
    ])

    with open(script_path, "w", encoding="utf-8", newline="\n") as output_file:
        output_file.write("\n".join(script_lines) + "\n")


def simplify_node_labels(output_dir):
    label_map = {
        "Food": "Food",
        "Chemical": "Chemical",
        "Organism": "Organism",
        "Disease": "Disease",
        "Gene": "Gene",
        "GeneGroup": "GeneGroup",
        "Acupoint": "Acupoint",
        "Anatomy": "Anatomy",
        "ActionTarget": "ActionTarget",
        "KampoMedicine": "KampoMedicine",
        "MedicinalHerb": "MedicinalHerb",
        "Supplement": "Supplement",
        "SupplementProduct": "SupplementProduct",
        "Symptom": "Symptom",
        "Physiology": "Physiology",
        "PsychologicalIntervention": "PsychologicalIntervention",
    }

    for base_name, canonical_label in label_map.items():
        for part_file in sorted(Path(output_dir).glob(f"{base_name}-part*.csv")):
            rows = []
            with open(part_file, "r", encoding="utf-8", newline="") as input_file:
                reader = csv.reader(input_file, delimiter=";", quotechar="'")
                for row in reader:
                    if row:
                        row[-1] = canonical_label
                        rows.append(row)

            with open(part_file, "w", encoding="utf-8", newline="") as output_file:
                writer = csv.writer(
                    output_file,
                    delimiter=";",
                    quotechar="'",
                    quoting=csv.QUOTE_MINIMAL,
                )
                writer.writerows(rows)


def prune_nodes_without_external_links(nodes, edges):
    """
    Remove nodes that only participate in within-ontology hierarchy and do not
    have any cross-knowledge-graph linkage.
    """
    retention_excluded_labels = {"IS_A", "IN_GENE_GROUP"}
    node_ids = {node_id for node_id, _label, _props in nodes}
    node_labels = {node_id: label for node_id, label, _props in nodes}

    cross_linked_ids = set()
    for _edge_id, source_id, target_id, label, _props in edges:
        if label in retention_excluded_labels:
            continue
        if source_id not in node_ids or target_id not in node_ids:
            continue

        source_label = node_labels.get(source_id)
        target_label = node_labels.get(target_id)
        if source_label and target_label and source_label != target_label:
            cross_linked_ids.add(source_id)
            cross_linked_ids.add(target_id)

    filtered_nodes = []
    for node_id, label, properties in nodes:
        keep_metadata_only_food = (
            label == "Food"
            and properties.get("source") == "USDA_FDC"
            and bool(properties.get("ingredient_text"))
        )
        if (
            node_id in cross_linked_ids
            or label in ALWAYS_KEEP_NODE_LABELS
            or keep_metadata_only_food
        ):
            filtered_nodes.append((node_id, label, properties))
    kept_node_ids = {node_id for node_id, _label, _props in filtered_nodes}

    filtered_edges = [
        edge for edge in edges
        if edge[1] in kept_node_ids and edge[2] in kept_node_ids
    ]

    removed_count = len(nodes) - len(filtered_nodes)
    print(
        "Pruned non-cross-linked nodes: "
        f"{removed_count} removed, {len(filtered_nodes)} kept."
    )

    return filtered_nodes, filtered_edges

# 1. Input Data Generators
def get_cam_nodes():
    nodes = []
    
    # Food
    df_food = pd.read_csv("cam_nodes.csv")
    for _, row in df_food.iterrows():
        # SKIP if it's a Chemical (ChEBI) ID - let the Chemical loader handle it
        if "CHEBI" in row["id"]:
            continue
            
        nodes.append((
            row["id"],
            "Food", 
            {
                "name": row["label"],
                "selection_method": row["selection_method"],
            }
        ))

    # USDA FDC Food
    if pd.io.common.file_exists("fdc_food_nodes.csv"):
        df_fdc_food = pd.read_csv("fdc_food_nodes.csv", dtype=str, keep_default_na=False)
        for _, row in df_fdc_food.iterrows():
            nodes.append((
                clean_text(row.get("id", "")),
                "Food",
                {
                    "name": clean_text(row.get("label", "")),
                    "selection_method": clean_text(row.get("selection_method", "")),
                    "source": clean_text(row.get("source", "")),
                    "data_type": clean_text(row.get("data_type", "")),
                    "external_id": clean_text(row.get("external_id", "")),
                    "food_category": clean_text(row.get("food_category", "")),
                    "food_category_id": clean_text(row.get("food_category_id", "")),
                    "brand_owner": clean_text(row.get("brand_owner", "")),
                    "brand_name": clean_text(row.get("brand_name", "")),
                    "subbrand_name": clean_text(row.get("subbrand_name", "")),
                    "gtin_upc": clean_text(row.get("gtin_upc", "")),
                    "market_country": clean_text(row.get("market_country", "")),
                    "publication_date": clean_text(row.get("publication_date", "")),
                    "ingredient_text": clean_text(row.get("ingredient_text", "")),
                }
            ))
    
    # Chemical
    df_chem = pd.read_csv("chebi_cam_nodes.csv")
    for _, row in df_chem.iterrows():
        nodes.append((
            row["id"],
            "Chemical", 
            {"name": row["label"], "reason": row.get("reason", "")}
        ))

    # Additional Chemical nodes (NAPDI object compounds not already mapped to ChEBI)
    if pd.io.common.file_exists("napdi_chemical_nodes.csv"):
        df_napdi_chem = pd.read_csv("napdi_chemical_nodes.csv", dtype=str, keep_default_na=False)
        for _, row in df_napdi_chem.iterrows():
            nodes.append((
                clean_text(row.get("id", "")),
                "Chemical",
                {
                    "name": clean_text(row.get("label", "")),
                    "reason": clean_text(row.get("reason", "")),
                },
            ))
        
    # Organism (NCBI)
    if pd.io.common.file_exists("ncbi_cam_nodes.csv"):
        df_org = pd.read_csv("ncbi_cam_nodes.csv")
        for _, row in df_org.iterrows():
            nodes.append((
                row["id"],
                "Organism",
                {"name": row["label"], "rank": str(row.get("rank", ""))}
            ))

    # Disease (GMRepo / MeSH)
    if pd.io.common.file_exists("gmrepo_disease_nodes.csv"):
        df_disease = pd.read_csv("gmrepo_disease_nodes.csv")
        for _, row in df_disease.iterrows():
            nodes.append((
                row["id"],
                "Disease",
                {
                    "name": row["label"],
                    "mesh_id": str(row.get("mesh_id", "")),
                    "source": str(row.get("source", "")),
                },
            ))

    # Disease (iDISK2 / UMLS)
    if pd.io.common.file_exists("idisk2_disease_nodes.csv"):
        df_idisk2_disease = pd.read_csv("idisk2_disease_nodes.csv", dtype=str, keep_default_na=False)
        for _, row in df_idisk2_disease.iterrows():
            nodes.append((
                clean_text(row.get("id", "")),
                "Disease",
                {
                    "name": clean_text(row.get("label", "")),
                    "mesh_id": clean_text(row.get("mesh_id", "")),
                    "umls_cui": clean_text(row.get("umls_cui", "")),
                    "terms": clean_text(row.get("terms", "")),
                    "source": clean_text(row.get("source", "")),
                    "external_id": clean_text(row.get("external_id", "")),
                },
            ))

    # Additional Disease nodes (AcuKG / MeSH)
    if pd.io.common.file_exists("acukg_disease_nodes.csv"):
        df_disease_acukg = pd.read_csv("acukg_disease_nodes.csv", dtype=str, keep_default_na=False)
        for _, row in df_disease_acukg.iterrows():
            nodes.append((
                clean_text(row.get("id", "")),
                "Disease",
                {
                    "name": clean_text(row.get("label", "")),
                    "mesh_id": clean_text(row.get("mesh_id", "")),
                    "source": clean_text(row.get("source", "")),
                },
            ))

    # Disease nodes (Disbiome / MedDRA) - new diseases not mapped to existing MeSH/UMLS nodes
    if pd.io.common.file_exists("disbiome_disease_nodes.csv"):
        df_disbiome_disease = pd.read_csv("disbiome_disease_nodes.csv", dtype=str, keep_default_na=False)
        for _, row in df_disbiome_disease.iterrows():
            nodes.append((
                clean_text(row.get("id", "")),
                "Disease",
                {
                    "name": clean_text(row.get("label", "")),
                    "mesh_id": clean_text(row.get("mesh_id", "")),
                    "umls_cui": clean_text(row.get("umls_cui", "")),
                    "terms": clean_text(row.get("terms", "")),
                    "source": clean_text(row.get("source", "")),
                    "external_id": clean_text(row.get("external_id", "")),
                },
            ))

    # Gene (HGNC)
    if pd.io.common.file_exists("hgnc_gene_nodes.csv"):
        df_gene = pd.read_csv("hgnc_gene_nodes.csv", dtype=str, keep_default_na=False)
        for _, row in df_gene.iterrows():
            nodes.append((
                row["id"],
                "Gene",
                {
                    "symbol": clean_text(row.get("symbol", "")),
                    "name": clean_text(row.get("name", "")),
                    "status": clean_text(row.get("status", "")),
                    "locus_group": clean_text(row.get("locus_group", "")),
                    "locus_type": clean_text(row.get("locus_type", "")),
                    "entrez_id": clean_text(row.get("entrez_id", "")),
                    "ensembl_gene_id": clean_text(row.get("ensembl_gene_id", "")),
                    "uniprot_ids": clean_text(row.get("uniprot_ids", "")),
                    "alias_symbol": clean_text(row.get("alias_symbol", "")),
                    "source": clean_text(row.get("source", "")),
                },
            ))

    # GeneGroup (HGNC)
    if pd.io.common.file_exists("hgnc_gene_group_nodes.csv"):
        df_gene_group = pd.read_csv("hgnc_gene_group_nodes.csv", dtype=str, keep_default_na=False)
        for _, row in df_gene_group.iterrows():
            nodes.append((
                row["id"],
                "GeneGroup",
                {
                    "name": clean_text(row.get("label", "")),
                    "source": clean_text(row.get("source", "")),
                },
            ))

    # Acupoint (AcuKG)
    if pd.io.common.file_exists("acukg_acupoint_nodes.csv"):
        df_acupoint = pd.read_csv("acukg_acupoint_nodes.csv", dtype=str, keep_default_na=False)
        for _, row in df_acupoint.iterrows():
            nodes.append((
                clean_text(row.get("id", "")),
                "Acupoint",
                {
                    "code": clean_text(row.get("code", "")),
                    "name": clean_text(row.get("name", "")),
                    "english_name": clean_text(row.get("english_name", "")),
                    "chinese_name": clean_text(row.get("chinese_name", "")),
                    "pinyin_name": clean_text(row.get("pinyin_name", "")),
                    "source": clean_text(row.get("source", "")),
                },
            ))

    # Anatomy (AcuKG)
    if pd.io.common.file_exists("acukg_anatomy_nodes.csv"):
        df_anatomy = pd.read_csv("acukg_anatomy_nodes.csv", dtype=str, keep_default_na=False)
        for _, row in df_anatomy.iterrows():
            nodes.append((
                clean_text(row.get("id", "")),
                "Anatomy",
                {
                    "name": clean_text(row.get("label", "")),
                    "uberon_id": clean_text(row.get("uberon_id", "")),
                    "snomed_id": clean_text(row.get("snomed_id", "")),
                    "source": clean_text(row.get("source", "")),
                },
            ))

    # ActionTarget (AcuKG)
    if pd.io.common.file_exists("acukg_action_target_nodes.csv"):
        df_action_target = pd.read_csv("acukg_action_target_nodes.csv", dtype=str, keep_default_na=False)
        for _, row in df_action_target.iterrows():
            nodes.append((
                clean_text(row.get("id", "")),
                "ActionTarget",
                {
                    "name": clean_text(row.get("label", "")),
                    "target_semantic_class": clean_text(row.get("target_semantic_class", "")),
                    "is_noisy": clean_text(row.get("is_noisy", "")),
                    "noisy_subgroup": clean_text(row.get("noisy_subgroup", "")),
                    "source": clean_text(row.get("source", "")),
                },
            ))

    # KampoMedicine (KampoDB formula-level records)
    if pd.io.common.file_exists("kampodb_formula_nodes.csv"):
        df_kampo_formula = pd.read_csv("kampodb_formula_nodes.csv", dtype=str, keep_default_na=False)
        for _, row in df_kampo_formula.iterrows():
            nodes.append((
                clean_text(row.get("id", "")),
                "KampoMedicine",
                {
                    "name": clean_text(row.get("name", "")),
                    "name_jp": clean_text(row.get("name_jp", "")),
                    "kana": clean_text(row.get("kana", "")),
                    "formula_id": clean_text(row.get("formula_id", "")),
                    "source": clean_text(row.get("source", "")),
                },
            ))

    # MedicinalHerb (KampoDB crude-drug-level records)
    if pd.io.common.file_exists("kampodb_crude_drug_nodes.csv"):
        df_kampo_crude = pd.read_csv("kampodb_crude_drug_nodes.csv", dtype=str, keep_default_na=False)
        for _, row in df_kampo_crude.iterrows():
            nodes.append((
                clean_text(row.get("id", "")),
                "MedicinalHerb",
                {
                    "name": clean_text(row.get("name", "")),
                    "name_jp": clean_text(row.get("name_jp", "")),
                    "kana": clean_text(row.get("kana", "")),
                    "origin_species": clean_text(row.get("origin_species", "")),
                    "crude_id": clean_text(row.get("crude_id", "")),
                    "source": clean_text(row.get("source", "")),
                },
            ))

    # Additional Chemical nodes (KampoDB compounds not already mapped)
    if pd.io.common.file_exists("kampodb_chemical_nodes.csv"):
        df_kampo_chem = pd.read_csv("kampodb_chemical_nodes.csv", dtype=str, keep_default_na=False)
        for _, row in df_kampo_chem.iterrows():
            nodes.append((
                clean_text(row.get("id", "")),
                "Chemical",
                {
                    "name": clean_text(row.get("label", "")),
                    "reason": clean_text(row.get("reason", "")),
                },
            ))

    # Supplement (SuppKG)
    if pd.io.common.file_exists("suppkg_supplement_nodes.csv"):
        df_supplement = pd.read_csv("suppkg_supplement_nodes.csv", dtype=str, keep_default_na=False)
        for _, row in df_supplement.iterrows():
            nodes.append((
                clean_text(row.get("id", "")),
                "Supplement",
                {
                    "name": clean_text(row.get("label", "")),
                    "umls_cui": clean_text(row.get("umls_cui", "")),
                    "semantic_types": clean_text(row.get("semantic_types", "")),
                    "terms": clean_text(row.get("terms", "")),
                    "source": clean_text(row.get("source", "")),
                },
            ))

    # Supplement (NAPDI)
    if pd.io.common.file_exists("napdi_supplement_nodes.csv"):
        df_napdi_supplement = pd.read_csv("napdi_supplement_nodes.csv", dtype=str, keep_default_na=False)
        for _, row in df_napdi_supplement.iterrows():
            nodes.append((
                clean_text(row.get("id", "")),
                "Supplement",
                {
                    "name": clean_text(row.get("label", "")),
                    "umls_cui": clean_text(row.get("umls_cui", "")),
                    "semantic_types": clean_text(row.get("semantic_types", "")),
                    "terms": clean_text(row.get("terms", "")),
                    "source": clean_text(row.get("source", "")),
                },
            ))

    # Supplement (iDISK2)
    if pd.io.common.file_exists("idisk2_supplement_nodes.csv"):
        df_idisk2_supplement = pd.read_csv("idisk2_supplement_nodes.csv", dtype=str, keep_default_na=False)
        for _, row in df_idisk2_supplement.iterrows():
            nodes.append((
                clean_text(row.get("id", "")),
                "Supplement",
                {
                    "name": clean_text(row.get("label", "")),
                    "umls_cui": clean_text(row.get("umls_cui", "")),
                    "semantic_types": clean_text(row.get("semantic_types", "")),
                    "terms": clean_text(row.get("terms", "")),
                    "background": clean_text(row.get("background", "")),
                    "safety": clean_text(row.get("safety", "")),
                    "mechanism_of_action": clean_text(row.get("mechanism_of_action", "")),
                    "source_material": clean_text(row.get("source_material", "")),
                    "source": clean_text(row.get("source", "")),
                    "external_id": clean_text(row.get("external_id", "")),
                },
            ))

    # SupplementProduct (iDISK2)
    if pd.io.common.file_exists("idisk2_supplement_product_nodes.csv"):
        df_idisk2_product = pd.read_csv("idisk2_supplement_product_nodes.csv", dtype=str, keep_default_na=False)
        for _, row in df_idisk2_product.iterrows():
            nodes.append((
                clean_text(row.get("id", "")),
                "SupplementProduct",
                {
                    "name": clean_text(row.get("name", "")),
                    "company_name": clean_text(row.get("company_name", "")),
                    "company_address": clean_text(row.get("company_address", "")),
                    "status": clean_text(row.get("status", "")),
                    "nhp_id": clean_text(row.get("nhp_id", "")),
                    "dsld_id": clean_text(row.get("dsld_id", "")),
                    "purpose": clean_text(row.get("purpose", "")),
                    "risk": clean_text(row.get("risk", "")),
                    "source": clean_text(row.get("source", "")),
                    "external_id": clean_text(row.get("external_id", "")),
                },
            ))

    # Symptom (iDISK2)
    if pd.io.common.file_exists("idisk2_symptom_nodes.csv"):
        df_idisk2_symptom = pd.read_csv("idisk2_symptom_nodes.csv", dtype=str, keep_default_na=False)
        for _, row in df_idisk2_symptom.iterrows():
            nodes.append((
                clean_text(row.get("id", "")),
                "Symptom",
                {
                    "name": clean_text(row.get("name", "")),
                    "umls_cui": clean_text(row.get("umls_cui", "")),
                    "terms": clean_text(row.get("terms", "")),
                    "source": clean_text(row.get("source", "")),
                    "external_id": clean_text(row.get("external_id", "")),
                },
            ))

    # Physiology (SuppKG)
    if pd.io.common.file_exists("suppkg_physiology_nodes.csv"):
        df_physiology = pd.read_csv("suppkg_physiology_nodes.csv", dtype=str, keep_default_na=False)
        for _, row in df_physiology.iterrows():
            nodes.append((
                clean_text(row.get("id", "")),
                "Physiology",
                {
                    "name": clean_text(row.get("label", "")),
                    "umls_cui": clean_text(row.get("umls_cui", "")),
                    "semantic_types": clean_text(row.get("semantic_types", "")),
                    "terms": clean_text(row.get("terms", "")),
                    "source": clean_text(row.get("source", "")),
                },
            ))

    # PsychologicalIntervention (MeSH/UMLS canonical seed layer)
    if pd.io.common.file_exists("psych_intervention_nodes.csv"):
        df_psych = pd.read_csv("psych_intervention_nodes.csv", dtype=str, keep_default_na=False)
        for _, row in df_psych.iterrows():
            nodes.append((
                clean_text(row.get("id", "")),
                "PsychologicalIntervention",
                {
                    "name": clean_text(row.get("label", "")),
                    "mesh_id": clean_text(row.get("mesh_id", "")),
                    "umls_cui": clean_text(row.get("umls_cui", "")),
                    "intervention_category": clean_text(row.get("intervention_category", "")),
                    "mesh_tree_numbers": clean_text(row.get("mesh_tree_numbers", "")),
                    "terms": clean_text(row.get("terms", "")),
                    "source": clean_text(row.get("source", "")),
                    "source_url": clean_text(row.get("source_url", "")),
                },
            ))
            
    return nodes

def get_cam_edges():
    edges = []
    
    # Food Edges
    df_food_edges = pd.read_csv("cam_edges.csv")
    for index, row in df_food_edges.iterrows():
        source, rel_type, target = row["source"], row["relationship"], row["target"]

        rel_raw = str(rel_type).strip()
        rel_norm = rel_raw.lower().replace(" ", "_")

        rel_to_label = {
            "has_ingredient": "HAS_INGREDIENT",
            "derives_from": "DERIVED_FROM",
            "in_taxon": "IN_TAXON",
            "chemically_related_to": "CHEMICALLY_RELATED",
        }

        properties = {}
        label = None
        if rel_raw == "subClassOf":
            label = "IS_A"
        elif rel_norm in ("has_ingredient", "has_defining_ingredient"):
            label = "HAS_INGREDIENT"
            properties["ingredient_role"] = (
                "defining" if rel_norm == "has_defining_ingredient" else "standard"
            )
        else:
            label = rel_to_label.get(rel_norm)

        if not label:
            label = "RELATED_TO"

        edge_id = f"FOOD_EDGE_{index + 1}"
        edges.append((edge_id, source, target, label, properties))

    # Chemical Edges (Mostly internal hierarchy)
    df_chem_edges = pd.read_csv("chebi_cam_edges.csv")
    for _, row in df_chem_edges.iterrows():
        edges.append((None, row["source"], row["target"], "IS_A", {}))
        
    # Organism Edges (Mostly internal hierarchy)
    if pd.io.common.file_exists("ncbi_cam_edges.csv"):
        df_org_edges = pd.read_csv("ncbi_cam_edges.csv")
        for _, row in df_org_edges.iterrows():
            edges.append((None, row["source"], row["target"], "IS_A", {}))

    # GMRepo microbe-disease project-level evidence
    if pd.io.common.file_exists("gmrepo_project_edges.csv"):
        df_gmrepo_edges = pd.read_csv("gmrepo_project_edges.csv")
        for index, row in df_gmrepo_edges.iterrows():
            relationship = str(row.get("relationship", "")).strip().lower()
            if relationship != "microbe_disease_association":
                continue

            properties = {
                "direction": str(row.get("direction", "")),
                "effect_size_lda": optional_float(row.get("effect_size_lda")),
                "p_value": optional_float(row.get("p_value")),
                "project_id": str(row.get("project_id", "")),
                "experiment_type": str(row.get("experiment_type", "")),
                "mci_healthy_ratio": optional_float(row.get("mci_healthy_ratio")),
                "evidence_type": str(row.get("evidence_type", "")),
                "source": str(row.get("source_name", "")),
            }

            edge_id = f"GMREPO_EDGE_{index + 1}"

            edges.append((
                edge_id,
                row["source"],
                row["target"],
                "MICROBE_DISEASE_ASSOCIATION",
                properties,
            ))

    # Disbiome microbe-disease curated evidence
    if pd.io.common.file_exists("disbiome_edges.csv"):
        df_disbiome_edges = pd.read_csv("disbiome_edges.csv", dtype=str, keep_default_na=False)
        for index, row in df_disbiome_edges.iterrows():
            relationship = str(row.get("relationship", "")).strip().lower()
            if relationship != "microbe_disease_association":
                continue

            properties = {
                "direction": str(row.get("direction", "")),
                "effect_size_lda": optional_float(row.get("effect_size_lda")),
                "p_value": optional_float(row.get("p_value")),
                "project_id": str(row.get("project_id", "")),
                "experiment_type": str(row.get("experiment_type", "")),
                "mci_healthy_ratio": optional_float(row.get("mci_healthy_ratio")),
                "evidence_type": str(row.get("evidence_type", "")),
                "pmid": str(row.get("pmid", "")),
                "body_site": str(row.get("body_site", "")),
                "detection_method": str(row.get("detection_method", "")),
                "source": str(row.get("source_name", "")),
            }

            edge_id = f"DISBIOME_EDGE_{index + 1}"

            edges.append((
                edge_id,
                row["source"],
                row["target"],
                "MICROBE_DISEASE_ASSOCIATION",
                properties,
            ))

    # HGNC gene-group edges
    if pd.io.common.file_exists("hgnc_gene_group_edges.csv"):
        df_gene_group_edges = pd.read_csv("hgnc_gene_group_edges.csv")
        for index, row in df_gene_group_edges.iterrows():
            relationship = str(row.get("relationship", "")).strip().lower()
            if relationship != "in_gene_group":
                continue

            edge_id = f"HGNC_GROUP_EDGE_{index + 1}"
            edges.append((
                edge_id,
                str(row["source"]),
                str(row["target"]),
                "IN_GENE_GROUP",
                {},
            ))

    # CTD chemical-disease cross-KG edges
    if pd.io.common.file_exists("ctd_chemical_disease_edges.csv"):
        df_ctd_chem_dis = pd.read_csv("ctd_chemical_disease_edges.csv", dtype=str, keep_default_na=False)
        for index, row in df_ctd_chem_dis.iterrows():
            relationship = clean_text(row.get("relationship", "")).lower()
            if relationship != "chemical_disease_association":
                continue

            properties = {
                "direct_evidence": clean_text(row.get("direct_evidence", "")),
                "evidence_count": optional_int(row.get("evidence_count")),
                "sample_pubmed_ids": clean_text(row.get("sample_pubmed_ids", "")),
                "source_name": clean_text(row.get("source_name", "")),
                "mapping_via": clean_text(row.get("mapping_via", "")),
            }

            edge_id = f"CTD_CHEM_DIS_EDGE_{index + 1}"
            edges.append((
                edge_id,
                clean_text(row.get("source", "")),
                clean_text(row.get("target", "")),
                "CHEMICAL_DISEASE_ASSOCIATION",
                properties,
            ))

    # CTD chemical-gene cross-KG edges
    if pd.io.common.file_exists("ctd_chemical_gene_edges.csv"):
        df_ctd_chem_gene = pd.read_csv("ctd_chemical_gene_edges.csv", dtype=str, keep_default_na=False)
        for index, row in df_ctd_chem_gene.iterrows():
            relationship = clean_text(row.get("relationship", "")).lower()
            if relationship != "chemical_gene_association":
                continue

            properties = {
                "interaction_actions": clean_text(row.get("interaction_actions", "")),
                "evidence_count": optional_int(row.get("evidence_count")),
                "sample_pubmed_ids": clean_text(row.get("sample_pubmed_ids", "")),
                "source_name": clean_text(row.get("source_name", "")),
                "mapping_via": clean_text(row.get("mapping_via", "")),
            }

            edge_id = f"CTD_CHEM_GENE_EDGE_{index + 1}"
            edges.append((
                edge_id,
                clean_text(row.get("source", "")),
                clean_text(row.get("target", "")),
                "CHEMICAL_GENE_ASSOCIATION",
                properties,
            ))

    # CTD gene-disease cross-KG edges
    if pd.io.common.file_exists("ctd_gene_disease_edges.csv"):
        df_ctd_gene_dis = pd.read_csv("ctd_gene_disease_edges.csv", dtype=str, keep_default_na=False)
        for index, row in df_ctd_gene_dis.iterrows():
            relationship = clean_text(row.get("relationship", "")).lower()
            if relationship != "gene_disease_association":
                continue

            properties = {
                "direct_evidence": clean_text(row.get("direct_evidence", "")),
                "evidence_count": optional_int(row.get("evidence_count")),
                "sample_pubmed_ids": clean_text(row.get("sample_pubmed_ids", "")),
                "inference_score_max": optional_float(row.get("inference_score_max")),
                "source_name": clean_text(row.get("source_name", "")),
            }

            edge_id = f"CTD_GENE_DIS_EDGE_{index + 1}"
            edges.append((
                edge_id,
                clean_text(row.get("source", "")),
                clean_text(row.get("target", "")),
                "GENE_DISEASE_ASSOCIATION",
                properties,
            ))

    # DrugBank chemical-target-gene cross-KG edges
    if pd.io.common.file_exists("drugbank_chemical_gene_edges.csv"):
        df_drugbank_chem_gene = pd.read_csv("drugbank_chemical_gene_edges.csv", dtype=str, keep_default_na=False)
        for index, row in df_drugbank_chem_gene.iterrows():
            relationship = clean_text(row.get("relationship", "")).lower()
            if relationship != "chemical_targets_gene":
                continue

            properties = {
                "action_types": clean_text(row.get("action_types", "")),
                "known_action_values": clean_text(row.get("known_action_values", "")),
                "evidence_count": optional_int(row.get("evidence_count")),
                "drugbank_ids": clean_text(row.get("drugbank_ids", "")),
                "mapping_methods": clean_text(row.get("mapping_methods", "")),
                "source_name": clean_text(row.get("source_name", "")),
            }

            edge_id = f"DRUGBANK_CHEM_GENE_EDGE_{index + 1}"
            edges.append((
                edge_id,
                clean_text(row.get("source", "")),
                clean_text(row.get("target", "")),
                "CHEMICAL_TARGETS_GENE",
                properties,
            ))

    # AcuKG acupoint-action-target edges
    if pd.io.common.file_exists("acukg_action_target_edges.csv"):
        df_acukg_action = pd.read_csv("acukg_action_target_edges.csv", dtype=str, keep_default_na=False)
        for index, row in df_acukg_action.iterrows():
            relationship = clean_text(row.get("relationship", "")).lower()
            if relationship != "acupoint_has_action_target":
                continue

            properties = {
                "action_verbs": clean_text(row.get("action_verbs", "")),
                "evidence_count": optional_int(row.get("evidence_count")),
                "source_name": clean_text(row.get("source_name", "")),
            }

            edge_id = f"ACUKG_ACTION_EDGE_{index + 1}"
            edges.append((
                edge_id,
                clean_text(row.get("source", "")),
                clean_text(row.get("target", "")),
                "ACUPOINT_HAS_ACTION_TARGET",
                properties,
            ))

    # AcuKG acupoint-anatomy edges
    if pd.io.common.file_exists("acukg_anatomy_edges.csv"):
        df_acukg_anatomy = pd.read_csv("acukg_anatomy_edges.csv", dtype=str, keep_default_na=False)
        for index, row in df_acukg_anatomy.iterrows():
            relationship = clean_text(row.get("relationship", "")).lower()
            if relationship != "acupoint_anatomy_relation":
                continue

            properties = {
                "relation_subtypes": clean_text(row.get("relation_subtypes", "")),
                "evidence_count": optional_int(row.get("evidence_count")),
                "source_name": clean_text(row.get("source_name", "")),
            }

            edge_id = f"ACUKG_ANATOMY_EDGE_{index + 1}"
            edges.append((
                edge_id,
                clean_text(row.get("source", "")),
                clean_text(row.get("target", "")),
                "ACUPOINT_ANATOMY_RELATION",
                properties,
            ))

    # AcuKG near-acupoint edges
    if pd.io.common.file_exists("acukg_near_acupoint_edges.csv"):
        df_acukg_near = pd.read_csv("acukg_near_acupoint_edges.csv", dtype=str, keep_default_na=False)
        for index, row in df_acukg_near.iterrows():
            relationship = clean_text(row.get("relationship", "")).lower()
            if relationship != "acupoint_near_acupoint":
                continue

            properties = {
                "evidence_count": optional_int(row.get("evidence_count")),
                "source_name": clean_text(row.get("source_name", "")),
            }

            edge_id = f"ACUKG_NEAR_EDGE_{index + 1}"
            edges.append((
                edge_id,
                clean_text(row.get("source", "")),
                clean_text(row.get("target", "")),
                "ACUPOINT_NEAR_ACUPOINT",
                properties,
            ))

    # AcuKG indication-based acupoint-disease edges
    if pd.io.common.file_exists("acukg_treats_disease_edges.csv"):
        df_acukg_treats = pd.read_csv("acukg_treats_disease_edges.csv", dtype=str, keep_default_na=False)
        for index, row in df_acukg_treats.iterrows():
            relationship = clean_text(row.get("relationship", "")).lower()
            if relationship != "acupoint_treats_disease":
                continue

            properties = {
                "indication_terms": clean_text(row.get("indication_terms", "")),
                "evidence_count": optional_int(row.get("evidence_count")),
                "mapping_method": clean_text(row.get("mapping_method", "")),
                "source_name": clean_text(row.get("source_name", "")),
            }

            edge_id = f"ACUKG_TREATS_EDGE_{index + 1}"
            edges.append((
                edge_id,
                clean_text(row.get("source", "")),
                clean_text(row.get("target", "")),
                "ACUPOINT_TREATS_DISEASE",
                properties,
            ))

    # AcuKG clinical-trial acupoint-disease edges
    if pd.io.common.file_exists("acukg_clinicaltrial_disease_edges.csv"):
        df_acukg_trials = pd.read_csv("acukg_clinicaltrial_disease_edges.csv", dtype=str, keep_default_na=False)
        for index, row in df_acukg_trials.iterrows():
            relationship = clean_text(row.get("relationship", "")).lower()
            if relationship != "acupoint_clinicaltrial_for_disease":
                continue

            properties = {
                "mesh_terms": clean_text(row.get("mesh_terms", "")),
                "nct_ids": clean_text(row.get("nct_ids", "")),
                "nct_freq": optional_int(row.get("nct_freq")),
                "evidence_count": optional_int(row.get("evidence_count")),
                "source_name": clean_text(row.get("source_name", "")),
            }

            edge_id = f"ACUKG_TRIAL_EDGE_{index + 1}"
            edges.append((
                edge_id,
                clean_text(row.get("source", "")),
                clean_text(row.get("target", "")),
                "ACUPOINT_CLINICALTRIAL_FOR_DISEASE",
                properties,
            ))

    # KampoDB medicine-herb edges
    if pd.io.common.file_exists("kampodb_formula_crude_edges.csv"):
        df_kampo_formula_crude = pd.read_csv("kampodb_formula_crude_edges.csv", dtype=str, keep_default_na=False)
        for index, row in df_kampo_formula_crude.iterrows():
            relationship = clean_text(row.get("relationship", "")).lower()
            if relationship not in {"kampo_has_crude_drug", "kampo_medicine_has_medicinal_herb"}:
                continue

            properties = {
                "source_name": clean_text(row.get("source_name", "")),
            }

            edge_id = f"KAMPODB_FORMULA_CRUDE_EDGE_{index + 1}"
            edges.append((
                edge_id,
                clean_text(row.get("source", "")),
                clean_text(row.get("target", "")),
                "KAMPO_MEDICINE_HAS_MEDICINAL_HERB",
                properties,
            ))

    # KampoDB medicine-chemical edges
    if pd.io.common.file_exists("kampodb_formula_chemical_edges.csv"):
        df_kampo_formula_chem = pd.read_csv("kampodb_formula_chemical_edges.csv", dtype=str, keep_default_na=False)
        for index, row in df_kampo_formula_chem.iterrows():
            relationship = clean_text(row.get("relationship", "")).lower()
            if relationship not in {"kampo_formula_has_chemical", "kampo_medicine_has_chemical"}:
                continue

            properties = {
                "source_name": clean_text(row.get("source_name", "")),
                "mapping_method": clean_text(row.get("mapping_method", "")),
            }

            edge_id = f"KAMPODB_FORMULA_CHEM_EDGE_{index + 1}"
            edges.append((
                edge_id,
                clean_text(row.get("source", "")),
                clean_text(row.get("target", "")),
                "KAMPO_MEDICINE_HAS_CHEMICAL",
                properties,
            ))

    # KampoDB medicine-gene edges
    if pd.io.common.file_exists("kampodb_formula_gene_edges.csv"):
        df_kampo_formula_gene = pd.read_csv("kampodb_formula_gene_edges.csv", dtype=str, keep_default_na=False)
        for index, row in df_kampo_formula_gene.iterrows():
            relationship = clean_text(row.get("relationship", "")).lower()
            if relationship not in {"kampo_formula_targets_gene", "kampo_medicine_targets_gene"}:
                continue

            properties = {
                "source_name": clean_text(row.get("source_name", "")),
                "mapping_method": clean_text(row.get("mapping_method", "")),
            }

            edge_id = f"KAMPODB_FORMULA_GENE_EDGE_{index + 1}"
            edges.append((
                edge_id,
                clean_text(row.get("source", "")),
                clean_text(row.get("target", "")),
                "KAMPO_MEDICINE_TARGETS_GENE",
                properties,
            ))

    # KampoDB herb-chemical edges
    if pd.io.common.file_exists("kampodb_crude_chemical_edges.csv"):
        df_kampo_crude_chem = pd.read_csv("kampodb_crude_chemical_edges.csv", dtype=str, keep_default_na=False)
        for index, row in df_kampo_crude_chem.iterrows():
            relationship = clean_text(row.get("relationship", "")).lower()
            if relationship not in {"crude_drug_has_chemical", "medicinal_herb_has_chemical"}:
                continue

            properties = {
                "source_name": clean_text(row.get("source_name", "")),
                "mapping_method": clean_text(row.get("mapping_method", "")),
            }

            edge_id = f"KAMPODB_CRUDE_CHEM_EDGE_{index + 1}"
            edges.append((
                edge_id,
                clean_text(row.get("source", "")),
                clean_text(row.get("target", "")),
                "MEDICINAL_HERB_HAS_CHEMICAL",
                properties,
            ))

    # SuppKG supplement-disease edges
    if pd.io.common.file_exists("suppkg_supplement_disease_edges.csv"):
        df_suppkg_dis = pd.read_csv("suppkg_supplement_disease_edges.csv", dtype=str, keep_default_na=False)
        for index, row in df_suppkg_dis.iterrows():
            relationship = clean_text(row.get("relationship", "")).lower()
            if relationship != "supplement_disease_association":
                continue

            properties = {
                "semrep_predicates": clean_text(row.get("semrep_predicates", "")),
                "proposal_relation_families": clean_text(row.get("proposal_relation_families", "")),
                "evidence_count": optional_int(row.get("evidence_count")),
                "sample_pubmed_ids": clean_text(row.get("sample_pubmed_ids", "")),
                "sample_sentences": clean_text(row.get("sample_sentences", "")),
                "confidence_max": optional_float(row.get("confidence_max")),
                "source_name": clean_text(row.get("source_name", "")),
                "mapping_method": clean_text(row.get("mapping_method", "")),
            }

            edge_id = f"SUPPKG_DIS_EDGE_{index + 1}"
            edges.append((
                edge_id,
                clean_text(row.get("source", "")),
                clean_text(row.get("target", "")),
                "SUPPLEMENT_DISEASE_ASSOCIATION",
                properties,
            ))

    # iDISK2 supplement product -> ingredient edges
    if pd.io.common.file_exists("idisk2_product_ingredient_edges.csv"):
        df_idisk2_product_ingredient = pd.read_csv("idisk2_product_ingredient_edges.csv", dtype=str, keep_default_na=False)
        for index, row in df_idisk2_product_ingredient.iterrows():
            relationship = clean_text(row.get("relationship", "")).lower()
            if relationship != "supplement_product_has_ingredient":
                continue

            properties = {
                "source_name": clean_text(row.get("source_name", "")),
            }

            edge_id = f"IDISK2_PRODUCT_INGREDIENT_EDGE_{index + 1}"
            edges.append((
                edge_id,
                clean_text(row.get("source", "")),
                clean_text(row.get("target", "")),
                "SUPPLEMENT_PRODUCT_HAS_INGREDIENT",
                properties,
            ))

    # iDISK2 supplement-disease effectiveness edges
    if pd.io.common.file_exists("idisk2_supplement_disease_edges.csv"):
        df_idisk2_disease = pd.read_csv("idisk2_supplement_disease_edges.csv", dtype=str, keep_default_na=False)
        for index, row in df_idisk2_disease.iterrows():
            relationship = clean_text(row.get("relationship", "")).lower()
            if relationship != "supplement_disease_effectiveness":
                continue

            properties = {
                "source_name": clean_text(row.get("source_name", "")),
                "effectiveness_rating": clean_text(row.get("effectiveness_rating", "")),
                "source_description": clean_text(row.get("source_description", "")),
            }

            edge_id = f"IDISK2_SUPPLEMENT_DISEASE_EDGE_{index + 1}"
            edges.append((
                edge_id,
                clean_text(row.get("source", "")),
                clean_text(row.get("target", "")),
                "SUPPLEMENT_DISEASE_EFFECTIVENESS",
                properties,
            ))

    # iDISK2 supplement-symptom adverse reaction edges
    if pd.io.common.file_exists("idisk2_supplement_symptom_edges.csv"):
        df_idisk2_symptom = pd.read_csv("idisk2_supplement_symptom_edges.csv", dtype=str, keep_default_na=False)
        for index, row in df_idisk2_symptom.iterrows():
            relationship = clean_text(row.get("relationship", "")).lower()
            if relationship != "supplement_adverse_reaction":
                continue

            properties = {
                "source_name": clean_text(row.get("source_name", "")),
            }

            edge_id = f"IDISK2_SUPPLEMENT_SYMPTOM_EDGE_{index + 1}"
            edges.append((
                edge_id,
                clean_text(row.get("source", "")),
                clean_text(row.get("target", "")),
                "SUPPLEMENT_ADVERSE_REACTION",
                properties,
            ))

    # SuppKG supplement-gene edges
    if pd.io.common.file_exists("suppkg_supplement_gene_edges.csv"):
        df_suppkg_gene = pd.read_csv("suppkg_supplement_gene_edges.csv", dtype=str, keep_default_na=False)
        for index, row in df_suppkg_gene.iterrows():
            relationship = clean_text(row.get("relationship", "")).lower()
            if relationship != "supplement_gene_association":
                continue

            properties = {
                "semrep_predicates": clean_text(row.get("semrep_predicates", "")),
                "proposal_relation_families": clean_text(row.get("proposal_relation_families", "")),
                "evidence_count": optional_int(row.get("evidence_count")),
                "sample_pubmed_ids": clean_text(row.get("sample_pubmed_ids", "")),
                "sample_sentences": clean_text(row.get("sample_sentences", "")),
                "confidence_max": optional_float(row.get("confidence_max")),
                "target_roles": clean_text(row.get("target_roles", "")),
                "sample_study_names": clean_text(row.get("sample_study_names", "")),
                "object_compounds": clean_text(row.get("object_compounds", "")),
                "experiment_types": clean_text(row.get("experiment_types", "")),
                "overall_effects": clean_text(row.get("overall_effects", "")),
                "measurement_types": clean_text(row.get("measurement_types", "")),
                "measurement_values": clean_text(row.get("measurement_values", "")),
                "measurement_units": clean_text(row.get("measurement_units", "")),
                "source_name": clean_text(row.get("source_name", "")),
                "supplement_mapping_method": clean_text(row.get("supplement_mapping_method", "")),
                "mapping_method": clean_text(row.get("mapping_method", "")),
            }

            edge_id = f"SUPPKG_GENE_EDGE_{index + 1}"
            edges.append((
                edge_id,
                clean_text(row.get("source", "")),
                clean_text(row.get("target", "")),
                "SUPPLEMENT_GENE_ASSOCIATION",
                properties,
            ))

    # NAPDI supplement-chemical edges
    if pd.io.common.file_exists("napdi_supplement_chemical_edges.csv"):
        df_napdi_chem = pd.read_csv("napdi_supplement_chemical_edges.csv", dtype=str, keep_default_na=False)
        for index, row in df_napdi_chem.iterrows():
            relationship = clean_text(row.get("relationship", "")).lower()
            if relationship != "supplement_chemical_association":
                continue

            properties = {
                "evidence_count": optional_int(row.get("evidence_count")),
                "sample_pubmed_ids": clean_text(row.get("sample_pubmed_ids", "")),
                "sample_study_names": clean_text(row.get("sample_study_names", "")),
                "experiment_types": clean_text(row.get("experiment_types", "")),
                "overall_effects": clean_text(row.get("overall_effects", "")),
                "measurement_types": clean_text(row.get("measurement_types", "")),
                "measurement_values": clean_text(row.get("measurement_values", "")),
                "measurement_units": clean_text(row.get("measurement_units", "")),
                "precipitant_compounds": clean_text(row.get("precipitant_compounds", "")),
                "object_metabolites": clean_text(row.get("object_metabolites", "")),
                "source_name": clean_text(row.get("source_name", "")),
                "supplement_mapping_method": clean_text(row.get("supplement_mapping_method", "")),
                "chemical_mapping_method": clean_text(row.get("chemical_mapping_method", "")),
            }

            edge_id = f"NAPDI_CHEM_EDGE_{index + 1}"
            edges.append((
                edge_id,
                clean_text(row.get("source", "")),
                clean_text(row.get("target", "")),
                "SUPPLEMENT_CHEMICAL_ASSOCIATION",
                properties,
            ))

    # NAPDI supplement-gene edges
    if pd.io.common.file_exists("napdi_supplement_gene_edges.csv"):
        df_napdi_gene = pd.read_csv("napdi_supplement_gene_edges.csv", dtype=str, keep_default_na=False)
        for index, row in df_napdi_gene.iterrows():
            relationship = clean_text(row.get("relationship", "")).lower()
            if relationship != "supplement_gene_association":
                continue

            properties = {
                "semrep_predicates": clean_text(row.get("semrep_predicates", "")),
                "proposal_relation_families": clean_text(row.get("proposal_relation_families", "")),
                "evidence_count": optional_int(row.get("evidence_count")),
                "sample_pubmed_ids": clean_text(row.get("sample_pubmed_ids", "")),
                "sample_sentences": clean_text(row.get("sample_sentences", "")),
                "confidence_max": optional_float(row.get("confidence_max")),
                "target_roles": clean_text(row.get("target_roles", "")),
                "sample_study_names": clean_text(row.get("sample_study_names", "")),
                "object_compounds": clean_text(row.get("object_compounds", "")),
                "experiment_types": clean_text(row.get("experiment_types", "")),
                "overall_effects": clean_text(row.get("overall_effects", "")),
                "measurement_types": clean_text(row.get("measurement_types", "")),
                "measurement_values": clean_text(row.get("measurement_values", "")),
                "measurement_units": clean_text(row.get("measurement_units", "")),
                "source_name": clean_text(row.get("source_name", "")),
                "supplement_mapping_method": clean_text(row.get("supplement_mapping_method", "")),
                "mapping_method": clean_text(row.get("gene_mapping_method", row.get("mapping_method", ""))),
            }

            edge_id = f"NAPDI_GENE_EDGE_{index + 1}"
            edges.append((
                edge_id,
                clean_text(row.get("source", "")),
                clean_text(row.get("target", "")),
                "SUPPLEMENT_GENE_ASSOCIATION",
                properties,
            ))

    # SuppKG supplement-organism edges
    if pd.io.common.file_exists("suppkg_supplement_organism_edges.csv"):
        df_suppkg_org = pd.read_csv("suppkg_supplement_organism_edges.csv", dtype=str, keep_default_na=False)
        for index, row in df_suppkg_org.iterrows():
            relationship = clean_text(row.get("relationship", "")).lower()
            if relationship != "supplement_organism_association":
                continue

            properties = {
                "semrep_predicates": clean_text(row.get("semrep_predicates", "")),
                "proposal_relation_families": clean_text(row.get("proposal_relation_families", "")),
                "evidence_count": optional_int(row.get("evidence_count")),
                "sample_pubmed_ids": clean_text(row.get("sample_pubmed_ids", "")),
                "sample_sentences": clean_text(row.get("sample_sentences", "")),
                "confidence_max": optional_float(row.get("confidence_max")),
                "source_name": clean_text(row.get("source_name", "")),
                "mapping_method": clean_text(row.get("mapping_method", "")),
            }

            edge_id = f"SUPPKG_ORG_EDGE_{index + 1}"
            edges.append((
                edge_id,
                clean_text(row.get("source", "")),
                clean_text(row.get("target", "")),
                "SUPPLEMENT_ORGANISM_ASSOCIATION",
                properties,
            ))

    # SuppKG supplement-physiology edges
    if pd.io.common.file_exists("suppkg_supplement_physiology_edges.csv"):
        df_suppkg_phys = pd.read_csv("suppkg_supplement_physiology_edges.csv", dtype=str, keep_default_na=False)
        for index, row in df_suppkg_phys.iterrows():
            relationship = clean_text(row.get("relationship", "")).lower()
            if relationship != "supplement_physiology_association":
                continue

            properties = {
                "semrep_predicates": clean_text(row.get("semrep_predicates", "")),
                "proposal_relation_families": clean_text(row.get("proposal_relation_families", "")),
                "evidence_count": optional_int(row.get("evidence_count")),
                "sample_pubmed_ids": clean_text(row.get("sample_pubmed_ids", "")),
                "sample_sentences": clean_text(row.get("sample_sentences", "")),
                "confidence_max": optional_float(row.get("confidence_max")),
                "source_name": clean_text(row.get("source_name", "")),
                "mapping_method": clean_text(row.get("mapping_method", "")),
            }

            edge_id = f"SUPPKG_PHYS_EDGE_{index + 1}"
            edges.append((
                edge_id,
                clean_text(row.get("source", "")),
                clean_text(row.get("target", "")),
                "SUPPLEMENT_PHYSIOLOGY_ASSOCIATION",
                properties,
            ))

    # Psychological/mind-body intervention controlled-vocabulary hierarchy
    if pd.io.common.file_exists("psych_intervention_edges.csv"):
        df_psych_edges = pd.read_csv("psych_intervention_edges.csv", dtype=str, keep_default_na=False)
        for index, row in df_psych_edges.iterrows():
            relationship = clean_text(row.get("relationship", "")).lower()
            if relationship != "psychological_intervention_is_a":
                continue

            properties = {
                "source_name": clean_text(row.get("source_name", "")),
                "evidence_type": clean_text(row.get("evidence_type", "")),
            }

            edge_id = f"PSYCH_INTERVENTION_EDGE_{index + 1}"
            edges.append((
                edge_id,
                clean_text(row.get("source", "")),
                clean_text(row.get("target", "")),
                "PSYCHOLOGICAL_INTERVENTION_IS_A",
                properties,
            ))

    # Psychological intervention -> disease literature-mined evidence
    if pd.io.common.file_exists("psych_intervention_disease_edges.csv"):
        df_psych_disease = pd.read_csv("psych_intervention_disease_edges.csv", dtype=str, keep_default_na=False)
        for index, row in df_psych_disease.iterrows():
            relationship = clean_text(row.get("relationship", "")).lower()
            if relationship != "psychological_intervention_disease_association":
                continue

            properties = {
                "semmed_predicates": clean_text(row.get("semmed_predicates", "")),
                "evidence_count": optional_int(row.get("evidence_count")),
                "edge_weight_sum": optional_int(row.get("edge_weight_sum")),
                "edge_weight_max": optional_int(row.get("edge_weight_max")),
                "source_name": clean_text(row.get("source_name", "")),
                "mapping_method": clean_text(row.get("mapping_method", "")),
            }

            edge_id = f"PSYCH_DISEASE_EDGE_{index + 1}"
            edges.append((
                edge_id,
                clean_text(row.get("source", "")),
                clean_text(row.get("target", "")),
                "PSYCHOLOGICAL_INTERVENTION_DISEASE_ASSOCIATION",
                properties,
            ))

    # Psychological intervention -> physiology literature-mined evidence
    if pd.io.common.file_exists("psych_intervention_physiology_edges.csv"):
        df_psych_physiology = pd.read_csv("psych_intervention_physiology_edges.csv", dtype=str, keep_default_na=False)
        for index, row in df_psych_physiology.iterrows():
            relationship = clean_text(row.get("relationship", "")).lower()
            if relationship != "psychological_intervention_physiology_association":
                continue

            properties = {
                "semmed_predicates": clean_text(row.get("semmed_predicates", "")),
                "evidence_count": optional_int(row.get("evidence_count")),
                "edge_weight_sum": optional_int(row.get("edge_weight_sum")),
                "edge_weight_max": optional_int(row.get("edge_weight_max")),
                "source_name": clean_text(row.get("source_name", "")),
                "mapping_method": clean_text(row.get("mapping_method", "")),
            }

            edge_id = f"PSYCH_PHYS_EDGE_{index + 1}"
            edges.append((
                edge_id,
                clean_text(row.get("source", "")),
                clean_text(row.get("target", "")),
                "PSYCHOLOGICAL_INTERVENTION_PHYSIOLOGY_ASSOCIATION",
                properties,
            ))
            
    return edges

def main():
    # Clear output directory to avoid duplicate part files from previous runs
    if os.path.exists(OUTPUT_DIR):
        print(f"Cleaning existing output directory: {OUTPUT_DIR}")
        shutil.rmtree(OUTPUT_DIR)
    os.makedirs(OUTPUT_DIR)

    nodes = get_cam_nodes()
    edges = get_cam_edges()

    # Remap merged/secondary NCBI taxon IDs on edge endpoints to current primary IDs
    # (e.g., Disbiome's NCBITaxon_1532 Blautia coccoides -> NCBITaxon_33035 Blautia producta).
    if pd.io.common.file_exists("ncbi_alt_id_map.csv"):
        df_remap = pd.read_csv("ncbi_alt_id_map.csv", dtype=str, keep_default_na=False)
        taxon_remap = dict(zip(df_remap["old_id"], df_remap["primary_id"]))
        if taxon_remap:
            remapped = 0
            new_edges = []
            for (edge_id, source, target, label, properties) in edges:
                new_source = taxon_remap.get(source, source)
                new_target = taxon_remap.get(target, target)
                if new_source != source or new_target != target:
                    remapped += 1
                new_edges.append((edge_id, new_source, new_target, label, properties))
            edges = new_edges
            print(f"Remapped {remapped} edge endpoints via merged NCBI taxon IDs "
                  f"({len(taxon_remap)} merge rules).")

    if PRUNE_INTERNAL_ISA_ONLY_NODES:
        nodes, edges = prune_nodes_without_external_links(nodes, edges)

    # Initialize BioCypher with the SCHEMA
    bc = BioCypher(
        schema_config_path="schema_config.yaml",
        output_directory=OUTPUT_DIR
    )

    print("Writing Nodes...")
    bc.write_nodes(nodes)
    print("Simplifying Node Labels...")
    simplify_node_labels(OUTPUT_DIR)

    print("Writing Edges...")
    bc.write_edges(edges)

    print("Writing Import Call...")
    bc.write_import_call()
    write_windows_import_call(OUTPUT_DIR)

    print(f"\nSuccess! BioCypher Graph generated in '{OUTPUT_DIR}'.")

if __name__ == "__main__":
    main()
