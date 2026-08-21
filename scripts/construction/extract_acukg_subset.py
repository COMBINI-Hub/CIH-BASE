import csv
import json
import re
from collections import defaultdict


ACUKG_DIR = "acukg/AcuKG"
ACUKG_JSON_DIR = "acukg/AcuKG_json"
LOCAL_ACUPOINT_VOCAB = "acukg/local_acupoint_vocabulary.csv"
MESH_CONDITION_FILE = "acukg/MeSH-Condition.csv"
GMREPO_DISEASE_NODES_FILE = "gmrepo_disease_nodes.csv"

ACUPOINT_PREFIX = "http://example.org/acukg/acupoint/"
ACTION_TARGET_PREFIX = "http://example.org/acukg/action_target/"
ANATOMY_PREFIX = "http://example.org/acukg/anatomy/"
UBERON_PREFIX = "http://purl.obolibrary.org/obo/"
SNOMED_PREFIX = "http://snomed.info/id/"
MESH_PREFIX = "http://id.nlm.nih.gov/mesh/"

SOURCE_NAME = "AcuKG"

OUT_ACUPOINT_NODES = "acukg_acupoint_nodes.csv"
OUT_ANATOMY_NODES = "acukg_anatomy_nodes.csv"
OUT_ACTION_TARGET_NODES = "acukg_action_target_nodes.csv"
OUT_ACTION_TARGET_MAPPING = "acukg_action_target_semantic_mapping.csv"
OUT_DISEASE_NODES = "acukg_disease_nodes.csv"

OUT_ACTION_TARGET_EDGES = "acukg_action_target_edges.csv"
OUT_ANATOMY_EDGES = "acukg_anatomy_edges.csv"
OUT_NEAR_ACUPOINT_EDGES = "acukg_near_acupoint_edges.csv"
OUT_TREATS_DISEASE_EDGES = "acukg_treats_disease_edges.csv"
OUT_CLINICALTRIAL_DISEASE_EDGES = "acukg_clinicaltrial_disease_edges.csv"


def clean_text(value):
    if value is None:
        return ""
    return " ".join(str(value).replace("\u3000", " ").split()).strip()


def normalize_acupoint_code(value):
    value = clean_text(value).upper()
    if not value:
        return ""
    return re.sub(r"[^A-Z0-9]", "", value)


def normalize_mesh_id(value):
    value = clean_text(value).upper()
    if not value:
        return ""
    if value.startswith("MESH:"):
        value = value.split(":", 1)[1]
    return value


def slugify(value):
    value = clean_text(value).lower()
    value = re.sub(r"[^a-z0-9]+", "_", value)
    return value.strip("_")


def join_sorted(values):
    if not values:
        return ""
    return "|".join(sorted(values))


def read_csv_dict(path):
    with open(path, "r", encoding="utf-8-sig") as input_file:
        return list(csv.DictReader(input_file))


def load_local_acupoint_vocab():
    vocab = {}
    for row in read_csv_dict(LOCAL_ACUPOINT_VOCAB):
        code = normalize_acupoint_code(row.get("Point", ""))
        if not code:
            continue
        vocab[code] = {
            "english_name": clean_text(row.get("English", "")),
            "chinese_name": clean_text(row.get("Name", "")),
            "pinyin_name": clean_text(row.get("Pinyin", "")),
        }
    return vocab


def load_mesh_term_map():
    mesh_term_to_id = {}
    mesh_id_to_term = {}

    for row in read_csv_dict(MESH_CONDITION_FILE):
        mesh_id = normalize_mesh_id(row.get("MeSH ID", ""))
        mesh_term = clean_text(row.get("MeSH Term", ""))
        if not mesh_id or not mesh_term:
            continue

        mesh_term_to_id.setdefault(mesh_term.lower(), mesh_id)
        mesh_id_to_term.setdefault(mesh_id, mesh_term)

    return mesh_term_to_id, mesh_id_to_term


def load_existing_disease_ids():
    existing_ids = set()
    if not GMREPO_DISEASE_NODES_FILE:
        return existing_ids

    try:
        rows = read_csv_dict(GMREPO_DISEASE_NODES_FILE)
    except FileNotFoundError:
        return existing_ids

    for row in rows:
        disease_id = clean_text(row.get("id", ""))
        if disease_id:
            existing_ids.add(disease_id)

    return existing_ids


def make_acupoint_id(code):
    return f"{ACUPOINT_PREFIX}{code}"


def make_action_target_id(label):
    return f"{ACTION_TARGET_PREFIX}{slugify(label)}"


def make_anatomy_id(uberon_code, snomed_code, anatomy_label):
    uberon_code = clean_text(uberon_code)
    snomed_code = clean_text(snomed_code)
    anatomy_label = clean_text(anatomy_label)

    if uberon_code:
        return f"{UBERON_PREFIX}{uberon_code}"
    if snomed_code:
        return f"{SNOMED_PREFIX}{snomed_code}"
    return f"{ANATOMY_PREFIX}{slugify(anatomy_label)}"


def make_mesh_disease_id(mesh_id):
    return f"{MESH_PREFIX}{mesh_id}"


ACTION_TARGET_CLASS_LABELS = {
    "anatomical_structure": "anatomical_structure",
    "functional_target": "functional_target",
}

ACTION_TARGET_EXACT_CLASSES = {
    "asthma": ("functional_target", "exact:asthma", "true"),
    "back pain": ("functional_target", "exact:back pain", "true"),
    "back stiffness": ("functional_target", "exact:back stiffness", "true"),
    "belching": ("functional_target", "exact:belching", "true"),
    "bleeding": ("functional_target", "exact:bleeding", "true"),
    "blood": ("functional_target", "exact:blood", "true"),
    "chest fullness": ("functional_target", "exact:chest fullness", "true"),
    "convulsions": ("functional_target", "exact:convulsions", "true"),
    "cough": ("functional_target", "exact:cough", "true"),
    "depression": ("functional_target", "exact:depression", "true"),
    "deficiency": ("functional_target", "exact:deficiency", "true"),
    "desertion": ("functional_target", "exact:desertion", "true"),
    "delivery": ("functional_target", "exact:delivery", "false"),
    "digestion": ("functional_target", "exact:digestion", "false"),
    "directing vessels": ("functional_target", "exact:directing vessels", "true"),
    "dizziness": ("functional_target", "exact:dizziness", "true"),
    "dysphagia": ("functional_target", "exact:dysphagia", "true"),
    "dyspnea": ("functional_target", "exact:dyspnea", "true"),
    "edema": ("functional_target", "exact:edema", "true"),
    "elumbar region": ("anatomical_structure", "exact:elumbar region", "false"),
    "emotions": ("functional_target", "exact:emotions", "true"),
    "ethereal soul": ("functional_target", "exact:ethereal soul", "true"),
    "fright": ("functional_target", "exact:fright", "true"),
    "food retention": ("functional_target", "exact:food retention", "true"),
    "fullness": ("functional_target", "exact:fullness", "true"),
    "hearing": ("functional_target", "exact:hearing", "false"),
    "heart blood": ("functional_target", "exact:heart blood", "true"),
    "hiccups": ("functional_target", "exact:hiccups", "true"),
    "itching": ("functional_target", "exact:itching", "true"),
    "jaundice": ("functional_target", "exact:jaundice", "true"),
    "lacrimation": ("functional_target", "exact:lacrimation", "false"),
    "lactation": ("functional_target", "exact:lactation", "false"),
    "liver": ("anatomical_structure", "exact:liver", "false"),
    "masses": ("functional_target", "exact:masses", "true"),
    "memory": ("functional_target", "exact:memory", "false"),
    "menses": ("functional_target", "exact:menses", "false"),
    "menstruation": ("functional_target", "exact:menstruation", "false"),
    "pain": ("functional_target", "exact:pain", "true"),
    "pulse": ("functional_target", "exact:pulse", "false"),
    "resuscitation": ("functional_target", "exact:resuscitation", "false"),
    "speech": ("functional_target", "exact:speech", "false"),
    "spleen": ("anatomical_structure", "exact:spleen", "false"),
    "spasms": ("functional_target", "exact:spasms", "true"),
    "stomach": ("anatomical_structure", "exact:stomach", "false"),
    "sweating": ("functional_target", "exact:sweating", "false"),
    "swelling": ("functional_target", "exact:swelling", "true"),
    "tetany": ("functional_target", "exact:tetany", "true"),
    "two intestines": ("anatomical_structure", "exact:two intestines", "false"),
    "water": ("functional_target", "exact:water", "true"),
    "urination": ("functional_target", "exact:urination", "false"),
    "urination difficulty": ("functional_target", "exact:urination difficulty", "true"),
    "vaginal discharge": ("functional_target", "exact:vaginal discharge", "true"),
    "vomiting": ("functional_target", "exact:vomiting", "true"),
    "will power": ("functional_target", "exact:will power", "true"),
}

ACTION_TARGET_ANATOMY_TERMS = {
    "back", "bladder", "body", "bones", "brain", "breasts", "chest", "diaphragm", "ears",
    "eyes", "gallbladder", "head", "heart", "intestines", "joints", "kidney", "kidneys",
    "knees", "legs", "limbs", "liver", "loins", "lower back", "lumbar", "lumbar region",
    "lumbar spine", "lumbus", "lungs", "muscles", "nose", "sinews", "spleen", "spine",
    "stomach", "tendons", "throat", "uterus",
}

ACTION_TARGET_PHYSIOLOGY_KEYWORDS = {
    "circulation", "concentration", "consciousness", "digestion", "disposition",
    "excretion", "flow", "function", "hearing", "memory", "mind", "nourishment",
    "passage", "passages", "pulse", "reception", "ripening", "rotting", "smooth flow",
    "speech", "transformation", "vitality", "waterway", "waterways",
}

ACTION_TARGET_SYMPTOM_KEYWORDS = {
    "difficulty", "discharge", "dizziness", "edema", "fullness", "hiccups", "itching",
    "jaundice", "obstruction", "obstructions", "pain", "problems", "spasms", "stiffness",
    "swelling", "tetany", "vomiting",
}

ACTION_TARGET_TCM_KEYWORDS = {
    "ascending", "burner", "channel", "channels", "cold", "conception", "connecting",
    "counterflow", "damp", "defensive qi", "depressed heat", "essence", "ethereal soul",
    "exterior", "fire", "fluid", "fluids", "gallbladder damp heat", "girdle vessel",
    "governing vessels", "heat", "interior wind", "lesser yang", "liver fire",
    "lung heat", "lung phlegm", "marrow", "nutritive qi", "orifices", "original qi",
    "original yang", "pathogenic heat", "penetrating vessels", "phlegm", "portals", "qi",
    "rebellious", "spirit", "stagnant qi", "stagnation", "stasis", "summer heat",
    "tai yang", "terminal yin", "triple burner", "vexation", "vitality gate", "water damp",
    "wind", "yang", "yin", "wei mai", "qiao mai",
}


def classify_noisy_action_target(label, classification_rule):
    normalized = clean_text(label).lower()
    classification_rule = clean_text(classification_rule).lower()

    symptom_exact_terms = {
        "asthma", "back pain", "back stiffness", "belching", "bleeding", "chest fullness",
        "convulsions", "cough", "depression", "dizziness", "dysphagia", "dyspnea", "edema",
        "fright", "fullness", "hiccups", "itching", "jaundice", "masses", "pain",
        "spasms", "swelling", "tetany", "urination difficulty", "vaginal discharge",
        "vomiting",
    }

    tcm_exact_terms = {
        "blood", "deficiency", "desertion", "directing vessels", "emotions", "ethereal soul",
        "food retention", "heart blood", "water", "will power",
    }

    if normalized in symptom_exact_terms:
        return "symptom_or_clinical_problem"

    if normalized in tcm_exact_terms:
        return "tcm_functional_concept"

    if classification_rule.startswith("keyword:"):
        keyword = classification_rule.split(":", 1)[1]
        if keyword in ACTION_TARGET_SYMPTOM_KEYWORDS:
            return "symptom_or_clinical_problem"
        if keyword in ACTION_TARGET_TCM_KEYWORDS:
            return "tcm_functional_concept"
        if keyword in ACTION_TARGET_PHYSIOLOGY_KEYWORDS:
            return "physiological_or_process_target"

    if normalized in {"binds", "center", "into tongue"} or classification_rule == "fallback":
        return "unresolved_lexical_noise"

    return "other_functional_noise"


def classify_action_target(label, anatomy_reference_terms):
    normalized = clean_text(label).lower()
    if not normalized:
        return ACTION_TARGET_CLASS_LABELS["functional_target"], "empty", "true"

    exact_match = ACTION_TARGET_EXACT_CLASSES.get(normalized)
    if exact_match:
        return ACTION_TARGET_CLASS_LABELS[exact_match[0]], exact_match[1], exact_match[2]

    if normalized in anatomy_reference_terms or normalized in ACTION_TARGET_ANATOMY_TERMS:
        return ACTION_TARGET_CLASS_LABELS["anatomical_structure"], f"anatomy:{normalized}", "false"

    for keyword in ACTION_TARGET_PHYSIOLOGY_KEYWORDS:
        if keyword in normalized:
            return ACTION_TARGET_CLASS_LABELS["functional_target"], f"keyword:{keyword}", "false"

    for keyword in ACTION_TARGET_SYMPTOM_KEYWORDS:
        if keyword in normalized:
            return ACTION_TARGET_CLASS_LABELS["functional_target"], f"keyword:{keyword}", "true"

    for keyword in ACTION_TARGET_TCM_KEYWORDS:
        if keyword in normalized:
            return ACTION_TARGET_CLASS_LABELS["functional_target"], f"keyword:{keyword}", "true"

    if normalized.endswith(" function"):
        return ACTION_TARGET_CLASS_LABELS["functional_target"], "suffix:function", "false"

    return ACTION_TARGET_CLASS_LABELS["functional_target"], "fallback", "true"


def collect_acupoint_name_maps():
    english_map = {}
    chinese_map = {}
    pinyin_map = {}

    for row in read_csv_dict(f"{ACUKG_DIR}/Englishname.csv"):
        code = normalize_acupoint_code(row.get("Acupoint_Code", ""))
        if code:
            english_map[code] = clean_text(row.get("English_Name", ""))

    for row in read_csv_dict(f"{ACUKG_DIR}/Chinesename.csv"):
        code = normalize_acupoint_code(row.get("Acupoint_Code", ""))
        if code:
            chinese_map[code] = clean_text(row.get("Chinese_Name", ""))

    for row in read_csv_dict(f"{ACUKG_DIR}/pinyinname.csv"):
        code = normalize_acupoint_code(row.get("Acupoint_Code", ""))
        if code:
            pinyin_map[code] = clean_text(row.get("Pinyin_Name", ""))

    return english_map, chinese_map, pinyin_map


def collect_acupoint_codes(*row_groups):
    codes = set()
    for rows in row_groups:
        for row in rows:
            source_code = normalize_acupoint_code(row.get("Acupoint_Code", ""))
            if source_code:
                codes.add(source_code)

            target_code = normalize_acupoint_code(row.get("Acupoint", ""))
            if target_code:
                codes.add(target_code)
    return codes


def main():
    print("--- AcuKG Subset Extractor ---")
    print("Loading AcuKG tables...")

    action_rows = read_csv_dict(f"{ACUKG_DIR}/Action_target.csv")
    indication_rows = read_csv_dict(f"{ACUKG_DIR}/Indication.csv")
    part_rows = read_csv_dict(f"{ACUKG_DIR}/part_of.csv")
    direction_rows = read_csv_dict(f"{ACUKG_DIR}/direction_of.csv")
    distance_rows = read_csv_dict(f"{ACUKG_DIR}/distance_of.csv")
    located_near_rows = read_csv_dict(f"{ACUKG_DIR}/located_near.csv")
    near_acupoint_rows = read_csv_dict(f"{ACUKG_DIR}/near_acupoint.csv")

    english_map, chinese_map, pinyin_map = collect_acupoint_name_maps()
    local_vocab = load_local_acupoint_vocab()
    mesh_term_to_id, mesh_id_to_term = load_mesh_term_map()
    existing_disease_ids = load_existing_disease_ids()

    clinicaltrial_rows = []
    with open(f"{ACUKG_JSON_DIR}/Clinicaltrial.json", "r", encoding="utf-8") as input_file:
        for line in input_file:
            line = line.strip()
            if line:
                clinicaltrial_rows.append(json.loads(line))

    print(f"Loaded Action_target rows: {len(action_rows)}")
    print(f"Loaded Indication rows: {len(indication_rows)}")
    print(f"Loaded Clinicaltrial rows: {len(clinicaltrial_rows)}")

    # Nodes
    acupoint_codes = collect_acupoint_codes(
        action_rows,
        indication_rows,
        part_rows,
        direction_rows,
        distance_rows,
        located_near_rows,
        near_acupoint_rows,
        clinicaltrial_rows,
    )

    acupoint_nodes = []
    for code in sorted(acupoint_codes):
        english_name = english_map.get(code) or local_vocab.get(code, {}).get("english_name", "")
        chinese_name = chinese_map.get(code) or local_vocab.get(code, {}).get("chinese_name", "")
        pinyin_name = pinyin_map.get(code) or local_vocab.get(code, {}).get("pinyin_name", "")
        display_name = english_name or code

        acupoint_nodes.append({
            "id": make_acupoint_id(code),
            "code": code,
            "name": display_name,
            "english_name": english_name,
            "chinese_name": chinese_name,
            "pinyin_name": pinyin_name,
            "source": SOURCE_NAME,
        })

    anatomy_nodes = {}
    acupoint_anatomy_edges = {}
    anatomy_reference_terms = set()
    anatomy_sources = [
        ("part_of", part_rows),
        ("direction_of", direction_rows),
        ("distance_of", distance_rows),
        ("located_near", located_near_rows),
    ]
    for source_file, rows in anatomy_sources:
        for row in rows:
            acupoint_code = normalize_acupoint_code(row.get("Acupoint_Code", ""))
            anatomy_name = clean_text(row.get("Anatomy", ""))
            if not acupoint_code or not anatomy_name:
                continue
            anatomy_reference_terms.add(anatomy_name.lower())

            uberon_code = clean_text(row.get("UBERON_code", ""))
            snomed_code = clean_text(row.get("SNOMED_CT_code", "")) or clean_text(row.get("SNOMED_code", ""))
            anatomy_id = make_anatomy_id(uberon_code, snomed_code, anatomy_name)
            acupoint_id = make_acupoint_id(acupoint_code)

            if anatomy_id not in anatomy_nodes:
                anatomy_nodes[anatomy_id] = {
                    "id": anatomy_id,
                    "name": anatomy_name,
                    "uberon_id": uberon_code,
                    "snomed_id": snomed_code,
                    "source": SOURCE_NAME,
                }

            relation_subtype = clean_text(row.get("Relation", "")) or source_file
            edge_key = (acupoint_id, anatomy_id)
            if edge_key not in acupoint_anatomy_edges:
                acupoint_anatomy_edges[edge_key] = {
                    "relation_subtypes": set(),
                    "evidence_count": 0,
                }

            edge_payload = acupoint_anatomy_edges[edge_key]
            edge_payload["relation_subtypes"].add(relation_subtype)
            edge_payload["evidence_count"] += 1

    action_target_nodes = {}
    acupoint_action_edges = {}
    for row in action_rows:
        acupoint_code = normalize_acupoint_code(row.get("Acupoint_Code", ""))
        action_target = clean_text(row.get("Action_Target", ""))
        action_verb = clean_text(row.get("Relation", ""))
        if not acupoint_code or not action_target:
            continue

        acupoint_id = make_acupoint_id(acupoint_code)
        action_target_id = make_action_target_id(action_target)

        if action_target_id not in action_target_nodes:
            target_semantic_class, classification_rule, is_noisy = classify_action_target(action_target, anatomy_reference_terms)
            noisy_subgroup = ""
            if is_noisy == "true":
                noisy_subgroup = classify_noisy_action_target(action_target, classification_rule)
            action_target_nodes[action_target_id] = {
                "id": action_target_id,
                "name": action_target,
                "target_semantic_class": target_semantic_class,
                "classification_rule": classification_rule,
                "is_noisy": is_noisy,
                "noisy_subgroup": noisy_subgroup,
                "source": SOURCE_NAME,
            }

        edge_key = (acupoint_id, action_target_id)
        if edge_key not in acupoint_action_edges:
            acupoint_action_edges[edge_key] = {
                "action_verbs": set(),
                "evidence_count": 0,
            }

        edge_payload = acupoint_action_edges[edge_key]
        if action_verb:
            edge_payload["action_verbs"].add(action_verb)
        edge_payload["evidence_count"] += 1

    disease_candidates = {}
    acupoint_treats_edges = {}
    for row in indication_rows:
        acupoint_code = normalize_acupoint_code(row.get("Acupoint_Code", ""))
        indication_term = clean_text(row.get("Indication", ""))
        if not acupoint_code or not indication_term:
            continue

        mesh_id = mesh_term_to_id.get(indication_term.lower(), "")
        if not mesh_id:
            continue

        disease_id = make_mesh_disease_id(mesh_id)
        disease_label = mesh_id_to_term.get(mesh_id, indication_term)
        disease_candidates[mesh_id] = disease_label

        acupoint_id = make_acupoint_id(acupoint_code)
        edge_key = (acupoint_id, disease_id)
        if edge_key not in acupoint_treats_edges:
            acupoint_treats_edges[edge_key] = {
                "indication_terms": set(),
                "evidence_count": 0,
            }

        edge_payload = acupoint_treats_edges[edge_key]
        edge_payload["indication_terms"].add(indication_term)
        edge_payload["evidence_count"] += 1

    acupoint_clinicaltrial_edges = {}
    for row in clinicaltrial_rows:
        acupoint_code = normalize_acupoint_code(row.get("Acupoint_Code", ""))
        mesh_id = normalize_mesh_id(row.get("Mesh_Id", ""))
        mesh_term = clean_text(row.get("Mesh_Term", ""))
        if not acupoint_code or not mesh_id:
            continue

        disease_id = make_mesh_disease_id(mesh_id)
        disease_candidates.setdefault(mesh_id, mesh_term or mesh_id)
        acupoint_id = make_acupoint_id(acupoint_code)

        edge_key = (acupoint_id, disease_id)
        if edge_key not in acupoint_clinicaltrial_edges:
            acupoint_clinicaltrial_edges[edge_key] = {
                "mesh_terms": set(),
                "nct_ids": set(),
                "nct_freq": 0,
                "evidence_count": 0,
            }

        edge_payload = acupoint_clinicaltrial_edges[edge_key]
        if mesh_term:
            edge_payload["mesh_terms"].add(mesh_term)

        nct_ids_raw = clean_text(row.get("NCT_Ids", ""))
        for token in nct_ids_raw.split(","):
            token = clean_text(token)
            if token:
                edge_payload["nct_ids"].add(token)

        nct_freq_raw = clean_text(row.get("NCT_freq", ""))
        try:
            nct_freq_value = int(float(nct_freq_raw)) if nct_freq_raw else 0
        except ValueError:
            nct_freq_value = 0
        edge_payload["nct_freq"] += nct_freq_value
        edge_payload["evidence_count"] += 1

    near_acupoint_edges = {}
    for row in near_acupoint_rows:
        source_code = normalize_acupoint_code(row.get("Acupoint_Code", ""))
        target_code = normalize_acupoint_code(row.get("Acupoint", ""))
        if not source_code or not target_code:
            continue

        edge_key = (make_acupoint_id(source_code), make_acupoint_id(target_code))
        if edge_key not in near_acupoint_edges:
            near_acupoint_edges[edge_key] = {
                "evidence_count": 0,
            }
        near_acupoint_edges[edge_key]["evidence_count"] += 1

    # Only write disease nodes that do not already exist from GMRepo.
    acukg_disease_nodes = []
    for mesh_id, disease_label in sorted(disease_candidates.items()):
        disease_id = make_mesh_disease_id(mesh_id)
        if disease_id in existing_disease_ids:
            continue
        acukg_disease_nodes.append({
            "id": disease_id,
            "label": disease_label or mesh_id,
            "mesh_id": mesh_id,
            "source": SOURCE_NAME,
        })

    print(f"Acupoint nodes: {len(acupoint_nodes)}")
    print(f"Anatomy nodes: {len(anatomy_nodes)}")
    print(f"ActionTarget nodes: {len(action_target_nodes)}")
    print(f"Additional Disease nodes from AcuKG: {len(acukg_disease_nodes)}")
    action_target_class_counts = defaultdict(int)
    noisy_action_target_count = 0
    noisy_subgroup_counts = defaultdict(int)
    for row in action_target_nodes.values():
        action_target_class_counts[row["target_semantic_class"]] += 1
        if row["is_noisy"] == "true":
            noisy_action_target_count += 1
            noisy_subgroup_counts[row["noisy_subgroup"]] += 1
    for target_semantic_class, count in sorted(action_target_class_counts.items()):
        print(f"  - ActionTarget class {target_semantic_class}: {count}")
    print(f"  - ActionTarget noisy terms: {noisy_action_target_count}")
    for noisy_subgroup, count in sorted(noisy_subgroup_counts.items()):
        print(f"    - noisy subgroup {noisy_subgroup}: {count}")

    print(f"Acupoint->ActionTarget edges: {len(acupoint_action_edges)}")
    print(f"Acupoint->Anatomy edges: {len(acupoint_anatomy_edges)}")
    print(f"Acupoint->Acupoint near edges: {len(near_acupoint_edges)}")
    print(f"Acupoint->Disease treats edges: {len(acupoint_treats_edges)}")
    print(f"Acupoint->Disease clinical trial edges: {len(acupoint_clinicaltrial_edges)}")

    # Write nodes
    with open(OUT_ACUPOINT_NODES, "w", newline="", encoding="utf-8") as output_file:
        writer = csv.writer(output_file)
        writer.writerow(["id", "code", "name", "english_name", "chinese_name", "pinyin_name", "source"])
        for row in acupoint_nodes:
            writer.writerow([
                row["id"],
                row["code"],
                row["name"],
                row["english_name"],
                row["chinese_name"],
                row["pinyin_name"],
                row["source"],
            ])

    with open(OUT_ANATOMY_NODES, "w", newline="", encoding="utf-8") as output_file:
        writer = csv.writer(output_file)
        writer.writerow(["id", "label", "uberon_id", "snomed_id", "source"])
        for anatomy_id in sorted(anatomy_nodes):
            row = anatomy_nodes[anatomy_id]
            writer.writerow([row["id"], row["name"], row["uberon_id"], row["snomed_id"], row["source"]])

    with open(OUT_ACTION_TARGET_NODES, "w", newline="", encoding="utf-8") as output_file:
        writer = csv.writer(output_file)
        writer.writerow(["id", "label", "target_semantic_class", "is_noisy", "noisy_subgroup", "source"])
        for action_target_id in sorted(action_target_nodes):
            row = action_target_nodes[action_target_id]
            writer.writerow([row["id"], row["name"], row["target_semantic_class"], row["is_noisy"], row["noisy_subgroup"], row["source"]])

    with open(OUT_ACTION_TARGET_MAPPING, "w", newline="", encoding="utf-8") as output_file:
        writer = csv.writer(output_file)
        writer.writerow(["id", "label", "target_semantic_class", "is_noisy", "noisy_subgroup", "classification_rule", "source"])
        for action_target_id in sorted(action_target_nodes):
            row = action_target_nodes[action_target_id]
            writer.writerow([
                row["id"],
                row["name"],
                row["target_semantic_class"],
                row["is_noisy"],
                row["noisy_subgroup"],
                row["classification_rule"],
                row["source"],
            ])

    with open(OUT_DISEASE_NODES, "w", newline="", encoding="utf-8") as output_file:
        writer = csv.writer(output_file)
        writer.writerow(["id", "label", "mesh_id", "source"])
        for row in acukg_disease_nodes:
            writer.writerow([row["id"], row["label"], row["mesh_id"], row["source"]])

    # Write edges
    with open(OUT_ACTION_TARGET_EDGES, "w", newline="", encoding="utf-8") as output_file:
        writer = csv.writer(output_file)
        writer.writerow(["source", "relationship", "target", "action_verbs", "evidence_count", "source_name"])
        for (source_id, target_id), payload in sorted(acupoint_action_edges.items()):
            writer.writerow([
                source_id,
                "acupoint_has_action_target",
                target_id,
                join_sorted(payload["action_verbs"]),
                payload["evidence_count"],
                SOURCE_NAME,
            ])

    with open(OUT_ANATOMY_EDGES, "w", newline="", encoding="utf-8") as output_file:
        writer = csv.writer(output_file)
        writer.writerow(["source", "relationship", "target", "relation_subtypes", "evidence_count", "source_name"])
        for (source_id, target_id), payload in sorted(acupoint_anatomy_edges.items()):
            writer.writerow([
                source_id,
                "acupoint_anatomy_relation",
                target_id,
                join_sorted(payload["relation_subtypes"]),
                payload["evidence_count"],
                SOURCE_NAME,
            ])

    with open(OUT_NEAR_ACUPOINT_EDGES, "w", newline="", encoding="utf-8") as output_file:
        writer = csv.writer(output_file)
        writer.writerow(["source", "relationship", "target", "evidence_count", "source_name"])
        for (source_id, target_id), payload in sorted(near_acupoint_edges.items()):
            writer.writerow([
                source_id,
                "acupoint_near_acupoint",
                target_id,
                payload["evidence_count"],
                SOURCE_NAME,
            ])

    with open(OUT_TREATS_DISEASE_EDGES, "w", newline="", encoding="utf-8") as output_file:
        writer = csv.writer(output_file)
        writer.writerow([
            "source",
            "relationship",
            "target",
            "indication_terms",
            "evidence_count",
            "mapping_method",
            "source_name",
        ])
        for (source_id, target_id), payload in sorted(acupoint_treats_edges.items()):
            writer.writerow([
                source_id,
                "acupoint_treats_disease",
                target_id,
                join_sorted(payload["indication_terms"]),
                payload["evidence_count"],
                "exact_mesh_condition_term_match",
                SOURCE_NAME,
            ])

    with open(OUT_CLINICALTRIAL_DISEASE_EDGES, "w", newline="", encoding="utf-8") as output_file:
        writer = csv.writer(output_file)
        writer.writerow([
            "source",
            "relationship",
            "target",
            "mesh_terms",
            "nct_ids",
            "nct_freq",
            "evidence_count",
            "source_name",
        ])
        for (source_id, target_id), payload in sorted(acupoint_clinicaltrial_edges.items()):
            writer.writerow([
                source_id,
                "acupoint_clinicaltrial_for_disease",
                target_id,
                join_sorted(payload["mesh_terms"]),
                join_sorted(payload["nct_ids"]),
                payload["nct_freq"],
                payload["evidence_count"],
                SOURCE_NAME,
            ])

    print("Wrote files:")
    print(f"  - {OUT_ACUPOINT_NODES}")
    print(f"  - {OUT_ANATOMY_NODES}")
    print(f"  - {OUT_ACTION_TARGET_NODES}")
    print(f"  - {OUT_ACTION_TARGET_MAPPING}")
    print(f"  - {OUT_DISEASE_NODES}")
    print(f"  - {OUT_ACTION_TARGET_EDGES}")
    print(f"  - {OUT_ANATOMY_EDGES}")
    print(f"  - {OUT_NEAR_ACUPOINT_EDGES}")
    print(f"  - {OUT_TREATS_DISEASE_EDGES}")
    print(f"  - {OUT_CLINICALTRIAL_DISEASE_EDGES}")
    print("Done.")


if __name__ == "__main__":
    main()
