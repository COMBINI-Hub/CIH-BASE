import csv
from pathlib import Path


SOURCE_NAME = "MeSH_2026_seed"
SOURCE_URL_BASE = "https://meshb.nlm.nih.gov/record/ui?ui="

NODE_OUTPUT = Path("psych_intervention_nodes.csv")
EDGE_OUTPUT = Path("psych_intervention_edges.csv")


def mesh_uri(mesh_id):
    return f"http://id.nlm.nih.gov/mesh/{mesh_id}"


def term(
    mesh_id,
    label,
    category,
    tree_numbers,
    synonyms=None,
    parents=None,
):
    return {
        "id": mesh_uri(mesh_id),
        "label": label,
        "mesh_id": mesh_id,
        "umls_cui": "",
        "intervention_category": category,
        "mesh_tree_numbers": "|".join(tree_numbers),
        "terms": "|".join([label] + (synonyms or [])),
        "source": SOURCE_NAME,
        "source_url": f"{SOURCE_URL_BASE}{mesh_id}",
        "parents": [mesh_uri(parent_id) for parent_id in (parents or [])],
    }


TERMS = [
    term("D026441", "Mind-Body Therapies", "mind_body_root", ["E02.190.525"], ["Mind-Body Medicine"]),
    term("D011613", "Psychotherapy", "psychotherapy_root", ["F04.754"]),
    term("D026421", "Sensory Art Therapies", "sensory_art_root", ["E02.190.888"], parents=["D026441"]),
    term("D019341", "Aromatherapy", "mind_body", ["E02.190.525.061", "E02.190.755.100", "E02.190.888.061", "F04.754.035"], ["Aroma Therapy", "Therapy, Aroma"], ["D026441", "D026421", "D011613"]),
    term("D001676", "Biofeedback, Psychology", "mind_body", ["E02.190.525.123", "F02.830.131", "F04.754.137.301", "F04.754.308.500"], ["Biofeedback", "Psychophysiologic Feedback"], ["D026441", "D001521"]),
    term("D058765", "Neurofeedback", "mind_body", ["E02.190.525.123.500", "F02.830.131.500", "F04.754.137.301.750"], ["EEG Biofeedback"], ["D001676"]),
    term("D001945", "Breathing Exercises", "mind_body", ["E02.190.525.186", "E02.779.474.124"], ["Respiratory Muscle Training"], ["D026441"]),
    term("D064906", "Qigong", "mind_body", ["E02.190.525.186.500", "E02.779.474.124.500"], ["Ch'i Kung", "Qi Gong"], ["D001945"]),
    term("D006990", "Hypnosis", "mind_body", ["E02.190.525.217", "F04.754.424"], ["Hypnotherapy"], ["D026441", "D011613"]),
    term("D019018", "Imagery, Psychotherapy", "mind_body", ["E02.190.525.249", "F04.754.462"], ["Guided Imagery"], ["D026441", "D011613"]),
    term("D027641", "Laughter Therapy", "mind_body", ["E02.190.525.311"], ["Humor Therapy"], ["D026441"]),
    term("D019122", "Meditation", "mind_body", ["E02.190.525.374", "E02.190.901.455", "F04.754.137.750.500"], ["Transcendental Meditation"], ["D026441", "D012064"]),
    term("D008602", "Mental Healing", "mind_body", ["E02.190.525.500", "E02.190.901.500"], ["Healing, Mental"], ["D026441"]),
    term("D011577", "Psychodrama", "mind_body", ["E02.190.525.781"], parents=["D026441"]),
    term("D000099302", "Reiki", "mind_body", ["E02.190.525.828", "E02.190.901.764"], parents=["D026441"]),
    term("D012064", "Relaxation Therapy", "mind_body", ["E02.190.525.875", "F04.754.137.750"], ["Ecotherapy", "Nature Therapy", "Relaxation Techniques", "Therapeutic Relaxation"], ["D026441", "D001521"]),
    term("D000099080", "Forest Therapy", "mind_body", ["E02.190.525.875.001"], ["Forest Bathing"], ["D012064"]),
    term("D026302", "Tai Ji", "mind_body", ["E02.190.525.890", "E02.779.474.913"], ["Tai Chi"], ["D026441"]),
    term("D019124", "Therapeutic Touch", "mind_body", ["E02.190.525.906", "E02.190.901.830"], ["Touch, Therapeutic", "Laying-on-of-Hands"], ["D026441"]),
    term("D015013", "Yoga", "mind_body", ["E02.190.525.937", "E02.190.901.984", "E02.779.474.937", "K01.844.799.867"], parents=["D026441"]),
    term("D056447", "Animal Assisted Therapy", "psychotherapy", ["E02.779.124", "F04.754.017"], ["Pet Therapy", "Pet-Assisted Therapy"], ["D011613"]),
    term("D056147", "Equine-Assisted Therapy", "psychotherapy", ["E02.779.124.500", "F04.754.017.500"], ["Equine-Assisted Psychotherapy", "Hippotherapy"], ["D056447"]),
    term("D001155", "Art Therapy", "sensory_art", ["E02.190.888.124", "F04.754.070"], ["Therapy, Art"], ["D026421", "D011613"]),
    term("D001638", "Bibliotherapy", "psychotherapy", ["F04.754.168"], parents=["D011613"]),
    term("D016500", "Color Therapy", "sensory_art", ["E02.190.888.249", "F04.754.215"], ["Chromotherapy"], ["D026421", "D011613"]),
    term("D003614", "Dance Therapy", "sensory_art", ["E02.190.888.374", "F04.754.278"], ["Dance Movement Therapy"], ["D026421", "D011613"]),
    term("D000096225", "Dignity Therapy", "psychotherapy", ["F04.754.286"], ["Dignity Psychotherapy"], ["D011613"]),
    term("D000071441", "Emotion-Focused Therapy", "psychotherapy", ["F04.754.293"], ["Emotionally Focused Therapy"], ["D011613"]),
    term("D058611", "Horticultural Therapy", "psychotherapy", ["E02.190.438", "F04.754.392"], ["Therapeutic Horticulture"], ["D011613"]),
    term("D000079062", "Interpersonal Psychotherapy", "psychotherapy", ["F04.754.506"], parents=["D011613"]),
    term("D009147", "Music Therapy", "sensory_art", ["E02.190.888.500", "F04.754.549"], ["Therapy, Music"], ["D026421", "D011613"]),
    term("D062525", "Narrative Therapy", "psychotherapy", ["F04.754.570"], parents=["D011613"]),
    term("D009629", "Person-Centered Psychotherapy", "psychotherapy", ["F04.754.592"], ["Client-Centered Psychotherapy"], ["D011613"]),
    term("D010989", "Play Therapy", "psychotherapy", ["E02.190.888.625", "F04.754.664"], ["Therapy, Play"], ["D026421", "D011613"]),
    term("D000083626", "Psychosocial Intervention", "psychotherapy", ["F04.754.715"], ["Psychological Intervention"], ["D011613"]),
    term("D012960", "Socioenvironmental Therapy", "psychotherapy", ["F04.754.864"], parents=["D011613"]),
    term("D001521", "Behavior Therapy", "behavioral", ["F04.754.137"], ["Behavior Change Techniques", "Behavior Modification", "Behavioral Therapy"], ["D011613"]),
    term("D000067449", "Anger Management Therapy", "behavioral", ["F04.754.137.087"], ["Anger Management", "Anger Management Training"], ["D001521"]),
    term("D000072357", "Applied Behavior Analysis", "behavioral", ["F04.754.137.131"], parents=["D001521"]),
    term("D001348", "Aversive Therapy", "behavioral", ["F04.754.137.174"], ["Aversion Therapy"], ["D001521"]),
    term("D015928", "Cognitive Behavioral Therapy", "behavioral", ["F04.754.137.350"], ["Cognitive Behavior Therapy", "Cognitive Therapy", "CBT"], ["D001521"]),
    term("D064869", "Acceptance and Commitment Therapy", "behavioral", ["F04.754.137.350.249"], ["ACT"], ["D015928"]),
    term("D000088686", "Cognitive Restructuring", "behavioral", ["F04.754.137.350.375"], ["Cognitive Reframing"], ["D015928"]),
    term("D064866", "Mindfulness", "mindfulness", ["F02.463.551", "F04.754.137.350.500"], ["Mindfulness Meditation"], ["D015928"]),
    term("D000099025", "Mindfulness-Based Cognitive Therapy", "mindfulness", ["F02.463.551.125", "F04.754.137.350.500.250"], ["MBCT"], ["D064866"]),
    term("D000099024", "Mindfulness-Based Stress Reduction", "mindfulness", ["F02.463.551.250", "F04.754.137.350.500.500"], ["MBSR", "MBSR Therapy"], ["D064866"]),
    term("D000077252", "Dialectical Behavior Therapy", "behavioral", ["F04.754.137.628"], ["Dialectical Behavioral Therapy", "DBT"], ["D001521"]),
]


def write_nodes():
    fields = [
        "id",
        "label",
        "mesh_id",
        "umls_cui",
        "intervention_category",
        "mesh_tree_numbers",
        "terms",
        "source",
        "source_url",
    ]
    with NODE_OUTPUT.open("w", newline="", encoding="utf-8") as output_file:
        writer = csv.DictWriter(output_file, fieldnames=fields)
        writer.writeheader()
        for row in TERMS:
            writer.writerow({field: row[field] for field in fields})


def write_edges():
    fields = ["source", "relationship", "target", "source_name", "evidence_type"]
    seen_edges = set()
    with EDGE_OUTPUT.open("w", newline="", encoding="utf-8") as output_file:
        writer = csv.DictWriter(output_file, fieldnames=fields)
        writer.writeheader()
        for row in TERMS:
            for parent_id in row["parents"]:
                edge = (
                    row["id"],
                    "psychological_intervention_is_a",
                    parent_id,
                    SOURCE_NAME,
                    "mesh_hierarchy_seed",
                )
                if edge in seen_edges:
                    continue
                seen_edges.add(edge)
                writer.writerow(dict(zip(fields, edge)))


def main():
    write_nodes()
    write_edges()
    print(f"Wrote {len(TERMS)} psychological/mind-body intervention nodes to {NODE_OUTPUT}")
    print(f"Wrote hierarchy edges to {EDGE_OUTPUT}")
    print("UMLS CUI values are intentionally blank until a local UMLS release/mapping is available.")


if __name__ == "__main__":
    main()
