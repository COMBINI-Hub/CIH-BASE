# -*- coding: utf-8 -*-
"""Build an auditable ClinicalTrials.gov co-occurrence benchmark for CIH-KG.

The benchmark is deliberately conservative:

* the ClinicalTrials.gov retrieval retains NCT identifiers and retrieval metadata;
* intervention mapping uses labels/synonyms only, never graph degree or embeddings;
* placebo/control and multi-component intervention labels are excluded;
* ambiguous mappings are excluded unless a single preferred chemical identifier exists;
* every mapped substance--condition pair already present as any direct CIH-KG edge
  is separated from the held-out benchmark.

The resulting pairs indicate that an intervention and condition were registered in
the same trial. They do not encode efficacy, causality, or an approved indication.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import time
import urllib.parse
import urllib.request
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path


ROOT = Path(__file__).resolve().parent
EVAL_DIR = ROOT / "kge_eval"
RAW_DEFAULT = EVAL_DIR / "ctgov_raw_v3.json"
BENCHMARK_DEFAULT = EVAL_DIR / "ctgov_benchmark_v3.json"
AUDIT_DEFAULT = EVAL_DIR / "ctgov_mapping_audit_v3.tsv"
MAPPING_CATALOG_DEFAULT = EVAL_DIR / "ctgov_mapping_catalog_v3.tsv"
TRIPLES_DEFAULT = EVAL_DIR / "all_triples.tsv"

QUERY = "AREA[InterventionType]DIETARY_SUPPLEMENT"
FIELDS = (
    "hasResults,"
    "protocolSection.identificationModule.nctId,"
    "protocolSection.statusModule.overallStatus,"
    "protocolSection.designModule.phases,"
    "protocolSection.armsInterventionsModule.interventions,"
    "derivedSection.conditionBrowseModule"
)
API_ENDPOINT = "https://clinicaltrials.gov/api/v2/studies"

STRIP = re.compile(
    r"\b(supplement(ation)?|capsule|tablet|softgel|caplet|oral|powder|active|daily|"
    r"group|arm|treatment|sachet|drink|beverage|gummy|gummies)\b",
    flags=re.I,
)
DOSE = re.compile(
    r"\b\d+(?:\.\d+)?\s*(?:mg|g|mcg|ug|iu|ml|l|%|billion|cfu|units?)\b",
    flags=re.I,
)
PLACEBO_OR_CONTROL = re.compile(r"\b(?:placebo|control|comparator)\b", flags=re.I)
COMBINATION = re.compile(r"(?:\+|&|/|,|\band\b|\bwith\b|\bplus\b)", flags=re.I)
GENERIC_NORMALIZED = {
    "",
    "dietary",
    "dietary supplement",
    "food",
    "food supplement",
    "nutrition",
    "nutritional",
    "nutritional supplement",
    "vitamin",
    "water",
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--refresh", action="store_true", help="Refresh the API cache.")
    parser.add_argument("--raw", type=Path, default=RAW_DEFAULT)
    parser.add_argument("--benchmark", type=Path, default=BENCHMARK_DEFAULT)
    parser.add_argument("--audit", type=Path, default=AUDIT_DEFAULT)
    parser.add_argument(
        "--mapping-catalog", type=Path, default=MAPPING_CATALOG_DEFAULT
    )
    parser.add_argument("--triples", type=Path, default=TRIPLES_DEFAULT)
    return parser.parse_args()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def normalize(text: str) -> str:
    text = DOSE.sub(" ", text.lower().strip().strip("\"'"))
    text = STRIP.sub(" ", text)
    text = re.sub(r"[^a-z0-9\s\-]", " ", text)
    return re.sub(r"\s+", " ", text).strip()


def build_node_indexes(mapping_catalog_path: Path):
    preferred_index: dict[str, set[str]] = defaultdict(set)
    alias_index: dict[str, set[str]] = defaultdict(set)
    node_name: dict[str, str] = {}
    node_type: dict[str, str] = {}

    with mapping_catalog_path.open(encoding="utf-8", newline="") as handle:
        catalog = list(csv.DictReader(handle, delimiter="\t"))

    for row in catalog:
        kind = row["node_type"]
        node_id = row["id"]
        name = row["name"]
        if kind in {"supplement", "chemical"}:
            node_name[node_id] = name
            node_type[node_id] = kind
            normalized = normalize(name)
            if len(normalized) >= 3:
                preferred_index[normalized].add(node_id)
            if kind == "supplement":
                for alias in row["aliases"].split("|"):
                    normalized = normalize(alias)
                    if len(normalized) >= 3:
                        alias_index[normalized].add(node_id)

    mesh_to_disease: dict[str, str] = {}
    disease_name: dict[str, str] = {}
    for row in catalog:
        if row["node_type"] != "disease":
            continue
        disease_id = row["id"]
        disease_name[disease_id] = row["name"]
        if row["mesh_id"]:
            mesh_to_disease[row["mesh_id"]] = disease_id

    return (
        preferred_index,
        alias_index,
        node_name,
        node_type,
        mesh_to_disease,
        disease_name,
    )


def choose_candidate(candidates, node_type, match_basis):
    candidates = sorted(candidates)
    chebi = [node_id for node_id in candidates if "CHEBI_" in node_id]
    chemicals = [node_id for node_id in candidates if node_type[node_id] == "chemical"]
    supplements = [
        node_id for node_id in candidates if node_type[node_id] == "supplement"
    ]
    if len(chebi) == 1:
        return chebi[0], f"{match_basis}_unique_chebi"
    if len(chebi) > 1:
        return None, f"{match_basis}_ambiguous_chebi"
    if len(chemicals) == 1:
        return chemicals[0], f"{match_basis}_unique_chemical"
    if len(chemicals) > 1:
        return None, f"{match_basis}_ambiguous_chemical"
    if len(supplements) == 1:
        return supplements[0], f"{match_basis}_unique_supplement"
    if len(supplements) > 1:
        return None, f"{match_basis}_ambiguous_supplement"
    return None, "unmatched"


def map_intervention(name: str, preferred_index, alias_index, node_type):
    normalized = normalize(name)
    preferred_candidates = sorted(preferred_index.get(normalized, set()))
    alias_candidates = sorted(alias_index.get(normalized, set()))

    if PLACEBO_OR_CONTROL.search(name):
        reason = "excluded_placebo_or_control"
        selected = None
        candidates = sorted(set(preferred_candidates) | set(alias_candidates))
    elif COMBINATION.search(name):
        reason = "excluded_multi_component"
        selected = None
        candidates = sorted(set(preferred_candidates) | set(alias_candidates))
    elif normalized in GENERIC_NORMALIZED or len(normalized) < 3:
        reason = "excluded_generic"
        selected = None
        candidates = sorted(set(preferred_candidates) | set(alias_candidates))
    elif preferred_candidates:
        candidates = preferred_candidates
        selected, reason = choose_candidate(candidates, node_type, "preferred")
    else:
        candidates = alias_candidates
        selected, reason = choose_candidate(candidates, node_type, "alias")

    return {
        "intervention_name": name,
        "normalized_name": normalized,
        "mapped_id": selected,
        "mapping_rule": reason,
        "candidate_ids": candidates,
    }


def fetch_json(params: dict) -> dict:
    url = API_ENDPOINT + "?" + urllib.parse.urlencode(params)
    request = urllib.request.Request(
        url,
        headers={"User-Agent": "CIH-KG reproducibility benchmark"},
    )
    last_error = None
    for attempt in range(4):
        try:
            with urllib.request.urlopen(request, timeout=120) as response:
                return json.load(response)
        except Exception as error:  # network errors are retried, then surfaced
            last_error = error
            if attempt < 3:
                time.sleep(2 ** attempt)
    raise RuntimeError(f"ClinicalTrials.gov request failed: {last_error}")


def harvest(raw_path: Path, refresh: bool) -> dict:
    if raw_path.exists() and not refresh:
        with raw_path.open(encoding="utf-8") as handle:
            cached = json.load(handle)
        if isinstance(cached, dict) and "trials" in cached:
            print(f"Loaded cached harvest: {len(cached['trials']):,} trials")
            return cached
        raise ValueError(
            f"{raw_path} is not the auditable v3 cache. Use --refresh to replace it."
        )

    trials = []
    token = None
    pages_fetched = 0
    api_total_count = None
    while True:
        params = {
            "format": "json",
            "filter.advanced": QUERY,
            "pageSize": 1000,
            "fields": FIELDS,
            "countTotal": "true",
        }
        if token:
            params["pageToken"] = token
        payload = fetch_json(params)
        pages_fetched += 1
        if payload.get("totalCount") is not None:
            api_total_count = payload["totalCount"]
        for study in payload.get("studies", []):
            protocol = study.get("protocolSection", {})
            nct_id = protocol.get("identificationModule", {}).get("nctId")
            interventions = [
                {
                    "name": item.get("name"),
                    "type": item.get("type"),
                    "arm_group_labels": item.get("armGroupLabels", []),
                    "other_names": item.get("otherNames", []),
                }
                for item in protocol.get("armsInterventionsModule", {}).get(
                    "interventions", []
                )
                if item.get("type") == "DIETARY_SUPPLEMENT" and item.get("name")
            ]
            meshes = [
                {"id": item.get("id"), "term": item.get("term")}
                for item in study.get("derivedSection", {})
                .get("conditionBrowseModule", {})
                .get("meshes", [])
                if item.get("id")
            ]
            if nct_id:
                trials.append(
                    {
                        "nct_id": nct_id,
                        "overall_status": protocol.get("statusModule", {}).get(
                            "overallStatus"
                        ),
                        "phases": protocol.get("designModule", {}).get("phases", []),
                        "interventions": interventions,
                        "condition_meshes": meshes,
                        "has_results": study.get("hasResults"),
                    }
                )
        token = payload.get("nextPageToken")
        print(f"Harvested {len(trials):,} eligible trials", end="\r")
        if not token:
            break

    result = {
        "_meta": {
            "retrieved_at_utc": datetime.now(timezone.utc)
            .replace(microsecond=0)
            .isoformat(),
            "api_endpoint": API_ENDPOINT,
            "query": QUERY,
            "fields": FIELDS,
            "studies_fetched": len(trials),
            "api_total_count": api_total_count,
            "pages_fetched": pages_fetched,
            "studies_with_dietary_supplement_intervention": sum(
                bool(trial["interventions"]) for trial in trials
            ),
            "studies_with_mesh_conditions": sum(
                bool(trial["condition_meshes"]) for trial in trials
            ),
            "studies_with_intervention_and_mesh": sum(
                bool(trial["interventions"]) and bool(trial["condition_meshes"])
                for trial in trials
            ),
            "pair_semantics": (
                "Intervention and MeSH condition were registered in the same trial; "
                "this does not imply efficacy, causality, or an approved indication."
            ),
        },
        "trials": sorted(trials, key=lambda item: item["nct_id"]),
    }
    raw_path.parent.mkdir(parents=True, exist_ok=True)
    with raw_path.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(result, handle, indent=2, ensure_ascii=False, sort_keys=True)
        handle.write("\n")
    print(f"\nSaved auditable harvest: {raw_path}")
    return result


def load_graph_pairs(triples_path: Path, node_type: dict[str, str]):
    direct: dict[tuple[str, str], set[str]] = defaultdict(set)
    gene_connected: set[str] = set()
    expected_gene_relation = {
        "supplement": "Supplement_gene_association",
        "chemical": "Chemical_gene_association",
    }
    with triples_path.open(encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 3:
                raise ValueError(
                    f"Expected three tab-separated fields at {triples_path}:{line_number}"
                )
            head, relation, tail = fields
            if head in node_type:
                direct[(head, tail)].add(relation)
                if relation == expected_gene_relation[node_type[head]]:
                    gene_connected.add(head)
            if tail in node_type:
                direct[(tail, head)].add(f"{relation} [reverse]")
    return direct, gene_connected


def build_benchmark(
    raw: dict,
    raw_path: Path,
    mapping_catalog_path: Path,
    triples_path: Path,
    benchmark_path: Path,
    audit_path: Path,
):
    (
        preferred_index,
        alias_index,
        node_name,
        node_type,
        mesh_to_disease,
        disease_name,
    ) = build_node_indexes(mapping_catalog_path)
    direct_pairs, gene_connected = load_graph_pairs(triples_path, node_type)

    pair_evidence = defaultdict(
        lambda: {
            "nct_ids": set(),
            "intervention_names": set(),
            "condition_mesh_ids": set(),
            "mapping_rules": set(),
        }
    )
    audit_rows = []
    mapping_counts = Counter()

    for trial in raw["trials"]:
        mapped_diseases = {
            mesh["id"]: mesh_to_disease[mesh["id"]]
            for mesh in trial["condition_meshes"]
            if mesh["id"] in mesh_to_disease
        }
        for intervention in trial["interventions"]:
            mapping = map_intervention(
                intervention["name"],
                preferred_index=preferred_index,
                alias_index=alias_index,
                node_type=node_type,
            )
            mapping_counts[mapping["mapping_rule"]] += 1
            audit_rows.append(
                {
                    "nct_id": trial["nct_id"],
                    "overall_status": trial.get("overall_status") or "",
                    "intervention_name": intervention["name"],
                    "normalized_name": mapping["normalized_name"],
                    "mapped_id": mapping["mapped_id"] or "",
                    "mapped_type": node_type.get(mapping["mapped_id"], ""),
                    "mapping_rule": mapping["mapping_rule"],
                    "candidate_count": len(mapping["candidate_ids"]),
                    "candidate_ids": "|".join(mapping["candidate_ids"]),
                    "condition_mesh_ids": "|".join(sorted(mapped_diseases)),
                }
            )
            if not mapping["mapped_id"]:
                continue
            substance_id = mapping["mapped_id"]
            for mesh_id, disease_id in mapped_diseases.items():
                evidence = pair_evidence[(substance_id, disease_id)]
                evidence["nct_ids"].add(trial["nct_id"])
                evidence["intervention_names"].add(intervention["name"])
                evidence["condition_mesh_ids"].add(mesh_id)
                evidence["mapping_rules"].add(mapping["mapping_rule"])

    records = []
    for (substance_id, disease_id), evidence in sorted(pair_evidence.items()):
        graph_relations = sorted(direct_pairs.get((substance_id, disease_id), set()))
        records.append(
            {
                "substance_id": substance_id,
                "substance_name": node_name.get(substance_id, substance_id),
                "substance_type": node_type[substance_id],
                "disease_id": disease_id,
                "disease_name": disease_name.get(disease_id, disease_id),
                "nct_ids": sorted(evidence["nct_ids"]),
                "trial_count": len(evidence["nct_ids"]),
                "intervention_names": sorted(evidence["intervention_names"]),
                "condition_mesh_ids": sorted(evidence["condition_mesh_ids"]),
                "mapping_rules": sorted(evidence["mapping_rules"]),
                "direct_graph_relations": graph_relations,
                "held_out": not graph_relations,
                "gene_connected_substance": substance_id in gene_connected,
            }
        )

    held_out = [
        [record["substance_id"], record["disease_id"]]
        for record in records
        if record["held_out"]
    ]
    held_out_connected = [
        [record["substance_id"], record["disease_id"]]
        for record in records
        if record["held_out"] and record["gene_connected_substance"]
    ]
    in_graph = [
        [record["substance_id"], record["disease_id"]]
        for record in records
        if not record["held_out"]
    ]
    relation_counts = Counter(
        relation
        for record in records
        for relation in record["direct_graph_relations"]
    )
    assert not (
        set(map(tuple, held_out)) & set(direct_pairs)
    ), "Held-out benchmark contains a direct graph-present pair"

    output = {
        "_meta": {
            "created_from_retrieval_at_utc": raw["_meta"]["retrieved_at_utc"],
            "raw_cache": str(raw_path.resolve().relative_to(ROOT)),
            "raw_sha256": sha256(raw_path),
            "mapping_catalog_file": str(
                mapping_catalog_path.resolve().relative_to(ROOT)
            ),
            "mapping_catalog_sha256": sha256(mapping_catalog_path),
            "triples_file": str(triples_path.relative_to(ROOT)),
            "triples_sha256": sha256(triples_path),
            "builder_sha256": sha256(Path(__file__)),
            "mapping_policy": (
                "Exact normalized whole-label matching only; exclude placebo/control, "
                "multi-component, generic, and unresolved ambiguous labels; prefer a "
                "single ChEBI match, then a single Chemical match, then a single "
                "SupplementIngredient match. Graph topology is never used for mapping."
            ),
            "pair_semantics": raw["_meta"]["pair_semantics"],
            "mapping_occurrence_counts": dict(sorted(mapping_counts.items())),
            "mapped_pair_count": len(records),
            "held_out_pair_count": len(held_out),
            "held_out_gene_connected_pair_count": len(held_out_connected),
            "in_graph_pair_count": len(in_graph),
            "in_graph_relation_counts": dict(sorted(relation_counts.items())),
            "distinct_held_out_substances": len({pair[0] for pair in held_out}),
            "distinct_held_out_diseases": len({pair[1] for pair in held_out}),
        },
        "held_out": held_out,
        "held_out_gene_connected": held_out_connected,
        "in_graph": in_graph,
        "type": {
            record["substance_id"]: record["substance_type"] for record in records
        },
        "records": records,
    }
    benchmark_path.parent.mkdir(parents=True, exist_ok=True)
    with benchmark_path.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(output, handle, indent=2, ensure_ascii=False, sort_keys=True)
        handle.write("\n")

    audit_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "nct_id",
        "overall_status",
        "intervention_name",
        "normalized_name",
        "mapped_id",
        "mapped_type",
        "mapping_rule",
        "candidate_count",
        "candidate_ids",
        "condition_mesh_ids",
    ]
    with audit_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        writer.writerows(
            sorted(
                audit_rows,
                key=lambda item: (item["nct_id"], item["intervention_name"]),
            )
        )

    print("\nBenchmark summary")
    print(f"  mapped substance-condition pairs : {len(records):,}")
    print(f"  direct pair already in CIH-KG    : {len(in_graph):,}")
    print(f"  held-out pairs                   : {len(held_out):,}")
    print(f"  held-out, gene-connected pairs   : {len(held_out_connected):,}")
    print(f"  held-out substances              : {len({p[0] for p in held_out}):,}")
    print(f"  held-out diseases                : {len({p[1] for p in held_out}):,}")
    print(f"Saved benchmark: {benchmark_path}")
    print(f"Saved mapping audit: {audit_path}")


def main():
    args = parse_args()
    raw = harvest(args.raw, refresh=args.refresh)
    build_benchmark(
        raw,
        args.raw,
        args.mapping_catalog,
        args.triples,
        args.benchmark,
        args.audit,
    )


if __name__ == "__main__":
    main()
