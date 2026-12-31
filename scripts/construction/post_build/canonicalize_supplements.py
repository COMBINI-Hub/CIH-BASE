"""Apply independently reviewed SupplementIngredient identities without changing assertions.

This non-overwriting stage preserves the complete input multigraph and changes
only approved SupplementIngredient identities and incident edge endpoints. Source tables,
unreviewed candidates, relationship semantics and evaluation splits are untouched.
Only fully pairwise-approved components are eligible: a chain is not identity
evidence for its missing pairs. Evaluation must deduplicate *after* this stage.
The seven-column edge projection is retained verbatim apart from endpoints;
source-native richer evidence stays in the unchanged source tables and remains
recoverable using the original-ID mapping and changed-edge audit sidecars.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import shutil
import tempfile
from collections import Counter, defaultdict
from pathlib import Path

NODE_COLUMNS = ["id", "name", "category", "node_type", "source"]
EDGE_COLUMNS = ["subject", "predicate", "relation", "object", "source", "pubmed_ids", "evidence_tier"]
STATUSES = {"merge_supported", "keep_separate", "requires_review"}
csv.field_size_limit(10**7)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_rows(path: Path, columns: list[str]):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if reader.fieldnames != columns:
            raise ValueError(f"Unexpected columns in {path}: {reader.fieldnames}")
        for record_number, row in enumerate(reader, 1):
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"Malformed record {record_number} in {path}")
            yield row


def load_nodes(path: Path) -> dict[str, dict[str, str]]:
    nodes = {}
    for node in read_rows(path, NODE_COLUMNS):
        if any(not node[key].strip() for key in ("id", "name", "category", "node_type")):
            raise ValueError(f"Missing node identity in {path}: {node}")
        if node["id"] in nodes:
            raise ValueError(f"Duplicate node ID: {node['id']}")
        nodes[node["id"]] = node
    return nodes


def write_json(path: Path, data) -> None:
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _component_set(groups) -> set[tuple[str, ...]]:
    if not isinstance(groups, list):
        raise ValueError("Supported components must be a list")
    result, seen = set(), set()
    for group in groups:
        if (not isinstance(group, list) or len(group) < 2
                or not all(isinstance(node, str) and node for node in group)
                or len(set(group)) != len(group) or seen.intersection(group)):
            raise ValueError(f"Malformed or overlapping support component: {group}")
        result.add(tuple(sorted(group)))
        seen.update(group)
    return result


def select_mapping(review: dict) -> dict:
    """Freeze complete approved groups; reject contradictory audit metadata."""
    if not isinstance(review.get("pairs"), list) or not isinstance(review.get("summary"), dict):
        raise ValueError("Review must have pairs and summary")
    pairs, parents = {}, {}

    def find(node):
        parents.setdefault(node, node)
        while node != parents[node]:
            parents[node] = parents[parents[node]]
            node = parents[node]
        return node

    for pair in review["pairs"]:
        a, b, status = pair.get("subject_id"), pair.get("object_id"), pair.get("status")
        if not isinstance(a, str) or not isinstance(b, str) or not a or not b or a == b:
            raise ValueError(f"Invalid review pair identity: {pair}")
        if status not in STATUSES:
            raise ValueError(f"Unknown review status: {status}")
        key = tuple(sorted((a, b)))
        if key in pairs:
            raise ValueError(f"Duplicate or conflicting review pair: {key}")
        pairs[key] = pair
        if status == "merge_supported":
            if not pair.get("reason") or not pair.get("review_evidence") or not pair.get("review_file"):
                raise ValueError(f"Supported pair lacks review rationale or evidence: {key}")
            parents[find(b)] = find(a)
    grouped = defaultdict(list)
    for node in list(parents):
        grouped[find(node)].append(node)
    components = sorted(tuple(sorted(group)) for group in grouped.values() if len(group) > 1)
    declared = _component_set(review["summary"].get("supported_components"))
    if set(components) != declared:
        raise ValueError("Declared support components do not match reviewed supported pairs")

    mapping, groups, deferred = {}, [], []
    for component in components:
        missing = []
        decisions = []
        for key in itertools.combinations(component, 2):
            decision = pairs.get(key)
            status = decision.get("status") if decision else None
            if status == "keep_separate":
                raise ValueError(f"Supported component contradicts keep-separate decision: {key}")
            if status != "merge_supported":
                missing.append({"subject_id": key[0], "object_id": key[1],
                                "status": status or "missing_review"})
            else:
                decisions.append(decision)
        if missing:
            deferred.append({"member_ids": list(component), "blocking_pairs": missing,
                             "reason": "Whole component deferred: full pairwise identity review is incomplete."})
            continue
        # Prefer an existing iDISK ingredient identifier; no invented CUI equivalence.
        canonical = min(component, key=lambda node: (not node.startswith("IDISK2:DSI:"), node))
        groups.append({"canonical_id": canonical, "member_ids": list(component), "decisions": decisions})
        mapping.update({node: canonical for node in component})

    declared_incomplete = _component_set(review["summary"].get("components_requiring_full_pairwise_review", []))
    actual_incomplete = {tuple(group["member_ids"]) for group in deferred}
    if actual_incomplete != declared_incomplete:
        raise ValueError("Declared incomplete components do not match missing pairwise reviews")
    return {"schema_version": 1, "mapping": mapping, "groups": groups,
            "deferred_components": deferred,
            "policy": "Complete pairwise-reviewed identity only; prefer existing iDISK2 DSI IDs; no inferred relations."}


def validate_mapping(plan: dict, nodes: dict[str, dict[str, str]]) -> None:
    """Fail closed on missing, partial, type-conflicting or chained mappings."""
    expected = {}
    for group in plan["groups"]:
        canonical, members = group["canonical_id"], group["member_ids"]
        if canonical not in members or len(set(members)) != len(members):
            raise ValueError("Canonical identity is absent from or repeated in its group")
        if canonical not in nodes:
            raise ValueError(f"Missing mapped input node: {canonical}")
        for member in members:
            if member in expected:
                raise ValueError(f"Overlapping canonical groups: {member}")
            if member not in nodes:
                raise ValueError(f"Missing mapped input node: {member}")
            if nodes[member]["node_type"] != "SupplementIngredient":
                raise ValueError(f"Cannot canonicalize non-SupplementIngredient node: {member}")
            if nodes[member]["category"] != nodes[canonical]["category"]:
                raise ValueError(f"Conflicting category within group: {member}")
            expected[member] = canonical
    if plan["mapping"] != expected:
        raise ValueError("Partial or conflicting mapping does not match approved groups")
    if any(expected.get(target, target) != target for target in expected.values()):
        raise ValueError("Mapping is not idempotent")
    deferred_ids = {node for group in plan["deferred_components"] for node in group["member_ids"]}
    if deferred_ids.intersection(expected):
        raise ValueError("Deferred identity is included in mapping")


def transform_nodes(nodes: dict[str, dict[str, str]], mapping: dict[str, str]) -> dict[str, dict[str, str]]:
    """Keep canonical record identity/name and deterministically union node sources."""
    source_values = defaultdict(set)
    for node_id, node in nodes.items():
        canonical = mapping.get(node_id, node_id)
        if canonical not in nodes:
            raise ValueError(f"Canonical node is absent: {canonical}")
        source_values[canonical].update(value.strip() for value in node["source"].split("|") if value.strip())
    result = {}
    for node_id, node in nodes.items():
        if mapping.get(node_id, node_id) != node_id:
            continue
        result[node_id] = dict(node)
        if node_id in mapping:
            result[node_id]["source"] = "|".join(sorted(source_values[node_id]))
    return result


def transform_edge(edge: dict[str, str], mapping: dict[str, str]) -> dict[str, str]:
    result = dict(edge)
    for key in ("subject", "object"):
        result[key] = mapping.get(edge[key], edge[key])
    return result


def _bind_review_to_graph(review: dict, inputs: dict) -> None:
    """The reviewed artifact must explicitly fingerprint these input graph tables."""
    protected = review["summary"].get("protected_inputs_sha256")
    if not isinstance(protected, dict):
        raise ValueError("Review lacks protected graph input fingerprints")
    for key, basename in (("graph_nodes", "cih_kg_nodes.tsv"), ("graph_edges", "cih_kg_edges.tsv")):
        fingerprints = {digest for name, digest in protected.items()
                        if name.replace("\\", "/").split("/")[-1] == basename}
        if fingerprints != {inputs[key]["sha256"]}:
            raise ValueError(f"Input {basename} does not match the reviewed graph fingerprint")


def _assemble_stage(graph: Path, review_path: Path, stage: Path) -> dict:
    input_paths = {"graph_nodes": graph / "cih_kg_nodes.tsv", "graph_edges": graph / "cih_kg_edges.tsv",
                   "review": review_path}
    inputs = {key: {"path": str(path), "sha256": sha256(path)} for key, path in input_paths.items()}
    review = json.loads(review_path.read_text(encoding="utf-8-sig"))
    _bind_review_to_graph(review, inputs)
    nodes = load_nodes(input_paths["graph_nodes"])
    for pair in review["pairs"]:
        for key in ("subject_id", "object_id"):
            if pair.get(key) not in nodes:
                raise ValueError(f"Reviewed candidate is absent from input graph: {pair.get(key)}")
    plan = select_mapping(review)
    validate_mapping(plan, nodes)
    canonical_nodes = transform_nodes(nodes, plan["mapping"])
    if transform_nodes(canonical_nodes, plan["mapping"]) != canonical_nodes:
        raise ValueError("Node canonicalization is not idempotent")
    merged_nodes = sum(a != b for a, b in plan["mapping"].items())
    if len(nodes) - len(canonical_nodes) != merged_nodes:
        raise ValueError("Unexpected node loss")

    stage.mkdir()
    shutil.copyfile(input_paths["graph_nodes"], stage / "original_nodes.tsv")
    write_json(stage / "supplement_canonical_mapping.json", plan)
    with (stage / "supplement_canonical_mapping.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(["original_id", "canonical_id"])
        writer.writerows(sorted(plan["mapping"].items()))
    with (stage / "cih_kg_nodes.tsv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=NODE_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(canonical_nodes.values())

    relation_counts, source_counts, tier_counts = Counter(), Counter(), Counter()
    original_triples, canonical_triples = set(), set()
    edge_count = changed_edges = changed_endpoints = 0
    with (stage / "cih_kg_edges.tsv").open("w", encoding="utf-8", newline="") as stream, \
            (stage / "changed_edges.jsonl").open("w", encoding="utf-8", newline="") as audit:
        writer = csv.DictWriter(stream, fieldnames=EDGE_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for edge_count, edge in enumerate(read_rows(input_paths["graph_edges"], EDGE_COLUMNS), 1):
            if edge["subject"] not in nodes or edge["object"] not in nodes:
                raise ValueError(f"Unresolved input endpoint at edge record {edge_count}")
            mapped = transform_edge(edge, plan["mapping"])
            if mapped["subject"] not in canonical_nodes or mapped["object"] not in canonical_nodes:
                raise ValueError(f"Unresolved canonical endpoint at edge record {edge_count}")
            if transform_edge(mapped, plan["mapping"]) != mapped:
                raise ValueError("Edge canonicalization is not idempotent")
            writer.writerow(mapped)
            if mapped != edge:
                changed_edges += 1
                changed_endpoints += sum(edge[key] != mapped[key] for key in ("subject", "object"))
                audit.write(json.dumps({"input_record_number": edge_count, "original": edge,
                                        "canonical": mapped}, ensure_ascii=False) + "\n")
            original_triples.add(tuple(edge[key] for key in ("subject", "relation", "object")))
            canonical_triples.add(tuple(mapped[key] for key in ("subject", "relation", "object")))
            relation_counts[edge["relation"]] += 1
            source_counts[edge["source"]] += 1
            tier_counts[edge["evidence_tier"]] += 1

    # Independently re-read the written artifacts before publication. This checks
    # row order and all non-endpoint fields rather than relying only on counters.
    sentinel = object()
    for original, actual in itertools.zip_longest(read_rows(input_paths["graph_edges"], EDGE_COLUMNS),
                                                 read_rows(stage / "cih_kg_edges.tsv", EDGE_COLUMNS),
                                                 fillvalue=sentinel):
        if original is sentinel or actual is sentinel or transform_edge(original, plan["mapping"]) != actual:
            raise ValueError("Written edge records are not the exact ordered endpoint-only transformation")
    if load_nodes(stage / "cih_kg_nodes.tsv") != canonical_nodes:
        raise ValueError("Written node records differ from validated canonical nodes")
    if sha256(stage / "original_nodes.tsv") != inputs["graph_nodes"]["sha256"]:
        raise ValueError("Original node audit copy differs from the input")
    for key, path in input_paths.items():
        if sha256(path) != inputs[key]["sha256"]:
            raise ValueError(f"Input changed during canonicalization: {path}")

    common_counts = {"edge_records": edge_count, "relation_counts": dict(sorted(relation_counts.items())),
                     "source_counts": dict(sorted(source_counts.items())), "evidence_classes": dict(sorted(tier_counts.items()))}
    before = dict(common_counts, nodes=len(nodes), unique_native_triples=len(original_triples),
                  node_types=dict(sorted(Counter(node["node_type"] for node in nodes.values()).items())))
    after = dict(common_counts, nodes=len(canonical_nodes), unique_native_triples=len(canonical_triples),
                 node_types=dict(sorted(Counter(node["node_type"] for node in canonical_nodes.values()).items())))
    outputs = {path.name: {"sha256": sha256(path), "bytes": path.stat().st_size}
               for path in sorted(stage.iterdir())}
    report = {
        "schema_version": 1,
        "scope": "Reviewed SupplementIngredient identity canonicalization only; no relation inference or record deletion.",
        "inputs": inputs, "outputs": outputs, "before": before, "after": after,
        "changes": {"mapping_groups": len(plan["groups"]), "mapped_original_nodes": len(plan["mapping"]),
                    "merged_nodes": merged_nodes, "changed_edge_records": changed_edges,
                    "changed_endpoints": changed_endpoints,
                    "unique_triples_coalesced": len(original_triples) - len(canonical_triples)},
        "deferred_components": plan["deferred_components"],
        "validation": {"reviewed_input_hashes_match": True, "inputs_unchanged": True,
                       "complete_pairwise_approval_required": True, "keep_separate_decisions_respected": True,
                       "unreviewed_pairs_not_merged": True, "unique_node_ids": True, "resolved_endpoints": True,
                       "node_types_preserved": True, "original_node_records_preserved": True,
                       "all_edge_records_preserved_in_order": True, "non_endpoint_edge_fields_unchanged": True,
                       "mapping_and_projection_idempotent": True, "no_semantic_edges_added": True},
        "evaluation_status": "Graph changed: existing evaluation metrics are not results for this graph. Regenerate deduplicated native triples and rerun the unchanged evaluation protocol.",
    }
    write_json(stage / "canonicalization_report.json", report)
    return report


def canonicalize(graph: Path, review: Path, out: Path) -> dict:
    """Publish a validated new directory atomically; never overwrite any input."""
    graph, review, out = graph.resolve(), review.resolve(), out.resolve()
    if not graph.is_dir() or not review.is_file():
        raise ValueError("Input graph directory and review file must exist")
    if out == graph or graph in out.parents or out in graph.parents or out == review or out in review.parents:
        raise ValueError("Choose an output outside all input locations")
    if out.exists():
        raise FileExistsError("Output already exists; choose a new directory")
    out.parent.mkdir(parents=True, exist_ok=True)
    # A sibling lock prevents concurrent invocations from racing to publish.
    lock = out.with_name(out.name + ".canonicalization.lock")
    lock_stream = lock.open("x", encoding="utf-8")
    try:
        with lock_stream:
            if out.exists():
                raise FileExistsError("Output appeared before publication")
            with tempfile.TemporaryDirectory(prefix=".supplement-canonicalization-", dir=out.parent) as temporary:
                stage = Path(temporary) / "graph"
                report = _assemble_stage(graph, review, stage)
                if out.exists():
                    raise FileExistsError("Output appeared before publication")
                stage.rename(out)
        return report
    finally:
        # Only remove the lock this invocation created, after its handle closes.
        lock.unlink()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--graph", type=Path, default=Path("output/cih-base-with-tarkg"))
    parser.add_argument("--review", type=Path,
                        default=Path("output/supplement-identity-audit-20260923/reviewed_candidates.json"))
    parser.add_argument("--out", type=Path, default=Path("output/cih-base-supplement-canonical"))
    args = parser.parse_args()
    report = canonicalize(args.graph, args.review, args.out)
    print(json.dumps({key: report[key] for key in ("before", "after", "changes", "validation")}, indent=2))


if __name__ == "__main__":
    main()
