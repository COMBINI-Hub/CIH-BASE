"""Assemble a validated TarKG composition layer with an existing CIH-BASE graph.

The evaluated input graph is read only. This additive assembly writes a separate
graph and records exact input hashes; existing evaluation results therefore remain
attributable to their original graph rather than to the enlarged assembly.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import tempfile
from collections import Counter
from pathlib import Path

NODE_COLUMNS = ["id", "name", "category", "node_type", "source"]
EDGE_COLUMNS = ["subject", "predicate", "relation", "object", "source", "pubmed_ids", "evidence_tier"]
COMPOSITION_RULES = {
    "Herbal_formula_has_medicinal_material": ("HerbalFormula", "MedicinalMaterial"),
    "Medicinal_material_has_constituent": ("MedicinalMaterial", "Chemical"),
}
csv.field_size_limit(10**7)


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def rows(path: Path, required: list[str]):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        if reader.fieldnames != required:
            raise ValueError(f"Unexpected columns in {path}: {reader.fieldnames}")
        for line, row in enumerate(reader, 2):
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"Malformed row {line} in {path}")
            yield row


def load_nodes(path: Path) -> dict[str, dict[str, str]]:
    nodes = {}
    for row in rows(path, NODE_COLUMNS):
        if not row["id"].strip() or not row["name"].strip() or not row["node_type"].strip():
            raise ValueError(f"Missing required node identity in {path}")
        if row["id"] in nodes:
            raise ValueError(f"Duplicate node ID in {path}: {row['id']}")
        nodes[row["id"]] = row
    return nodes


def validate_composition(edge, nodes):
    relation = edge["relation"]
    if relation not in COMPOSITION_RULES:
        raise ValueError(f"Unapproved TarKG relation: {relation}")
    expected = COMPOSITION_RULES[relation]
    actual = tuple(nodes[edge[key]]["node_type"] for key in ("subject", "object"))
    if actual != expected:
        raise ValueError(f"Wrong endpoint types for {relation}: {actual}")
    if edge["predicate"] != "biolink:has_part" or edge["evidence_tier"] != "composition":
        raise ValueError(f"Composition semantics changed: {edge}")
    if "TarKG" not in edge["source"]:
        raise ValueError("TarKG attribution missing")


def _assemble_staged(base: Path, layer: Path, out: Path) -> dict:
    base, layer, out = base.resolve(), layer.resolve(), out.resolve()
    if out == base or out == layer or base in out.parents or layer in out.parents:
        raise ValueError("Choose a separate output directory outside both input directories")
    targets = [out / name for name in ("cih_kg_nodes.tsv", "cih_kg_edges.tsv", "integration_report.json")]
    if any(path.exists() for path in targets):
        raise FileExistsError("Output already exists; choose a new output directory")
    inputs = {
        "base_nodes": base / "cih_kg_nodes.tsv", "base_edges": base / "cih_kg_edges.tsv",
        "layer_nodes": layer / "nodes.tsv", "layer_edges": layer / "edges.tsv",
    }
    nodes = load_nodes(inputs["base_nodes"])
    baseline_ids = set(nodes)
    layer_nodes = load_nodes(inputs["layer_nodes"])
    for node_id, node in layer_nodes.items():
        if node_id in nodes:
            if (node["node_type"], node["category"]) != (nodes[node_id]["node_type"], nodes[node_id]["category"]):
                raise ValueError(f"Node type/category collision for {node_id}")
        else:
            nodes[node_id] = node

    layer_edges = list(rows(inputs["layer_edges"], EDGE_COLUMNS))
    layer_triples, layer_used, connected_baseline = set(), set(), set()
    parents = {}

    def find(item):
        parents.setdefault(item, item)
        while parents[item] != item:
            parents[item] = parents[parents[item]]
            item = parents[item]
        return item

    for edge in layer_edges:
        if edge["subject"] not in nodes or edge["object"] not in nodes:
            raise ValueError(f"Unresolved TarKG endpoint: {edge}")
        validate_composition(edge, nodes)
        triple = tuple(edge[key] for key in ("subject", "relation", "object"))
        if triple in layer_triples:
            raise ValueError(f"Duplicate TarKG assertion: {triple}")
        layer_triples.add(triple)
        for key in ("subject", "object"):
            layer_used.add(edge[key])
            if edge[key] in baseline_ids:
                connected_baseline.add(edge[key])
        parents[find(edge["subject"])] = find(edge["object"])
    unused_new = (set(layer_nodes) - baseline_ids) - layer_used
    if unused_new:
        raise ValueError(f"TarKG layer has {len(unused_new)} unconnected new nodes")
    if not connected_baseline:
        raise ValueError("TarKG layer has no shared entity with the existing graph")

    out.mkdir(parents=True, exist_ok=True)
    relation_counts, source_counts, tier_counts = Counter(), Counter(), Counter()
    unique_triples, baseline_count, canonical_overlap = set(), 0, 0
    with targets[1].open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=EDGE_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for edge in rows(inputs["base_edges"], EDGE_COLUMNS):
            if edge["subject"] not in baseline_ids or edge["object"] not in baseline_ids:
                raise ValueError("The supplied baseline itself has an unresolved endpoint")
            writer.writerow(edge)
            baseline_count += 1
            relation_counts[edge["relation"]] += 1
            source_counts[edge["source"]] += 1
            tier_counts[edge["evidence_tier"]] += 1
            unique_triples.add(tuple(edge[key] for key in ("subject", "relation", "object")))
        baseline_unique = len(unique_triples)
        for edge in layer_edges:
            triple = tuple(edge[key] for key in ("subject", "relation", "object"))
            canonical_overlap += triple in unique_triples
            unique_triples.add(triple)
            writer.writerow(edge)
            relation_counts[edge["relation"]] += 1
            source_counts[edge["source"]] += 1
            tier_counts[edge["evidence_tier"]] += 1
    with targets[0].open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=NODE_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for node in nodes.values():
            writer.writerow(node)

    anchored = {find(node_id) for node_id in connected_baseline}
    roots = {find(node_id) for node_id in layer_used}
    new_ids = set(nodes) - baseline_ids
    report = {
        "scope": "TarKG explicit composition only; no path-expanded target or disease edges",
        "baseline": {"nodes": len(baseline_ids), "edge_records": baseline_count, "unique_triples": baseline_unique},
        "tarkg": {
            "node_records": len(layer_nodes), "new_nodes": len(new_ids), "edge_records": len(layer_edges),
            "relations": dict(Counter(edge["relation"] for edge in layer_edges)),
            "shared_existing_endpoints": len(connected_baseline),
            "same_native_triples_as_baseline": canonical_overlap,
            "components": len(roots), "components_with_existing_entity": len(anchored),
            "new_nodes_connected_to_existing_entity": sum(find(node_id) in anchored for node_id in new_ids),
        },
        "combined": {
            "nodes": len(nodes), "edge_records": baseline_count + len(layer_edges),
            "unique_triples": len(unique_triples), "node_types": dict(Counter(n["node_type"] for n in nodes.values())),
            "relation_counts": dict(relation_counts), "source_counts": dict(source_counts), "evidence_classes": dict(tier_counts),
        },
        "validation": {"unique_node_ids": True, "resolved_endpoints": True, "new_relation_endpoint_types_valid": True,
                       "baseline_records_preserved": True, "no_new_isolated_nodes": True},
        "evaluation_status": "Existing embedding and registry results apply to the unchanged input graph; the TarKG extension has structural validation only.",
        "inputs": {key: {"path": str(path), "sha256": sha256(path)} for key, path in inputs.items()},
        "outputs": {path.name: {"sha256": sha256(path), "bytes": path.stat().st_size} for path in targets[:2]},
    }
    targets[2].write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return report


def assemble(base: Path, layer: Path, out: Path) -> dict:
    base, layer, out = base.resolve(), layer.resolve(), out.resolve()
    if out == base or out == layer or base in out.parents or layer in out.parents:
        raise ValueError("Choose a separate output directory outside both input directories")
    if out.exists():
        raise FileExistsError("Output already exists; choose a new output directory")
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".tarkg-assembly-", dir=out.parent) as temporary:
        stage = Path(temporary) / "graph"
        report = _assemble_staged(base, layer, stage)
        stage.rename(out)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=Path("CIH-KG-v1.0"))
    parser.add_argument("--layer", type=Path, default=Path("tarkg/integration"))
    parser.add_argument("--out", type=Path, default=Path("output/cih-base-with-tarkg"))
    args = parser.parse_args()
    report = assemble(args.base, args.layer, args.out)
    print(json.dumps({key: report[key] for key in ("baseline", "tarkg", "combined", "validation")}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
