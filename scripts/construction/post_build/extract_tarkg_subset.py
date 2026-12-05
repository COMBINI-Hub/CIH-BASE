"""Extract explicitly recorded TarKG formula/material/constituent composition.

The output is an additive layer against an existing CIH-BASE node table. It does
not rebuild, overwrite, or reinterpret the evaluated graph. Only exact complete
standard InChI matches to existing ChEBI entities are canonicalized. Source
identifiers are retained where chemical identities cannot be resolved uniquely.

Cached composition CSVs from tarkg/audit may replace the full edge exports via
--edges and --edge-mappings; the same semantic filters apply in either case.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import tempfile
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

csv.field_size_limit(10**8)
NODE_COLUMNS = ["id", "name", "category", "node_type", "source"]
EDGE_COLUMNS = ["subject", "predicate", "relation", "object", "source", "pubmed_ids", "evidence_tier"]
PROVENANCE_COLUMNS = EDGE_COLUMNS + [
    "tarkg_edge_index", "tarkg_subject", "tarkg_object", "tarkg_relation",
    "upstream_subject", "upstream_subject_type", "upstream_relation", "upstream_object",
    "upstream_object_type", "upstream_db_source", "upstream_kg", "upstream_kg_index",
    "upstream_change", "subject_mapping", "object_mapping",
]
MAPPING_COLUMNS = ["tarkg_id", "tarkg_type", "cih_id", "mapping_method", "name",
                   "catalog_rows", "standard_inchi_count", "standard_inchi",
                   "canonical_candidates", "source_identifiers", "identity_warning"]
COMPOSITION = {
    ("TCM_Prescription", "includes", "TCM_CMM"): "Herbal_formula_has_medicinal_material",
    ("TCM_CMM", "includes", "Compound"): "Medicinal_material_has_constituent",
}
TYPES = {
    "TCM_Prescription": ("FORMULA", "HerbalFormula", "biolink:NamedThing"),
    "TCM_CMM": ("CMM", "MedicinalMaterial", "biolink:NamedThing"),
    "Compound": ("COMPOUND", "Chemical", "biolink:ChemicalEntity"),
}
RDF = "{http://www.w3.org/1999/02/22-rdf-syntax-ns#}"
OWL_CLASS = "{http://www.w3.org/2002/07/owl#}Class"
CHEBI_PREFIX = "http://purl.obolibrary.org/obo/CHEBI_"


def csv_rows(path: Path, delimiter=","):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter=delimiter)
        for number, row in enumerate(reader, 2):
            if None in row or any(value is None for value in row.values()):
                raise ValueError(f"{path}:{number}: malformed CSV record")
            yield row


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(2**20), b""):
            digest.update(block)
    return digest.hexdigest()


def plain(value):
    return " ".join((value or "").split())


def composition_key(row):
    return row["node1_type"], row["relation"], row["node2_type"]


def read_composition_edges(path):
    selected = {}
    counts = Counter()
    for row in csv_rows(path):
        counts["input_rows"] += 1
        key = composition_key(row)
        if key not in COMPOSITION:
            continue
        index = row["index"]
        if not index or not row["node1"] or not row["node2"]:
            raise ValueError("Blank composition edge identifier or endpoint")
        if index in selected:
            raise ValueError(f"Duplicate canonical TarKG edge index: {index}")
        selected[index] = row
        counts["selected_rows"] += 1
        counts[COMPOSITION[key]] += 1
    if not selected:
        raise ValueError("No permitted composition edges found")
    return selected, counts


def load_baseline(path):
    baseline = {}
    for row in csv_rows(path, "\t"):
        if row["id"] in baseline:
            raise ValueError(f"Duplicate baseline node ID: {row['id']}")
        baseline[row["id"]] = {key: row[key] for key in NODE_COLUMNS}
    return baseline


def load_selected_catalogs(raw, selected):
    requested = defaultdict(set)
    for row in selected.values():
        requested[row["node1_type"]].add(row["node1"])
        requested[row["node2_type"]].add(row["node2"])
    catalogs = defaultdict(list)
    files = {"TCM_CMM": "TCM_CMM_nodes.csv", "TCM_Prescription": "TCM_Prescription_nodes.csv",
             "Compound": "Compound_nodes.csv"}
    for kind, filename in files.items():
        for row in csv_rows(raw / filename):
            uid = row["unify_id"]
            if uid in requested[kind]:
                if row["kind"] != kind:
                    raise ValueError(f"Wrong kind in {filename}: {uid}")
                # Keep only fields needed for identity/provenance, not long text.
                keep = ["unify_id", "kind", "name", "dbid", "db_source", "std_inchi", "stru", "kgid",
                        "中文名称", "PinYin", "Latin", "type", "kg", "kg_index"]
                catalogs[(kind, uid)].append({key: row.get(key, "") for key in keep})
    missing = sorted((kind, uid) for kind, ids in requested.items() for uid in ids
                     if (kind, uid) not in catalogs)
    if missing:
        raise ValueError(f"Missing composition endpoints in typed catalogs: {missing[:20]} ({len(missing)} total)")
    return catalogs


def quarantine_identity_conflicts(catalogs, selected):
    """Contradictory preferred material names or compound structures need review."""
    conflicts = {}
    for (kind, uid), records in catalogs.items():
        if kind == "TCM_CMM":
            identities = {plain(row.get("中文名称", "")) for row in records if plain(row.get("中文名称", ""))}
        elif kind == "Compound":
            identities = {row.get("std_inchi", "").strip() for row in records if row.get("std_inchi", "").strip()}
        else:
            continue
        if len(identities) > 1:
            conflicts[(kind, uid)] = records
    kept, excluded = {}, []
    for index, row in selected.items():
        endpoints = {(row["node1_type"], row["node1"]), (row["node2_type"], row["node2"])}
        if endpoints & conflicts.keys():
            excluded.append(row)
        else:
            kept[index] = row
    linked = {(row[f"node{side}_type"], row[f"node{side}"]) for row in kept.values() for side in [1, 2]}
    catalogs = {key: value for key, value in catalogs.items() if key in linked}
    return catalogs, kept, conflicts, excluded


def load_existing_chebi_structures(path, baseline):
    """Complete InChI, including stereochemical/isotopic layers; no partial keys."""
    wanted = {uid for uid, row in baseline.items()
              if uid.startswith(CHEBI_PREFIX) and row["node_type"] == "Chemical"}
    by_structure = defaultdict(set)
    by_id = defaultdict(set)
    for _event, element in ET.iterparse(path, events=("end",)):
        if element.tag != OWL_CLASS:
            continue
        uid = element.get(RDF + "about", "")
        if uid in wanted:
            for child in element:
                if child.tag.rsplit("}", 1)[-1] in {"inchi_string", "inchi"}:
                    structure = (child.text or "").strip()
                    if structure.startswith("InChI=1S/"):
                        by_structure[structure].add(uid)
                        by_id[uid].add(structure)
        element.clear()
    # A baseline identifier carrying multiple full structures is not a safe target.
    ambiguous = {uid for uid, structures in by_id.items() if len(structures) != 1}
    for ids in by_structure.values():
        ids.difference_update(ambiguous)
    return by_structure, {"baseline_chebi_nodes": len(wanted),
                           "baseline_chebi_with_standard_inchi": len(by_id),
                           "baseline_chebi_with_conflicting_inchi": len(ambiguous)}


def resolve_compound(uid, records, structure_map, baseline):
    structures = {row.get("std_inchi", "").strip() for row in records if row.get("std_inchi", "").strip()}
    source_ids = sorted({row.get("db_source", "") + ":" + row.get("dbid", "")
                         for row in records if row.get("dbid", "")})
    result = {"cih_id": f"TARKG:COMPOUND:{uid}", "mapping_method": "source_identifier",
              "standard_inchi_count": len(structures),
              "standard_inchi": "|".join(sorted(structures)), "canonical_candidates": "",
              "source_identifiers": "|".join(source_ids), "identity_warning": ""}
    if len(structures) > 1:
        result["identity_warning"] = "conflicting_standard_inchi_in_source_catalog"
        return result
    if not structures or not next(iter(structures)).startswith("InChI=1S/"):
        result["identity_warning"] = "missing_or_nonstandard_inchi"
        return result
    candidates = set(structure_map.get(next(iter(structures)), ()))
    result["canonical_candidates"] = "|".join(sorted(candidates))
    # A direct ChEBI alias contradicting the structural mapping prevents merging.
    direct_chebi = {CHEBI_PREFIX + row["dbid"].replace("CHEBI:", "").replace("CHEBI_", "")
                    for row in records if row.get("db_source", "").upper() == "CHEBI"}
    direct_existing = direct_chebi & baseline.keys()
    if direct_existing and candidates != direct_existing:
        result["identity_warning"] = "chebi_cross_reference_structure_disagreement"
    elif len(candidates) == 1:
        result["cih_id"] = next(iter(candidates))
        result["mapping_method"] = "exact_full_standard_inchi"
    elif len(candidates) > 1:
        result["identity_warning"] = "multiple_baseline_nodes_with_same_full_inchi"
    return result


def map_entities(catalogs, structure_map, baseline):
    mappings, nodes, details = {}, {}, []
    counts = Counter()
    for (kind, uid), records in sorted(catalogs.items()):
        prefix, node_type, category = TYPES[kind]
        names = sorted({plain(row.get("name", "")) for row in records if plain(row.get("name", ""))})
        chinese_names = sorted({plain(row.get("中文名称", "")) for row in records if plain(row.get("中文名称", ""))})
        name = (names or chinese_names or [uid])[0]
        if kind == "Compound":
            mapping = resolve_compound(uid, records, structure_map, baseline)
        else:
            mapping = {"cih_id": f"TARKG:{prefix}:{uid}", "mapping_method": "source_identifier",
                       "standard_inchi_count": 0, "standard_inchi": "", "canonical_candidates": "",
                       "source_identifiers": "|".join(sorted({row["dbid"] for row in records})),
                       "identity_warning": ""}
        mapping.update(tarkg_id=uid, tarkg_type=kind, name=name, catalog_rows=len(records))
        mappings[(kind, uid)] = mapping
        nid = mapping["cih_id"]
        if nid in baseline:
            node = baseline[nid].copy()
        else:
            node = dict(id=nid, name=name, category=category, node_type=node_type, source="TarKG")
        if nid in nodes and nodes[nid] != node:
            raise ValueError(f"Conflicting output metadata for {nid}")
        nodes[nid] = node
        details.append(mapping)
        counts[f"{kind}:{mapping['mapping_method']}"] += 1
        if mapping["identity_warning"]:
            counts["warning:" + mapping["identity_warning"]] += 1
    return mappings, nodes, details, counts


def edge_record(canonical, mappings):
    key = composition_key(canonical)
    left = mappings[(canonical["node1_type"], canonical["node1"])]
    right = mappings[(canonical["node2_type"], canonical["node2"])]
    return {"subject": left["cih_id"], "predicate": "biolink:has_part", "relation": COMPOSITION[key],
            "object": right["cih_id"], "source": "TarKG", "pubmed_ids": "", "evidence_tier": "composition"}


def write_table(path, columns, records):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in records:
            writer.writerow({key: row.get(key, "") for key in columns})


def validate_provenance_endpoints(row, edge, catalogs):
    """Validate cached canonical fields plus raw, potentially InChI-based aliases."""
    for side in [1, 2]:
        field = f"node{side}"
        kind = edge[field + "_type"]
        uid = edge[field]
        if row[field + "_type"] != kind:
            raise ValueError(f"Composition mapping endpoint type disagrees on edge {edge['index']}")
        for suffix in ["", "_type"]:
            cached = "canonical_" + field + suffix
            if cached in row and row[cached] != edge[field + suffix]:
                raise ValueError(f"Cached canonical mapping disagrees on edge {edge['index']}")
        aliases = {uid}
        for record in catalogs[(kind, uid)]:
            for alias_key in ["std_inchi", "stru", "dbid", "kgid"]:
                if record.get(alias_key):
                    aliases.add(record[alias_key].strip())
        if row[field].strip() not in aliases:
            raise ValueError(f"Unverified source endpoint alias on edge {edge['index']}: {row[field]!r}")
    if "canonical_relation" in row and row["canonical_relation"] != edge["relation"]:
        raise ValueError(f"Cached canonical relation disagrees on edge {edge['index']}")


def write_provenance(path, canonical, mappings, catalogs, mapping_path):
    covered, counts = set(), Counter()
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=PROVENANCE_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in csv_rows(mapping_path):
            index = row["index"]
            if index not in canonical:
                continue
            edge = canonical[index]
            validate_provenance_endpoints(row, edge, catalogs)
            if row["relation"] != "includes":
                raise ValueError(f"Unexpected upstream composition predicate {row['relation']!r} on {index}")
            output = edge_record(edge, mappings)
            output.update(tarkg_edge_index=index, tarkg_subject=edge["node1"], tarkg_object=edge["node2"],
                          tarkg_relation=edge["relation"], upstream_subject=row["node1"],
                          upstream_subject_type=row["node1_type"], upstream_relation=row["relation"],
                          upstream_object=row["node2"], upstream_object_type=row["node2_type"],
                          upstream_db_source=row.get("db_source", ""), upstream_kg=row.get("kg", ""),
                          upstream_kg_index=row.get("kg_index", ""), upstream_change=row.get("change", ""),
                          subject_mapping=mappings[(edge["node1_type"], edge["node1"])]["mapping_method"],
                          object_mapping=mappings[(edge["node2_type"], edge["node2"])]["mapping_method"])
            writer.writerow(output)
            covered.add(index)
            counts["rows"] += 1
            counts["db_source:" + row.get("db_source", "")] += 1
            counts["kg:" + row.get("kg", "")] += 1
    missing = set(canonical) - covered
    if missing:
        raise ValueError(f"{len(missing)} selected composition edges have no source mapping")
    counts["canonical_edges_with_provenance"] = len(covered)
    return counts


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, default=Path("tarkg"))
    parser.add_argument("--baseline-nodes", type=Path, default=Path("CIH-KG-v1.0/cih_kg_nodes.tsv"))
    parser.add_argument("--chebi-owl", type=Path, default=Path("chebi/chebi.owl"))
    parser.add_argument("--edges", type=Path)
    parser.add_argument("--edge-mappings", type=Path)
    parser.add_argument("--out", type=Path, default=Path("tarkg/integration"))
    args = parser.parse_args(argv)
    args.edges = args.edges or args.raw / "TarKG_edges.csv"
    args.edge_mappings = args.edge_mappings or args.raw / "TarKG_edges_mapping.csv"
    if args.out.exists():
        raise ValueError(f"Output directory already exists: {args.out}; choose a new directory")
    baseline = load_baseline(args.baseline_nodes)
    selected, edge_counts = read_composition_edges(args.edges)
    print(f"Selected {len(selected):,} composition records", flush=True)
    catalogs = load_selected_catalogs(args.raw, selected)
    catalogs, selected, identity_conflicts, quarantined_edges = quarantine_identity_conflicts(catalogs, selected)
    structures, structure_stats = load_existing_chebi_structures(args.chebi_owl, baseline)
    mappings, nodes, mapping_rows, mapping_counts = map_entities(catalogs, structures, baseline)
    edge_set = {tuple(edge_record(row, mappings)[key] for key in EDGE_COLUMNS) for row in selected.values()}
    edges = [dict(zip(EDGE_COLUMNS, row)) for row in sorted(edge_set)]
    linked = {row[key] for row in edges for key in ["subject", "object"]}
    if linked != nodes.keys():
        raise ValueError("Layer has missing or disconnected node records")
    if any(row["subject"] == row["object"] for row in edges):
        raise ValueError("Composition self-loop after canonicalization")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    temporary = tempfile.TemporaryDirectory(prefix="tarkg-layer-", dir=args.out.parent)
    staging = Path(temporary.name) / "layer"
    staging.mkdir()
    try:
        provenance_counts = write_provenance(staging / "provenance.tsv", selected, mappings, catalogs, args.edge_mappings)
        write_table(staging / "nodes.tsv", NODE_COLUMNS, [nodes[key] for key in sorted(nodes)])
        write_table(staging / "edges.tsv", EDGE_COLUMNS, edges)
        write_table(staging / "node_mapping.tsv", MAPPING_COLUMNS, mapping_rows)
        write_table(staging / "quarantined_edges.tsv", ["index", "node1", "node1_type", "relation", "node2", "node2_type"], quarantined_edges)
        report = finish_report(args, staging, baseline, nodes, selected, edges, edge_counts,
                               structure_stats, identity_conflicts, quarantined_edges, mapping_counts, provenance_counts)
        staging.rename(args.out)
    finally:
        temporary.cleanup()
    print(json.dumps({key: report[key] for key in ["layer_nodes", "layer_edges", "new_nodes", "shared_baseline_nodes",
                                                 "node_types", "relations", "mapping_counts", "quarantined_edges"]}, ensure_ascii=False, indent=2))
    return 0


def finish_report(args, staging, baseline, nodes, selected, edges, edge_counts,
                  structure_stats, identity_conflicts, quarantined_edges, mapping_counts, provenance_counts):
    counts = Counter(row["node_type"] for row in nodes.values())
    shared = set(nodes) & baseline.keys()
    report = {
        "scope": "Explicit formula-to-medicinal-material and medicinal-material-to-constituent composition only",
        "excluded_claims": ["inferred herb/formula targets", "inferred herb/formula disease associations",
                            "background biomedical graph", "symptom/syndrome indication relations"],
        "node_type_semantics": {"HerbalFormula": "Chinese medicinal prescription",
                                "MedicinalMaterial": "Medicinal material/crude drug, including plant, animal, fungus and mineral origins",
                                "Chemical": "Chemical constituent; composition does not assert therapeutic activity"},
        "mapping_policy": "Exact full standard InChI to one existing ChEBI node; retain source IDs for unmatched/conflicting identities. No name-only merging.",
        "baseline_nodes": len(baseline), "layer_nodes": len(nodes), "layer_edges": len(edges),
        "new_nodes": len(nodes) - len(shared), "shared_baseline_nodes": len(shared),
        "shared_baseline_node_types": dict(Counter(baseline[uid]["node_type"] for uid in shared)),
        "node_types": dict(counts), "relations": dict(Counter(row["relation"] for row in edges)),
        "edge_selection": dict(edge_counts), "chemical_structure_reference": structure_stats,
        "quarantined_identity_conflicts": [{"tarkg_type": key[0], "tarkg_id": key[1], "records": value}
                                          for key, value in identity_conflicts.items()],
        "quarantined_edges": len(quarantined_edges),
        "mapping_counts": dict(mapping_counts), "provenance_counts": dict(provenance_counts),
        "canonicalization_collapsed_edge_records": len(selected) - len(edges),
        "edges_touching_baseline": sum(row["subject"] in baseline or row["object"] in baseline for row in edges),
        "validations": {"dangling_endpoints": 0, "isolated_nodes": 0, "duplicate_layer_edge_records": 0,
                        "baseline_node_metadata_unchanged": all(nodes[uid] == baseline[uid] for uid in shared),
                        "composition_only": all(row["evidence_tier"] == "composition" for row in edges)},
        "inputs": {}, "outputs": {},
    }
    inputs = [args.baseline_nodes, args.edges, args.edge_mappings, args.chebi_owl] + [
        args.raw / name for name in ["TCM_CMM_nodes.csv", "TCM_Prescription_nodes.csv", "Compound_nodes.csv"]]
    for path in inputs:
        report["inputs"][str(path.resolve())] = {"bytes": path.stat().st_size, "sha256": sha256(path)}
    for name in ["nodes.tsv", "edges.tsv", "node_mapping.tsv", "provenance.tsv", "quarantined_edges.tsv"]:
        path = staging / name
        report["outputs"][name] = {"bytes": path.stat().st_size, "sha256": sha256(path)}
    (staging / "integration_report.json").write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return report


if __name__ == "__main__":
    raise SystemExit(main())
