"""Add the SuppKG edges that the 2026-11-20 source fixes recover to the reviewed graph.

Two kinds of edge qualify, and each is checked against its basis before it is added:

* Supplement_disease_association: edges the pre-fix extraction lost only because a
  disease name matched both a padded and an unpadded ID of one MeSH concept (per the
  reviewed padded-MeSH mapping), making the name ambiguous.
* Supplement_organism_association: edges the unchanged extraction rules produce from
  the NCBI subset table the graph already uses. The old intermediate file predated that
  table, so it lacked them.

The pre-fix outputs in _pre_mesh_fix_backup/ are compared with the current ones. An
added edge that fails its basis check stops the run. An edge with an endpoint that is
not already a graph node (after the supplement-canonical and reviewed-changeset ID
mappings) is NOT added. Adding it would create a supplement node that never went
through the supplement identity review, and several such concepts share a UMLS CUI
with an existing iDISK 2.0 ingredient. These edges are listed in the report as pending
identity review. The output goes to a new directory; the input graph is not modified.
"""
import argparse
import collections
import csv
import hashlib
import json
import shutil
from collections import defaultdict
from pathlib import Path

import extract_suppkg_subset as sx

REPO = Path(__file__).resolve().parent
BACKUP = REPO / "_pre_mesh_fix_backup"
MESH_MAPPING = REPO / "artifacts/cih-base-mesh-only-20261030/audit/approved_mesh_mapping.json"
SUPPLEMENT_MAPPING = REPO / "artifacts/cih-base-mesh-only-20261030/audit/existing_supplement_mapping.tsv"
CHANGESET = REPO / "artifacts/combined-reviewed-batch-20261023/input_final_changeset_snapshot.json"
RELATIONS = {
    "supplement_disease_association": ("Supplement_disease_association", "suppkg_supplement_disease_edges.csv"),
    "supplement_organism_association": ("Supplement_organism_association", "suppkg_supplement_organism_edges.csv"),
}

csv.field_size_limit(2**31 - 1)


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(2**20), b""):
            digest.update(block)
    return digest.hexdigest()


def read_csv(path, delimiter=","):
    with Path(path).open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def disease_name_ids(acukg_directory):
    """Name -> disease IDs as the SuppKG extractor sees them (GMRepo is unchanged by the fix)."""
    names = defaultdict(set)
    for path in (REPO / sx.GMREPO_DISEASE_NODES, acukg_directory / sx.ACUKG_DISEASE_NODES):
        for row in read_csv(path):
            node_id, label = sx.clean_text(row.get("id", "")), sx.clean_text(row.get("label", ""))
            if node_id and label:
                for form in sx.candidate_name_forms(label):
                    names[form].add(node_id)
    return names


def padding_resolved_targets(mesh):
    """Disease IDs whose name was ambiguous before the fix only because of MeSH padding."""
    before, after = disease_name_ids(BACKUP), disease_name_ids(REPO)
    targets = set()
    for form, ids in after.items():
        old = before.get(form, set())
        if len(ids) == 1 and len(old) > 1:
            target = next(iter(ids))
            if {mesh.get(i, i) for i in old} != {target}:
                raise SystemExit(f"Name {form!r} became unambiguous for a reason other than MeSH padding")
            targets.add(target)
    return targets


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--graph", type=Path, required=True, help="reviewed graph directory")
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    graph, out = args.graph.resolve(), args.out.resolve()
    staging = out.with_name(out.name + ".partial")
    if out.exists() or staging.exists():
        raise SystemExit(f"Refusing to overwrite {out} or {staging}")

    mesh = {a["source_id"]: a["target_id"] for a in json.loads(MESH_MAPPING.read_text(encoding="utf-8"))}
    supplement = {r["original_id"]: r["canonical_id"] for r in read_csv(SUPPLEMENT_MAPPING, "\t")}
    changes = {c["source_id"]: c["target_id"] for c in json.loads(CHANGESET.read_text(encoding="utf-8"))["node_corrections"]}

    def canon(node):
        node = supplement.get(node, node)
        while node in changes:
            node = changes[node]
        return node

    nodes = {r["id"]: r for r in read_csv(graph / "cih_kg_nodes.tsv", "\t")}
    ncbi = {r["id"] for r in read_csv(REPO / "ncbi_cam_nodes.csv")}
    resolved = padding_resolved_targets(mesh)

    # Release format of existing rows for each relation (predicate, source, tier).
    formats = defaultdict(set)
    existing = collections.Counter()
    with (graph / "cih_kg_edges.tsv").open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        edge_fields = reader.fieldnames
        for e in reader:
            existing[(e["subject"], e["relation"], e["object"])] += 1
            if e["source"] == "SuppKG" and e["relation"] in {r for r, _ in RELATIONS.values()}:
                formats[e["relation"]].add((e["predicate"], e["evidence_tier"]))

    added, report, pending = [], defaultdict(list), []
    for raw_relation, (relation, filename) in RELATIONS.items():
        old = {(r["source"], mesh.get(r["target"], r["target"])) for r in read_csv(BACKUP / filename)}
        (fmt,) = formats[relation]
        for r in read_csv(REPO / filename):
            if (r["source"], r["target"]) in old:
                continue
            if raw_relation == "supplement_disease_association":
                basis = r["target"] in resolved
            else:
                basis = r["target"] in ncbi
            if not basis:
                raise SystemExit(f"Recovered edge without a clear basis: {r['source']} {raw_relation} {r['target']}")
            subject, obj = canon(r["source"]), canon(r["target"])
            missing = [node for node in (subject, obj) if node not in nodes]
            if missing:
                pending.append(dict(relation=relation, source_record=f"{r['source']} -> {r['target']}",
                                    missing_endpoints=missing, pubmed_ids=r["sample_pubmed_ids"],
                                    reason="endpoint is not a graph node; adding it needs a supplement identity review"))
                continue
            row = dict.fromkeys(edge_fields, "")
            row.update(subject=subject, predicate=fmt[0], relation=relation, object=obj, source="SuppKG",
                       pubmed_ids=r["sample_pubmed_ids"], evidence_tier=fmt[1])
            added.append(row)
            report[relation].append(dict(source_record=f"{r['source']} -> {r['target']}", subject=subject, object=obj,
                                         parallel_to_existing=existing[(subject, relation, obj)] > 0))

    staging.mkdir(parents=True)
    try:
        shutil.copyfile(graph / "cih_kg_nodes.tsv", staging / "cih_kg_nodes.tsv")
        with (graph / "cih_kg_edges.tsv").open(encoding="utf-8", newline="") as src, \
                (staging / "cih_kg_edges.tsv").open("x", encoding="utf-8", newline="") as dst:
            shutil.copyfileobj(src, dst)
            writer = csv.DictWriter(dst, edge_fields, delimiter="\t", lineterminator="\n")
            writer.writerows(sorted(added, key=lambda e: (e["relation"], e["subject"], e["object"])))
        triples = set(existing)
        triples.update((e["subject"], e["relation"], e["object"]) for e in added)
        counts = dict(nodes=len(nodes), edge_records=sum(existing.values()) + len(added),
                      unique_triples=len(triples), relations=len({t[1] for t in triples}))
        with (staging / "report.json").open("x", encoding="utf-8") as handle:
            json.dump(dict(
                status="recovered_edges_added", counts=counts,
                added_by_relation={k: len(v) for k, v in report.items()},
                basis={"Supplement_disease_association": "lost only to padded/unpadded MeSH name ambiguity",
                       "Supplement_organism_association": "unchanged rules applied to the NCBI subset table the graph uses"},
                added=report,
                not_added_pending_identity_review=pending,
                inputs={str(p.relative_to(REPO)): sha256(p) for p in (
                    graph / "cih_kg_nodes.tsv", graph / "cih_kg_edges.tsv", MESH_MAPPING, SUPPLEMENT_MAPPING, CHANGESET,
                    REPO / "ncbi_cam_nodes.csv", *(REPO / f for _, f in RELATIONS.values()),
                    *(BACKUP / f for _, f in RELATIONS.values()))},
                outputs={n: sha256(staging / n) for n in ("cih_kg_nodes.tsv", "cih_kg_edges.tsv")},
                script_sha256=sha256(Path(__file__)),
            ), handle, ensure_ascii=False, indent=2)
            handle.write("\n")
    except BaseException:
        shutil.rmtree(staging)
        raise
    staging.rename(out)
    print(json.dumps(dict(counts=counts, added={k: len(v) for k, v in report.items()},
                          not_added_pending_identity_review=len(pending))))


if __name__ == "__main__":
    main()
