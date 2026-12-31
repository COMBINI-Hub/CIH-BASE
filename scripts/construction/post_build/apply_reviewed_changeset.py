"""Apply the reviewed CIH-BASE changeset of 2026-10-23 to the frozen canonical graph.

The changeset was reviewed and count-simulated against the frozen graph
(output/cih-base-supplement-canonical) by
discovery_pipeline/cih_audit/consolidate_reviewed_batch.py. This script performs
exactly those operations and writes the result to a NEW directory:

  * 469 reviewed whole-identifier mappings (310 renames, 159 node merges);
  * 158 record-scoped Disbiome redirects and 3 record-scoped Disbiome holds;
  * 15 composition holds and 8 SuppKG holds, each selected by graph line and content;
  * 96 reviewed AcuKG treatment-indication edges;
  * node-name corrections that the changeset gives as exact values.

Every operation must match exactly once. Held edges and unexported node records are
written to audit files, never discarded. Nodes are exported incident-only, following
the existing export rule. The run fails, writing nothing, unless every count equals
the reviewed simulation (combined_count_simulation.json).

Input is the frozen graph or a copy of it in the same edge order; the 368 padded-MeSH
renames may already be applied, as in artifacts/cih-base-mesh-only-20261030/data.
A graph rebuilt from the sources has a different edge order and is rejected.
"""
import argparse
import collections
import csv
import hashlib
import json
import re
import shutil
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parent
BATCH = REPO / "artifacts/combined-reviewed-batch-20261023"
PLAN = BATCH / "input_final_changeset_snapshot.json"
PLAN_SHA256 = "aafba90f1369debd898d7aca8cc6c197cc5b45772fb6f0d0f6cf8b54231d5a9e"
FULL_PLAN = REPO / "artifacts/acukg-deterministic-audit-20261014/FINAL_CHANGESET.json"
COMPOSITION_HOLDS = BATCH / "composition_hold_list.json"
SUPPKG_ADDENDUM = REPO / "artifacts/acukg-deterministic-audit-20261014/SUPPKG_TYPE_CONFLICT_ADDENDUM_20261015.json"
SIMULATION = BATCH / "combined_count_simulation.json"
MESH_DESCRIPTORS = REPO / "artifacts/acukg-deterministic-audit-20261014/desc2026.xml"

csv.field_size_limit(2**31 - 1)


def sha256(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for block in iter(lambda: handle.read(2**20), b""):
            digest.update(block)
    return digest.hexdigest()


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def read_tsv(path):
    with Path(path).open(encoding="utf-8", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def write_tsv(path, fields, rows):
    with Path(path).open("x", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def write_json(path, value):
    with Path(path).open("x", encoding="utf-8") as handle:
        json.dump(value, handle, ensure_ascii=False, indent=2)
        handle.write("\n")


def mesh_names():
    names, ui = {}, None
    with MESH_DESCRIPTORS.open(encoding="utf-8") as handle:
        for line in handle:
            if "<DescriptorUI>" in line:
                ui = re.search(r"<DescriptorUI>(D\d+)</DescriptorUI>", line).group(1)
            elif ui and "<String>" in line:
                names[ui] = re.search(r"<String>(.*?)</String>", line).group(1)
                ui = None
    return names


class Changeset:
    def __init__(self):
        if sha256(PLAN) != PLAN_SHA256:
            raise SystemExit(f"{PLAN} does not match the snapshot the simulation used")
        plan = read_json(PLAN)
        full = read_json(FULL_PLAN)
        self.corrections = plan["node_corrections"]
        mapping = {c["source_id"]: c["target_id"] for c in self.corrections}
        if len(mapping) != 469:
            raise SystemExit("Expected 469 reviewed identifier mappings")

        def canon(node, seen=()):
            if node in seen:
                raise SystemExit(f"Cyclic identifier mapping at {node}")
            return canon(mapping[node], (*seen, node)) if node in mapping else node

        self.mapping = {source: canon(source) for source in mapping}
        self.padded_mesh = {c["source_id"] for c in self.corrections if c.get("proposal_group") == "padded_mesh"}
        self.scoped = {a["graph_line"]: a for a in plan["scoped_edge_actions"]}
        self.additions = plan["add_indication_edges"]
        self.new_nodes = {n["id"]: n["name"] for n in plan["new_scoped_disease_nodes"]}
        self.composition = {h["edge"]["graph_line"]: h for h in read_json(COMPOSITION_HOLDS)}
        self.suppkg = {}
        for decision in read_json(SUPPKG_ADDENDUM)["assertion_decisions"]:
            r = decision["record"]
            key = (r["source"], "Supplement_physiology_association", r["target"], "SuppKG", r["sample_pubmed_ids"])
            self.suppkg[key] = decision
        if (len(self.scoped), len(self.additions), len(self.composition), len(self.suppkg)) != (161, 96, 15, 8):
            raise SystemExit("Changeset item counts differ from the reviewed batch")
        # Node-name corrections given as exact values in the full changeset.
        meta = full["metadata_only"]
        self.renames = {u["node_id"]: dict(name=u["proposed_name"], reason=u["reason"], source_alias=u["retain_source_alias"])
                        for u in ([meta["acupoint_label_update"]] if isinstance(meta["acupoint_label_update"], dict)
                                  else meta["acupoint_label_update"])}
        for r in full["retain_distinct_metadata_corrections"]:
            self.renames[r["source_node"]["id"]] = dict(name=r["proposed_label"], reason=r["identity_disposition"],
                                                        source_alias=r["source_node"]["name"])
        self.not_applicable = {
            "condition_vocabulary_blank_id_repairs": "AcuKG vocabulary rows; their reviewed graph effect is the 96 added edges",
            "condition_vocabulary_label_update": "Source vocabulary label; the descriptor has no node in the graph",
            "special_source_coding_corrections": "Raw source-code flag; the graph has no raw-code column",
            "retain_original_alias / retain_source_alias": "The graph node table has no alias column; recorded in audit only",
            "identifier_policy / schema_policy": "Policies about equivalent codes outside the graph columns",
        }

    def canon(self, node):
        return self.mapping.get(node, node)


def canonical_edge(edge, changeset):
    return dict(edge, subject=changeset.canon(edge["subject"]), object=changeset.canon(edge["object"]))


def apply(nodes_path, edges_path, out_dir):
    cs = Changeset()
    nodes = list(read_tsv(nodes_path))
    node_fields = list(nodes[0])
    by_id = {r["id"]: r for r in nodes}
    if len(by_id) != len(nodes):
        raise SystemExit("Duplicate node identifiers in input")
    for source in cs.mapping:
        if source not in by_id and not (source in cs.padded_mesh and cs.mapping[source] in by_id):
            raise SystemExit(f"Mapped identifier {source} is absent from the input graph")

    staging = out_dir.with_name(out_dir.name + ".partial")
    if out_dir.exists() or staging.exists():
        raise SystemExit(f"Refusing to overwrite {out_dir} or {staging}")
    (staging / "audit").mkdir(parents=True)

    held, matched = [], collections.Counter()
    edge_counts, relation_records, source_records = collections.Counter(), collections.Counter(), collections.Counter()
    evidence, pmid_records = collections.Counter(), 0
    template = {}
    with edges_path.open(encoding="utf-8", newline="") as handle, \
            (staging / "cih_kg_edges.tsv").open("x", encoding="utf-8", newline="") as out:
        reader = csv.DictReader(handle, delimiter="\t")
        edge_fields = reader.fieldnames
        writer = csv.DictWriter(out, edge_fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for line, edge in enumerate(reader, 2):
            edge_c = canonical_edge(edge, cs)
            action = cs.scoped.get(line)
            if action:
                if canonical_edge(action["old_edge"], cs) != edge_c:
                    raise SystemExit(f"Scoped action for graph line {line} does not match the input edge")
                matched["scoped"] += 1
                if action["kind"] == "hold":
                    held.append(dict(edge, graph_line=line, category="Disbiome", experiment_id=action["experiment_id"],
                                     reason="Previously approved exact experiment hold"))
                    continue
                edge_c["object"] = cs.canon(action["target_id"])
            hold = cs.composition.get(line)
            if hold:
                expected = {k: v for k, v in hold["edge"].items() if k in edge_fields}
                if canonical_edge(expected, cs) != canonical_edge(edge, cs):
                    raise SystemExit(f"Composition hold for graph line {line} does not match the input edge")
                matched["composition"] += 1
                held.append(dict(edge, graph_line=line, category="composition", experiment_id="", reason=hold["reason"]))
                continue
            supp_key = (edge_c["subject"], edge_c["relation"], edge_c["object"], edge_c["source"], edge_c["pubmed_ids"])
            if supp_key in cs.suppkg:
                matched["suppkg"] += 1
                held.append(dict(edge, graph_line=line, category="SuppKG", experiment_id="",
                                 reason=cs.suppkg[supp_key]["reason"]))
                continue
            if edge_c["relation"] == "Acupoint_treats_disease":
                template.setdefault((edge_c["predicate"], edge_c["source"], edge_c["evidence_tier"]), 0)
            writer.writerow(edge_c)
            edge_counts[(edge_c["subject"], edge_c["relation"], edge_c["object"])] += 1
            relation_records[edge_c["relation"]] += 1
            source_records[edge_c["source"]] += 1
            evidence[edge_c["evidence_tier"]] += 1
            pmid_records += bool(edge_c["pubmed_ids"])
        if matched != {"scoped": 161, "composition": 15, "suppkg": 8}:
            raise SystemExit(f"Held/scoped selections did not each match once: {dict(matched)}")
        if len(template) != 1:
            raise SystemExit(f"Acupoint_treats_disease rows disagree on predicate/source/tier: {template}")
        (predicate, source, tier), = template
        for addition in sorted(cs.additions, key=lambda a: (a["subject"], a["object"])):
            row = dict.fromkeys(edge_fields, "")
            row.update(subject=cs.canon(addition["subject"]), predicate=predicate, relation=addition["relation"],
                       object=cs.canon(addition["object"]), source=source, evidence_tier=tier)
            triple = (row["subject"], row["relation"], row["object"])
            if edge_counts[triple]:
                raise SystemExit(f"Reviewed addition already present: {triple}")
            writer.writerow(row)
            edge_counts[triple] += 1
            relation_records[row["relation"]] += 1
            source_records[source] += 1
            evidence[tier] += 1

    # Nodes: merge reviewed groups, add new MeSH nodes, export incident-only.
    incident = {n for s, _, o in edge_counts for n in (s, o)}
    sources_of = collections.defaultdict(set)
    groups = collections.defaultdict(list)
    for row in nodes:
        groups[cs.canon(row["id"])].append(row)
    names = mesh_names()
    exported, unexported = [], []
    for node_id in sorted(set(groups) | incident):
        members = groups.get(node_id, [])
        if members:
            row = dict(by_id.get(node_id, members[0]))
            row["source"] = "|".join(sorted({s for m in members for s in m["source"].split("|") if s}))
        else:
            ui = node_id.rsplit("/", 1)[-1]
            if not node_id.startswith("http://id.nlm.nih.gov/mesh/") or ui not in names:
                raise SystemExit(f"New node {node_id} is not a MeSH 2026 descriptor")
            if node_id in cs.new_nodes and cs.new_nodes[node_id] != names[ui]:
                raise SystemExit(f"Reviewed name for {node_id} differs from MeSH 2026")
            sources_of[node_id] = set()
            row = dict(id=node_id, name=names[ui], category="biolink:Disease", node_type="Disease", source="")
        row["id"] = node_id
        (exported if node_id in incident else unexported).append(row)
    new_ids = sorted(sources_of)
    if new_ids:
        for line_edge in read_tsv(staging / "cih_kg_edges.tsv"):
            for key in ("subject", "object"):
                if line_edge[key] in sources_of:
                    sources_of[line_edge[key]].add(line_edge["source"])
        for row in exported:
            if row["id"] in sources_of:
                row["source"] = "|".join(sorted(sources_of[row["id"]]))
    applied_renames = []
    for row in exported:
        if row["id"] in cs.renames:
            change = cs.renames[row["id"]]
            applied_renames.append(dict(id=row["id"], old_name=row["name"], new_name=change["name"],
                                        source_alias_retained_in_audit=change["source_alias"], reason=change["reason"]))
            row["name"] = change["name"]
    types = {row["id"]: row["node_type"] for row in exported}
    bad = [t for t in edge_counts if t[1] == "Supplement_physiology_association"
           and (types[t[0]], types[t[2]]) != ("SupplementIngredient", "Physiology")]
    if bad:
        raise SystemExit(f"Supplement_physiology_association endpoint types wrong: {bad[:5]}")

    after = dict(nodes=len(exported), edge_records=sum(edge_counts.values()), unique_triples=len(edge_counts),
                 relations=len(relation_records))
    sim = read_json(SIMULATION)
    checks = {
        "counts": (after, sim["after"]),
        "relation_records": (dict(relation_records), {r["relation"]: r["records_after"] for r in sim["relations"]}),
        "relation_unique": ({r: sum(t[1] == r for t in edge_counts) for r in relation_records},
                            {r["relation"]: r["unique_after"] for r in sim["relations"]}),
        "sources": (dict(source_records), {s["source"]: s["after"] for s in sim["sources"] if s["after"]}),
        "evidence": (dict(evidence), sim["evidence_after"]),
        "pmid_records": (pmid_records, sim["pmid_records_after"]),
        "node_types": (dict(collections.Counter(types.values())), sim["node_types_after"]),
        "new_node_ids": (new_ids, sim["new_projected_node_ids"]),
        "unexported_ids": (sorted(r["id"] for r in unexported), sorted(n["id"] for n in sim["orphaned_projected_nodes"])),
    }
    failed = {k: v for k, v in checks.items() if v[0] != v[1]}
    if failed:
        shutil.rmtree(staging)
        for key, (got, want) in failed.items():
            print(f"MISMATCH {key}:\n  got  {got}\n  want {want}", file=sys.stderr)
        raise SystemExit("Result differs from the reviewed simulation; nothing written")

    write_tsv(staging / "cih_kg_nodes.tsv", node_fields, exported)
    held_fields = [*edge_fields, "graph_line", "category", "experiment_id", "reason"]
    write_tsv(staging / "audit/held_edge_records.tsv", held_fields, sorted(held, key=lambda h: h["graph_line"]))
    write_tsv(staging / "audit/unexported_node_records.tsv", node_fields, unexported)
    write_tsv(staging / "audit/original_mapped_node_records.tsv", node_fields,
              [r for r in nodes if r["id"] in cs.mapping or r["id"] in set(cs.mapping.values())])
    write_json(staging / "audit/applied_name_corrections.json", applied_renames)
    write_json(staging / "report.json", dict(
        status="applied_and_matches_reviewed_simulation",
        counts=after, checks_passed=sorted(checks),
        held_by_category=dict(collections.Counter(h["category"] for h in held)),
        node_export_rule="incident-only (existing rule); unexported records in audit/unexported_node_records.tsv",
        not_applied_metadata=cs.not_applicable,
        inputs={str(p.relative_to(REPO)) if p.is_relative_to(REPO) else str(p): sha256(p)
                for p in (nodes_path, edges_path, PLAN, FULL_PLAN, COMPOSITION_HOLDS, SUPPKG_ADDENDUM, SIMULATION, MESH_DESCRIPTORS)},
        outputs={p.name: sha256(p) for p in (staging / "cih_kg_nodes.tsv", staging / "cih_kg_edges.tsv")},
        script_sha256=sha256(Path(__file__)),
    ))
    staging.rename(out_dir)
    print(json.dumps(after))


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--nodes", type=Path, required=True)
    parser.add_argument("--edges", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    out = args.out.resolve()
    staging = out.with_name(out.name + ".partial")
    preexisting = staging.exists()
    try:
        apply(args.nodes.resolve(), args.edges.resolve(), out)
    except BaseException:
        if not preexisting and staging.exists():
            shutil.rmtree(staging)
        raise


if __name__ == "__main__":
    main()
