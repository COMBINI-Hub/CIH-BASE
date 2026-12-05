# -*- coding: utf-8 -*-
"""Join the CIH-BASE layers you hold into a single node and edge table.

CIH-BASE is distributed as one directory per source layer, because the layers carry
mutually incompatible licences (see data/layers/README.md). This script joins
whichever layers are present into a working graph.

It reports honestly on what is missing: layers you do not have, and edges left
dangling because an endpoint lives in a layer you do not have.

Usage:
    py -3.11 scripts/assemble_graph.py --layers data/layers --out assembled/

    # keep edges whose endpoints are missing (default is to drop them)
    py -3.11 scripts/assemble_graph.py --layers data/layers --out assembled/ --keep-dangling

    # leave out the layers whose terms restrict commercial use
    py -3.11 scripts/assemble_graph.py --layers data/layers --out assembled/ \
        --exclude gmrepo drugbank ctd

    # keep only curated, composition, and ontology edges
    py -3.11 scripts/assemble_graph.py --layers data/layers --out assembled/ \
        --exclude-tier literature_mined predicted

Every edge carries an evidence_tier (curated, literature_mined, predicted, composition,
ontology). Leaving out a tier removes its edges from every layer; nodes left with no edge
are reported, and kept, so that identifiers stay stable across assemblies.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
from collections import Counter

csv.field_size_limit(10 ** 7)

NODE_COLUMNS = ["id", "name", "category", "node_type", "source"]
EDGE_COLUMNS = ["subject", "predicate", "relation", "object", "source", "pubmed_ids",
                "evidence_tier"]
TIERS = ["curated", "literature_mined", "predicted", "composition", "ontology"]


def read_tsv(path):
    with open(path, encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--layers", required=True, help="directory produced by build_layered_release.py")
    ap.add_argument("--out", required=True, help="output directory")
    ap.add_argument("--exclude", nargs="*", default=[], help="layer keys to leave out")
    ap.add_argument("--exclude-tier", nargs="*", default=[], choices=TIERS,
                    help="evidence tiers to leave out, e.g. literature_mined predicted")
    ap.add_argument("--keep-dangling", action="store_true",
                    help="keep edges whose endpoints are absent (default: drop)")
    args = ap.parse_args()

    index_path = os.path.join(args.layers, "_index.json")
    index = json.load(open(index_path, encoding="utf-8")) if os.path.exists(index_path) else None

    excluded = set(args.exclude)
    excluded_tiers = set(args.exclude_tier)
    tier_dropped = Counter()
    nodes, edges = {}, []
    present, missing, skipped = [], [], []

    declared = [l["key"] for l in index["layers"]] if index else sorted(
        d for d in os.listdir(args.layers)
        if os.path.isdir(os.path.join(args.layers, d)) and not d.startswith("_"))

    for key in declared:
        if key in excluded:
            skipped.append(key)
            continue
        d = os.path.join(args.layers, key)
        npath, epath = os.path.join(d, "nodes.tsv"), os.path.join(d, "edges.tsv")
        if not os.path.isdir(d) or not (os.path.exists(npath) or os.path.exists(epath)):
            missing.append(key)
            continue
        n = e = 0
        if os.path.exists(npath):
            for row in read_tsv(npath):
                nodes[row["id"]] = row
                n += 1
        if os.path.exists(epath):
            for row in read_tsv(epath):
                tier = row.get("evidence_tier", "")
                if tier not in TIERS:
                    raise SystemExit("%s: edge with unknown evidence tier %r" % (epath, tier))
                if tier in excluded_tiers:
                    tier_dropped[tier] += 1
                    continue
                edges.append(row)
                e += 1
        present.append((key, n, e))

    # resolve endpoints
    kept, dangling = [], Counter()
    for row in edges:
        ok = row["subject"] in nodes and row["object"] in nodes
        if ok or args.keep_dangling:
            kept.append(row)
        if not ok:
            dangling[row["source"]] += 1

    os.makedirs(args.out, exist_ok=True)
    npath = os.path.join(args.out, "cih_kg_nodes.tsv")
    epath = os.path.join(args.out, "cih_kg_edges.tsv")
    with open(npath, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=NODE_COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for row in nodes.values():
            w.writerow({k: row.get(k, "") for k in NODE_COLUMNS})
    with open(epath, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=EDGE_COLUMNS, delimiter="\t", lineterminator="\n")
        w.writeheader()
        for row in kept:
            w.writerow({k: row.get(k, "") for k in EDGE_COLUMNS})

    # ------------------------------------------------------------- report
    print("layers assembled:")
    for key, n, e in present:
        print("  %-20s %7s nodes  %7s edges" % (key, f"{n:,}", f"{e:,}"))
    if skipped:
        print("\nexcluded by request: %s" % ", ".join(skipped))
    if tier_dropped:
        print("\nleft out by evidence tier:")
        for tier, n in tier_dropped.most_common():
            print("  %-20s %s edges" % (tier, f"{n:,}"))
        linked = {row[k] for row in kept for k in ("subject", "object")}
        unlinked = sum(1 for node_id in nodes if node_id not in linked)
        if unlinked:
            print("  %s nodes now have no edge (kept, so identifiers stay stable)"
                  % f"{unlinked:,}")
    if missing:
        print("\nlayers not present -- each directory has a README with download steps:")
        for key in missing:
            print("  %-20s data/layers/%s/README.md" % (key, key))

    print("\nassembled: %s nodes, %s edges" % (f"{len(nodes):,}", f"{len(kept):,}"))
    if dangling:
        total = sum(dangling.values())
        verb = "kept" if args.keep_dangling else "dropped"
        print("\n%s edges %s because an endpoint is missing:" % (f"{total:,}", verb))
        for src, n in dangling.most_common():
            print("  %-28s %s" % (src, f"{n:,}"))
        print("\nThis is expected when a layer is absent: its nodes are missing, so edges\n"
              "from other layers that point at them cannot resolve.")

    full_edges = None
    if index and "totals" in index:
        tot = index["totals"]
        # the key was renamed from withheld_* to obtain_*; accept either
        other = tot.get("obtain_edges", tot.get("withheld_edges", 0))
        full_edges = tot.get("included_edges", 0) + other
    if full_edges:
        print("\ncoverage: %.2f%% of the complete v1.0 graph (%s of %s edges)"
              % (100.0 * len(kept) / full_edges, f"{len(kept):,}", f"{full_edges:,}"))
    print("\nwrote -> %s" % os.path.abspath(args.out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
