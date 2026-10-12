# -*- coding: utf-8 -*-
"""Load CIH-KG v1.0, validate its tables, and run example queries.

Requirements
------------
Validation: pandas
Example graph queries: pandas and networkx

The default data directory is the directory containing this script, so the
loader works when invoked from any current working directory.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd


DEFAULT_DATA_DIR = Path(__file__).resolve().parent
NODE_COLUMNS = {"id", "name", "category", "node_type", "source"}
EDGE_COLUMNS = {"subject", "predicate", "relation", "object", "source", "pubmed_ids",
                "evidence_tier"}
EVIDENCE_TIERS = {"curated", "literature_mined", "predicted", "composition", "ontology"}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--data-dir",
        type=Path,
        default=DEFAULT_DATA_DIR,
        help="Directory containing cih_kg_nodes.tsv and cih_kg_edges.tsv.",
    )
    parser.add_argument(
        "--validate-only",
        action="store_true",
        help="Validate table structure and endpoints without building NetworkX.",
    )
    return parser.parse_args()


def _resolve_table(data_dir: Path, stem: str) -> Path:
    """Accept the full-release name and the public-slice name.

    Layers assembled by assemble_graph.py use the canonical names; an older
    slice format used a '_public' suffix. Both are accepted.
    """
    for name in (f"{stem}.tsv", f"{stem}_public.tsv"):
        candidate = data_dir / name
        if candidate.is_file():
            return candidate
    return data_dir / f"{stem}.tsv"


def load_tables(data_dir: Path):
    data_dir = data_dir.resolve()
    node_path = _resolve_table(data_dir, "cih_kg_nodes")
    edge_path = _resolve_table(data_dir, "cih_kg_edges")
    missing = [str(path) for path in (node_path, edge_path) if not path.is_file()]
    if missing:
        raise FileNotFoundError(f"Missing CIH-KG table(s): {missing}")
    nodes = pd.read_csv(node_path, sep="\t", dtype=str, keep_default_na=False)
    edges = pd.read_csv(edge_path, sep="\t", dtype=str, keep_default_na=False)
    return nodes, edges


def validate_tables(nodes: pd.DataFrame, edges: pd.DataFrame) -> None:
    missing_node_columns = sorted(NODE_COLUMNS - set(nodes.columns))
    missing_edge_columns = sorted(EDGE_COLUMNS - set(edges.columns))
    if missing_node_columns or missing_edge_columns:
        raise ValueError(
            "Missing required columns: "
            f"nodes={missing_node_columns}, edges={missing_edge_columns}"
        )
    if nodes["id"].duplicated().any():
        raise ValueError("Node table contains duplicate identifiers.")
    if nodes["id"].eq("").any() or nodes["name"].str.strip().eq("").any():
        raise ValueError("Node table contains a blank identifier or name.")

    node_ids = set(nodes["id"])
    dangling_subjects = int((~edges["subject"].isin(node_ids)).sum())
    dangling_objects = int((~edges["object"].isin(node_ids)).sum())
    if dangling_subjects or dangling_objects:
        raise ValueError(
            "Edge table contains dangling endpoints: "
            f"subjects={dangling_subjects}, objects={dangling_objects}"
        )
    if edges[list(EDGE_COLUMNS - {"pubmed_ids"})].eq("").any().any():
        raise ValueError("Edge table contains a blank required field.")
    unknown_tiers = sorted(set(edges["evidence_tier"]) - EVIDENCE_TIERS)
    if unknown_tiers:
        raise ValueError(f"Edge table contains unknown evidence tiers: {unknown_tiers}")

    print(f"{len(nodes):,} nodes, {len(edges):,} edge records")
    print(f"{edges[['subject', 'relation', 'object']].drop_duplicates().shape[0]:,} unique native-relation triples")
    print("node types:", nodes["node_type"].value_counts().to_dict())
    print("evidence tiers:", edges["evidence_tier"].value_counts().to_dict())
    print("validation: unique node IDs, non-empty labels, and resolved endpoints")


def main() -> None:
    args = parse_args()
    nodes, edges = load_tables(args.data_dir)
    validate_tables(nodes, edges)
    if args.validate_only:
        return

    try:
        import networkx as nx
    except ImportError as exc:
        raise SystemExit(
            "NetworkX is required for the example queries. "
            "Install it with `pip install networkx`, or use --validate-only."
        ) from exc

    # A MultiDiGraph preserves parallel relation types between entity pairs.
    graph = nx.from_pandas_edgelist(
        edges,
        source="subject",
        target="object",
        edge_attr=["predicate", "relation", "source", "pubmed_ids", "evidence_tier"],
        create_using=nx.MultiDiGraph,
    )
    nx.set_node_attributes(
        graph,
        nodes.set_index("id")[["name", "category", "node_type", "source"]].to_dict(
            "index"
        ),
    )
    print(
        f"graph: {graph.number_of_nodes():,} nodes, "
        f"{graph.number_of_edges():,} edges"
    )

    name_to_id = {}
    for node_id, name in zip(nodes["id"], nodes["name"]):
        if name:
            name_to_id.setdefault(name.lower(), node_id)

    def neighbours(node_id, relation=None):
        """Return outgoing (relation, neighbour ID, neighbour name) triples."""
        output = []
        for _, neighbour_id, data in graph.out_edges(node_id, data=True):
            if relation is None or data["relation"] == relation:
                output.append(
                    (
                        data["relation"],
                        neighbour_id,
                        graph.nodes[neighbour_id].get("name", neighbour_id),
                    )
                )
        return output

    # Example 1: direct chemical-gene neighbours.
    curcumin_id = name_to_id.get("curcumin")
    if curcumin_id:
        gene_edges = neighbours(curcumin_id, "Chemical_gene_association")
        print(
            f"\ncurcumin -> {len(gene_edges)} gene targets; first 5:",
            [edge[2] for edge in gene_edges[:5]],
        )

    # Example 2: two-hop substance -> gene -> disease traversal.
    if curcumin_id:
        genes = [
            target
            for _, target, _ in neighbours(
                curcumin_id, "Chemical_gene_association"
            )
        ]
        diseases = {}
        for gene in genes:
            for _, disease, disease_name in neighbours(
                gene, "Gene_disease_association"
            ):
                diseases[disease] = disease_name
        print(
            f"curcumin reaches {len(diseases)} diseases via gene targets; first 5:",
            list(diseases.values())[:5],
        )

    # Example 3: relation-specific edge slice.
    microbe_disease = edges[
        edges["relation"] == "Microbe_disease_association"
    ]
    print(f"\nMicrobe_disease_association edges: {len(microbe_disease):,}")
    print(
        microbe_disease[["subject", "predicate", "object", "source"]]
        .head(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
