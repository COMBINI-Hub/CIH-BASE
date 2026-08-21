# -*- coding: utf-8 -*-
"""Evaluate the auditable ClinicalTrials.gov co-occurrence benchmark.

Only benchmark pairs absent as direct CIH-KG edges are admitted. The two-hop
candidate space and degree baseline are constructed from training triples only.
ClinicalTrials.gov pairs are treated as registered intervention--condition
co-occurrences, not as efficacy labels or causal indications.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.metadata
import json
import math
import time
from collections import Counter, defaultdict
from datetime import datetime, timezone
from pathlib import Path

import torch

from kge_common import ALL, DEVICE, load_array, load_split

from pykeen.models import model_resolver
from pykeen.training import SLCWATrainingLoop
from pykeen.utils import set_random_seed


ROOT = Path(__file__).resolve().parent
DEFAULT_BENCHMARK = ROOT / "kge_eval" / "ctgov_benchmark_v3.json"
DEFAULT_OUTPUT = ROOT / "kge_eval" / "ctgov_results_v3.json"
DEFAULT_EMBEDDING = ROOT / "kge_eval" / "rotate_entity_emb_v3.pt"
DEFAULT_NODES = ROOT / "CIH-KG-v1.0" / "cih_kg_nodes.tsv"
KGE_COMMON = ROOT / "kge_common.py"


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--benchmark", type=Path, default=DEFAULT_BENCHMARK)
    parser.add_argument("--nodes", type=Path, default=DEFAULT_NODES)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--embedding-out", type=Path, default=DEFAULT_EMBEDDING)
    parser.add_argument(
        "--seeds",
        default="42",
        help="Comma-separated training seeds; for example 38,39,40,41,42.",
    )
    parser.add_argument("--epochs", type=int, default=100)
    parser.add_argument("--topk-genes", type=int, default=64)
    parser.add_argument("--embedding-dim", type=int, default=128)
    parser.add_argument("--batch-size", type=int, default=8192)
    parser.add_argument("--negative-samples", type=int, default=16)
    parser.add_argument("--learning-rate", type=float, default=0.005)
    return parser.parse_args()


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def node_ids(path: Path, node_type: str) -> set[str]:
    with path.open(encoding="utf-8", newline="") as handle:
        return {
            row["id"]
            for row in csv.DictReader(handle, delimiter="\t")
            if row["node_type"] == node_type
        }


def train_rotate(
    train,
    *,
    dimension: int,
    epochs: int,
    learning_rate: float,
    batch_size: int,
    negative_samples: int,
    seed: int,
):
    set_random_seed(seed)
    model = model_resolver.make(
        "RotatE",
        triples_factory=train,
        embedding_dim=dimension,
        random_seed=seed,
    ).to(DEVICE)
    optimizer = torch.optim.Adam(model.parameters(), lr=learning_rate)
    SLCWATrainingLoop(
        model=model,
        triples_factory=train,
        optimizer=optimizer,
        negative_sampler="basic",
        negative_sampler_kwargs={"num_negs_per_pos": negative_samples},
    ).train(
        triples_factory=train,
        num_epochs=epochs,
        batch_size=batch_size,
        use_tqdm=False,
    )
    model.eval()
    return model


def ranks_for(scores, answers, filtered, candidates):
    ranks = {}
    for answer in answers:
        answer_score = scores[answer]
        greater = sum(
            1
            for candidate in candidates
            if candidate not in filtered
            and candidate != answer
            and scores[candidate] > answer_score
        )
        equal = sum(
            1
            for candidate in candidates
            if candidate not in filtered
            and candidate != answer
            and scores[candidate] == answer_score
        )
        ranks[answer] = greater + 1 + equal / 2.0
    return ranks


def summarize(ranks):
    if not ranks:
        return {"n": 0}
    return {
        "n": len(ranks),
        "MRR": sum(1.0 / rank for rank in ranks) / len(ranks),
        "Hits@1": sum(rank <= 1 for rank in ranks) / len(ranks),
        "Hits@3": sum(rank <= 3 for rank in ranks) / len(ranks),
        "Hits@10": sum(rank <= 10 for rank in ranks) / len(ranks),
    }


def aggregate_seed_metrics(seed_results):
    methods = sorted(seed_results[0]["metrics"])
    output = {}
    for method in methods:
        strata = sorted(seed_results[0]["metrics"][method])
        output[method] = {}
        for stratum in strata:
            metrics = sorted(
                key
                for key in seed_results[0]["metrics"][method][stratum]
                if key != "n"
            )
            values = {
                metric: [
                    seed_result["metrics"][method][stratum].get(metric)
                    for seed_result in seed_results
                ]
                for metric in metrics
            }
            output[method][stratum] = {
                "n": seed_results[0]["metrics"][method][stratum]["n"]
            }
            for metric, observed in values.items():
                observed = [value for value in observed if value is not None]
                mean = sum(observed) / len(observed)
                variance = (
                    sum((value - mean) ** 2 for value in observed)
                    / (len(observed) - 1)
                    if len(observed) > 1
                    else 0.0
                )
                output[method][stratum][metric] = {
                    "mean": mean,
                    "sd_across_seeds": math.sqrt(variance),
                    "values": observed,
                }
    return output


def main():
    args = parse_args()
    seeds = [int(value.strip()) for value in args.seeds.split(",") if value.strip()]
    if not seeds:
        raise ValueError("At least one seed is required.")

    benchmark = json.loads(args.benchmark.read_text(encoding="utf-8"))
    held_out = {tuple(pair) for pair in benchmark["held_out"]}
    pair_records = {
        (record["substance_id"], record["disease_id"]): record
        for record in benchmark["records"]
    }

    all_array = load_array()
    direct_graph_pairs = set()
    for head, _relation, tail in all_array:
        if (head, tail) in held_out:
            direct_graph_pairs.add((head, tail))
        if (tail, head) in held_out:
            direct_graph_pairs.add((tail, head))
    if direct_graph_pairs:
        examples = sorted(direct_graph_pairs)[:5]
        raise AssertionError(
            f"{len(direct_graph_pairs)} benchmark pairs are direct graph edges: {examples}"
        )

    triples_factory, train, valid, test = load_split()
    entity_to_id = triples_factory.entity_to_id
    relation_to_id = triples_factory.relation_to_id
    relation_gene_disease = relation_to_id["Gene_disease_association"]
    relation_to_gene = {
        "supplement": relation_to_id["Supplement_gene_association"],
        "chemical": relation_to_id["Chemical_gene_association"],
    }
    relation_to_disease = {
        "supplement": relation_to_id["Supplement_disease_association"],
        "chemical": relation_to_id["Chemical_disease_association"],
    }

    train_triples = train.mapped_triples
    train_gene_disease = train_triples[
        train_triples[:, 1] == relation_gene_disease
    ]
    disease_space = sorted(set(train_gene_disease[:, 2].tolist()))
    disease_space_set = set(disease_space)
    gene_ids = sorted(
        entity_to_id[node_id]
        for node_id in node_ids(args.nodes, "Gene")
        if node_id in entity_to_id
    )
    gene_tensor = torch.tensor(gene_ids, device=DEVICE)

    connected_heads = {}
    for substance_type, relation_id in relation_to_gene.items():
        connected_heads[substance_type] = set(
            train_triples[train_triples[:, 1] == relation_id][:, 0].tolist()
        )

    eligible = []
    exclusions = Counter()
    for substance_id, disease_id in sorted(held_out):
        substance_type = benchmark["type"].get(substance_id)
        if substance_id not in entity_to_id or disease_id not in entity_to_id:
            exclusions["entity_not_in_embedding_space"] += 1
            continue
        substance_numeric = entity_to_id[substance_id]
        disease_numeric = entity_to_id[disease_id]
        if disease_numeric not in disease_space_set:
            exclusions["disease_not_in_training_two_hop_space"] += 1
            continue
        if substance_numeric not in connected_heads[substance_type]:
            exclusions["substance_has_no_training_gene_edge"] += 1
            continue
        eligible.append((substance_id, disease_id))

    if not eligible:
        raise RuntimeError("No benchmark pairs satisfy the pre-specified eligibility rules.")

    by_substance = defaultdict(set)
    for substance_id, disease_id in eligible:
        by_substance[substance_id].add(disease_id)

    popularity = Counter(train_gene_disease[:, 2].tolist())
    degree_sorted = sorted(
        disease_space, key=lambda disease: (-popularity[disease], disease)
    )
    high_degree = set(degree_sorted[: max(1, len(degree_sorted) // 5)])

    full_triples = torch.cat(
        [train.mapped_triples, valid.mapped_triples, test.mapped_triples], dim=0
    )
    known_direct = defaultdict(set)
    direct_relation_ids = set(relation_to_disease.values())
    for head, relation, tail in full_triples.tolist():
        if relation in direct_relation_ids:
            known_direct[head].add(tail)

    all_disease_ids = sorted(
        entity_to_id[node_id]
        for node_id in node_ids(args.nodes, "Disease")
        if node_id in entity_to_id
    )

    seed_results = []
    for seed_index, seed in enumerate(seeds):
        print(f"Training RotatE for seed {seed} on {DEVICE} ...")
        started = time.time()
        model = train_rotate(
            train,
            dimension=args.embedding_dim,
            epochs=args.epochs,
            learning_rate=args.learning_rate,
            batch_size=args.batch_size,
            negative_samples=args.negative_samples,
            seed=seed,
        )
        training_seconds = time.time() - started
        print(f"Finished seed {seed} in {training_seconds:.1f} seconds")

        if seed_index == 0:
            args.embedding_out.parent.mkdir(parents=True, exist_ok=True)
            torch.save(
                {
                    "embedding": model.entity_representations[0](indices=None)
                    .detach()
                    .cpu(),
                    "entity_to_id": entity_to_id,
                    "seed": seed,
                    "benchmark_sha256": sha256(args.benchmark),
                    "nodes_sha256": sha256(args.nodes),
                    "triples_sha256": sha256(Path(ALL)),
                    "evaluator_sha256": sha256(Path(__file__)),
                    "kge_common_sha256": sha256(KGE_COMMON),
                },
                args.embedding_out,
            )

        pair_ranks = []
        with torch.no_grad():
            for substance_id, gold_diseases in sorted(by_substance.items()):
                substance_numeric = entity_to_id[substance_id]
                substance_type = benchmark["type"][substance_id]
                gold_numeric = {
                    entity_to_id[disease_id] for disease_id in gold_diseases
                }

                first_hop_scores = model.score_t(
                    torch.tensor(
                        [[substance_numeric, relation_to_gene[substance_type]]],
                        device=DEVICE,
                    )
                ).flatten()
                top = torch.topk(
                    first_hop_scores[gene_tensor],
                    min(args.topk_genes, gene_tensor.shape[0]),
                )
                top_genes = gene_tensor[top.indices]
                first_values = top.values
                second_hop_scores = model.score_t(
                    torch.stack(
                        [
                            top_genes,
                            torch.full_like(top_genes, relation_gene_disease),
                        ],
                        dim=1,
                    )
                )[:, torch.tensor(disease_space, device=DEVICE)]
                composed = torch.logsumexp(
                    first_values.unsqueeze(1) + second_hop_scores, dim=0
                )
                two_hop_scores = {
                    disease: float(composed[index])
                    for index, disease in enumerate(disease_space)
                }
                popularity_scores = {
                    disease: float(popularity[disease]) for disease in disease_space
                }
                filtered = set(gold_numeric)
                two_hop_ranks = ranks_for(
                    two_hop_scores, gold_numeric, filtered, disease_space
                )
                popularity_ranks = ranks_for(
                    popularity_scores, gold_numeric, filtered, disease_space
                )

                direct_scores_tensor = model.score_t(
                    torch.tensor(
                        [[substance_numeric, relation_to_disease[substance_type]]],
                        device=DEVICE,
                    )
                ).flatten()
                direct_scores = {
                    disease: float(direct_scores_tensor[disease])
                    for disease in all_disease_ids
                }
                direct_ranks = ranks_for(
                    direct_scores,
                    gold_numeric,
                    set(gold_numeric) | known_direct[substance_numeric],
                    all_disease_ids,
                )

                for disease_id in sorted(gold_diseases):
                    disease_numeric = entity_to_id[disease_id]
                    evidence = pair_records[(substance_id, disease_id)]
                    pair_ranks.append(
                        {
                            "substance_id": substance_id,
                            "disease_id": disease_id,
                            "trial_count": evidence["trial_count"],
                            "nct_ids": evidence["nct_ids"],
                            "degree_stratum": (
                                "high_degree"
                                if disease_numeric in high_degree
                                else "lower_degree"
                            ),
                            "two_hop_rank": two_hop_ranks[disease_numeric],
                            "popularity_rank": popularity_ranks[disease_numeric],
                            "direct_rank": direct_ranks[disease_numeric],
                        }
                    )

        def select(method: str, stratum: str):
            key = f"{method}_rank"
            return [
                record[key]
                for record in pair_ranks
                if stratum == "overall" or record["degree_stratum"] == stratum
            ]

        metrics = {}
        for method in ("two_hop", "popularity", "direct"):
            metrics[method] = {
                stratum: summarize(select(method, stratum))
                for stratum in ("overall", "high_degree", "lower_degree")
            }
        seed_results.append(
            {
                "seed": seed,
                "training_seconds": training_seconds,
                "metrics": metrics,
                "pair_ranks": pair_ranks,
            }
        )

    output = {
        "_meta": {
            "created_at_utc": datetime.now(timezone.utc)
            .replace(microsecond=0)
            .isoformat(),
            "benchmark_file": str(args.benchmark.resolve().relative_to(ROOT)),
            "benchmark_sha256": sha256(args.benchmark),
            "nodes_file": str(args.nodes.resolve().relative_to(ROOT)),
            "nodes_sha256": sha256(args.nodes),
            "triples_file": str(Path(ALL).resolve().relative_to(ROOT)),
            "triples_sha256": sha256(Path(ALL)),
            "evaluator_sha256": sha256(Path(__file__)),
            "kge_common_sha256": sha256(KGE_COMMON),
            "embedding_file": str(args.embedding_out.resolve().relative_to(ROOT)),
            "device": DEVICE,
            "torch_version": torch.__version__,
            "pykeen_version": importlib.metadata.version("pykeen"),
            "split_seed": 42,
            "split_ratios": [0.90, 0.05, 0.05],
            "training_seeds": seeds,
            "epochs": args.epochs,
            "embedding_dimension": args.embedding_dim,
            "learning_rate": args.learning_rate,
            "batch_size": args.batch_size,
            "negative_samples": args.negative_samples,
            "topk_genes": args.topk_genes,
            "candidate_space_policy": (
                "Gene-disease tails observed in the training split only."
            ),
            "degree_strata_policy": (
                "Top 20% of candidate diseases by training gene-disease in-degree "
                "versus the remaining lower-degree diseases."
            ),
            "pair_semantics": benchmark["_meta"]["pair_semantics"],
            "held_out_pairs_input": len(held_out),
            "eligible_pairs": len(eligible),
            "eligible_substances": len(by_substance),
            "eligible_diseases": len({disease for _, disease in eligible}),
            "eligibility_exclusions": dict(sorted(exclusions.items())),
            "training_two_hop_disease_space": len(disease_space),
            "high_degree_diseases": len(high_degree),
        },
        "aggregate": aggregate_seed_metrics(seed_results),
        "per_seed": seed_results,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", encoding="utf-8", newline="\n") as handle:
        json.dump(output, handle, indent=2, ensure_ascii=False, sort_keys=True)
        handle.write("\n")
    print(f"Saved results: {args.output}")
    for method, strata in output["aggregate"].items():
        overall = strata["overall"]
        print(
            f"  {method:10s} n={overall['n']:4d} "
            f"MRR={overall['MRR']['mean']:.4f} "
            f"H@10={overall['Hits@10']['mean']:.4f}"
        )


if __name__ == "__main__":
    main()
