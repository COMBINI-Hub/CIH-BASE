#!/usr/bin/env python3
"""Reproducible integration ablation for microbe-disease link prediction.

The comparison uses one frozen full-graph split and the exact same held-out
microbe-disease triples, entity/relation mappings, candidate entities, and
filtered positives for both settings. The only graph-content difference is
whether training uses the full integrated graph or only its microbe-disease
training edges.

The compute policy matches optimizer updates while retaining one complete
exposure to each setting's training graph per epoch. Because the two graphs
contain different numbers of edges, this necessarily uses different batch
sizes and does *not* claim equal positive-example or FLOP budgets. The script
counts optimizer.step() calls and refuses to report a pair if they differ.

The dependency-free ``--check-only`` mode validates and fingerprints the TSV
without importing PyTorch or PyKEEN and never writes an output file.
"""

from __future__ import annotations

import argparse
import gc
import json
import math
import sys
import time
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Sequence

from kge_benchmark_v2 import (
    DEFAULT_TRIPLES,
    SCHEMA_VERSION,
    atomic_write_json,
    environment_metadata,
    import_kge_stack,
    load_labeled_triples,
    mapped_triples_sha256,
    mapping_sha256,
    metric_dict,
    parse_models,
    parse_seed_tokens,
    resolve_device,
    scan_labeled_triples,
    sha256_file,
    summarize,
    utc_now,
    validate_ratios,
)


DEFAULT_OUTPUT = "kge_eval/kge_ablation_v2_results.json"
DEFAULT_MODELS = ("DistMult", "RotatE")
DEFAULT_RELATION = "Microbe_disease_association"
SETTING_FULL = "full_graph"
SETTING_RELATION = "microbe_disease_only"


def batches_per_epoch(num_triples: int, batch_size: int) -> int:
    if num_triples <= 0:
        raise ValueError("Training triples must be positive.")
    if batch_size <= 0:
        raise ValueError("Batch size must be positive.")
    return int(math.ceil(num_triples / float(batch_size)))


def batch_size_for_exact_batches(num_triples: int, target_batches: int) -> int:
    """Return a positive batch size whose ceiling division is exactly the target.

    Not every target batch count is attainable for every number of triples.
    This function fails explicitly when exact optimizer-update matching cannot
    be achieved using one ordinary pass over the graph.
    """
    if num_triples <= 0:
        raise ValueError("Training triples must be positive.")
    if target_batches <= 0:
        raise ValueError("Target batches must be positive.")
    if target_batches > num_triples:
        raise ValueError(
            f"Cannot obtain {target_batches} non-empty batches from "
            f"{num_triples} triples."
        )
    if target_batches == 1:
        return num_triples

    lower = int(math.ceil(num_triples / float(target_batches)))
    upper = int(math.ceil(num_triples / float(target_batches - 1))) - 1
    if lower > upper or batches_per_epoch(num_triples, lower) != target_batches:
        raise ValueError(
            f"No integer batch size gives exactly {target_batches} batches "
            f"for {num_triples} triples."
        )
    return lower


def paired_difference(
    full_metrics: Mapping[str, float],
    relation_metrics: Mapping[str, float],
) -> Dict[str, Dict[str, Optional[float]]]:
    output: Dict[str, Dict[str, Optional[float]]] = {}
    for metric in full_metrics:
        full_value = float(full_metrics[metric])
        relation_value = float(relation_metrics[metric])
        difference = full_value - relation_value
        output[metric] = {
            "absolute": difference,
            "relative_percent": (
                100.0 * difference / relation_value if relation_value != 0.0 else None
            ),
        }
    return output


def aggregate_ablation_pairs(
    pairs: Sequence[Mapping[str, Any]],
) -> Dict[str, Any]:
    by_model: Dict[str, List[Mapping[str, Any]]] = {}
    for pair in pairs:
        if set(pair.get("settings", {})) != {SETTING_FULL, SETTING_RELATION}:
            continue
        by_model.setdefault(str(pair["model"]), []).append(pair)

    output: Dict[str, Any] = {}
    for model, model_pairs in sorted(by_model.items()):
        model_pairs = sorted(
            model_pairs, key=lambda item: int(item["training_seed"])
        )
        settings: Dict[str, Any] = {}
        for setting in (SETTING_FULL, SETTING_RELATION):
            settings[setting] = {
                "metrics": {
                    metric: summarize(
                        pair["settings"][setting]["metrics"][metric]
                        for pair in model_pairs
                    )
                    for metric in model_pairs[0]["settings"][setting]["metrics"]
                },
                "runtime_seconds": summarize(
                    pair["settings"][setting]["runtime_seconds"]
                    for pair in model_pairs
                ),
                "optimizer_updates": sorted(
                    {
                        int(pair["settings"][setting]["actual_optimizer_updates"])
                        for pair in model_pairs
                    }
                ),
            }
        differences: Dict[str, Any] = {}
        for metric in model_pairs[0]["paired_difference"]:
            absolute = [
                pair["paired_difference"][metric]["absolute"]
                for pair in model_pairs
            ]
            relative = [
                pair["paired_difference"][metric]["relative_percent"]
                for pair in model_pairs
                if pair["paired_difference"][metric]["relative_percent"] is not None
            ]
            differences[metric] = {
                "absolute": summarize(absolute),
                "relative_percent": summarize(relative) if relative else None,
            }
        output[model] = {
            "training_seeds": [
                int(pair["training_seed"]) for pair in model_pairs
            ],
            "settings": settings,
            "paired_full_minus_microbe_disease_only": differences,
        }
    return output


def make_counting_adam(torch_module: Any) -> Any:
    class CountingAdam(torch_module.optim.Adam):
        def __init__(self, *args: Any, **kwargs: Any) -> None:
            super().__init__(*args, **kwargs)
            self.step_count = 0

        def step(self, *args: Any, **kwargs: Any) -> Any:
            self.step_count += 1
            return super().step(*args, **kwargs)

    return CountingAdam


def train_one_setting(
    stack: Mapping[str, Any],
    model_name: str,
    factory: Any,
    training_seed: int,
    embedding_dim: int,
    epochs: int,
    batch_size: int,
    learning_rate: float,
    negatives: int,
    device: str,
    progress: bool,
) -> Dict[str, Any]:
    torch_module = stack["torch"]
    model_resolver = stack["model_resolver"]
    SLCWATrainingLoop = stack["SLCWATrainingLoop"]
    set_random_seed = stack["set_random_seed"]

    set_random_seed(training_seed)
    if torch_module.cuda.is_available():
        torch_module.backends.cudnn.benchmark = False
        torch_module.backends.cudnn.deterministic = True

    model = model_resolver.make(
        model_name,
        triples_factory=factory,
        embedding_dim=embedding_dim,
        random_seed=training_seed,
    ).to(device)
    optimizer_class = make_counting_adam(torch_module)
    training_loop = SLCWATrainingLoop(
        model=model,
        triples_factory=factory,
        optimizer=optimizer_class,
        optimizer_kwargs={"lr": learning_rate},
        negative_sampler="basic",
        negative_sampler_kwargs={"num_negs_per_pos": negatives},
        automatic_memory_optimization=False,
    )
    started = time.perf_counter()
    training_loop.train(
        triples_factory=factory,
        num_epochs=epochs,
        batch_size=batch_size,
        use_tqdm=progress,
    )
    return {
        "model": model,
        "optimizer_updates": int(training_loop.optimizer.step_count),
        "training_runtime_seconds": time.perf_counter() - started,
    }


def import_ablation_stack() -> Dict[str, Any]:
    stack = import_kge_stack()
    from pykeen.models import model_resolver
    from pykeen.training import SLCWATrainingLoop
    from pykeen.utils import set_random_seed

    stack.update(
        {
            "model_resolver": model_resolver,
            "SLCWATrainingLoop": SLCWATrainingLoop,
            "set_random_seed": set_random_seed,
        }
    )
    return stack


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Run a fixed-test, fixed-candidate-space, multi-seed ablation of "
            "full-graph versus microbe-disease-only KGE training."
        )
    )
    parser.add_argument("--triples", default=DEFAULT_TRIPLES)
    parser.add_argument("--output", default=DEFAULT_OUTPUT)
    parser.add_argument("--relation", default=DEFAULT_RELATION)
    parser.add_argument("--models", nargs="+", default=list(DEFAULT_MODELS))
    parser.add_argument(
        "--seeds",
        nargs="+",
        default=["38-42"],
        help="Training seeds; accepts spaces, commas, and inclusive ranges.",
    )
    parser.add_argument(
        "--split-seed",
        type=int,
        default=42,
        help="One frozen split seed shared by every model/training seed.",
    )
    parser.add_argument("--ratios", nargs=3, type=float, default=[0.90, 0.05, 0.05])
    parser.add_argument("--epochs", type=int, default=100)
    parser.add_argument("--embedding-dim", type=int, default=128)
    parser.add_argument(
        "--full-batch-size",
        type=int,
        default=8192,
        help=(
            "Full-graph batch size. The relation-only batch size is derived "
            "to produce the same number of optimizer updates per epoch."
        ),
    )
    parser.add_argument("--learning-rate", type=float, default=0.005)
    parser.add_argument("--negatives", type=int, default=16)
    parser.add_argument("--device", choices=("auto", "cpu", "cuda"), default="auto")
    parser.add_argument("--progress", action="store_true", help="Show PyKEEN progress bars.")
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Replace an existing v2 output file.",
    )
    parser.add_argument(
        "--check-only",
        action="store_true",
        help=(
            "Dependency-free smoke test: validate/hash the TSV and print the "
            "execution plan without importing PyTorch/PyKEEN or writing output."
        ),
    )
    return parser


def validate_positive_arguments(args: argparse.Namespace) -> None:
    for name in ("epochs", "embedding_dim", "full_batch_size", "negatives"):
        if int(getattr(args, name)) <= 0:
            raise ValueError(f"--{name.replace('_', '-')} must be positive.")
    if args.learning_rate <= 0:
        raise ValueError("--learning-rate must be positive.")


def run_check_only(
    args: argparse.Namespace,
    seeds: Sequence[int],
    models: Sequence[str],
    ratios: Sequence[float],
) -> None:
    scan = scan_labeled_triples(args.triples)
    relation_count = int(scan["relation_counts"].get(args.relation, 0))
    if relation_count == 0:
        raise ValueError(f"Relation absent from triples: {args.relation}")
    print(
        json.dumps(
            {
                "status": "check_only",
                "schema_version": SCHEMA_VERSION,
                "input": scan,
                "plan": {
                    "comparison": [SETTING_FULL, SETTING_RELATION],
                    "target_relation": args.relation,
                    "target_relation_triples_before_split": relation_count,
                    "models": list(models),
                    "training_seeds": list(seeds),
                    "split_seed": args.split_seed,
                    "split_ratios": list(ratios),
                    "epochs": args.epochs,
                    "embedding_dim": args.embedding_dim,
                    "full_graph_batch_size": args.full_batch_size,
                    "relation_only_batch_size": (
                        "derived after the frozen split to exactly match "
                        "optimizer updates per epoch"
                    ),
                    "learning_rate": args.learning_rate,
                    "negatives_per_positive": args.negatives,
                    "device_request": args.device,
                    "output_if_run": str(Path(args.output).resolve()),
                },
                "output_written": False,
            },
            indent=2,
        )
    )


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    validate_positive_arguments(args)
    seeds = parse_seed_tokens(args.seeds)
    models = parse_models(args.models)
    ratios = validate_ratios(args.ratios)

    if args.check_only:
        run_check_only(args, seeds, models, ratios)
        return 0

    output_path = Path(args.output)
    if output_path.exists() and not args.overwrite:
        parser.error(f"{output_path} already exists; pass --overwrite to replace it.")

    input_scan = scan_labeled_triples(args.triples)
    if args.relation not in input_scan["relation_counts"]:
        parser.error(f"Relation absent from triples: {args.relation}")

    stack = import_ablation_stack()
    np_module = stack["np"]
    torch_module = stack["torch"]
    TriplesFactory = stack["TriplesFactory"]
    RankBasedEvaluator = stack["RankBasedEvaluator"]
    device = resolve_device(args.device, torch_module)

    labeled = load_labeled_triples(args.triples, np_module)
    factory = TriplesFactory.from_labeled_triples(labeled)
    train, valid, test = factory.split(ratios, random_state=args.split_seed)
    relation_id = factory.relation_to_id[args.relation]
    train_relation = train.mapped_triples[
        train.mapped_triples[:, 1] == relation_id
    ]
    test_relation = test.mapped_triples[test.mapped_triples[:, 1] == relation_id]
    if int(train_relation.shape[0]) == 0:
        raise RuntimeError("Frozen split contains no target-relation training triples.")
    if int(test_relation.shape[0]) == 0:
        raise RuntimeError("Frozen split contains no target-relation test triples.")

    relation_factory = train.clone_and_exchange_triples(train_relation)
    if int(relation_factory.num_entities) != int(train.num_entities):
        raise RuntimeError("Relation-only factory did not preserve the entity mapping.")
    if relation_factory.entity_to_id != train.entity_to_id:
        raise RuntimeError("Relation-only factory changed the entity mapping.")
    if relation_factory.relation_to_id != train.relation_to_id:
        raise RuntimeError("Relation-only factory changed the relation mapping.")

    full_batches = batches_per_epoch(int(train.num_triples), args.full_batch_size)
    relation_batch_size = batch_size_for_exact_batches(
        int(relation_factory.num_triples), full_batches
    )
    relation_batches = batches_per_epoch(
        int(relation_factory.num_triples), relation_batch_size
    )
    if full_batches != relation_batches:
        raise RuntimeError("Internal error: planned optimizer updates do not match.")
    planned_updates = int(args.epochs * full_batches)

    split_metadata = {
        "split_seed": args.split_seed,
        "ratios": ratios,
        "train_triples": int(train.num_triples),
        "validation_triples": int(valid.num_triples),
        "test_triples": int(test.num_triples),
        "train_sha256": mapped_triples_sha256(train.mapped_triples),
        "validation_sha256": mapped_triples_sha256(valid.mapped_triples),
        "test_sha256": mapped_triples_sha256(test.mapped_triples),
        "entity_mapping_sha256": mapping_sha256(factory.entity_to_id),
        "relation_mapping_sha256": mapping_sha256(factory.relation_to_id),
        "target_relation": args.relation,
        "target_relation_id": int(relation_id),
        "target_relation_train_triples": int(train_relation.shape[0]),
        "target_relation_test_triples": int(test_relation.shape[0]),
        "target_relation_train_sha256": mapped_triples_sha256(train_relation),
        "target_relation_test_sha256": mapped_triples_sha256(test_relation),
        "candidate_entity_space": {
            "policy": "all entities in the original full graph for both settings",
            "num_entities": int(factory.num_entities),
            "mapping_sha256": mapping_sha256(factory.entity_to_id),
        },
        "evaluation": {
            "identical_test_triples_for_both_settings": True,
            "filtered_with": "full-graph train+validation+test positives",
            "rank_sides": "both head and tail",
            "rank_tie_handling": "realistic",
        },
    }
    budget = {
        "policy": (
            "Match optimizer updates exactly while exposing each model once per "
            "epoch to every edge in its own training graph."
        ),
        "claim_boundary": (
            "Optimizer updates and graph passes are matched; positive-example "
            "counts, batch sizes, negative-example counts, and FLOPs are not "
            "equal because graph sizes differ."
        ),
        "epochs": args.epochs,
        "full_graph": {
            "train_triples": int(train.num_triples),
            "batch_size": args.full_batch_size,
            "batches_per_epoch": full_batches,
            "planned_optimizer_updates": planned_updates,
            "positive_examples_per_all_epochs": int(train.num_triples) * args.epochs,
        },
        "microbe_disease_only": {
            "train_triples": int(relation_factory.num_triples),
            "batch_size": relation_batch_size,
            "batches_per_epoch": relation_batches,
            "planned_optimizer_updates": planned_updates,
            "positive_examples_per_all_epochs": (
                int(relation_factory.num_triples) * args.epochs
            ),
        },
    }
    helper_path = Path(__file__).with_name("kge_benchmark_v2.py")
    payload: Dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "script": {
            "path": str(Path(__file__).resolve()),
            "sha256": sha256_file(__file__),
            "helper_path": str(helper_path.resolve()),
            "helper_sha256": sha256_file(helper_path),
            "argv": sys.argv if argv is None else [Path(__file__).name, *argv],
        },
        "created_utc": utc_now(),
        "status": "running",
        "input": input_scan,
        "environment": environment_metadata(stack, device),
        "split": split_metadata,
        "configuration": {
            "models": models,
            "training_seeds": seeds,
            "embedding_dim": args.embedding_dim,
            "learning_rate": args.learning_rate,
            "optimizer": "Adam",
            "negative_sampler": "basic",
            "negatives_per_positive": args.negatives,
            "early_stopping": False,
            "paired_initialization": (
                "Each setting resets the same training seed before model creation."
            ),
        },
        "budget": budget,
        "pairs": [],
        "aggregate": {},
    }

    filters = [train.mapped_triples, valid.mapped_triples, test.mapped_triples]
    settings = (
        (SETTING_FULL, train, args.full_batch_size),
        (SETTING_RELATION, relation_factory, relation_batch_size),
    )
    for model_name in models:
        for training_seed in seeds:
            pair: Dict[str, Any] = {
                "model": model_name,
                "training_seed": training_seed,
                "split_seed": args.split_seed,
                "settings": {},
            }
            payload["pairs"].append(pair)
            for setting_name, setting_factory, batch_size in settings:
                setting_started = time.perf_counter()
                trained = train_one_setting(
                    stack=stack,
                    model_name=model_name,
                    factory=setting_factory,
                    training_seed=training_seed,
                    embedding_dim=args.embedding_dim,
                    epochs=args.epochs,
                    batch_size=batch_size,
                    learning_rate=args.learning_rate,
                    negatives=args.negatives,
                    device=device,
                    progress=args.progress,
                )
                # Collect the finished training loop first, so its optimizer state is not
                # still on the GPU while evaluation runs.
                gc.collect()
                if device == "cuda":
                    torch_module.cuda.empty_cache()
                evaluator = RankBasedEvaluator(filtered=True)
                metric_results = evaluator.evaluate(
                    model=trained["model"],
                    mapped_triples=test_relation,
                    additional_filter_triples=filters,
                    # A fixed, small evaluation batch. Without one, PyKEEN searches for the
                    # largest batch that fits by catching out-of-memory errors and halving,
                    # but torch 2.8 raises some of them as torch.AcceleratorError, which the
                    # search does not recognise, so the run aborts instead of retrying
                    # smaller. Ranks do not depend on the evaluation batch size.
                    batch_size=16,
                    use_tqdm=args.progress,
                )
                actual_updates = int(trained["optimizer_updates"])
                if actual_updates != planned_updates:
                    raise RuntimeError(
                        f"{setting_name} produced {actual_updates} optimizer updates; "
                        f"the explicit budget requires {planned_updates}."
                    )
                setting_record = {
                    "train_triples": int(setting_factory.num_triples),
                    "batch_size": int(batch_size),
                    "batches_per_epoch": int(
                        batches_per_epoch(int(setting_factory.num_triples), batch_size)
                    ),
                    "planned_optimizer_updates": planned_updates,
                    "actual_optimizer_updates": actual_updates,
                    "metrics": metric_dict(metric_results),
                    "training_runtime_seconds": trained["training_runtime_seconds"],
                    "runtime_seconds": time.perf_counter() - setting_started,
                }
                pair["settings"][setting_name] = setting_record
                payload["completed_settings"] = sum(
                    len(existing_pair["settings"])
                    for existing_pair in payload["pairs"]
                )
                payload["expected_settings"] = len(models) * len(seeds) * 2
                atomic_write_json(output_path, payload)
                print(
                    f"{model_name} seed={training_seed} {setting_name}: "
                    f"MRR={setting_record['metrics']['MRR']:.4f} "
                    f"Hits@10={setting_record['metrics']['Hits@10']:.4f} "
                    f"updates={actual_updates} "
                    f"({setting_record['runtime_seconds']:.1f}s)",
                    flush=True,
                )
                # Free this setting's model before the next one. The training loop and its
                # optimizer hold reference cycles, so their GPU tensors survive until the
                # cyclic garbage collector runs; without an explicit collection they pile up
                # across the twenty settings and, once past dedicated GPU memory, Windows
                # silently spills them into shared system memory and training slows by an
                # order of magnitude. This changes memory use only, not results.
                del trained, metric_results, evaluator
                gc.collect()
                if device == "cuda":
                    torch_module.cuda.empty_cache()

            pair["paired_difference"] = paired_difference(
                pair["settings"][SETTING_FULL]["metrics"],
                pair["settings"][SETTING_RELATION]["metrics"],
            )
            atomic_write_json(output_path, payload)

    payload["aggregate"] = aggregate_ablation_pairs(payload["pairs"])
    payload["status"] = "complete"
    payload["completed_utc"] = utc_now()
    atomic_write_json(output_path, payload)
    print(f"Saved complete v2 ablation -> {output_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
