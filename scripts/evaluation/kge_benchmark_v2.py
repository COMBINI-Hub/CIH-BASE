#!/usr/bin/env python3
"""Reproducible multi-seed KGE benchmark for CIH-KG.

Version 2 keeps one frozen train/validation/test split for every model and
training seed. It records input/script hashes, split fingerprints, environment
details, and all hyperparameters, then reports per-seed results plus mean and
sample standard deviation.

The dependency-free ``--check-only`` mode validates and fingerprints the TSV
without importing PyTorch or PyKEEN and never writes an output file.
"""

from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import math
import os
import platform
import statistics
import sys
import tempfile
import time
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Iterable, List, Mapping, Optional, Sequence, Union


SCHEMA_VERSION = "2.0"
DEFAULT_TRIPLES = "kge_eval/all_triples.tsv"
DEFAULT_OUTPUT = "kge_eval/kge_benchmark_v2_results.json"
DEFAULT_MODELS = ("TransE", "DistMult", "ComplEx", "RotatE")
DEFAULT_SEEDS = (38, 39, 40, 41, 42)
DEFAULT_RELATIONS = (
    "Microbe_disease_association",
    "Supplement_physiology_association",
    "Gene_disease_association",
    "Acupoint_clinicaltrial_for_disease",
    "Supplement_gene_association",
    "Supplement_disease_association",
    "Supplement_adverse_reaction",
    "Acupoint_treats_disease",
    "Supplement_disease_effectiveness",
)
METRIC_KEYS = {
    "MRR": "both.realistic.inverse_harmonic_mean_rank",
    "Hits@1": "both.realistic.hits_at_1",
    "Hits@3": "both.realistic.hits_at_3",
    "Hits@10": "both.realistic.hits_at_10",
}


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def sha256_file(
    path: Union[os.PathLike, str], chunk_size: int = 1024 * 1024
) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        while True:
            chunk = handle.read(chunk_size)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


def parse_seed_tokens(tokens: Sequence[Union[str, int]]) -> List[int]:
    """Expand CLI seed tokens such as ``38-42``, ``38,39``, or ``42``."""
    seeds: List[int] = []
    for raw in tokens:
        for token in str(raw).split(","):
            token = token.strip()
            if not token:
                continue
            if "-" in token[1:]:
                left, right = token.split("-", 1)
                start, stop = int(left), int(right)
                step = 1 if stop >= start else -1
                seeds.extend(range(start, stop + step, step))
            else:
                seeds.append(int(token))
    unique: List[int] = []
    seen = set()
    for seed in seeds:
        if seed not in seen:
            seen.add(seed)
            unique.append(seed)
    if not unique:
        raise ValueError("At least one training seed is required.")
    return unique


def parse_models(tokens: Sequence[str]) -> List[str]:
    models: List[str] = []
    for raw in tokens:
        models.extend(x.strip() for x in raw.split(",") if x.strip())
    if not models:
        raise ValueError("At least one model is required.")
    return models


def validate_ratios(ratios: Sequence[float]) -> List[float]:
    values = [float(x) for x in ratios]
    if len(values) != 3 or any(x <= 0 for x in values):
        raise ValueError("--ratios requires three positive values.")
    if not math.isclose(sum(values), 1.0, rel_tol=0.0, abs_tol=1e-9):
        raise ValueError(f"Split ratios must sum to 1.0, got {sum(values):.12f}.")
    return values


def scan_labeled_triples(path: Union[os.PathLike, str]) -> Dict[str, Any]:
    """Validate the three-column input and return dependency-free summary metadata."""
    entities = set()
    relations: Counter[str] = Counter()
    rows = 0
    with open(path, encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            text = line.rstrip("\r\n")
            if not text:
                continue
            parts = text.split("\t")
            if len(parts) != 3 or any(not part for part in parts):
                raise ValueError(
                    f"{path}:{line_number}: expected three non-empty tab-separated fields."
                )
            head, relation, tail = parts
            entities.add(head)
            entities.add(tail)
            relations[relation] += 1
            rows += 1
    if rows == 0:
        raise ValueError(f"No triples found in {path}.")
    return {
        "path": str(Path(path).resolve()),
        "sha256": sha256_file(path),
        "triples": rows,
        "entities": len(entities),
        "relations": len(relations),
        "relation_counts": dict(sorted(relations.items())),
    }


def load_labeled_triples(path: Union[os.PathLike, str], np_module: Any) -> Any:
    rows: List[List[str]] = []
    with open(path, encoding="utf-8") as handle:
        for line_number, line in enumerate(handle, 1):
            text = line.rstrip("\r\n")
            if not text:
                continue
            parts = text.split("\t")
            if len(parts) != 3 or any(not part for part in parts):
                raise ValueError(
                    f"{path}:{line_number}: expected three non-empty tab-separated fields."
                )
            rows.append(parts)
    return np_module.asarray(rows, dtype=str)


def mapped_triples_sha256(mapped_triples: Any) -> str:
    array = mapped_triples.detach().cpu().contiguous().numpy()
    digest = hashlib.sha256()
    digest.update(str(array.shape).encode("ascii"))
    digest.update(str(array.dtype).encode("ascii"))
    digest.update(array.tobytes(order="C"))
    return digest.hexdigest()


def mapping_sha256(mapping: Mapping[str, int]) -> str:
    payload = json.dumps(
        sorted((str(key), int(value)) for key, value in mapping.items()),
        ensure_ascii=False,
        separators=(",", ":"),
    ).encode("utf-8")
    return hashlib.sha256(payload).hexdigest()


def metric_dict(metric_results: Any) -> Dict[str, float]:
    return {
        name: float(metric_results.get_metric(metric_key))
        for name, metric_key in METRIC_KEYS.items()
    }


def summarize(values: Iterable[float]) -> Dict[str, Any]:
    data = [float(value) for value in values]
    if not data:
        raise ValueError("Cannot summarize an empty collection.")
    return {
        "n": len(data),
        "mean": statistics.mean(data),
        "sd": statistics.stdev(data) if len(data) > 1 else None,
        "min": min(data),
        "max": max(data),
    }


def aggregate_benchmark_runs(runs: Sequence[Mapping[str, Any]]) -> Dict[str, Any]:
    by_model: Dict[str, List[Mapping[str, Any]]] = {}
    for run in runs:
        by_model.setdefault(str(run["model"]), []).append(run)
    output: Dict[str, Any] = {}
    for model, model_runs in sorted(by_model.items()):
        model_runs = sorted(model_runs, key=lambda item: int(item["training_seed"]))
        overall = {
            metric: summarize(run["metrics"][metric] for run in model_runs)
            for metric in METRIC_KEYS
        }
        relation_names = sorted(
            set().union(*(set(run.get("per_relation", {})) for run in model_runs))
        )
        per_relation: Dict[str, Any] = {}
        for relation in relation_names:
            available = [
                run["per_relation"][relation]
                for run in model_runs
                if relation in run.get("per_relation", {})
            ]
            per_relation[relation] = {
                "test_triples": sorted({int(item["test_triples"]) for item in available}),
                "metrics": {
                    metric: summarize(item["metrics"][metric] for item in available)
                    for metric in METRIC_KEYS
                },
            }
        output[model] = {
            "training_seeds": [int(run["training_seed"]) for run in model_runs],
            "overall": overall,
            "per_relation": per_relation,
            "runtime_seconds": summarize(run["runtime_seconds"] for run in model_runs),
        }
    return output


def package_version(distribution: str) -> Optional[str]:
    try:
        return importlib.metadata.version(distribution)
    except importlib.metadata.PackageNotFoundError:
        return None


def import_kge_stack() -> Dict[str, Any]:
    # PyKEEN 1.11.0 can encounter a Python 3.9 typing incompatibility with
    # class-resolver >=0.5. This compatibility shim is the same no-op type-hint
    # workaround used by the legacy benchmark.
    import class_resolver.func as class_resolver_func

    class_resolver_func.FunctionResolver.__class_getitem__ = classmethod(
        lambda cls, item: cls
    )

    import numpy as np
    import pykeen
    import torch
    from pykeen.evaluation import RankBasedEvaluator
    from pykeen.pipeline import pipeline
    from pykeen.triples import TriplesFactory

    return {
        "np": np,
        "pykeen": pykeen,
        "torch": torch,
        "RankBasedEvaluator": RankBasedEvaluator,
        "pipeline": pipeline,
        "TriplesFactory": TriplesFactory,
    }


def resolve_device(requested: str, torch_module: Any) -> str:
    if requested == "auto":
        return "cuda" if torch_module.cuda.is_available() else "cpu"
    if requested == "cuda" and not torch_module.cuda.is_available():
        raise RuntimeError("--device cuda was requested, but CUDA is unavailable.")
    return requested


def environment_metadata(stack: Mapping[str, Any], device: str) -> Dict[str, Any]:
    torch_module = stack["torch"]
    gpu_name = None
    if device == "cuda":
        gpu_name = torch_module.cuda.get_device_name(torch_module.cuda.current_device())
    return {
        "python": sys.version,
        "python_executable": sys.executable,
        "platform": platform.platform(),
        "machine": platform.machine(),
        "processor": platform.processor(),
        "working_directory": str(Path.cwd().resolve()),
        "device": device,
        "cuda_available": bool(torch_module.cuda.is_available()),
        "cuda_runtime": torch_module.version.cuda,
        "cudnn_version": (
            torch_module.backends.cudnn.version()
            if torch_module.backends.cudnn.is_available()
            else None
        ),
        "gpu_name": gpu_name,
        "packages": {
            "torch": package_version("torch"),
            "pykeen": package_version("pykeen"),
            "class-resolver": package_version("class-resolver"),
            "numpy": package_version("numpy"),
            "scipy": package_version("scipy"),
            "pandas": package_version("pandas"),
        },
        "pythonhashseed": os.environ.get("PYTHONHASHSEED"),
    }


def atomic_write_json(
    path: Union[os.PathLike, str], payload: Mapping[str, Any]
) -> None:
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    temporary_name = None
    try:
        with tempfile.NamedTemporaryFile(
            mode="w",
            encoding="utf-8",
            dir=target.parent,
            prefix=f".{target.name}.",
            suffix=".tmp",
            delete=False,
        ) as handle:
            temporary_name = handle.name
            json.dump(payload, handle, indent=2, ensure_ascii=False)
            handle.write("\n")
        os.replace(temporary_name, target)
    finally:
        if temporary_name and os.path.exists(temporary_name):
            os.unlink(temporary_name)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Run a fixed-split, multi-seed CIH-KG embedding benchmark with "
            "full provenance and mean/SD aggregation."
        )
    )
    parser.add_argument("--triples", default=DEFAULT_TRIPLES)
    parser.add_argument("--output", default=DEFAULT_OUTPUT)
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
    parser.add_argument("--batch-size", type=int, default=8192)
    parser.add_argument("--learning-rate", type=float, default=0.005)
    parser.add_argument("--negatives", type=int, default=16)
    parser.add_argument("--device", choices=("auto", "cpu", "cuda"), default="auto")
    parser.add_argument(
        "--relations",
        nargs="*",
        default=list(DEFAULT_RELATIONS),
        help="Relations for a per-relation breakdown; pass an empty list to omit it.",
    )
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
    for name in ("epochs", "embedding_dim", "batch_size", "negatives"):
        if int(getattr(args, name)) <= 0:
            raise ValueError(f"--{name.replace('_', '-')} must be positive.")
    if args.learning_rate <= 0:
        raise ValueError("--learning-rate must be positive.")


def run_check_only(
    args: argparse.Namespace, seeds: Sequence[int], models: Sequence[str], ratios: Sequence[float]
) -> None:
    scan = scan_labeled_triples(args.triples)
    missing_relations = sorted(set(args.relations) - set(scan["relation_counts"]))
    if missing_relations:
        raise ValueError(f"Requested relations absent from the triples: {missing_relations}")
    print(
        json.dumps(
            {
                "status": "check_only",
                "schema_version": SCHEMA_VERSION,
                "input": scan,
                "plan": {
                    "models": list(models),
                    "training_seeds": list(seeds),
                    "split_seed": args.split_seed,
                    "split_ratios": list(ratios),
                    "epochs": args.epochs,
                    "embedding_dim": args.embedding_dim,
                    "batch_size": args.batch_size,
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
    missing_relations = sorted(set(args.relations) - set(input_scan["relation_counts"]))
    if missing_relations:
        parser.error(f"Requested relations absent from the triples: {missing_relations}")

    stack = import_kge_stack()
    np_module = stack["np"]
    torch_module = stack["torch"]
    TriplesFactory = stack["TriplesFactory"]
    RankBasedEvaluator = stack["RankBasedEvaluator"]
    pipeline = stack["pipeline"]
    device = resolve_device(args.device, torch_module)

    labeled = load_labeled_triples(args.triples, np_module)
    factory = TriplesFactory.from_labeled_triples(labeled)
    train, valid, test = factory.split(ratios, random_state=args.split_seed)
    split_meta = {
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
        "candidate_entity_space": "all entities",
        "filtered_with": "train+validation+test positives",
        "rank_sides": "both head and tail",
        "rank_tie_handling": "realistic",
    }
    config = {
        "models": models,
        "training_seeds": seeds,
        "epochs": args.epochs,
        "embedding_dim": args.embedding_dim,
        "batch_size": args.batch_size,
        "learning_rate": args.learning_rate,
        "negative_sampler": "basic",
        "negatives_per_positive": args.negatives,
        "optimizer": "Adam",
        "early_stopping": False,
        "per_relation_targets": list(args.relations),
    }
    payload: Dict[str, Any] = {
        "schema_version": SCHEMA_VERSION,
        "script": {
            "path": str(Path(__file__).resolve()),
            "sha256": sha256_file(__file__),
            "argv": sys.argv if argv is None else [Path(__file__).name, *argv],
        },
        "created_utc": utc_now(),
        "status": "running",
        "input": input_scan,
        "environment": environment_metadata(stack, device),
        "split": split_meta,
        "configuration": config,
        "runs": [],
        "aggregate": {},
    }

    filters = [train.mapped_triples, valid.mapped_triples, test.mapped_triples]
    relation_to_id = factory.relation_to_id
    test_mapped = test.mapped_triples

    for model_name in models:
        for training_seed in seeds:
            started = time.perf_counter()
            evaluator = RankBasedEvaluator(filtered=True)
            result = pipeline(
                training=train,
                validation=valid,
                testing=test,
                model=model_name,
                model_kwargs={"embedding_dim": args.embedding_dim},
                optimizer="Adam",
                optimizer_kwargs={"lr": args.learning_rate},
                negative_sampler="basic",
                negative_sampler_kwargs={"num_negs_per_pos": args.negatives},
                training_kwargs={
                    "num_epochs": args.epochs,
                    "batch_size": args.batch_size,
                    "use_tqdm": args.progress,
                },
                evaluator=evaluator,
                evaluation_kwargs={"use_tqdm": args.progress},
                random_seed=training_seed,
                device=device,
            )
            per_relation: Dict[str, Any] = {}
            relation_evaluator = RankBasedEvaluator(filtered=True)
            for relation in args.relations:
                relation_id = relation_to_id[relation]
                mask = test_mapped[:, 1] == relation_id
                count = int(mask.sum().item())
                if count == 0:
                    continue
                relation_metrics = relation_evaluator.evaluate(
                    model=result.model,
                    mapped_triples=test_mapped[mask],
                    additional_filter_triples=filters,
                    use_tqdm=args.progress,
                )
                per_relation[relation] = {
                    "test_triples": count,
                    "metrics": metric_dict(relation_metrics),
                }
            run_record = {
                "model": model_name,
                "training_seed": training_seed,
                "split_seed": args.split_seed,
                "metrics": metric_dict(result.metric_results),
                "per_relation": per_relation,
                "runtime_seconds": time.perf_counter() - started,
            }
            payload["runs"].append(run_record)
            payload["completed_runs"] = len(payload["runs"])
            payload["expected_runs"] = len(models) * len(seeds)
            atomic_write_json(output_path, payload)
            print(
                f"{model_name} seed={training_seed}: "
                f"MRR={run_record['metrics']['MRR']:.4f} "
                f"Hits@10={run_record['metrics']['Hits@10']:.4f} "
                f"({run_record['runtime_seconds']:.1f}s)",
                flush=True,
            )
            del result
            if device == "cuda":
                torch_module.cuda.empty_cache()

    payload["aggregate"] = aggregate_benchmark_runs(payload["runs"])
    payload["status"] = "complete"
    payload["completed_utc"] = utc_now()
    atomic_write_json(output_path, payload)
    print(f"Saved complete v2 benchmark -> {output_path}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
