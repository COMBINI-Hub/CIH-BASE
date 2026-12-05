"""Within-stratum re-scoring of the registry benchmark from the saved RotatE models.

Run from the root of the extracted cih-base-final-20261120 bundle after the five
registry_RotatE_<seed> jobs have completed. Nothing is trained.

Why: the original evaluator stratifies answers by training Gene--disease in-degree but
ranks every answer among all candidate diseases. The degree baseline therefore ranks
every high-degree disease above every lower-degree answer, so its lower-degree result
is fixed by construction. Here each answer is ranked only among the candidates of its
own stratum, which gives the baseline a fair comparison. Direct intervention--disease
scoring is additionally ranked over the same candidate diseases as two-hop retrieval.

Steps
1. Verify the bundle, the prepared split and the completed registry jobs.
2. Rebuild the evaluator's candidate space, eligibility and degree strata, and check
   them against each job's recorded metadata.
3. For each seed, load the saved model, recompute the original two-hop, degree and
   direct ranks, and require exact agreement with the recorded per-pair ranks.
4. Compute within-stratum ranks, same-candidate direct ranks and the expected score
   of a random ranking, then aggregate across seeds.
"""
import json
import math
import sys
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results" / "registry_strata"
STRATA = ("high_degree", "lower_degree")
METHODS = ("two_hop", "popularity", "direct")


# ---------- pure helpers (no torch; unit-tested locally) ----------

def stratum_of(disease, high_degree):
    return "high_degree" if disease in high_degree else "lower_degree"


def within_stratum_ranks(scores, gold, filtered, candidates, high_degree, ranks_for):
    """Rank each gold answer only among candidates in its own degree stratum."""
    ranks = {}
    for stratum in STRATA:
        pool = [c for c in candidates if stratum_of(c, high_degree) == stratum]
        answers = [g for g in gold if stratum_of(g, high_degree) == stratum]
        if answers:
            ranks.update(ranks_for(scores, answers, filtered, pool))
    return ranks


def random_expectation(answer, filtered, candidates):
    """Expected reciprocal rank and Hits@k when the answer's position is uniform."""
    m = 1 + sum(1 for c in candidates if c not in filtered and c != answer)
    harmonic = sum(1.0 / k for k in range(1, m + 1))
    return {"m": m, "RR": harmonic / m, "Hits@1": min(1, m) / m,
            "Hits@3": min(3, m) / m, "Hits@10": min(10, m) / m}


def summarize_expected(rows):
    if not rows:
        return {"n": 0}
    out = {"n": len(rows), "MRR": sum(r["RR"] for r in rows) / len(rows)}
    for k in ("Hits@1", "Hits@3", "Hits@10"):
        out[k] = sum(r[k] for r in rows) / len(rows)
    return out


def mean_sd(values):
    mean = sum(values) / len(values)
    var = sum((v - mean) ** 2 for v in values) / (len(values) - 1) if len(values) > 1 else 0.0
    return {"mean": mean, "sd_across_seeds": math.sqrt(var), "values": values}


def aggregate(per_seed, key):
    """per_seed: list of {analysis: {method: {stratum: metrics}}}; mean +- sample SD."""
    first = per_seed[0][key]
    out = {}
    for method, strata in first.items():
        out[method] = {}
        for stratum, metrics in strata.items():
            out[method][stratum] = {"n": metrics["n"]}
            for metric in metrics:
                if metric != "n":
                    out[method][stratum][metric] = mean_sd([s[key][method][stratum][metric] for s in per_seed])
    return out


def paired(per_seed, key, a, b, strata):
    out = {}
    for stratum in strata:
        out[stratum] = {}
        for metric in ("MRR", "Hits@10"):
            out[stratum][metric] = mean_sd([s[key][a][stratum][metric] - s[key][b][stratum][metric] for s in per_seed])
    return out


# ---------- bundle-dependent part ----------

def write_new(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="utf-8", newline="\n") as handle:
        json.dump(data, handle, indent=2, ensure_ascii=False, sort_keys=True)
        handle.write("\n")


def main():
    import run_experiments as runner
    assert not OUT.exists(), "results/registry_strata exists; inspect it instead of overwriting"
    runner.verify()
    runner.verify_prepared()
    runner.environment(gpu=True)
    jobs = ["registry_RotatE_%d" % s for s in runner.SEEDS]
    recorded = {}
    for job in jobs:
        assert (runner.RESULTS / job / "completed.json").exists(), "Job not completed: " + job
        recorded[job] = runner.validate_job(job)

    import torch
    import kge_common as common
    import ctgov_benchmark_eval as e

    factory, train, valid, test = common.load_split(str(runner.TRIPLES))
    runner.check_factories(train, valid, test)
    entity_to_id, relation_to_id = factory.entity_to_id, factory.relation_to_id
    benchmark = runner.read(ROOT / "registry/benchmark.json")
    held_out = {tuple(p) for p in benchmark["held_out"]}
    rel_gd = relation_to_id["Gene_disease_association"]
    rel_gene = {"supplement": relation_to_id["Supplement_gene_association"],
                "chemical": relation_to_id["Chemical_gene_association"]}
    rel_disease = {"supplement": relation_to_id["Supplement_disease_association"],
                   "chemical": relation_to_id["Chemical_disease_association"]}

    triples = train.mapped_triples
    train_gd = triples[triples[:, 1] == rel_gd]
    disease_space = sorted(set(train_gd[:, 2].tolist()))
    disease_set = set(disease_space)
    gene_ids = sorted(entity_to_id[n] for n in e.node_ids(runner.DATA / "nodes.tsv", "Gene") if n in entity_to_id)
    gene_tensor = torch.tensor(gene_ids, device=common.DEVICE)
    heads = {k: set(triples[triples[:, 1] == r][:, 0].tolist()) for k, r in rel_gene.items()}

    eligible, exclusions = [], Counter()
    for sub, dis in sorted(held_out):
        kind = benchmark["type"].get(sub)
        if sub not in entity_to_id or dis not in entity_to_id:
            exclusions["entity_not_in_embedding_space"] += 1
            continue
        if entity_to_id[dis] not in disease_set:
            exclusions["disease_not_in_training_two_hop_space"] += 1
            continue
        if entity_to_id[sub] not in heads[kind]:
            exclusions["substance_has_no_training_gene_edge"] += 1
            continue
        eligible.append((sub, dis))
    by_sub = defaultdict(set)
    for sub, dis in eligible:
        by_sub[sub].add(dis)

    popularity = Counter(train_gd[:, 2].tolist())
    ordered = sorted(disease_space, key=lambda d: (-popularity[d], d))
    high_degree = set(ordered[: max(1, len(ordered) // 5)])

    full = torch.cat([train.mapped_triples, valid.mapped_triples, test.mapped_triples], dim=0)
    direct_rel = set(rel_disease.values())
    known_direct = defaultdict(set)
    for h, r, t in full.tolist():
        if r in direct_rel:
            known_direct[h].add(t)
    all_diseases = sorted(entity_to_id[n] for n in e.node_ids(runner.DATA / "nodes.tsv", "Disease") if n in entity_to_id)
    assert disease_set <= set(all_diseases), "Two-hop candidates must be Disease nodes"

    setup = {"eligible_pairs": len(eligible), "eligible_substances": len(by_sub),
             "eligible_diseases": len({d for _, d in eligible}),
             "training_two_hop_disease_space": len(disease_space),
             "high_degree_diseases": len(high_degree),
             "eligibility_exclusions": dict(sorted(exclusions.items()))}
    for job in jobs:
        meta = recorded[job]["_meta"]
        for k, v in setup.items():
            assert meta[k] == v, (job, k, meta[k], v)

    # Expected score of a uniformly random ranking (seed-independent), two-hop filtering.
    expected = {"overall": [], "high_degree": [], "lower_degree": [], "within_high_degree": [], "within_lower_degree": []}
    for sub, gold_ids in sorted(by_sub.items()):
        gold = {entity_to_id[d] for d in gold_ids}
        for g in gold:
            s = stratum_of(g, high_degree)
            row = random_expectation(g, gold, disease_space)
            expected["overall"].append(row)
            expected[s].append(row)
            pool = [c for c in disease_space if stratum_of(c, high_degree) == s]
            expected["within_" + s].append(random_expectation(g, gold, pool))
    expected = {k: summarize_expected(v) for k, v in expected.items()}

    per_seed = []
    for job, seed in zip(jobs, runner.SEEDS):
        folder = runner.RESULTS / job
        checkpoint = torch.load(folder / "model.pt", weights_only=False, map_location=common.DEVICE)
        assert checkpoint["training_seed"] == seed and checkpoint["entity_to_id"] == entity_to_id
        assert checkpoint["relation_to_id"] == relation_to_id
        model = checkpoint["model"].to(common.DEVICE)
        model.eval()
        record = {(r["substance_id"], r["disease_id"]): r for r in recorded[job]["per_seed"][0]["pair_ranks"]}
        assert len(record) == len(eligible)
        mismatches, pairs = [], []
        with torch.no_grad():
            for sub, gold_ids in sorted(by_sub.items()):
                sub_n = entity_to_id[sub]
                kind = benchmark["type"][sub]
                gold = {entity_to_id[d] for d in gold_ids}
                first = model.score_t(torch.tensor([[sub_n, rel_gene[kind]]], device=common.DEVICE)).flatten()
                top = torch.topk(first[gene_tensor], min(recorded[job]["_meta"]["topk_genes"], gene_tensor.shape[0]))
                top_genes = gene_tensor[top.indices]
                second = model.score_t(torch.stack([top_genes, torch.full_like(top_genes, rel_gd)], dim=1))[
                    :, torch.tensor(disease_space, device=common.DEVICE)]
                composed = torch.logsumexp(top.values.unsqueeze(1) + second, dim=0)
                scores = {"two_hop": {d: float(composed[i]) for i, d in enumerate(disease_space)},
                          "popularity": {d: float(popularity[d]) for d in disease_space}}
                direct_tensor = model.score_t(torch.tensor([[sub_n, rel_disease[kind]]], device=common.DEVICE)).flatten()
                scores["direct"] = {d: float(direct_tensor[d]) for d in all_diseases}
                filt = {"two_hop": gold, "popularity": gold, "direct": gold | known_direct[sub_n]}

                original = {
                    "two_hop": e.ranks_for(scores["two_hop"], gold, gold, disease_space),
                    "popularity": e.ranks_for(scores["popularity"], gold, gold, disease_space),
                    "direct": e.ranks_for(scores["direct"], gold, filt["direct"], all_diseases)}
                same_space_direct = e.ranks_for(scores["direct"], gold, filt["direct"], disease_space)
                within = {m: within_stratum_ranks(scores[m], gold, filt[m], disease_space, high_degree, e.ranks_for)
                          for m in METHODS}
                for dis in sorted(gold_ids):
                    d = entity_to_id[dis]
                    old = record[(sub, dis)]
                    expected_stratum = stratum_of(d, high_degree)
                    for m in METHODS:
                        if old[m + "_rank"] != original[m][d]:
                            mismatches.append([sub, dis, m, old[m + "_rank"], original[m][d]])
                    if old["degree_stratum"] != expected_stratum:
                        mismatches.append([sub, dis, "stratum", old["degree_stratum"], expected_stratum])
                    pairs.append({"substance_id": sub, "disease_id": dis, "degree_stratum": expected_stratum,
                                  "two_hop_rank": original["two_hop"][d], "popularity_rank": original["popularity"][d],
                                  "direct_rank_all_diseases": original["direct"][d],
                                  "direct_rank_two_hop_candidates": same_space_direct[d],
                                  "within_stratum_two_hop_rank": within["two_hop"][d],
                                  "within_stratum_popularity_rank": within["popularity"][d],
                                  "within_stratum_direct_rank": within["direct"][d]})
        if mismatches:
            write_new(OUT / ("reproduction_failure_%d.json" % seed), {"seed": seed, "mismatches": mismatches})
            raise SystemExit("Seed %d: %d recorded ranks were not reproduced; nothing else written" % (seed, len(mismatches)))

        def pick(key, stratum=None):
            return [p[key] for p in pairs if stratum is None or p["degree_stratum"] == stratum]

        def block(key):
            out = {"overall": e.summarize(pick(key))}
            out.update({s: e.summarize(pick(key, s)) for s in STRATA})
            return out

        per_seed.append({
            "seed": seed,
            "reproduced_original_ranks": True,
            "original": {"two_hop": block("two_hop_rank"), "popularity": block("popularity_rank"),
                         "direct_all_diseases": block("direct_rank_all_diseases")},
            "within_stratum": {"two_hop": block("within_stratum_two_hop_rank"),
                               "popularity": block("within_stratum_popularity_rank"),
                               "direct_two_hop_candidates": block("within_stratum_direct_rank")},
            "same_candidates": {"direct_two_hop_candidates": block("direct_rank_two_hop_candidates"),
                                "two_hop": block("two_hop_rank")},
            "pair_ranks": pairs})
        print("Seed %d: all %d recorded pair ranks reproduced" % (seed, len(pairs)), flush=True)

    every = ("overall",) + STRATA
    result = {
        "_meta": {
            "purpose": "Within-stratum and same-candidate re-scoring of the registry benchmark; no training.",
            "within_stratum_policy": "Each answer is ranked only among two-hop candidate diseases in its own "
                                     "training Gene--disease in-degree stratum (top 20% versus the rest); "
                                     "filtering as in the original evaluator.",
            "same_candidate_direct_policy": "Direct intervention--disease scores ranked over the two-hop candidate "
                                            "diseases, filtering other reference conditions and known direct edges.",
            "random_policy": "Expected reciprocal rank and Hits@k under a uniformly random order of the same "
                             "candidates with two-hop filtering.",
            "seeds": list(runner.SEEDS),
            "setup": setup,
            "model_sha256": {job: runner.sha(runner.RESULTS / job / "model.pt") for job in jobs},
            "recorded_result_sha256": {job: runner.sha(runner.RESULTS / job / "result.json") for job in jobs},
            "script_sha256": runner.sha(Path(__file__)),
            "evaluator_sha256": runner.sha(ROOT / "ctgov_benchmark_eval.py"),
        },
        "random_expectation": expected,
        "aggregate": {key: aggregate(per_seed, key) for key in ("original", "within_stratum", "same_candidates")},
        "paired_differences": {
            "within_stratum_two_hop_minus_popularity": paired(per_seed, "within_stratum", "two_hop", "popularity", every),
            "original_two_hop_minus_popularity": paired(per_seed, "original", "two_hop", "popularity", every),
            "same_candidates_direct_minus_two_hop": paired(per_seed, "same_candidates", "direct_two_hop_candidates",
                                                           "two_hop", every),
        },
        "per_seed": per_seed,
    }
    write_new(OUT / "result.json", result)
    destination = ROOT / "registry-strata-results.zip"
    with zipfile.ZipFile(destination, "x", zipfile.ZIP_DEFLATED) as z:
        for p in sorted(OUT.rglob("*")):
            z.write(p, p.relative_to(ROOT))
    agg = result["aggregate"]
    for label, key, methods in (("within-stratum", "within_stratum", ("two_hop", "popularity", "direct_two_hop_candidates")),
                                ("same candidates", "same_candidates", ("two_hop", "direct_two_hop_candidates"))):
        for m in methods:
            for s in every:
                x = agg[key][m][s]
                print("%-16s %-26s %-13s n=%3d MRR=%.3f H@10=%.3f" % (label, m, s, x["n"], x["MRR"]["mean"], x["Hits@10"]["mean"]))
    print("Download:", destination)


if __name__ == "__main__":
    main()
