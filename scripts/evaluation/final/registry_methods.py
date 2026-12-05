"""Pre-specified alternative scorers for the registry benchmark (see PROTOCOL.md).

  python registry_methods.py select     # KG-internal validation only; never reads the registry
  python registry_methods.py evaluate   # registry evaluation + permutation control, once

Run with the cih-base-final venv (Python 3.9, pinned torch/PyKEEN) on a CUDA GPU.
"""
import hashlib
import json
import math
import os
import random
import sys
import time
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
BUNDLE = HERE.parent / "cih-base-final-20261120"
sys.path.insert(0, str(BUNDLE))
os.chdir(BUNDLE)
import run_experiments as runner  # noqa: E402
import registry_strata as rs  # noqa: E402  (within-stratum helpers, already used for the manuscript)

OUT = HERE / "output"
SELECTION = OUT / "selection.json"
RESULT = OUT / "registry_result.json"
W_GRID = [round(i / 20, 2) for i in range(21)]
D_GRID = [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]
C_GRID = [0.01, 0.1, 1.0, 10.0]
C_DAMPING = 0.4
N_PERM_FAST, N_PERM_A = 20, 5
TOPK = 64
STRATA = ("high_degree", "lower_degree")


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def script_sha():
    return hashlib.sha256(Path(__file__).read_bytes()).hexdigest()


def write_new(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x", encoding="utf-8", newline="\n") as f:
        json.dump(data, f, indent=2, sort_keys=True)
        f.write("\n")


# ---------------------------------------------------------------- graph context

def context():
    import torch
    import kge_common as common
    import ctgov_benchmark_eval as e
    runner.verify()
    runner.verify_prepared()
    factory, train, valid, test = common.load_split(str(runner.TRIPLES))
    runner.check_factories(train, valid, test)
    e2i, r2i = factory.entity_to_id, factory.relation_to_id
    rel_gene = {"chemical": r2i["Chemical_gene_association"], "supplement": r2i["Supplement_gene_association"]}
    rel_dis = {"chemical": r2i["Chemical_disease_association"], "supplement": r2i["Supplement_disease_association"]}
    rel_gd = r2i["Gene_disease_association"]
    tr = train.mapped_triples.tolist()
    gene_edges = {k: sorted({(h, t) for h, r, t in tr if r == rid}) for k, rid in rel_gene.items()}
    gd_edges = sorted({(h, t) for h, r, t in tr if r == rel_gd})
    disease_space = sorted({t for _, t in gd_edges})
    known_direct = defaultdict(set)
    for part in (train, valid, test):
        for h, r, t in part.mapped_triples.tolist():
            if r in rel_dis.values():
                known_direct[h].add(t)
    genes = sorted(e2i[n] for n in e.node_ids(runner.DATA / "nodes.tsv", "Gene") if n in e2i)
    return dict(torch=torch, common=common, e=e, factory=factory, train=train, valid=valid, test=test,
                e2i=e2i, r2i=r2i, rel_gene=rel_gene, rel_dis=rel_dis, rel_gd=rel_gd,
                gene_edges=gene_edges, gd_edges=gd_edges, disease_space=disease_space,
                known_direct=known_direct, genes=genes,
                gene_tensor=torch.tensor(genes, device=common.DEVICE))


class Structure:
    """Degrees and adjacency of the scorer relations (possibly permuted)."""

    def __init__(self, gene_edges, gd_edges):
        self.sg = {k: defaultdict(set) for k in gene_edges}
        self.deg_s = {k: Counter() for k in gene_edges}
        self.deg_g_sg = {k: Counter() for k in gene_edges}
        for k, edges in gene_edges.items():
            for s, g in edges:
                self.sg[k][s].add(g)
                self.deg_s[k][s] += 1
                self.deg_g_sg[k][g] += 1
        self.gd = defaultdict(set)
        self.deg_g_gd, self.deg_d = Counter(), Counter()
        for g, d in gd_edges:
            self.gd[g].add(d)
            self.deg_g_gd[g] += 1
            self.deg_d[d] += 1

    def paths(self, kind, s, damping):
        pc, dw = Counter(), defaultdict(float)
        for g in self.sg[kind].get(s, ()):
            base = self.deg_s[kind][s] * self.deg_g_sg[kind][g] * self.deg_g_gd[g]
            for d in self.gd.get(g, ()):
                pc[d] += 1
                dw[d] += (base * self.deg_d[d]) ** (-damping)
        return pc, dw


def zscore(values):
    m = sum(values) / len(values)
    sd = math.sqrt(sum((v - m) ** 2 for v in values) / len(values))
    return [(v - m) / sd if sd > 0 else 0.0 for v in values]


def two_hop(ctx, model, s, kind):
    torch, dev = ctx["torch"], ctx["common"].DEVICE
    with torch.no_grad():
        first = model.score_t(torch.tensor([[s, ctx["rel_gene"][kind]]], device=dev)).flatten()
        top = torch.topk(first[ctx["gene_tensor"]], min(TOPK, ctx["gene_tensor"].shape[0]))
        genes = ctx["gene_tensor"][top.indices]
        second = model.score_t(torch.stack([genes, torch.full_like(genes, ctx["rel_gd"])], dim=1))[
            :, torch.tensor(ctx["disease_space"], device=dev)]
        comp = torch.logsumexp(top.values.unsqueeze(1) + second, dim=0)
    return [float(x) for x in comp]


def load_model(ctx, seed):
    ck = ctx["torch"].load(runner.RESULTS / ("registry_RotatE_%d" % seed) / "model.pt",
                           weights_only=False, map_location=ctx["common"].DEVICE)
    assert ck["training_seed"] == seed and ck["entity_to_id"] == ctx["e2i"]
    m = ck["model"].to(ctx["common"].DEVICE)
    m.eval()
    return m


def dwpc_scores(ctx, struct, s, kind, damping):
    dw = struct.paths(kind, s, damping)[1]
    return [dw.get(d, 0.0) for d in ctx["disease_space"]]


def degree_z(ctx, struct):
    return zscore([math.log1p(struct.deg_d[d]) for d in ctx["disease_space"]])


def features(ctx, struct, kind, s):
    pc, dw = struct.paths(kind, s, C_DAMPING)
    return [[math.log1p(pc[d]), math.log1p(100.0 * dw[d]), math.log1p(struct.deg_d[d])] for d in ctx["disease_space"]]


# ---------------------------------------------------------------- queries and ranking

def validation_queries(ctx):
    heads = {k: {s for s, _ in edges} for k, edges in ctx["gene_edges"].items()}
    space = set(ctx["disease_space"])
    answers = defaultdict(set)
    kinds = {v: k for k, v in ctx["rel_dis"].items()}
    for h, r, t in ctx["valid"].mapped_triples.tolist():
        if r in kinds and t in space and h in heads[kinds[r]]:
            answers[(h, kinds[r])].add(t)
    return [(s, kind, gold, ctx["known_direct"][s] | gold) for (s, kind), gold in sorted(answers.items())]


def registry_queries(ctx):
    bench = runner.read(BUNDLE / "registry/benchmark.json")
    e2i = ctx["e2i"]
    rec = runner.read(runner.RESULTS / "registry_strata/result.json")["per_seed"][0]["pair_ranks"]
    by = defaultdict(set)
    for p in rec:
        by[(e2i[p["substance_id"]], bench["type"][p["substance_id"]])].add(e2i[p["disease_id"]])
    assert sum(len(v) for v in by.values()) == 172
    return [(s, kind, gold, set(gold)) for (s, kind), gold in sorted(by.items())]


def evaluate_scores(ctx, queries, score_fn, high=None):
    """score_fn(s, kind) -> list aligned with disease_space. Returns overall (and within) ranks."""
    e, space = ctx["e"], ctx["disease_space"]
    overall, within = [], {k: [] for k in STRATA}
    for s, kind, gold, filt in queries:
        sc = dict(zip(space, score_fn(s, kind)))
        r = e.ranks_for(sc, gold, filt, space)
        overall.extend(r.values())
        if high is not None:
            w = rs.within_stratum_ranks(sc, gold, filt, space, high, e.ranks_for)
            for d, rank in w.items():
                within[rs.stratum_of(d, high)].append(rank)
    out = {"overall": e.summarize(overall)}
    if high is not None:
        out.update({"within_" + k: e.summarize(v) for k, v in within.items()})
    return out


def logistic(ctx, struct, C):
    from sklearn.linear_model import LogisticRegression
    import numpy as np
    heads = {k: {s for s, _ in edges} for k, edges in ctx["gene_edges"].items()}
    kinds = {v: k for k, v in ctx["rel_dis"].items()}
    space = set(ctx["disease_space"])
    pos = defaultdict(set)
    for h, r, t in ctx["train"].mapped_triples.tolist():
        if r in kinds and t in space and h in heads[kinds[r]]:
            pos[(h, kinds[r])].add(t)
    X, y = [], []
    for (s, kind), gold in sorted(pos.items()):
        for d, f in zip(ctx["disease_space"], features(ctx, struct, kind, s)):
            X.append(f)
            y.append(1 if d in gold else 0)
    X, y = np.array(X), np.array(y)
    mu, sd = X.mean(0), X.std(0)
    sd[sd == 0] = 1
    clf = LogisticRegression(C=C, max_iter=2000).fit((X - mu) / sd, y)

    def score(s, kind):
        F = (np.array(features(ctx, struct, kind, s)) - mu) / sd
        return list(F @ clf.coef_[0])
    return score, {"coef": clf.coef_[0].tolist(), "rows": int(len(y)), "positives": int(y.sum()),
                   "feature_names": ["log1p_path_count", "log1p_100_dwpc_0.4", "log1p_disease_degree"]}


def xswap(edges, rng, factor=10):
    edges = list(edges)
    present = set(edges)
    n = len(edges)
    for _ in range(factor * n):
        i, j = rng.randrange(n), rng.randrange(n)
        (a1, b1), (a2, b2) = edges[i], edges[j]
        if a1 == a2 or b1 == b2 or (a1, b2) in present or (a2, b1) in present:
            continue
        present.difference_update([(a1, b1), (a2, b2)])
        present.update([(a1, b2), (a2, b1)])
        edges[i], edges[j] = (a1, b2), (a2, b1)
    return sorted(edges)


# ---------------------------------------------------------------- phases

def select():
    assert not SELECTION.exists(), "Selection already made; inspect output/selection.json"
    ctx = context()
    runner.environment(gpu=True)
    struct = Structure(ctx["gene_edges"], ctx["gd_edges"])
    q = validation_queries(ctx)
    log("validation queries", len(q), "answers", sum(len(g) for _, _, g, _ in q))
    dz = degree_z(ctx, struct)
    report = {"validation_queries": len(q), "validation_answers": sum(len(g) for _, _, g, _ in q)}
    report["degree_baseline"] = evaluate_scores(ctx, q, lambda s, k: [float(struct.deg_d[d]) for d in ctx["disease_space"]])
    # A
    per_w = {w: [] for w in W_GRID}
    for seed in runner.SEEDS:
        model = load_model(ctx, seed)
        cache = {(s, k): zscore(two_hop(ctx, model, s, k)) for s, k, _, _ in q}
        for w in W_GRID:
            per_w[w].append(evaluate_scores(ctx, q, lambda s, k: [(1 - w) * a + w * b for a, b in zip(cache[(s, k)], dz)])["overall"]["MRR"])
        log("A seed", seed, "done")
    report["A_validation_mrr_by_w"] = {str(w): sum(v) / len(v) for w, v in per_w.items()}
    w_best = max(W_GRID, key=lambda w: (sum(per_w[w]) / len(per_w[w]), -w))
    # B
    report["B_validation_mrr_by_damping"] = {}
    for d in D_GRID:
        report["B_validation_mrr_by_damping"][str(d)] = evaluate_scores(
            ctx, q, lambda s, k: dwpc_scores(ctx, struct, s, k, d))["overall"]["MRR"]
    d_best = max(D_GRID, key=lambda d: (report["B_validation_mrr_by_damping"][str(d)], -d))
    # C
    report["C_validation_mrr_by_C"] = {}
    for C in C_GRID:
        fn, info = logistic(ctx, struct, C)
        report["C_validation_mrr_by_C"][str(C)] = evaluate_scores(ctx, q, fn)["overall"]["MRR"]
        log("C", C, report["C_validation_mrr_by_C"][str(C)], info["coef"])
    c_best = max(C_GRID, key=lambda c: (report["C_validation_mrr_by_C"][str(c)], -c))
    selection = {"A_w": w_best, "B_damping": d_best, "C_C": c_best, "script_sha256": script_sha(),
                 "protocol_sha256": hashlib.sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest(),
                 "registry_read": False, "validation": report}
    write_new(SELECTION, selection)
    log("selected", {k: selection[k] for k in ("A_w", "B_damping", "C_C")})


def evaluate():
    sel = runner.read(SELECTION)
    assert sel["script_sha256"] == script_sha(), "Script changed after selection"
    assert not RESULT.exists(), "Registry evaluation already run; inspect output/registry_result.json"
    ctx = context()
    runner.environment(gpu=True)
    struct = Structure(ctx["gene_edges"], ctx["gd_edges"])
    q = registry_queries(ctx)
    ordered = sorted(ctx["disease_space"], key=lambda d: (-struct.deg_d[d], d))
    high = set(ordered[: len(ordered) // 5])
    dz = degree_z(ctx, struct)
    res = {"selection": {k: sel[k] for k in ("A_w", "B_damping", "C_C")}}
    res["degree_baseline"] = evaluate_scores(ctx, q, lambda s, k: [float(struct.deg_d[d]) for d in ctx["disease_space"]], high)
    w, per_seed = sel["A_w"], []
    for seed in runner.SEEDS:
        model = load_model(ctx, seed)
        cache = {(s, k): two_hop(ctx, model, s, k) for s, k, _, _ in q}
        th = evaluate_scores(ctx, q, lambda s, k: cache[(s, k)], high)
        A = evaluate_scores(ctx, q, lambda s, k: [(1 - w) * a + w * b for a, b in zip(zscore(cache[(s, k)]), dz)], high)
        per_seed.append({"seed": seed, "two_hop": th, "A": A})
        log("registry A seed", seed, A["overall"]["MRR"])
    res["A_per_seed"] = per_seed
    res["B"] = evaluate_scores(ctx, q, lambda s, k: dwpc_scores(ctx, struct, s, k, sel["B_damping"]), high)
    fn, info = logistic(ctx, struct, sel["C_C"])
    res["C"] = evaluate_scores(ctx, q, fn, high)
    res["C_model"] = info
    write_new(OUT / "registry_real.json", res)
    log("real-graph registry results written")

    # permutation control
    perms = {"B": [], "C": [], "A_seed42": []}
    for i in range(N_PERM_FAST):
        rng = random.Random(1000 + i)
        pg = {k: xswap(v, rng) for k, v in ctx["gene_edges"].items()}
        pgd = xswap(ctx["gd_edges"], rng)
        ps = Structure(pg, pgd)
        assert all(ps.deg_d[d] == struct.deg_d[d] for d in ctx["disease_space"])
        perms["B"].append(evaluate_scores(ctx, q, lambda s, k: dwpc_scores(ctx, ps, s, k, sel["B_damping"]), high))
        pfn, _ = logistic(ctx, ps, sel["C_C"])
        perms["C"].append(evaluate_scores(ctx, q, pfn, high))
        log("perm", i, "B", perms["B"][-1]["overall"]["MRR"], "C", perms["C"][-1]["overall"]["MRR"])
        if i < N_PERM_A:
            perms["A_seed42"].append(permuted_rotate(ctx, pg, pgd, q, high, dz, w))
            log("perm", i, "A", perms["A_seed42"][-1]["overall"]["MRR"])
    res["permutations"] = perms
    real42 = next(p for p in per_seed if p["seed"] == 42)["A"]["overall"]["MRR"]
    res["permutation_p"] = {
        "B": (1 + sum(p["overall"]["MRR"] >= res["B"]["overall"]["MRR"] for p in perms["B"])) / (1 + N_PERM_FAST),
        "C": (1 + sum(p["overall"]["MRR"] >= res["C"]["overall"]["MRR"] for p in perms["C"])) / (1 + N_PERM_FAST),
        "A_seed42": (1 + sum(p["overall"]["MRR"] >= real42 for p in perms["A_seed42"])) / (1 + N_PERM_A)}
    res["script_sha256"] = script_sha()
    write_new(RESULT, res)
    log("done", res["permutation_p"])


def permuted_rotate(ctx, pg, pgd, q, high, dz, w):
    torch = ctx["torch"]
    from pykeen.triples import TriplesFactory
    replaced = set(ctx["rel_gene"].values()) | {ctx["rel_gd"]}
    keep = [row for row in ctx["train"].mapped_triples.tolist() if row[1] not in replaced]
    for k, edges in pg.items():
        keep += [[s, ctx["rel_gene"][k], g] for s, g in edges]
    keep += [[g, ctx["rel_gd"], d] for g, d in pgd]
    assert len(keep) == ctx["train"].num_triples
    tf = TriplesFactory(mapped_triples=torch.tensor(keep, dtype=torch.long),
                        entity_to_id=ctx["e2i"], relation_to_id=ctx["r2i"])
    proto = runner.read(BUNDLE / "historical/registry_protocol.json")
    model = ctx["e"].train_rotate(tf, dimension=proto["embedding_dimension"], epochs=proto["epochs"],
                                  learning_rate=proto["learning_rate"], batch_size=proto["batch_size"],
                                  negative_samples=proto["negative_samples"], seed=42)
    cache = {(s, k): two_hop(ctx, model, s, k) for s, k, _, _ in q}
    del model
    torch.cuda.empty_cache()
    return evaluate_scores(ctx, q, lambda s, k: [(1 - w) * a + w * b for a, b in zip(zscore(cache[(s, k)]), dz)], high)


if __name__ == "__main__":
    sys.path.insert(0, str(HERE.parent))
    import run_local  # noqa: F401  (applies the local environment check: Linux assertion removed)
    {"select": select, "evaluate": evaluate}[sys.argv[1]]()
