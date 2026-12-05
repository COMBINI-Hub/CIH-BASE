"""Amendment 2 (see PROTOCOL.md): joint validation selection of the path-feature model's
DWPC damping and regularization, one registry evaluation of the selected model with 100
degree-preserving rewirings, and a full post-hoc registry sensitivity analysis.

  python amend_path_feature.py select     # validation only; never reads the registry
  python amend_path_feature.py evaluate   # registry, once
"""
import hashlib
import random
import statistics as st
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import registry_methods as rm  # noqa: E402  (unchanged, hash-checked functions)
import run_local  # noqa: E402,F401

SEL = rm.OUT / "amendment_selection.json"
RES = rm.OUT / "amendment_result.json"
N_PERM = 100


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def features(ctx, struct, kind, s, damping):
    pc, _ = struct.paths(kind, s, 0.0)
    _, dw = struct.paths(kind, s, damping)
    return [[rm.math.log1p(pc[d]), rm.math.log1p(100.0 * dw[d]), rm.math.log1p(struct.deg_d[d])]
            for d in ctx["disease_space"]]


def training_rows(ctx):
    heads = {k: {s for s, _ in e} for k, e in ctx["gene_edges"].items()}
    kinds = {v: k for k, v in ctx["rel_dis"].items()}
    space = set(ctx["disease_space"])
    pos = {}
    for h, r, t in ctx["train"].mapped_triples.tolist():
        if r in kinds and t in space and h in heads[kinds[r]]:
            pos.setdefault((h, kinds[r]), set()).add(t)
    return sorted(pos.items())


def fit(ctx, struct, damping, C, rows):
    """Same model as registry_methods.logistic, with the DWPC damping as a parameter."""
    import numpy as np
    from sklearn.linear_model import LogisticRegression
    X, y = [], []
    for (s, kind), gold in rows:
        for d, f in zip(ctx["disease_space"], features(ctx, struct, kind, s, damping)):
            X.append(f)
            y.append(1 if d in gold else 0)
    X, y = np.array(X), np.array(y)
    mu, sd = X.mean(0), X.std(0)
    sd[sd == 0] = 1
    clf = LogisticRegression(C=C, max_iter=2000).fit((X - mu) / sd, y)

    def score(s, kind):
        return list(((np.array(features(ctx, struct, kind, s, damping)) - mu) / sd) @ clf.coef_[0])
    return score, clf.coef_[0].tolist()


def select():
    assert not SEL.exists()
    base = rm.runner.read(rm.SELECTION)
    assert base["script_sha256"] == rm.script_sha()
    ctx = rm.context()
    rm.runner.environment(gpu=True)
    struct = rm.Structure(ctx["gene_edges"], ctx["gd_edges"])
    q = rm.validation_queries(ctx)
    rows = training_rows(ctx)
    grid = {}
    for d in rm.D_GRID:
        for C in rm.C_GRID:
            fn, coef = fit(ctx, struct, d, C, rows)
            grid["%s|%s" % (d, C)] = {"d": d, "C": C, "MRR": rm.evaluate_scores(ctx, q, fn)["overall"]["MRR"], "coef": coef}
            rm.log("validation d", d, "C", C, grid["%s|%s" % (d, C)]["MRR"])
    # Consistency with the original selection run (d = 0.4 cells were computed there too).
    for C in rm.C_GRID:
        assert grid["0.4|%s" % C]["MRR"] == base["validation"]["C_validation_mrr_by_C"][str(C)], C
    best = max(grid.values(), key=lambda g: (g["MRR"], -g["d"], -g["C"]))
    rm.write_new(SEL, {"d": best["d"], "C": best["C"], "validation_grid": grid, "registry_read": False,
                       "script_sha256": sha(__file__), "registry_methods_sha256": rm.script_sha(),
                       "protocol_sha256": sha(HERE / "PROTOCOL.md")})
    rm.log("selected d", best["d"], "C", best["C"], "validation MRR", best["MRR"])


def evaluate():
    sel = rm.runner.read(SEL)
    assert sel["script_sha256"] == sha(__file__) and sel["registry_methods_sha256"] == rm.script_sha()
    assert not RES.exists()
    base_sel = rm.runner.read(rm.SELECTION)
    prior = rm.runner.read(rm.OUT / "registry_result_100perm.json")
    ctx = rm.context()
    rm.runner.environment(gpu=True)
    struct = rm.Structure(ctx["gene_edges"], ctx["gd_edges"])
    q = rm.registry_queries(ctx)
    ordered = sorted(ctx["disease_space"], key=lambda d: (-struct.deg_d[d], d))
    high = set(ordered[: len(ordered) // 5])
    dz = rm.degree_z(ctx, struct)
    rows = training_rows(ctx)
    res = {"selection": {"d": sel["d"], "C": sel["C"]}}

    # primary: jointly selected path-feature model
    fn, coef = fit(ctx, struct, sel["d"], sel["C"], rows)
    res["primary"] = rm.evaluate_scores(ctx, q, fn, high)
    res["primary_coef"] = coef
    rm.log("primary registry", res["primary"]["overall"])

    # full sensitivity grids on the registry (post hoc)
    sens = {"path_feature": {}, "dwpc": {}, "hybrid": {}}
    for d in rm.D_GRID:
        sens["dwpc"][str(d)] = rm.evaluate_scores(ctx, q, lambda s, k: rm.dwpc_scores(ctx, struct, s, k, d), high)
        for C in rm.C_GRID:
            f2, _ = fit(ctx, struct, d, C, rows)
            sens["path_feature"]["%s|%s" % (d, C)] = rm.evaluate_scores(ctx, q, f2, high)
    caches = []
    for seed in rm.runner.SEEDS:
        model = rm.load_model(ctx, seed)
        caches.append({(s, k): rm.zscore(rm.two_hop(ctx, model, s, k)) for s, k, _, _ in q})
    for w in rm.W_GRID:
        per = [rm.evaluate_scores(ctx, q, lambda s, k: [(1 - w) * a + w * b for a, b in zip(c[(s, k)], dz)], high) for c in caches]
        sens["hybrid"][str(w)] = {k: {m: st.mean(p[k][m] for p in per) for m in ("MRR", "Hits@10")} for k in per[0]}
    res["sensitivity"] = sens
    # consistency with already reported values
    assert sens["dwpc"][str(base_sel["B_damping"])] == prior["B"]
    assert sens["path_feature"]["0.4|%s" % base_sel["C_C"]] == prior["C"]
    assert abs(sens["hybrid"][str(base_sel["A_w"])]["overall"]["MRR"] - st.mean(p["A"]["overall"]["MRR"] for p in prior["A_per_seed"])) < 1e-12
    rm.log("sensitivity done; reproduces reported B, original C and hybrid exactly")

    # 100 degree-preserving rewirings for the primary model (same rewirings as B)
    perms = []
    for i in range(N_PERM):
        rng = random.Random(1000 + i)
        pg = {k: rm.xswap(v, rng) for k, v in ctx["gene_edges"].items()}
        pgd = rm.xswap(ctx["gd_edges"], rng)
        ps = rm.Structure(pg, pgd)
        if i == 0:
            check = rm.evaluate_scores(ctx, q, lambda s, k: rm.dwpc_scores(ctx, ps, s, k, base_sel["B_damping"]), high)
            assert check == prior["permutations"]["B"][0], "Rewiring 0 differs from the reported control"
        pf, _ = fit(ctx, ps, sel["d"], sel["C"], rows)
        perms.append(rm.evaluate_scores(ctx, q, pf, high))
        rm.log("perm", i, perms[-1]["overall"]["MRR"])
    res["permutations"] = perms
    res["permutation_p"] = {k: {m: (1 + sum(p[k][m] >= res["primary"][k][m] for p in perms)) / (1 + N_PERM)
                                for m in ("MRR", "Hits@10")} for k in res["primary"]}
    res["script_sha256"] = sha(__file__)
    rm.write_new(RES, res)
    rm.log("done", res["permutation_p"])


if __name__ == "__main__":
    {"select": select, "evaluate": evaluate}[sys.argv[1]]()
