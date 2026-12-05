"""Amendment (2026-11-29, after the 20-permutation result): extend the B and C permutation
control from 20 to 100 degree-preserving permutations so the empirical p-value is not
bounded at 1/21. Permutations 20-99 use XSwap rng seeds 1020-1099, continuing the original
scheme; permutations 0-19 are taken from output/registry_result.json and permutation 0 is
recomputed as a determinism check. A (RotatE retraining, ~5.5 min each) stays at 5.
Writes output/registry_result_100perm.json; the 20-permutation result is kept unchanged.
"""
import hashlib
import random
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import registry_methods as rm  # noqa: E402
import run_local  # noqa: E402,F401

N_TOTAL = 100
OUT = rm.OUT / "registry_result_100perm.json"


def p_value(real, values):
    return (1 + sum(v >= real for v in values)) / (1 + len(values))


def main():
    assert not OUT.exists()
    base = rm.runner.read(rm.RESULT)
    sel = rm.runner.read(rm.SELECTION)
    assert sel["script_sha256"] == rm.script_sha() == base["script_sha256"]
    ctx = rm.context()
    rm.runner.environment(gpu=True)
    struct = rm.Structure(ctx["gene_edges"], ctx["gd_edges"])
    q = rm.registry_queries(ctx)
    ordered = sorted(ctx["disease_space"], key=lambda d: (-struct.deg_d[d], d))
    high = set(ordered[: len(ordered) // 5])
    perms = {"B": list(base["permutations"]["B"]), "C": list(base["permutations"]["C"])}
    assert len(perms["B"]) == len(perms["C"]) == rm.N_PERM_FAST
    for i in [0] + list(range(rm.N_PERM_FAST, N_TOTAL)):
        rng = random.Random(1000 + i)
        pg = {k: rm.xswap(v, rng) for k, v in ctx["gene_edges"].items()}
        pgd = rm.xswap(ctx["gd_edges"], rng)
        ps = rm.Structure(pg, pgd)
        b = rm.evaluate_scores(ctx, q, lambda s, k: rm.dwpc_scores(ctx, ps, s, k, sel["B_damping"]), high)
        pfn, _ = rm.logistic(ctx, ps, sel["C_C"])
        c = rm.evaluate_scores(ctx, q, pfn, high)
        if i == 0:
            assert b == perms["B"][0] and c == perms["C"][0], "Permutation 0 not reproduced"
            rm.log("perm 0 reproduced exactly")
            continue
        perms["B"].append(b)
        perms["C"].append(c)
        rm.log("perm", i, "B", b["overall"]["MRR"], "C", c["overall"]["MRR"])
    res = dict(base)
    res["permutations"] = dict(base["permutations"], B=perms["B"], C=perms["C"])
    res["permutation_p"] = dict(base["permutation_p"])
    res["permutation_p_by_ranking"] = {}
    for m in ("B", "C"):
        res["permutation_p"][m] = p_value(res[m]["overall"]["MRR"], [p["overall"]["MRR"] for p in perms[m]])
        res["permutation_p_by_ranking"][m] = {
            k: {"MRR": p_value(res[m][k]["MRR"], [p[k]["MRR"] for p in perms[m]]),
                "Hits@10": p_value(res[m][k]["Hits@10"], [p[k]["Hits@10"] for p in perms[m]])}
            for k in res[m]}
    res["amendment"] = __doc__.strip()
    res["extend_script_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    rm.write_new(OUT, res)
    rm.log("done", res["permutation_p"], res["permutation_p_by_ranking"])


if __name__ == "__main__":
    main()
