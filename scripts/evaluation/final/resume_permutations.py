"""Finish the permutation control after an interrupted `registry_methods.py evaluate`.

The real-graph registry results (output/registry_real.json) were written before the
interruption. Permutations are deterministic (XSwap rng seed 1000 + i, RotatE seed 42), so
they are recomputed from the start with the unchanged, hash-checked functions of
registry_methods.py. The B/C values of permutations 0-2 and the A values of permutations
0-1 printed before the interruption are checked against the recomputation.
"""
import hashlib
import random
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(HERE.parent))
import registry_methods as rm  # noqa: E402
import run_local  # noqa: E402,F401  (local environment check: Linux assertion removed)

LOGGED = {"B": [0.07530475521120791, 0.06325655821107211, 0.06961342305579277],
          "C": [0.10859727589291222, 0.1047361022258639, 0.08797404271012238],
          "A_seed42": [0.07294103353641439, 0.09902830755400858]}


def main():
    sel = rm.runner.read(rm.SELECTION)
    assert sel["script_sha256"] == rm.script_sha(), "registry_methods.py changed after selection"
    assert not rm.RESULT.exists(), "Final result already exists"
    res = rm.runner.read(rm.OUT / "registry_real.json")
    ctx = rm.context()
    rm.runner.environment(gpu=True)
    struct = rm.Structure(ctx["gene_edges"], ctx["gd_edges"])
    q = rm.registry_queries(ctx)
    ordered = sorted(ctx["disease_space"], key=lambda d: (-struct.deg_d[d], d))
    high = set(ordered[: len(ordered) // 5])
    dz = rm.degree_z(ctx, struct)
    check = rm.evaluate_scores(ctx, q, lambda s, k: [float(struct.deg_d[d]) for d in ctx["disease_space"]], high)
    assert check == res["degree_baseline"], "Registry setup differs from the interrupted run"
    w = sel["A_w"]
    perms = {"B": [], "C": [], "A_seed42": []}
    replay = {}
    for i in range(rm.N_PERM_FAST):
        rng = random.Random(1000 + i)
        pg = {k: rm.xswap(v, rng) for k, v in ctx["gene_edges"].items()}
        pgd = rm.xswap(ctx["gd_edges"], rng)
        ps = rm.Structure(pg, pgd)
        assert all(ps.deg_d[d] == struct.deg_d[d] for d in ctx["disease_space"])
        perms["B"].append(rm.evaluate_scores(ctx, q, lambda s, k: rm.dwpc_scores(ctx, ps, s, k, sel["B_damping"]), high))
        pfn, _ = rm.logistic(ctx, ps, sel["C_C"])
        perms["C"].append(rm.evaluate_scores(ctx, q, pfn, high))
        rm.log("perm", i, "B", perms["B"][-1]["overall"]["MRR"], "C", perms["C"][-1]["overall"]["MRR"])
        if i < rm.N_PERM_A:
            perms["A_seed42"].append(rm.permuted_rotate(ctx, pg, pgd, q, high, dz, w))
            rm.log("perm", i, "A", perms["A_seed42"][-1]["overall"]["MRR"])
    for key, values in LOGGED.items():
        replay[key] = [{"logged": v, "recomputed": perms[key][i]["overall"]["MRR"],
                        "equal": v == perms[key][i]["overall"]["MRR"]} for i, v in enumerate(values)]
    for key in ("B", "C"):
        assert all(x["equal"] for x in replay[key]), ("Deterministic permutation not reproduced", key, replay[key])
    res["permutations"] = perms
    res["replay_of_interrupted_run"] = replay
    real42 = next(p for p in res["A_per_seed"] if p["seed"] == 42)["A"]["overall"]["MRR"]
    res["permutation_p"] = {
        "B": (1 + sum(p["overall"]["MRR"] >= res["B"]["overall"]["MRR"] for p in perms["B"])) / (1 + rm.N_PERM_FAST),
        "C": (1 + sum(p["overall"]["MRR"] >= res["C"]["overall"]["MRR"] for p in perms["C"])) / (1 + rm.N_PERM_FAST),
        "A_seed42": (1 + sum(p["overall"]["MRR"] >= real42 for p in perms["A_seed42"])) / (1 + rm.N_PERM_A)}
    res["script_sha256"] = rm.script_sha()
    res["resume_script_sha256"] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
    rm.write_new(rm.RESULT, res)
    rm.log("done", res["permutation_p"], "A replay", replay["A_seed42"])


if __name__ == "__main__":
    main()
