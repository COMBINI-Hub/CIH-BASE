# Rebuilding CIH-KG v1.0 locally

This repository ships the code, not the graph. Once you have obtained the source layers
(see [`../sources/ACQUISITION.md`](../sources/ACQUISITION.md)), these steps rebuild the
graph and reproduce the manuscript's numbers.

---

## Environment

Two interpreters are needed, because the GPU stack pins an older Python.

| Purpose | Interpreter | Packages |
|---|---|---|
| Construction (steps 1-17) | Python 3.9 (used for the v1.0 tables) | `biocypher`, `pandas`, `rdflib` |
| Evaluation (steps A-J) | Python 3.9 | `torch` (CUDA build), `pykeen==1.11.0`, `class-resolver==0.5.5` |

All construction scripts use bare relative filenames, so **run them from the repository
root**, not from `scripts/construction/`.

---

## Part 1: build the graph

Run in exactly this order. The dependency chain is real: several scripts read files that
earlier scripts write.

```
 1  export_full_kg.py                    FoodOn OWL -> foodon_nodes.csv, foodon_edges.csv
 2  extract_cam_subset.py                FoodOn CIH slice
 3  extract_chebi_subset.py
 4  extract_gmrepo_subset.py
 5  extract_hgnc_subset.py
 6  extract_ctd_drugbank_crosskg.py
 7  extract_idisk2_subset.py
 8  extract_acukg_subset.py
 9  extract_disbiome_subset.py           writes disbiome_required_taxa.csv (step 10 needs it)
10  extract_ncbi_subset.py               reads cam_edges + gmrepo/disbiome required taxa
11  extract_suppkg_subset.py             reads ncbi_cam_nodes (so it MUST follow step 10)
12  extract_napdi_subset.py
13  fetch_kampodb_snapshot.py            KampoDB REST API -> kampodb/raw/<date>/
14  extract_kampodb_subset.py
15  extract_us_fdc_subset.py
16  build_cam_kg.py                      BioCypher build -> biocypher-out/
17  build_cih_kg_v1.py                   -> CIH-KG-v1.0/cih_kg_{nodes,edges}.tsv,
                                          with an evidence_tier on every edge
```

`build_cam_kg.py` requires `schema_config.yaml` (shipped at the repository root) and reads
55 intermediate CSVs from the working directory. `build_cih_kg_v1.py` requires
`biolink_relation_mapping_active.csv` (also shipped).

### Expected result

```
111,893 nodes   963,604 edge records   957,624 unique triples
14 node types   26 relationship types   0 dangling endpoints
evidence tiers: composition 421,778 | predicted 270,530 | curated 251,986 |
                literature_mined 17,850 | ontology 1,460
```

---

## Part 2: reproduce the manuscript numbers

```
A  py -3.11 kge_extract.py
      -> kge_eval/all_triples.tsv
      Verify: SHA-256 must equal
      9c87030287ce5c7a8dee09a4b824be6521c9aa8b6d0e71a4e49c69c7414a5491
      If it does not match, stop: the graph differs from the evaluated snapshot.

B  py -3.11 freeze_ctgov_mapping_catalog.py
C  py -3.11 ctgov_benchmark.py                 (reuses the cached registry snapshot
                                                 unless you pass --refresh)
D  py -3.11 prepare_ctgov_mapping_review.py

E  py -3.9  run_tests.py -v                       (17 tests)

F  py -3.9  kge_benchmark_v2.py --models TransE DistMult ComplEx --seeds 42 \
              --output kge_eval/kge_benchmark_v2_comparator_results.json
G  py -3.9  kge_benchmark_v2.py --models RotatE --seeds 38-42
H  py -3.9  kge_ablation_v2.py --models DistMult RotatE --seeds 38-42
I  py -3.9  ctgov_benchmark_eval.py --seeds 38,39,40,41,42

J  py -3.11 freeze_reproducibility_manifest.py
```

Steps F-I require a CUDA GPU. Step J validates every artifact against the manifest and
recomputes the composition tables; it fails loudly if anything is inconsistent.

### Evaluation hyperparameters

The commands above pass no hyperparameters because the published runs used the script
defaults. They are recorded here so the settings behind the reported numbers are readable
without opening the code:

| Setting | Value | Flag |
|---|---|---|
| Split | 90/5/5 transductive, split seed 42 | `--ratios`, `--split-seed` |
| Training seeds | 38-42 (five-seed runs); 42 (single-run screen) | `--seeds` |
| Embedding dimension | 128 | `--embedding-dim` |
| Optimizer | Adam, learning rate 0.005 | `--learning-rate` |
| Negatives per positive | 16 | `--negatives` |
| Batch size | 8,192 (156 for the relation-only setting in step H) | `--batch-size` |
| Epochs | 100, no early stopping | `--epochs` |

Training uses PyKEEN's stochastic local closed-world assumption with the basic negative
sampler; ranking is filtered against all 111,893 entities with realistic tie handling
(tied scores receive the mean of their ranks). The pinned stack is PyKEEN 1.11.0 on
PyTorch 2.8.0+cu128.

### What the ablation in step H matches, and what it does not

The context-sensitivity run trains one model on the full graph and one on the
microbe-disease relation alone, then scores the same 1,002 held-out edges. The two
settings are equalized where it is possible to equalize them, and differ where the
graphs themselves differ:

| Held identical | Differs by design |
|---|---|
| Entity and relation vocabulary | Training triples: 861,861 vs 16,518 |
| Held-out test edges and the positive filter | Batch size: 8,192 vs 156 |
| Initialization seed per run | Positive examples seen: 86,186,100 vs 1,651,800 |
| Epoch count (100) | Negative-example counts |
| Optimizer updates (10,600 per run) | Floating-point operations and runtime |

Batch size is what makes the update counts match: both settings complete 106 updates
per epoch and one pass over their own training graph. Because example exposure scales
with graph size, the comparison shows the direction of the effect of graph content, not
a calibrated effect size. Paired differences are computed within each seed, so they
describe variation across seeds and are not confidence intervals or significance tests.

Which table comes from which step:

| Output | Produces |
|---|---|
| `kge_benchmark_v2_comparator_results.json` (F) | four-model comparator screen |
| `kge_benchmark_v2_results.json` (G) | five-seed RotatE benchmark and per-relation results |
| `kge_ablation_v2_results.json` (H) | integration context-sensitivity analysis |
| `ctgov_results_v3.json` (I) | ClinicalTrials.gov retrieval evaluation |
| `REPRODUCIBILITY_MANIFEST.json` (J) | graph composition tables and all artifact hashes |

---

## Also see

- [`../sources/ACQUISITION.md`](../sources/ACQUISITION.md) — how to obtain each source layer
- [`../data/layers/README.md`](../data/layers/README.md) — the layer inventory, licences, and how to assemble
