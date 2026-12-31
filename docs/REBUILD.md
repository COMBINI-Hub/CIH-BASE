# Rebuilding CIH-BASE v1.0 locally

This repository ships the code, not the graph. Once you have obtained the source layers
(see [`../sources/ACQUISITION.md`](../sources/ACQUISITION.md)), these steps rebuild the
graph and reproduce the manuscript's numbers.

---

## Environment

Two interpreters are needed, because the GPU stack pins an older Python.

| Purpose | Interpreter | Packages |
|---|---|---|
| Construction (steps 1-23) | Python 3.9 (used for the v1.0 tables) | `biocypher`, `pandas`, `rdflib` |
| Evaluation (Part 2) | Python 3.9 | `torch` (CUDA build), `pykeen==1.11.0`, `class-resolver==0.5.5` |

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

### Expected result of the base build

```
111,893 nodes   963,604 edge records   957,624 unique triples
14 node types   26 relationship types   0 dangling endpoints
```

---

## Part 1b: from the base build to the v1.0 tables

The released graph is the base build plus five post-build steps. The scripts are in
`scripts/construction/post_build/`; run them in this order, each reading the previous
step's output.

```
18  extract_tarkg_subset.py        TarKG formula -> medicinal material -> constituent
                                   composition; chemicals join ChEBI only on an exact
                                   standard InChI match
19  integrate_tarkg_layer.py       adds the TarKG layer (HerbalFormula, MedicinalMaterial)
20  canonicalize_supplements.py    merges equivalent SupplementIngredient nodes across sources
21  build_mesh_only_graph.py       applies reviewed MeSH identifier corrections
22  apply_reviewed_changeset.py    applies the reviewed identity mappings, holds, and
                                   AcuKG additions
23  add_recovered_edges.py         restores SuppKG edges lost to MeSH name ambiguity
```

Steps 21-23 read reviewed decision files (identifier mappings and per-assertion
decisions) that are not part of this repository; each script records the SHA-256 of
every input it reads.

### Expected result

```
151,141 nodes   1,112,999 edge records   1,106,759 unique triples
16 node types   28 relationship types    0 dangling endpoints
evidence tiers: composition 570,909 | predicted 270,530 | curated 252,079 |
                literature_mined 18,021 | ontology 1,460
```

`scripts/build_layered_release.py` splits these tables into `data/layers/`; assembling all
16 layers reproduces them exactly.

---

## Part 2: reproduce the manuscript numbers

The final evaluation code is in `scripts/evaluation/final/` and calls the core modules in
`scripts/evaluation/` (`kge_common.py`, `kge_benchmark_v2.py`, `kge_ablation_v2.py`,
`ctgov_benchmark.py`, `ctgov_benchmark_eval.py`).

```
run_experiments.py      23 hash-verified jobs: TransE, DistMult, ComplEx (seed 42) and
                        RotatE (seeds 38-42) link prediction; DistMult and RotatE
                        full-graph vs microbe-disease-only ablation (seeds 38-42);
                        registry RotatE two-hop retrieval (seeds 38-42)
run_local.py            the same jobs on a local Windows GPU machine
registry_strata.py      within-stratum (high- vs lower-degree) registry ranking
registry_methods.py     DWPC, path-feature model, and hybrid rankings: selection on
                        KG-internal validation edges, then one registry evaluation
amend_path_feature.py   joint selection of DWPC damping and regularization strength
                        for the path-feature model
extend_permutations.py  degree-preserving rewiring control, 100 rewired graphs
resume_permutations.py  resumes an interrupted rewiring run
```

The runners expect the bundle layout they were written for (`data/`, `registry/`,
`historical/`), and training requires a CUDA GPU with Python 3.9 and the pinned packages.

### Evaluation settings

| Setting | Value |
|---|---|
| Split | 90/5/5 transductive, split seed 42 |
| Training seeds | 38-42 (RotatE, ablation, registry); 42 (four-model comparison) |
| Embedding dimension | 128 |
| Optimizer | Adam, learning rate 0.005 |
| Negatives per positive | 16 |
| Batch size | 8,192 (relation-only ablation: matched optimizer updates) |
| Epochs | 100, no early stopping |

Ranking is filtered against all 151,141 entities, with tied scores receiving the mean of
their ranks. The microbe-disease ablation scores the same 1,014 held-out triples in both
settings, with 12,200 optimizer updates each. The registry benchmark ranks 172
intervention-condition pairs among 115 candidate diseases.

---

## Also see

- [`../sources/ACQUISITION.md`](../sources/ACQUISITION.md) — how to obtain each source layer
- [`../data/layers/README.md`](../data/layers/README.md) — the layer inventory, licences, and how to assemble
