# Rebuilding CIH-KG v1.0 locally

This repository ships the code, not the graph. Once you have obtained the source layers
(see [`../sources/ACQUISITION.md`](../sources/ACQUISITION.md)), these steps rebuild the
graph and reproduce the manuscript's numbers.

Read the [Known gaps](#known-gaps) section first. Three of them will stop a from-scratch
rebuild, and one of them fails **silently**.

---

## Environment

Two interpreters are needed, because the GPU stack pins an older Python.

| Purpose | Interpreter | Packages |
|---|---|---|
| Construction (steps 1-19) | Python 3.11 | `biocypher`, `pandas`, `rdflib` |
| Evaluation (steps A-J) | Python 3.9 | `torch` (CUDA build), `pykeen==1.11.0`, `class-resolver==0.5.5` |

Install with `pip install -r requirements-construction.txt` and
`pip install -r requirements-evaluation.txt` respectively. Read the header of the
evaluation file first: PyTorch must be installed before it, matching your CUDA.

Note that `rdflib` is required by step 1 but was **absent from the historical install
instructions**, which listed only `biocypher` and `pandas`.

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
15  extract_psych_intervention_subset.py
16  extract_psych_semmed_subset.py       see Known gap 1
17  extract_us_fdc_subset.py
18  build_cam_kg.py                      BioCypher build -> biocypher-out/
19  build_cih_kg_v1.py                   -> CIH-KG-v1.0/cih_kg_{nodes,edges}.tsv
```

`build_cam_kg.py` requires `schema_config.yaml` (shipped at the repository root) and reads
55 intermediate CSVs from the working directory. `build_cih_kg_v1.py` requires
`biolink_relation_mapping_active.csv` (also shipped).

### Why this order differs from the historical pipeline document

The pipeline documentation that shipped with earlier snapshots is wrong in two places, and
both failures are **silent**:

1. It ran `extract_suppkg_subset.py` before `extract_ncbi_subset.py`, but the former reads
   `ncbi_cam_nodes.csv`.
2. It omitted `extract_disbiome_subset.py` entirely, although that script writes
   `disbiome_required_taxa.csv` (consumed by `extract_ncbi_subset.py`) and contributes
   10,717 microbe-disease edges.

Both cross-reads are guarded by file-existence checks that **skip without warning**. Follow
the old order and you get a smaller, differently-hashed graph and no error message. Use the
order above.

### Expected result

```
111,940 nodes   963,789 edge records   957,809 unique triples
15 node types   29 relationship types   0 dangling endpoints
```

---

## Part 2: reproduce the manuscript numbers

```
A  py -3.11 kge_extract.py
      -> kge_eval/all_triples.tsv
      Verify: SHA-256 must equal
      90d45e95d8cf9617875173762abbd7b25ef92f713c9456220e29a892de871d3f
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

Which table comes from which step:

| Output | Produces |
|---|---|
| `kge_benchmark_v2_comparator_results.json` (F) | four-model comparator screen |
| `kge_benchmark_v2_results.json` (G) | five-seed RotatE benchmark and per-relation results |
| `kge_ablation_v2_results.json` (H) | integration context-sensitivity analysis |
| `ctgov_results_v3.json` (I) | ClinicalTrials.gov retrieval evaluation |
| `REPRODUCIBILITY_MANIFEST.json` (J) | graph composition tables and all artifact hashes |

---

## Known gaps

These are limitations of the v1.0 release, stated so you do not lose time to them.

**1. The psychological-intervention layer cannot be rebuilt.**
`extract_psych_semmed_subset.py` reads `mesh_therapy_neighborhoods.tsv`, a pre-computed
SemMedDB one-hop neighbourhood file supplied by a collaborator. **No script in this
repository generates it**, and because it is UMLS-licensed derived data it cannot be
shipped here either. A UMLS licence does not help: the extraction step that produced it is
undocumented. Step 16 will raise `FileNotFoundError`, and the
`Psychological_intervention_*` relations (128 + 30 edges) will be absent.

**2. The GMRepo layer cannot be rebuilt.**
`extract_gmrepo_subset.py` starts from `gmrepo/marker_edges_project_level.tsv`, an
intermediate produced by an upstream script (`extract_all_subsets.py`) that is not in this
repository. The source dump is recorded only as a local working filename with no URL,
date, or checksum.

**3. Upstream sources have drifted, so counts will not match exactly.**
DrugBank 5.1.13 is no longer obtainable and academic downloads are paused; CTD's monthly
files have been refreshed since; AcuKG's HEAD differs from the pinned commit; iDISK 2.0
ships from unversioned Google Drive folders whose contents already disagree with our
copies. See `sources/ACQUISITION.md` for the specific snapshot each layer used.

**4. Exact upstream versions and retrieval dates were not recorded consistently.**
Only the derived artifacts are pinned, by SHA-256, in `REPRODUCIBILITY_MANIFEST.json`.
This is a stated limitation of v1.0.

Because of gaps 1 and 2, a from-scratch rebuild reproduces most of the graph but not all of
it. To verify the evaluated snapshot itself, use the artifact hashes in the manifest rather
than a full reconstruction.

---

## Also see

- [`KNOWN_ISSUES.md`](KNOWN_ISSUES.md) — defects in the frozen v1.0 release and their status
- [`../sources/ACQUISITION.md`](../sources/ACQUISITION.md) — how to obtain each source layer
- [`../data/layers/README.md`](../data/layers/README.md) — the layer inventory, licences, and how to assemble
