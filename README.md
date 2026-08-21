# CIH-KG

A provenance-aware, Biolink-aligned knowledge graph integrating **complementary and
integrative health (CIH)** evidence: 111,940 nodes and 963,789 edges harmonised from 14
source modules spanning the three NCCIH intervention areas plus chemical, gene, and disease
reference layers.

This repository accompanies the CIH-KG manuscript and contains the graph data, the complete
construction and evaluation code, and instructions for the parts that cannot be
redistributed.

---

## The graph ships as layers, not as one file

CIH-KG integrates sources whose licences are **mutually incompatible**. KampoDB is
CC BY-SA 4.0, which requires derivatives to be share-alike and permits commercial use.
GMRepo and DrugBank are CC BY-NC, which forbids commercial use. No single artifact can
carry both conditions.

So the graph is distributed as **one directory per source layer**, each under its own
licence, and you join the ones you are entitled to use:

```bash
python scripts/assemble_graph.py --layers data/layers --out assembled
```

| | Nodes | Edges | Share of edges |
|---|---:|---:|---:|
| Shipped here (14 layers) | 111,264 | 961,182 | **99.7 %** |
| Withheld (3 layers) | 676 | 2,607 | 0.3 % |

Assembling everything shipped yields **960,133 edges, 99.62 % of the complete graph**, with
no permissions required. See [`data/layers/README.md`](data/layers/README.md) for the layer
inventory and the conditions attached to each.

### Three layers you fetch yourself

| Layer | Edges | Why | Instructions |
|---|---:|---|---|
| `idisk_safety` | 2,169 | MSKCC About Herbs content is not openly licensed | [README](data/layers/idisk_safety/README.md) |
| `napdi` | 310 | Terms set per contributing study | [README](data/layers/napdi/README.md) |
| `semmeddb` | 128 | UMLS Metathesaurus Licence; excluded from public archives | [README](data/layers/semmeddb/README.md) |

Each has its own directory under `data/layers/` holding a short README with the download
route, the build command, and where to put the result.

---

## Layout

```
LICENSE               Apache-2.0, covering this project's own source code
LICENSE-DATA          CC BY 4.0, covering this project's documentation and derived data
NOTICE                Upstream attributions and what is deliberately not included

data/layers/          One directory per source layer; shipped layers carry data and a
                      LICENSE.md, the three you fetch yourself carry a README
  _index.json         Machine-readable manifest with SHA-256 of every shipped file
sources/              ACQUISITION.md: download route, terms, and snapshot for each source
scripts/
  assemble_graph.py         Join the layers you hold into a working graph
  build_layered_release.py  Regenerate the layers from a full release (maintainers)
  construction/       19 scripts: source extraction through to the frozen release tables
  evaluation/          8 scripts: link prediction, context sensitivity, ClinicalTrials.gov
  utility/             4 scripts: reproducibility manifest, bundling, KGX export, loader
tests/                17 automated mapping-policy and evaluation-protocol tests
docs/
  REBUILD.md          Correct execution order and environment requirements
  KNOWN_ISSUES.md     Defects in the frozen v1.0 release, with status
schema_config.yaml                    BioCypher schema definition
biolink_relation_mapping_active.csv   Native relation to Biolink predicate mapping
requirements.txt                      Minimal: assemble and inspect
requirements-construction.txt         Rebuild the graph (Python 3.11)
requirements-evaluation.txt           Reproduce the evaluations (Python 3.9 + GPU)
```

## Quick start

```bash
pip install -r requirements.txt

# Assemble the shipped layers into a graph
python scripts/assemble_graph.py --layers data/layers --out assembled

# Inspect it
python scripts/utility/load_cih_kg.py --data-dir assembled

# Run the test suite (7 of 17 skip unless the evaluation artifacts are present)
python run_tests.py -v
```

To exclude the non-commercial layers, for example to build something CC BY-SA compatible:

```bash
python scripts/assemble_graph.py --layers data/layers --out assembled \
    --exclude gmrepo drugbank
```

## Conditions you must honour

Read each layer's `LICENSE.md` before redistributing. Four carry obligations beyond
attribution:

- **`kampodb`** — share-alike; derivatives of that layer must be CC BY-SA 4.0.
- **`ctd`** — research and educational use only; you must cite CTD, hyperlink back from
  online applications, notify CTD of your use, and give it periodic access to your
  publication. Commercial use needs prior written permission.
- **`gmrepo`, `drugbank`** — non-commercial.
- **`disbiome`** — CC BY, but its Disease nodes are MedDRA-coded and MedDRA is governed by a
  separate MSSO agreement.
- **`suppkg`, `acukg`** — shared with their authors' permission while an upstream licence is
  being selected. Both also embed third-party vocabulary their authors cannot license:
  1,701 UMLS CUI nodes in `suppkg` and 176 SNOMED CT nodes in `acukg`. Check the upstream
  repositories for the published licence before redistributing these layers onward.

## Rebuilding from source

[`docs/REBUILD.md`](docs/REBUILD.md) gives the environment, the correct execution order, and
the commands that reproduce every number in the manuscript.

Two honest limits: the **GMRepo** layer depends on an upstream script that is not in this
repository, and the **psychological-intervention** layer depends on a collaborator-supplied
SemMedDB extract that can be neither shipped nor regenerated here. Several upstream sources
have also drifted since construction, so a rebuild today will not reproduce the published
counts exactly. All of this is documented rather than glossed over.

## Known issues

[`docs/KNOWN_ISSUES.md`](docs/KNOWN_ISSUES.md) records defects found by our own auditing,
including provenance mismatches found in a deterministic edge screen, a placeholder
identifier namespace scheduled for v1.1, and second-layer identifier licensing (SNOMED CT,
UMLS, MedDRA) that cuts across the per-source licence model.

## What is not included

- **Raw source distributions** — obtain them from their providers; see `sources/ACQUISITION.md`.
- **Superseded code** — scripts for experiments removed from the manuscript (LLM grounding,
  t-SNE projection, causal-path reasoning, error analysis) and first-generation versions of
  scripts later replaced. Shipping them would invite reproduction of results the paper does
  not report.
- **Large derived artifacts** — embedding checkpoints and the de-duplicated triple file are
  regenerated by the pipeline rather than shipped.

## Citation

The manuscript is under review. Please cite it once published; in the meantime cite this
repository and the source resources it builds on, whose required attributions are in
[`NOTICE`](NOTICE) and in each layer's `LICENSE.md`.

## Licence

Code is Apache-2.0 ([`LICENSE`](LICENSE)). Documentation and this project's own derived data
are CC BY 4.0 ([`LICENSE-DATA`](LICENSE-DATA)). **Third-party data under `data/layers/`
remains under its upstream licences, which these files do not supersede** — see each layer's
`LICENSE.md`.

## Disclaimer

CIH-KG supports graph completion and hypothesis generation. It does **not** establish causal
mechanisms or clinical efficacy, and nothing in it is medical advice. Source traceability is
not the same as independent verification of an assertion.
