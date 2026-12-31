# CIH-BASE

A provenance-aware, Biolink-aligned knowledge graph integrating **complementary and
integrative health (CIH)** evidence: 151,141 nodes and 1,112,999 edges harmonised from 14
sources. It integrates dietary supplement, traditional medicine (Kampo and traditional
Chinese medicine), acupuncture, and microbiome resources that exist in structured form, and
joins them through chemical, gene, organism, and disease reference layers.

This repository accompanies the CIH-BASE manuscript and contains the graph data, the complete
construction and evaluation code, machine-readable DCAT/CodeMeta/CFF metadata, and
instructions for the parts that cannot be redistributed.

- **Persistent identifier (Zenodo DOI):** <https://doi.org/10.5281/zenodo.24855309>
- **Release version:** `v1.1.0`
- **Machine-readable metadata:** [`metadata.ttl`](metadata.ttl) (DCAT 3 Turtle),
  [`metadata.jsonld`](metadata.jsonld) (DCAT 3 JSON-LD), [`codemeta.json`](codemeta.json),
  [`CITATION.cff`](CITATION.cff)

---

## The graph ships as layers, not as one file

CIH-BASE integrates sources whose licences are **mutually incompatible**. KampoDB is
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
| Shipped here (13 layers) | 111,128 | 961,385 | **86.4 %** |
| Fetch yourself (3 layers) | 40,013 | 151,614 | 13.6 % |

Assembling everything shipped yields **960,999 edges, 86.3 % of the complete graph**, with
no permissions required; 386 shipped edges point at nodes that only a withheld layer
provides. See [`data/layers/README.md`](data/layers/README.md) for the layer
inventory and the conditions attached to each.

### Three layers you fetch yourself

| Layer | Edges | Why | Instructions |
|---|---:|---|---|
| `tarkg` | 149,135 | TarKG publishes its data for download but states no licence | [README](data/layers/tarkg/README.md) |
| `idisk_safety` | 2,169 | MSKCC About Herbs content is not openly licensed | [README](data/layers/idisk_safety/README.md) |
| `napdi` | 310 | Terms set per contributing study | [README](data/layers/napdi/README.md) |

Each has its own directory under `data/layers/` holding a short README with the download
route, the build command, and where to put the result.

### Evidence tiers

Every edge carries an `evidence_tier` naming the kind of claim its source makes:
`curated`, `literature_mined`, `predicted`, `composition`, or `ontology`. The release
includes all five; to set aside the literature-mined and predicted assertions as a group,

```bash
python scripts/assemble_graph.py --layers data/layers --out assembled \
    --exclude-tier literature_mined predicted
```

[`data/layers/README.md`](data/layers/README.md) lists what each tier asserts and its size.

---

## Layout

```
LICENSE               MIT, covering this project's own source code
LICENSE-DATA          CC BY 4.0, covering this project's documentation and derived data
NOTICE                Upstream attributions and what is deliberately not included
CITATION.cff          Citation and machine-readable licence metadata (CFF 1.2)
codemeta.json         CodeMeta / Schema.org machine-readable repository metadata
metadata.ttl          DCAT 3 dataset and per-layer distribution metadata (Turtle)
metadata.jsonld       DCAT 3 dataset and per-layer distribution metadata (JSON-LD)

data/layers/          One directory per source layer; shipped layers carry data and a
                      LICENSE.md, the three you fetch yourself carry a README
  _index.json         Machine-readable manifest with SHA-256 of every shipped file
sources/              ACQUISITION.md: download route, terms, and snapshot for each source
scripts/
  assemble_graph.py         Join the layers you hold into a working graph
  build_layered_release.py  Regenerate the layers from a full release (maintainers)
  construction/       Source extraction and the base build
    post_build/       TarKG integration, supplement canonicalization, and reviewed
                      corrections that turn the base build into the v1.0 tables
  evaluation/         Link prediction and ClinicalTrials.gov benchmark code
    final/            Runners, path-feature model, strata, and rewiring used for the
                      manuscript's final results
  utility/            Reproducibility manifest, bundling, KGX export, loader
tests/                17 automated mapping-policy and evaluation-protocol tests
docs/
  REBUILD.md          Execution order and environment requirements
schema_config.yaml                    BioCypher schema definition
biolink_relation_mapping_active.csv   Native relation to Biolink predicate mapping
requirements.txt                      Minimal: assemble and inspect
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
  1,699 UMLS CUI nodes in `suppkg` and 176 SNOMED CT nodes in `acukg`. Check the upstream
  repositories for the published licence before redistributing these layers onward.

## Rebuilding from source

[`docs/REBUILD.md`](docs/REBUILD.md) gives the environment, the correct execution order, and
the commands that reproduce every number in the manuscript.

## Licence

Code is MIT-licensed ([`LICENSE`](LICENSE)). Documentation and this project's own derived data
are CC BY 4.0 ([`LICENSE-DATA`](LICENSE-DATA)). **Third-party data under `data/layers/`
remains under its upstream licences, which these files do not supersede** — see each layer's
`LICENSE.md`.

## Disclaimer

CIH-BASE supports graph completion and hypothesis generation. It does **not** establish causal
mechanisms or clinical efficacy, and nothing in it is medical advice. Source traceability is
not the same as independent verification of an assertion.
