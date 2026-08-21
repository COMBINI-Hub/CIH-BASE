# SemMedDB psychological-intervention evidence

**This layer is not shipped. Fetch it yourself, then drop it in here.**

It contributes 0 nodes and 128 edges to CIH-KG v1.0.

**Why it is not shipped:** SemMedDB is distributed only under a UMLS Metathesaurus Licence, which precludes public archiving of its derived predications.

## 1. Download

Create a UTS account at https://uts.nlm.nih.gov/uts/signup-login, then request the UMLS Metathesaurus Licence (issued to individuals, free, usually approved in 3-5 business days). The dumps are then downloadable from the source page linked below.

Source: <https://lhncbc.nlm.nih.gov/ii/tools/SemRep_SemMedDB_SKR/SemMedDB_download.html>

## 2. Build the layer

From the repository root:

```bash
python scripts/construction/extract_psych_semmed_subset.py
```

## 3. Place the output here

Put `nodes.tsv` and/or `edges.tsv` in this directory. `scripts/assemble_graph.py` picks the layer up automatically on the next run.

## Before you start

A UMLS licence is necessary but NOT sufficient here. The extraction script starts from `mesh_therapy_neighborhoods.tsv`, a one-hop neighbourhood file supplied by a collaborator, and no script in this repository generates it. See docs/REBUILD.md, known gap 1.

---

**Licence:** UMLS Metathesaurus License  
**Terms:** <https://www.nlm.nih.gov/research/umls/license.html>  
**Cite:** Kilicoglu H et al. Bioinformatics 2012;28:3158-3160.
