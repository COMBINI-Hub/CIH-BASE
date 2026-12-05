# NaPDI natural product interactions

**This layer is not shipped. Fetch it yourself, then drop it in here.**

It contributes 80 nodes and 310 edges to CIH-BASE v1.0.

**Why it is not shipped:** The repository states no licence and describes itself as a work in progress; terms are set per contributing study.

## 1. Download

Browse Natural Products / Studies / Compounds at the repository and use the CSV Download button. Note that repo.napdi.org and napdicenter.org did not resolve on 2026-08-21, so check availability first; contact info@napdi.org if they are still down.

Source: <https://repo.napdi.org/>

## 2. Build the layer

From the repository root:

```bash
python scripts/construction/extract_napdi_subset.py
```

## 3. Place the output here

Put `nodes.tsv` and/or `edges.tsv` in this directory. `scripts/assemble_graph.py` picks the layer up automatically on the next run.

---

**Licence:** Per contributing study; no repository-level licence  
**Terms:** <https://repo.napdi.org/>  
**Cite:** Tanna RS et al. Drug Metab Dispos 2020;48:1058-1064.
