# TarKG traditional Chinese medicine composition

**This layer is not shipped. Fetch it yourself, then drop it in here.**

It contributes 39,427 nodes and 149,135 edges to CIH-BASE v1.0.

**Why it is not shipped:** TarKG publishes its data for download but states no licence, so redistribution rights are not established.

## 1. Download

Download the TarKG node and relation tables from https://tarkg.ddtmlab.org/download. Only the TCM composition relations (formula -> medicinal material -> constituent) are used; `integrate_tarkg_layer.py` then joins them to the other layers (see docs/REBUILD.md).

Source: <https://tarkg.ddtmlab.org/>

## 2. Build the layer

From the repository root:

```bash
python scripts/construction/extract_tarkg_subset.py
```

## 3. Place the output here

Put `nodes.tsv` and/or `edges.tsv` in this directory. `scripts/assemble_graph.py` picks the layer up automatically on the next run.

---

**Licence:** No published data licence  
**Terms:** <https://tarkg.ddtmlab.org/download>  
**Cite:** Zhou C et al. Bioinformatics 2024;40:btae598.
