# iDISK 2.0 supplement safety evidence

**This layer is not shipped. Fetch it yourself, then drop it in here.**

It contributes 596 nodes and 2,169 edges to CIH-BASE v1.0.

**Why it is not shipped:** The adverse-reaction and effectiveness edges derive from MSKCC About Herbs content, which is not openly licensed.

## 1. Download

Download the iDISK 2.0 relation tables from the Google Drive folder linked in the repository README (cloning alone is not enough); you need `dsi_ss.csv` and `dsi_dis.csv`.

Source: <https://github.com/houyurain/iDISK2.0>

## 2. Build the layer

From the repository root:

```bash
python scripts/construction/extract_idisk2_subset.py
```

## 3. Place the output here

Put `nodes.tsv` and/or `edges.tsv` in this directory. `scripts/assemble_graph.py` picks the layer up automatically on the next run.

---

**Licence:** MSKCC About Herbs -- not openly licensed  
**Terms:** <https://www.mskcc.org/cancer-care/diagnosis-treatment/symptom-management/integrative-medicine/herbs>  
**Cite:** Hou Y, Bishop JR, Liu H, Zhang R. JMIR 2025;27:e67677.
