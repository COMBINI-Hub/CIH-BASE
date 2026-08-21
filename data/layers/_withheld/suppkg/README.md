# SuppKG literature-mined supplement associations -- NOT INCLUDED

This layer contributes **3,406 nodes** and **17,850 edges** to CIH-KG v1.0 but is **not distributed here**.

**Licence status:** No data licence recorded

## Why it is withheld

PERMISSION INDICATED, LICENCE PENDING. The upstream repository carries no LICENSE file, so as of this release no redistribution right has been formally granted and the layer is held back. The SuppKG authors have confirmed the resource may be shared and open-sourced, and are selecting an appropriate licence. This layer will ship once that licence is in place upstream.

## How to obtain it

Download SuppKG v1 (`supp_kg.json.tar.bz2`) from the repository above. Do NOT use `suppkg_v2.edgelist.tar.bz2`: v2 dropped PMIDs and confidence scores and produces a different, provenance-poorer layer.

Terms / source: <https://github.com/zhang-informatics/SemRep_DS>

Cite: Schutte D et al. J Biomed Inform 2022;131:104120.

Once obtained, rebuild this layer with the extraction script in `scripts/construction/` and place the result here; `scripts/assemble_graph.py` will pick it up automatically.
