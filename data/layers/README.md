# CIH-KG layers

CIH-KG is distributed as **one directory per source layer**, not as a single file.

That is not tidiness, it is a legal requirement. The source modules carry mutually
incompatible terms: KampoDB is CC BY-SA 4.0, which requires derivatives to be CC BY-SA 4.0
and permits commercial use, while GMRepo and DrugBank are CC BY-NC, which forbids
commercial use. **No single artifact can satisfy both**, so each layer ships under its own
licence and you join the ones you are entitled to use.

**14 of 17 layers ship here: 111,264 nodes and 961,182 edges, 99.7 % of the complete
graph.** The remaining 3 layers are described under [`_withheld/`](_withheld/), with
instructions for obtaining each.

## Assembling

```bash
# join everything present
python ../../scripts/assemble_graph.py --layers . --out ../../assembled

# leave out the non-commercial layers, e.g. for a CC BY-SA-compatible build
python ../../scripts/assemble_graph.py --layers . --out ../../assembled \
    --exclude gmrepo drugbank
```

The assembler reports which layers were found, which are missing, and how many edges were
dropped because an endpoint lives in a layer you do not have. Assembling everything shipped
here yields **960,133 edges, 99.62 % of v1.0** (1,049 edges dangle into withheld layers).

Each included layer directory contains `nodes.tsv` and/or `edges.tsv` in the release schema,
plus a `LICENSE.md` stating its terms, attribution, and citation.
[`_index.json`](_index.json) is the machine-readable manifest, including SHA-256 of every
shipped file and of the two release tables they were cut from.

## Included layers

| Layer | Nodes | Edges | Licence |
|---|---:|---:|---|
| `hgnc` | 22,165 | 0 | CC0 1.0 (attribution requested) |
| `chebi` | 3,148 | 0 | CC BY 4.0 |
| `ncbi_taxonomy` | 2,315 | 0 | Public domain (NCBI/NLM) |
| `foodon` | 96 | 96 | CC BY 4.0 |
| `mesh` | 47 | 57 | Public domain (NLM) |
| `ontology_hierarchy` | 0 | 1,364 | CC BY 4.0 / public domain |
| `kampodb` | 1,440 | 375,246 | **CC BY-SA 4.0 (share-alike)** |
| `ctd` | 0 | 210,386 | **Custom CTD terms (research/educational)** |
| `idisk_products` | 76,781 | 317,062 | NIH DSLD (public domain) + Health Canada NHP |
| `gmrepo` | 142 | 13,770 | **CC BY-NC 3.0 (non-commercial)** |
| `disbiome` | 273 | 10,717 | CC BY 4.0 (MedDRA caveat) |
| `drugbank` | 0 | 6,377 | **CC BY-NC 4.0 (non-commercial)** |
| `suppkg` | 3,406 | 17,850 | Author permission; upstream licence pending |
| `acukg` | 1,451 | 8,257 | Author permission; upstream licence pending |

Layers with **0 nodes** contribute only edges over entities defined in other layers, which
is why assembly matters: `ctd` and `drugbank` are meaningless without `hgnc` and `chebi`.

## Conditions you must honour

Read each layer's `LICENSE.md` before redistributing anything. Six carry obligations beyond
attribution:

- **`kampodb` — share-alike.** A redistributed derivative of this layer must itself be
  CC BY-SA 4.0. It cannot be merged into a non-commercial distribution.
- **`ctd` — research and educational use only.** Publications must cite CTD; online
  applications must hyperlink back to the applicable CTD data pages; you must notify CTD
  describing your use and give it periodic access to your publication. Commercial use needs
  prior written permission.
- **`gmrepo`, `drugbank` — non-commercial.** These cannot be merged into a CC BY-SA
  distribution, which permits commercial use.
- **`disbiome` — MedDRA caveat.** The source is CC BY, but the Disease nodes carry
  MedDRA-coded identifiers and terms. MedDRA is governed by a separate MSSO subscription
  agreement that the CC BY licence does not override. Review before redistributing.
- **`suppkg`, `acukg` — permission-based, upstream licence pending.** Both are shipped with
  their authors' confirmation that the resources may be shared and open-sourced, while an
  appropriate licence is selected upstream. Check the upstream repositories for the
  published licence before redistributing either layer onward. Both also embed vocabulary
  their authors cannot license on the owner's behalf: `suppkg` carries 1,701 nodes with UMLS
  CUIs and UMLS preferred terms (NLM, UMLS Metathesaurus Licence), and `acukg` carries 176
  Anatomy nodes with SNOMED CT codes and terms (SNOMED International affiliate licence). If
  you redistribute either layer, consider shipping those identifiers without the preferred
  labels.

For GMRepo, the terms shown are from the **v2** data-availability statement. The v3 paper,
which matches the snapshot used here, does not restate a licence, so the v2 terms are
applied as the conservative reading.

## Withheld layers

| Layer | Nodes | Edges | Why |
|---|---:|---:|---|
| `idisk_safety` | 596 | 2,169 | MSKCC About Herbs content is not openly licensed |
| `napdi` | 80 | 310 | Terms are set per contributing study |
| `semmeddb` | 0 | 128 | UMLS Metathesaurus Licence; may not appear in a public archive |

Together these are **0.3 % of edges**. See each directory under
[`_withheld/`](_withheld/) for the acquisition route, and
[`../../sources/ACQUISITION.md`](../../sources/ACQUISITION.md) for full details.

Once you obtain a withheld layer, rebuild it with the matching script in
`scripts/construction/`, drop `nodes.tsv` / `edges.tsv` into a directory of that name here,
and `assemble_graph.py` will pick it up automatically.

## Not legal advice

These are the terms this project recorded for each source, read from the providers' own
statements. Exact upstream versions and retrieval dates were not captured consistently for
v1.0, so confirm the terms against the specific snapshot before relying on them. Verify
your own obligations before redistributing.
