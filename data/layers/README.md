# CIH-BASE layers

CIH-BASE is distributed as **one directory per source layer**, not as a single file.

That is not tidiness, it is a legal requirement. The source modules carry mutually
incompatible terms: KampoDB is CC BY-SA 4.0, which requires derivatives to be
CC BY-SA 4.0 and permits commercial use, while GMRepo and DrugBank are CC BY-NC,
which forbids commercial use. **No single artifact can satisfy both**, so each layer
ships under its own licence and you join the ones you are entitled to use.

**13 of 16 layers ship here: 111,128 nodes and 961,385 edges, 86.4 % of the complete graph.**
The remaining 3 each have their own directory holding a short README with download
and build steps instead of data.

## Assembling

```bash
# join everything present
python ../../scripts/assemble_graph.py --layers . --out ../../assembled

# leave out the layers whose terms restrict commercial use
python ../../scripts/assemble_graph.py --layers . --out ../../assembled \
    --exclude gmrepo drugbank ctd

# keep only curated, composition, and ontology edges
python ../../scripts/assemble_graph.py --layers . --out ../../assembled \
    --exclude-tier literature_mined predicted
```

The assembler reports which layers were found, which are missing, and how many edges
were dropped because an endpoint lives in a layer you do not have.

Each shipped layer directory contains `nodes.tsv` and/or `edges.tsv` in the release
schema, plus a `LICENSE.md` stating its terms, attribution, and citation.
[`_index.json`](_index.json) is the machine-readable manifest, including SHA-256 of
every shipped file and of the two release tables they were cut from.

## Evidence tiers

Every edge carries an `evidence_tier` naming the kind of claim its source makes, so
literature-mined and predicted assertions can be kept or set aside as a group:

| Tier | Edges | What it asserts |
|---|---:|---|
| `curated` | 252,079 | asserted by a curated database, trial registry record, or expert review (CTD, DrugBank, GMRepo, Disbiome, AcuKG, NaPDI, and iDISK 2.0 safety records) |
| `literature_mined` | 18,021 | extracted automatically from article text (SuppKG) |
| `predicted` | 270,530 | computationally predicted rather than observed (KampoDB gene targets) |
| `composition` | 570,909 | what a product, formula, or crude drug contains, as its source declares it (iDISK 2.0 products, KampoDB composition) |
| `ontology` | 1,460 | subclass and taxonomic structure asserted by FoodOn, ChEBI, and NCBI Taxonomy |

Counts cover the complete graph, including the layers you fetch yourself.
`--exclude-tier` drops a tier from every layer at assembly time; each layer's
tier counts are in [`_index.json`](_index.json).

## Shipped layers

| Layer | Nodes | Edges | Licence |
|---|---:|---:|---|
| `hgnc` | 22,165 | 0 | CC0 1.0 Universal (attribution requested) |
| `chebi` | 3,148 | 0 | CC BY 4.0 |
| `ncbi_taxonomy` | 2,315 | 0 | Public domain (NCBI/NLM data policies) |
| `foodon` | 96 | 96 | CC BY 4.0 |
| `ontology_hierarchy` | 0 | 1,364 | CC BY 4.0 (FoodOn, ChEBI); public domain (NCBI Taxonomy) |
| `kampodb` | 1,440 | 375,242 | CC BY-SA 4.0 -- SHARE-ALIKE |
| `ctd` | 0 | 210,386 | Custom CTD terms -- research and educational use only |
| `idisk_products` | 76,780 | 317,062 | Mixed upstream: NIH DSLD (public domain) and Health Canada LNHPD/NHP |
| `gmrepo` | 142 | 13,770 | CC BY-NC 3.0 -- NON-COMMERCIAL |
| `disbiome` | 271 | 10,714 | CC BY 4.0 (see MedDRA caveat) |
| `drugbank` | 0 | 6,377 | CC BY-NC 4.0 -- NON-COMMERCIAL |
| `suppkg` | 3,403 | 18,021 | Shared with the permission of the SuppKG authors; upstream licence pending |
| `acukg` | 1,432 | 8,353 | Shared with the permission of the AcuKG authors; upstream licence pending |

Layers with **0 nodes** contribute only edges over entities defined in other layers,
which is why assembly matters: `ctd` and `drugbank` are meaningless without `hgnc`
and `chebi`.

## Conditions you must honour

Read each layer's `LICENSE.md` before redistributing anything. These carry
obligations beyond attribution:

- **`kampodb`** — Share-alike: any redistributed derivative of THIS LAYER must itself be CC BY-SA 4.0. This is why it is shipped separately rather than merged.
- **`ctd`** — CTD imposes obligations beyond attribution: publications MUST cite CTD; online applications MUST hyperlink back to the applicable CTD data pages; you MUST notify CTD describing your use; you must give CTD periodic access to your publication for quality control; commercial use requires prior written permission from MDI Biological Laboratory and NC State University.
- **`idisk_products`** — The iDISK 2.0 repository licence (Apache-2.0) covers its CODE, not the integrated source data. This layer carries only the DSLD- and NHP-derived product/ingredient content. The MSKCC-derived safety layer is withheld separately; see the idisk_safety directory.
- **`gmrepo`** — Terms taken from the GMrepo v2 data-availability statement. The v3 paper, which corresponds to the snapshot used here, does not restate a licence, so the v2 terms are applied as the conservative reading. Non-commercial: this layer may not be merged into a CC BY-SA distribution.
- **`disbiome`** — CAVEAT: the Disease nodes in this layer carry MedDRA-coded identifiers and MedDRA-style terms. MedDRA content is governed by a separate MSSO subscription agreement that the CC BY licence on Disbiome does not override. Review before onward redistribution.
- **`drugbank`** — DrugBank states that use or redistribution of its content requires a licence and proper citation. Snapshot used: 5.1.13 (2025-01-02), which is no longer obtainable; academic downloads were paused as of 2026-08-21.
- **`suppkg`** — The upstream repository does not yet carry a LICENSE file. The SuppKG authors have confirmed that the resource may be shared and open-sourced and are selecting an appropriate licence; this layer is redistributed on that basis. Check the upstream repository for the published licence before redistributing this layer onward.
- **`acukg`** — The upstream repository does not yet carry a LICENSE file. The AcuKG authors have confirmed that the resource may be shared and open-sourced and are selecting an appropriate licence; this layer is redistributed on that basis. Check the upstream repository for the published licence before redistributing this layer onward. The snapshot used here corresponds to upstream commit b1bd9bac8f83303b0a060cb00dd88f236a4db2c5 (2025-10-27); later commits re-added files this snapshot does not contain.

## Layers you fetch yourself

These 3 are not redistributable, so their directories hold a short README with
download and build steps instead of data. Together they are 13.6 % of edges.

| Layer | Nodes | Edges | Why | Instructions |
|---|---:|---:|---|---|
| `tarkg` | 39,427 | 149,135 | TarKG publishes its data for download but states no licence, so redistribution rights are not established | [README](tarkg/README.md) |
| `idisk_safety` | 596 | 2,169 | The adverse-reaction and effectiveness edges derive from MSKCC About Herbs content, which is not openly licensed | [README](idisk_safety/README.md) |
| `napdi` | 80 | 310 | The repository states no licence and describes itself as a work in progress; terms are set per contributing study | [README](napdi/README.md) |

Each README gives the download route, the build command, and where to put the
result. Drop `nodes.tsv` / `edges.tsv` into the layer's directory and
`assemble_graph.py` picks it up automatically.
[`../../sources/ACQUISITION.md`](../../sources/ACQUISITION.md) has the full
per-source detail.

## Not legal advice

These are the terms this project recorded for each source, read from the providers'
own statements. Exact upstream versions and retrieval dates were not captured
consistently for v1.0, so confirm the terms against the specific snapshot before
relying on them. Verify your own obligations before redistributing.

<!-- Generated by scripts/build_layered_release.py. Do not edit by hand. -->
