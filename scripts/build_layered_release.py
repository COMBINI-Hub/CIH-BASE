# -*- coding: utf-8 -*-
"""Split CIH-BASE v1.0 into per-source layers for a licence-correct public release.

WHY LAYERS. The source modules carry mutually incompatible terms: KampoDB is
CC BY-SA 4.0 (share-alike, commercial use permitted) while GMRepo and DrugBank
are CC BY-NC (commercial use forbidden). A single combined artifact cannot carry
both conditions, so the graph is distributed as one directory per source, each
under its own licence, plus `assemble_graph.py` to join whichever layers the user
is entitled to use.

POLICY. Every layer declares an explicit status:

  include   - redistributable; ships nodes.tsv/edges.tsv and its own LICENSE.md
  obtain    - not redistributable; ships a directory with a short README telling
              the user where to download it and how to build it into place

The source-token maps are exhaustive and fail closed: an unrecognised token aborts
the build rather than defaulting into a shipped layer.

Usage:
    py -3.11 scripts/build_layered_release.py \
        --release ../CIH-BASE-v1.0 --out data/layers
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import os
import sys
from collections import Counter, defaultdict

csv.field_size_limit(10 ** 7)


# ---------------------------------------------------------------------------
# Layer definitions
# ---------------------------------------------------------------------------
# edge_sources : literal tokens in the edges `source` column
# node_sources : literal tokens in the nodes `source` column; "(blank):<NS>"
#                matches a blank source field with identifier namespace <NS>
# node_types   : optional restriction, used where one source token feeds two
#                layers with different terms (iDISK products vs safety)

LAYERS = [
    # ---------------------------------------------------------------- open
    dict(key="hgnc", title="HGNC gene nomenclature", status="include",
         licence="CC0 1.0 Universal (attribution requested)",
         terms="https://creativecommons.org/publicdomain/zero/1.0/",
         home="https://www.genenames.org/",
         cite="Seal RL et al. Nucleic Acids Research 2026;54:D1098-D1107.",
         node_sources=["HGNC"], edge_sources=[]),
    dict(key="chebi", title="ChEBI chemical entities", status="include",
         licence="CC BY 4.0", terms="https://creativecommons.org/licenses/by/4.0/",
         home="https://www.ebi.ac.uk/chebi/",
         cite="Hastings J et al. Nucleic Acids Research 2016;44:D1214-D1219.",
         node_sources=["(blank):CHEBI"], edge_sources=[]),
    dict(key="ncbi_taxonomy", title="NCBI Taxonomy organisms", status="include",
         licence="Public domain (NCBI/NLM data policies)",
         terms="https://www.ncbi.nlm.nih.gov/home/about/policies/",
         home="https://www.ncbi.nlm.nih.gov/taxonomy",
         cite="Schoch CL et al. Database 2020;2020:baaa062.",
         node_sources=["(blank):NCBITaxon"], edge_sources=[]),
    dict(key="foodon", title="FoodOn food concepts and composition", status="include",
         licence="CC BY 4.0", terms="https://creativecommons.org/licenses/by/4.0/",
         home="https://foodon.org/",
         cite="Dooley DM et al. npj Science of Food 2018;2:23.",
         node_sources=["(blank):FOODON"], edge_sources=["FoodOn"]),
    dict(key="ontology_hierarchy", title="Combined FoodOn/ChEBI/NCBI Taxonomy hierarchy",
         status="include", licence="CC BY 4.0 (FoodOn, ChEBI); public domain (NCBI Taxonomy)",
         terms="See the foodon, chebi, and ncbi_taxonomy layers",
         home="", cite="Attribute all three upstream ontologies.",
         node_sources=[],
         edge_sources=["FoodOn / ChEBI / NCBI Taxonomy ontology hierarchy among retained nodes"]),

    # -------------------------------------------------- conditional but open
    dict(key="kampodb", title="KampoDB Kampo medicine", status="include",
         licence="CC BY-SA 4.0 -- SHARE-ALIKE",
         terms="https://creativecommons.org/licenses/by-sa/4.0/",
         home="https://wakanmoview.inm.u-toyama.ac.jp/kampo/",
         cite="Sawada R et al. Scientific Reports 2018;8:11216.",
         note=("Share-alike: any redistributed derivative of THIS LAYER must itself be "
               "CC BY-SA 4.0. This is why it is shipped separately rather than merged."),
         node_sources=["KampoDB", "(blank):KAMPODB"], edge_sources=["KampoDB"]),
    dict(key="ctd", title="CTD chemical-gene-disease evidence", status="include",
         licence="Custom CTD terms -- research and educational use only",
         terms="http://ctdbase.org/about/legal.jsp",
         home="https://ctdbase.org/",
         cite="Davis AP et al. Nucleic Acids Research 2025;53:D1328-D1334.",
         note=("CTD imposes obligations beyond attribution: publications MUST cite CTD; "
               "online applications MUST hyperlink back to the applicable CTD data pages; "
               "you MUST notify CTD describing your use; you must give CTD periodic access "
               "to your publication for quality control; commercial use requires prior "
               "written permission from MDI Biological Laboratory and NC State University."),
         node_sources=[],
         edge_sources=["CTD_chem_gene_ixns", "CTD_curated_genes_diseases",
                       "CTD_curated_chemicals_diseases"]),
    dict(key="idisk_products", title="iDISK 2.0 supplement products and ingredients",
         status="include",
         licence="Mixed upstream: NIH DSLD (public domain) and Health Canada LNHPD/NHP",
         terms="https://github.com/houyurain/iDISK2.0",
         home="https://github.com/houyurain/iDISK2.0",
         cite="Hou Y, Bishop JR, Liu H, Zhang R. JMIR 2025;27:e67677.",
         note=("The iDISK 2.0 repository licence (Apache-2.0) covers its CODE, not the "
               "integrated source data. This layer carries only the DSLD- and NHP-derived "
               "product/ingredient content. The MSKCC-derived safety layer is withheld "
               "separately; see the idisk_safety directory."),
         node_sources=["iDISK2.0"],
         node_types=["SupplementProduct", "SupplementIngredient"],
         edge_sources=["NHP", "DSLD", "NHP, DSLD"]),
    dict(key="gmrepo", title="GMRepo microbe-disease associations", status="include",
         licence="CC BY-NC 3.0 -- NON-COMMERCIAL",
         terms="https://creativecommons.org/licenses/by-nc/3.0/",
         home="https://gmrepo.humangut.info",
         cite="Liu C et al. Nucleic Acids Research 2026;54:D734-D742.",
         note=("Terms taken from the GMrepo v2 data-availability statement. The v3 paper, "
               "which corresponds to the snapshot used here, does not restate a licence, so "
               "the v2 terms are applied as the conservative reading. Non-commercial: this "
               "layer may not be merged into a CC BY-SA distribution."),
         node_sources=["GMrepo_v3"], edge_sources=["GMrepo_v3"]),
    dict(key="disbiome", title="Disbiome microbe-disease associations", status="include",
         licence="CC BY 4.0 (see MedDRA caveat)",
         terms="https://creativecommons.org/licenses/by/4.0/",
         home="https://disbiome.ugent.be/",
         cite="Janssens Y et al. BMC Microbiology 2018;18:50.",
         note=("CAVEAT: the Disease nodes in this layer carry MedDRA-coded identifiers and "
               "MedDRA-style terms. MedDRA content is governed by a separate MSSO "
               "subscription agreement that the CC BY licence on Disbiome does not "
               "override. Review before onward redistribution."),
         node_sources=["Disbiome"], edge_sources=["Disbiome"]),
    dict(key="drugbank", title="DrugBank chemical-gene targets", status="include",
         licence="CC BY-NC 4.0 -- NON-COMMERCIAL",
         terms="https://creativecommons.org/licenses/by-nc/4.0/",
         home="https://go.drugbank.com/",
         cite="Wishart DS et al. Nucleic Acids Research 2018;46:D1074-D1082.",
         note=("DrugBank states that use or redistribution of its content requires a licence "
               "and proper citation. Snapshot used: 5.1.13 (2025-01-02), which is no longer "
               "obtainable; academic downloads were paused as of 2026-08-21."),
         node_sources=[], edge_sources=["DrugBank_v5.1"]),

    dict(key="tarkg", title="TarKG traditional Chinese medicine composition", status="obtain",
         licence="No published data licence",
         terms="https://tarkg.ddtmlab.org/download",
         home="https://tarkg.ddtmlab.org/",
         cite="Zhou C et al. Bioinformatics 2024;40:btae598.",
         reason=("TarKG publishes its data for download but states no licence, so "
                 "redistribution rights are not established."),
         howto=("Download the TarKG node and relation tables from "
                "https://tarkg.ddtmlab.org/download. Only the TCM composition relations "
                "(formula -> medicinal material -> constituent) are used; "
                "`integrate_tarkg_layer.py` then joins them to the other layers (see "
                "docs/REBUILD.md)."),
         script="extract_tarkg_subset.py",
         node_sources=["TarKG"], edge_sources=["TarKG"]),
    # ------------------------------------------------------------- withheld
    dict(key="suppkg", title="SuppKG literature-mined supplement associations",
         status="include",
         licence="Shared with the permission of the SuppKG authors; upstream licence pending",
         terms="https://github.com/zhang-informatics/SemRep_DS",
         home="https://github.com/zhang-informatics/SemRep_DS",
         cite="Schutte D et al. J Biomed Inform 2022;131:104120.",
         note=("The upstream repository does not yet carry a LICENSE file. The SuppKG "
               "authors have confirmed that the resource may be shared and open-sourced and "
               "are selecting an appropriate licence; this layer is redistributed on that "
               "basis. Check the upstream repository for the published licence before "
               "redistributing this layer onward.\n\n"
               "EMBEDDED THIRD-PARTY VOCABULARY: 1,701 nodes in this layer carry UMLS "
               "Concept Unique Identifiers together with UMLS preferred terms (1,571 "
               "Physiology, 130 SupplementIngredient). That vocabulary content belongs to the NLM and "
               "is governed by the UMLS Metathesaurus Licence, which the SuppKG authors "
               "cannot license on the NLM's behalf. A further 1,705 SupplementIngredient nodes carry "
               "iDISK identifiers. If you need to redistribute this layer, consider shipping "
               "the identifiers without the UMLS preferred labels, or hold a UMLS licence."),
         node_sources=["SuppKG"], edge_sources=["SuppKG"]),
    dict(key="acukg", title="AcuKG acupuncture", status="include",
         licence="Shared with the permission of the AcuKG authors; upstream licence pending",
         terms="https://github.com/yimingli99/AcuKG-Knowledge-graph-for-medical-acupuncture",
         home="https://github.com/yimingli99/AcuKG-Knowledge-graph-for-medical-acupuncture",
         cite="Li Y et al. JAMIA 2026;33(2):359-370.",
         note=("The upstream repository does not yet carry a LICENSE file. The AcuKG authors "
               "have confirmed that the resource may be shared and open-sourced and are "
               "selecting an appropriate licence; this layer is redistributed on that basis. "
               "Check the upstream repository for the published licence before "
               "redistributing this layer onward. The snapshot used here corresponds to "
               "upstream commit b1bd9bac8f83303b0a060cb00dd88f236a4db2c5 (2025-10-27); "
               "later commits re-added files this snapshot does not contain.\n\n"
               "EMBEDDED THIRD-PARTY VOCABULARY: 176 Anatomy nodes in this layer carry "
               "SNOMED CT concept identifiers together with SNOMED CT terms. That vocabulary "
               "content is governed by a SNOMED International affiliate licence, required in "
               "many jurisdictions, which the AcuKG authors cannot license on SNOMED "
               "International's behalf. If you need to redistribute this layer, consider "
               "shipping the identifiers without the SNOMED preferred labels, or confirm "
               "your affiliate status."),
         node_sources=["AcuKG"], edge_sources=["AcuKG"]),
    # ------------------------------------------------- fetch these yourself
    dict(key="idisk_safety", title="iDISK 2.0 supplement safety evidence",
         status="obtain", licence="MSKCC About Herbs -- not openly licensed",
         terms="https://www.mskcc.org/cancer-care/diagnosis-treatment/symptom-management/integrative-medicine/herbs",
         home="https://github.com/houyurain/iDISK2.0",
         cite="Hou Y, Bishop JR, Liu H, Zhang R. JMIR 2025;27:e67677.",
         reason=("The adverse-reaction and effectiveness edges derive from MSKCC About Herbs "
                 "content, which is not openly licensed."),
         howto=("Download the iDISK 2.0 relation tables from the Google Drive folder linked "
                "in the repository README (cloning alone is not enough); you need "
                "`dsi_ss.csv` and `dsi_dis.csv`."),
         script="extract_idisk2_subset.py",
         node_sources=["iDISK2.0", "MSKCC"], node_types=["Symptom", "Disease"],
         edge_sources=["MSKCC"]),
    dict(key="napdi", title="NaPDI natural product interactions", status="obtain",
         licence="Per contributing study; no repository-level licence",
         terms="https://repo.napdi.org/", home="https://repo.napdi.org/",
         cite="Tanna RS et al. Drug Metab Dispos 2020;48:1058-1064.",
         reason=("The repository states no licence and describes itself as a work in "
                 "progress; terms are set per contributing study."),
         howto=("Browse Natural Products / Studies / Compounds at the repository and use the "
                "CSV Download button. Note that repo.napdi.org and napdicenter.org did not "
                "resolve on 2026-08-21, so check availability first; contact info@napdi.org "
                "if they are still down."),
         script="extract_napdi_subset.py",
         node_sources=["NAPDI", "(blank):NAPDI"], edge_sources=["NAPDI"]),
]


def sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def id_namespace(node_id: str) -> str:
    if node_id.startswith("http"):
        return node_id.rstrip("/").split("/")[-1].split("_")[0]
    return node_id.split(":")[0]


# What each evidence tier asserts; the tier itself is written by build_cih_kg_v1.py.
TIER_DESCRIPTIONS = [
    ("curated", "asserted by a curated database, trial registry record, or expert review "
                "(CTD, DrugBank, GMRepo, Disbiome, AcuKG, NaPDI, and iDISK 2.0 safety records)"),
    ("literature_mined", "extracted automatically from article text (SuppKG)"),
    ("predicted", "computationally predicted rather than observed (KampoDB gene targets)"),
    ("composition", "what a product, formula, or crude drug contains, as its source declares it "
                    "(iDISK 2.0 products, KampoDB composition)"),
    ("ontology", "subclass and taxonomic structure asserted by FoodOn, ChEBI, and NCBI Taxonomy"),
]


def build_maps():
    """source token -> layer key, failing loudly on any ambiguity."""
    edge_map, node_map, typed_node_map = {}, {}, defaultdict(dict)
    for layer in LAYERS:
        for tok in layer["edge_sources"]:
            if tok in edge_map:
                raise SystemExit("edge source %r claimed by %s and %s"
                                 % (tok, edge_map[tok], layer["key"]))
            edge_map[tok] = layer["key"]
        for tok in layer["node_sources"]:
            types = layer.get("node_types")
            if types:
                for t in types:
                    if t in typed_node_map[tok]:
                        raise SystemExit("node source %r type %r claimed twice" % (tok, t))
                    typed_node_map[tok][t] = layer["key"]
            else:
                if tok in node_map:
                    raise SystemExit("node source %r claimed by %s and %s"
                                     % (tok, node_map[tok], layer["key"]))
                node_map[tok] = layer["key"]
    return edge_map, node_map, typed_node_map


def licence_text(layer) -> str:
    out = ["# %s" % layer["title"], ""]
    out.append("**Licence:** %s" % layer["licence"])
    out.append("")
    if layer.get("terms"):
        out.append("**Terms:** <%s>" % layer["terms"])
        out.append("")
    if layer.get("home"):
        out.append("**Source:** <%s>" % layer["home"])
        out.append("")
    if layer.get("cite"):
        out.append("**Cite:** %s" % layer["cite"])
        out.append("")
    if layer.get("note"):
        out.append("## Conditions")
        out.append("")
        out.append(layer["note"])
        out.append("")
    out.append("This layer is redistributed as part of the CIH-BASE release. The licence "
               "above governs it; the CIH-BASE repository licence does not supersede it.")
    out.append("")
    return "\n".join(out)


def layers_readme_text(rows, totals) -> str:
    """Generate data/layers/README.md so its tables can never drift from the build.

    `rows` is a list of (layer, n_nodes, n_edges) in declaration order.
    """
    inc = [r for r in rows if r[0]["status"] == "include"]
    obt = [r for r in rows if r[0]["status"] == "obtain"]
    tot_e = totals["included_edges"] + totals["obtain_edges"]
    tot_n = totals["included_nodes"] + totals["obtain_nodes"]
    pct = 100.0 * totals["included_edges"] / tot_e

    o = []
    o.append("# CIH-BASE layers")
    o.append("")
    o.append("CIH-BASE is distributed as **one directory per source layer**, not as a single file.")
    o.append("")
    o.append("That is not tidiness, it is a legal requirement. The source modules carry mutually")
    o.append("incompatible terms: KampoDB is CC BY-SA 4.0, which requires derivatives to be")
    o.append("CC BY-SA 4.0 and permits commercial use, while GMRepo and DrugBank are CC BY-NC,")
    o.append("which forbids commercial use. **No single artifact can satisfy both**, so each layer")
    o.append("ships under its own licence and you join the ones you are entitled to use.")
    o.append("")
    o.append("**%d of %d layers ship here: %s nodes and %s edges, %.1f %% of the complete graph.**"
             % (len(inc), len(rows), f"{totals['included_nodes']:,}",
                f"{totals['included_edges']:,}", pct))
    o.append("The remaining %d each have their own directory holding a short README with download"
             % len(obt))
    o.append("and build steps instead of data.")
    o.append("")
    o.append("## Assembling")
    o.append("")
    o.append("```bash")
    o.append("# join everything present")
    o.append("python ../../scripts/assemble_graph.py --layers . --out ../../assembled")
    o.append("")
    o.append("# leave out the layers whose terms restrict commercial use")
    o.append("python ../../scripts/assemble_graph.py --layers . --out ../../assembled \\")
    o.append("    --exclude gmrepo drugbank ctd")
    o.append("")
    o.append("# keep only curated, composition, and ontology edges")
    o.append("python ../../scripts/assemble_graph.py --layers . --out ../../assembled \\")
    o.append("    --exclude-tier literature_mined predicted")
    o.append("```")
    o.append("")
    o.append("The assembler reports which layers were found, which are missing, and how many edges")
    o.append("were dropped because an endpoint lives in a layer you do not have.")
    o.append("")
    o.append("Each shipped layer directory contains `nodes.tsv` and/or `edges.tsv` in the release")
    o.append("schema, plus a `LICENSE.md` stating its terms, attribution, and citation.")
    o.append("[`_index.json`](_index.json) is the machine-readable manifest, including SHA-256 of")
    o.append("every shipped file and of the two release tables they were cut from.")
    o.append("")
    tiers = totals.get("evidence_tiers", {})
    o.append("## Evidence tiers")
    o.append("")
    o.append("Every edge carries an `evidence_tier` naming the kind of claim its source makes, so")
    o.append("literature-mined and predicted assertions can be kept or set aside as a group:")
    o.append("")
    o.append("| Tier | Edges | What it asserts |")
    o.append("|---|---:|---|")
    for tier, text in TIER_DESCRIPTIONS:
        o.append("| `%s` | %s | %s |" % (tier, f"{tiers.get(tier, 0):,}", text))
    o.append("")
    o.append("Counts cover the complete graph, including the layers you fetch yourself.")
    o.append("`--exclude-tier` drops a tier from every layer at assembly time; each layer's")
    o.append("tier counts are in [`_index.json`](_index.json).")
    o.append("")
    o.append("## Shipped layers")
    o.append("")
    o.append("| Layer | Nodes | Edges | Licence |")
    o.append("|---|---:|---:|---|")
    for layer, n, e in inc:
        o.append("| `%s` | %s | %s | %s |" % (layer["key"], f"{n:,}", f"{e:,}", layer["licence"]))
    o.append("")
    o.append("Layers with **0 nodes** contribute only edges over entities defined in other layers,")
    o.append("which is why assembly matters: `ctd` and `drugbank` are meaningless without `hgnc`")
    o.append("and `chebi`.")
    o.append("")
    o.append("## Conditions you must honour")
    o.append("")
    o.append("Read each layer's `LICENSE.md` before redistributing anything. These carry")
    o.append("obligations beyond attribution:")
    o.append("")
    for layer, _, _ in inc:
        if layer.get("note"):
            first = layer["note"].split("\n\n")[0]
            o.append("- **`%s`** — %s" % (layer["key"], first))
    o.append("")
    o.append("## Layers you fetch yourself")
    o.append("")
    o.append("These %d are not redistributable, so their directories hold a short README with"
             % len(obt))
    o.append("download and build steps instead of data. Together they are %.1f %% of edges."
             % (100.0 * totals["obtain_edges"] / tot_e))
    o.append("")
    o.append("| Layer | Nodes | Edges | Why | Instructions |")
    o.append("|---|---:|---:|---|---|")
    for layer, n, e in obt:
        o.append("| `%s` | %s | %s | %s | [README](%s/README.md) |"
                 % (layer["key"], f"{n:,}", f"{e:,}",
                    layer["reason"].rstrip("."), layer["key"]))
    o.append("")
    o.append("Each README gives the download route, the build command, and where to put the")
    o.append("result. Drop `nodes.tsv` / `edges.tsv` into the layer's directory and")
    o.append("`assemble_graph.py` picks it up automatically.")
    o.append("[`../../sources/ACQUISITION.md`](../../sources/ACQUISITION.md) has the full")
    o.append("per-source detail.")
    o.append("")
    o.append("## Not legal advice")
    o.append("")
    o.append("These are the terms this project recorded for each source, read from the providers'")
    o.append("own statements. Exact upstream versions and retrieval dates were not captured")
    o.append("consistently for v1.0, so confirm the terms against the specific snapshot before")
    o.append("relying on them. Verify your own obligations before redistributing.")
    o.append("")
    o.append("<!-- Generated by scripts/build_layered_release.py. Do not edit by hand. -->")
    o.append("")
    return "\n".join(o)


def obtain_text(layer, n_nodes, n_edges) -> str:
    """Short, practical instructions for a layer the user must fetch themselves."""
    out = ["# %s" % layer["title"], ""]
    out.append("**This layer is not shipped. Fetch it yourself, then drop it in here.**")
    out.append("")
    out.append("It contributes %s nodes and %s edges to CIH-BASE v1.0."
               % (f"{n_nodes:,}", f"{n_edges:,}"))
    out.append("")
    out.append("**Why it is not shipped:** %s" % layer["reason"])
    out.append("")
    out.append("## 1. Download")
    out.append("")
    out.append(layer["howto"])
    out.append("")
    out.append("Source: <%s>" % layer["home"])
    out.append("")
    out.append("## 2. Build the layer")
    out.append("")
    out.append("From the repository root:")
    out.append("")
    out.append("```bash")
    out.append("python scripts/construction/%s" % layer["script"])
    out.append("```")
    out.append("")
    out.append("## 3. Place the output here")
    out.append("")
    out.append("Put `nodes.tsv` and/or `edges.tsv` in this directory. "
               "`scripts/assemble_graph.py` picks the layer up automatically on the next run.")
    out.append("")
    if layer.get("caveat"):
        out.append("## Before you start")
        out.append("")
        out.append(layer["caveat"])
        out.append("")
    out.append("---")
    out.append("")
    out.append("**Licence:** %s  " % layer["licence"])
    out.append("**Terms:** <%s>  " % layer["terms"])
    out.append("**Cite:** %s" % layer["cite"])
    out.append("")
    return "\n".join(out)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--release", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    nodes_in = os.path.join(args.release, "cih_kg_nodes.tsv")
    edges_in = os.path.join(args.release, "cih_kg_edges.tsv")
    for p in (nodes_in, edges_in):
        if not os.path.exists(p):
            print("missing input: %s" % p, file=sys.stderr)
            return 1

    edge_map, node_map, typed_node_map = build_maps()
    by_key = {l["key"]: l for l in LAYERS}

    # ---------------------------------------------------------------- nodes
    layer_nodes = defaultdict(list)
    node_layer = {}
    node_header = None
    unknown_nodes = Counter()
    with open(nodes_in, encoding="utf-8", newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        node_header = rd.fieldnames
        for row in rd:
            src = (row.get("source") or "").strip()
            toks = src.split("|") if src else ["(blank):%s" % id_namespace(row["id"])]
            keys = []
            for tok in toks:
                key = None
                if tok in typed_node_map:
                    key = typed_node_map[tok].get(row["node_type"])
                if key is None:
                    key = node_map.get(tok)
                if key is None:
                    unknown_nodes[(tok, row["node_type"])] += 1
                elif key not in keys:
                    keys.append(key)
            for key in keys:
                layer_nodes[key].append(row)
            node_layer[row["id"]] = keys

    # ---------------------------------------------------------------- edges
    layer_edges = defaultdict(list)
    edge_header = None
    unknown_edges = Counter()
    with open(edges_in, encoding="utf-8", newline="") as fh:
        rd = csv.DictReader(fh, delimiter="\t")
        edge_header = rd.fieldnames
        for row in rd:
            tok = (row.get("source") or "").strip()
            key = edge_map.get(tok)
            if key is None:
                unknown_edges[tok] += 1
                continue
            layer_edges[key].append(row)

    if unknown_nodes or unknown_edges:
        print("FAIL: unclassified source tokens (fail-closed policy)", file=sys.stderr)
        for k, v in unknown_nodes.items():
            print("  node %r type %r: %d" % (k[0], k[1], v), file=sys.stderr)
        for k, v in unknown_edges.items():
            print("  edge %r: %d" % (k, v), file=sys.stderr)
        return 2

    # ---------------------------------------------------------------- write
    os.makedirs(args.out, exist_ok=True)
    index = {"layers": [], "policy": "per-source layers, each under its own licence"}
    inc_n = inc_e = wh_n = wh_e = 0
    shipped_ids, obtain_ids = set(), set()
    tier_totals = Counter()
    readme_rows = []

    for layer in LAYERS:
        key = layer["key"]
        nrows, erows = layer_nodes.get(key, []), layer_edges.get(key, [])
        entry = dict(key=key, title=layer["title"], status=layer["status"],
                     licence=layer["licence"], nodes=len(nrows), edges=len(erows))
        layer_tiers = Counter(r.get("evidence_tier", "") for r in erows)
        entry["evidence_tiers"] = dict(layer_tiers.most_common())
        tier_totals.update(layer_tiers)

        if layer["status"] == "include":
            d = os.path.join(args.out, key)
            os.makedirs(d, exist_ok=True)
            files = {}
            if nrows:
                p = os.path.join(d, "nodes.tsv")
                with open(p, "w", encoding="utf-8", newline="") as fh:
                    w = csv.DictWriter(fh, fieldnames=node_header, delimiter="\t",
                                       lineterminator="\n")
                    w.writeheader()
                    w.writerows(nrows)
                files["nodes.tsv"] = sha256(p)
            if erows:
                p = os.path.join(d, "edges.tsv")
                with open(p, "w", encoding="utf-8", newline="") as fh:
                    w = csv.DictWriter(fh, fieldnames=edge_header, delimiter="\t",
                                       lineterminator="\n")
                    w.writeheader()
                    w.writerows(erows)
                files["edges.tsv"] = sha256(p)
            with open(os.path.join(d, "LICENSE.md"), "w", encoding="utf-8",
                      newline="\n") as fh:
                fh.write(licence_text(layer))
            entry["files"] = files
            shipped_ids.update(r["id"] for r in nrows); inc_e += len(erows)
        else:
            # Layers the user fetches themselves still get a real directory, so the
            # instructions sit exactly where the data will go.
            d = os.path.join(args.out, key)
            os.makedirs(d, exist_ok=True)
            with open(os.path.join(d, "README.md"), "w", encoding="utf-8",
                      newline="\n") as fh:
                fh.write(obtain_text(layer, len(nrows), len(erows)))
            obtain_ids.update(r["id"] for r in nrows); wh_e += len(erows)

        index["layers"].append(entry)
        readme_rows.append((layer, len(nrows), len(erows)))

    # A merged node can sit in several layers; count each identifier once, and count
    # as 'to obtain' only the nodes that no shipped layer carries.
    inc_n, wh_n = len(shipped_ids), len(obtain_ids - shipped_ids)
    totals = dict(included_nodes=inc_n, included_edges=inc_e,
                  obtain_nodes=wh_n, obtain_edges=wh_e,
                  evidence_tiers=dict(tier_totals.most_common()))
    index["totals"] = totals
    with open(os.path.join(args.out, "README.md"), "w", encoding="utf-8",
              newline="\n") as fh:
        fh.write(layers_readme_text(readme_rows, totals))
    index["inputs"] = {
        "nodes_tsv": {"sha256": sha256(nodes_in)},
        "edges_tsv": {"sha256": sha256(edges_in)},
    }
    with open(os.path.join(args.out, "_index.json"), "w", encoding="utf-8") as fh:
        json.dump(index, fh, indent=2, ensure_ascii=False)

    tot_e = inc_e + wh_e
    print("layers shipped        : %d" % sum(1 for l in LAYERS if l["status"] == "include"))
    print("layers to obtain      : %d" % sum(1 for l in LAYERS if l["status"] == "obtain"))
    print("nodes  shipped        : %7d   to obtain: %7d" % (inc_n, wh_n))
    print("edges  shipped        : %7d   to obtain: %7d   (%.2f%% of %d shipped)"
          % (inc_e, wh_e, 100.0 * inc_e / tot_e, tot_e))
    print("\nwrote ->", os.path.abspath(args.out))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
