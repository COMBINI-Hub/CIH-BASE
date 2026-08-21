# Obtaining the restricted source layers

Most of CIH-KG **is** distributed here, as per-source layers under `data/layers/` carrying
97.0 % of the graph's edges. This document covers the two cases that need you to go
upstream:

1. **Five layers are withheld** and must be obtained from their providers before you can
   assemble them: SuppKG, AcuKG, the iDISK safety layer, NaPDI, and SemMedDB.
2. **Rebuilding any layer from scratch** requires the provider's own distribution, since
   this repository ships derived tables rather than raw source dumps.

For each source below: where to get it, what permission is required, its licence, and which
snapshot this project used.

Access details were verified on **2026-08-21**. Providers change without notice, so treat
every URL and status note below as a starting point rather than a guarantee.

---

## Read this first: two layers cannot be rebuilt from the shipped scripts

We would rather state this plainly than have you discover it halfway through.

| Layer | Why it cannot be rebuilt here |
|---|---|
| **GMRepo** | `extract_gmrepo_subset.py` starts from `gmrepo/marker_edges_project_level.tsv`, an intermediate produced by an upstream script (`extract_all_subsets.py`) that is **not in this repository**. The source dump is recorded only as a local working name (`gmdb_2025_working.sql`) with no download URL, date, or checksum. |
| **SemMedDB** | `extract_psych_semmed_subset.py` starts from `mesh_therapy_neighborhoods.tsv`, a pre-computed one-hop neighbourhood file supplied by a collaborator, not from a SemMedDB release. A UMLS licence alone is therefore not sufficient: the neighbourhood-extraction step and its SemMedDB version are undocumented. |

For the other seven layers, the extraction scripts in `scripts/construction/` run from the
provider's own distribution once you have obtained it.

Separately, note that **no source module has a DOI or version tag**, and exact retrieval
dates were not recorded consistently during construction. Where a version *is* recoverable
from the artifacts we hold, it is given below. Several upstream sources have changed since,
so a rebuild today will not reproduce the paper's counts exactly.

---

## 1. GMRepo (microbiome)

- **Get it:** <https://gmrepo.humangut.info> (Help then Data downloads). Full MySQL dump:
  <https://gmrepo.humangut.info/Downloads/SQLDumps/gmrepo.sql.gz>
  (verified reachable 2026-08-21; 160,413,932 bytes, Last-Modified 2025-12-11).
  REST access: <https://github.com/evolgeniusteam/GMrepoProgrammableAccess>
- **Permission:** none to download. No registration, login, or agreement.
- **Licence:** the GMrepo **v2** paper states CC BY-NC 3.0. The **v3** paper, which is the
  version used here, says only that data may be downloaded for research purposes and does
  not restate a licence, so the terms governing the v3 data are **not confirmed** from a
  version-specific authoritative source. Onward redistribution of a derived graph is
  unconfirmed.
- **Snapshot used:** token `GMrepo_v3`. Local notes describe a GMRepo v3 SQL dump
  (`gmdb_2025_working.sql`, 1.1 GB) filtered from 14,941 LEfSe rows to 13,770
  Health-referenced rows. The server dump was refreshed 2025-12-11.
- **Rebuild gap:** see the table above.

## 2. CTD (Comparative Toxicogenomics Database)

- **Get it:** <https://ctdbase.org/downloads/>. The three files used here download
  directly (all verified 2026-08-21):
  - `https://ctdbase.org/reports/CTD_curated_chemicals_diseases.csv.gz`
  - `https://ctdbase.org/reports/CTD_chem_gene_ixns.csv.gz`
  - `https://ctdbase.org/reports/CTD_curated_genes_diseases.csv.gz`
- **Permission:** no account or signed agreement. Note that CTD's **HTML** pages now sit
  behind an ALTCHA human-verification interstitial; the `/reports/` file URLs above are
  unaffected.
- **Licence:** custom CTD terms (<http://ctdbase.org/about/legal.jsp>), summarised from the
  header of the exact file used: research and educational purposes only; publications
  **must cite CTD**; online applications **must hyperlink** back to the applicable CTD data
  pages; you **must notify CTD** describing your use; you must provide CTD periodic access
  to your publication for quality control; commercial use requires prior written permission
  from MDI Biological Laboratory and NC State University.
- **Snapshot used:** the **January 2026** monthly release (report timestamps of 2026-01-29
  in the file headers), downloaded 2026-02-28. Upstream files were refreshed 2026-07-30, so
  counts will differ.

## 3. DrugBank (chemical to gene targets)

- **Get it:** <https://go.drugbank.com/releases/latest>, Complete Database,
  `full database.xml.zip`. Academic programme:
  <https://go.drugbank.com/academic_research>
- **Permission:** a free DrugBank account plus acceptance of the click-through Academic
  License. **Status 2026-08-21: academic dataset downloads are temporarily paused** while
  DrugBank changes how it distributes data; a notify-me option and a support contact for
  urgent needs are offered.
- **Licence:** CC BY-NC 4.0 for academic downloads. DrugBank states that use or
  redistribution of its content requires a licence and proper citation. The separate
  DrugBank Open Data subset is CC0 but is a much smaller dataset and is **not** what this
  project used.
- **Snapshot used:** **5.1.13**, exported 2025-01-02 (from the XML root attributes of the
  file we hold). The latest release is 5.1.22 (2026-06-27). **5.1.13 is no longer
  obtainable**, so the 6,377 DrugBank-derived edges will not reproduce exactly.
- **Verification caveat:** DrugBank's pages are bot-gated, so the pause notice and licence
  wording were read via fetched summaries rather than a direct page load. **Re-check in a
  browser** before relying on them.

## 4. KampoDB (Kampo medicine)

- **Get it:** <https://wakanmoview.inm.u-toyama.ac.jp/kampo/>. There is no bulk download;
  use the REST API at `https://wakanmoview.inm.u-toyama.ac.jp/kampo/api/`
  (`/api/{formula|crude|compound|protein}/...`). The fetch script in
  `scripts/construction/` calls exactly this.
- **Permission:** none. No registration, login, or agreement. Maintained by the Institute
  of Natural Medicine, University of Toyama.
- **Licence:** **CC BY-SA 4.0**. Share-alike is the operative constraint: a redistributed
  KampoDB-derived layer would itself have to carry CC BY-SA 4.0, which is why it is held
  out of the combined artifact here.
- **Snapshot used:** the best-recorded module in the project. Snapshot `2026-04-03`,
  fetched 2026-04-03T10:33:53, with 298 formulas, 180 crude drugs, 2,410 compounds.

## 5. SemMedDB (psychological-intervention evidence)

- **Get it:**
  <https://lhncbc.nlm.nih.gov/ii/tools/SemRep_SemMedDB_SKR/SemMedDB_download.html>
- **Permission, and this is the strictest route here:**
  1. Create a UTS account at <https://uts.nlm.nih.gov/uts/signup-login>.
  2. Submit the UMLS Metathesaurus Licence request.
  3. NLM reviews and emails approval, typically within **3 to 5 business days**.

  Licences are issued **to individuals**; there are no organisational licences, and there
  is no fee.
- **Licence:** UMLS Metathesaurus License Agreement
  (<https://www.nlm.nih.gov/research/umls/license.html>). **Not** an open licence.
  SemMedDB-derived predications must not appear in any public archive.
- **Deprecation:** version 43 is the final SemMedDB update; the tools have been
  unmaintained since 2024-12-31.
- **Rebuild gap:** see the table above. A UMLS licence does not by itself let you
  regenerate this layer.

## 6. AcuKG (acupuncture)

- **Get it:** <https://github.com/yimingli99/AcuKG-Knowledge-graph-for-medical-acupuncture>
- **Permission:** free to download, but **there is no licence of any kind**. The GitHub API
  reports `license: null` and the repository has no LICENSE file (verified 2026-08-21).
  Default copyright therefore applies, so redistributing AcuKG-derived records requires
  **written permission from the authors**.
- **Snapshot used:** pin commit **`b1bd9bac8f83303b0a060cb00dd88f236a4db2c5`** (2025-10-27),
  **not** HEAD. Upstream commits in March and June 2026 re-added files that our snapshot
  does not contain.
- **Cite:** Li Y et al., JAMIA 2026;33(2):359-370, doi:10.1093/jamia/ocaf179.

## 7. SuppKG (dietary-supplement literature associations)

- **Get it:** <https://github.com/zhang-informatics/SemRep_DS>, folder `SuppKG/`.
- **Permission:** free to download, but **no data licence** exists (`license: null`, no
  LICENSE file, verified 2026-08-21). The article's publisher licence is *not* a data
  licence. Redistribution requires author permission.
- **Snapshot used:** **SuppKG v1**, the file `supp_kg.json.tar.bz2` (56,635 nodes /
  595,222 edges, with per-edge PMIDs, sentences, and confidence scores). **Do not use
  `suppkg_v2.edgelist.tar.bz2`** from the same folder: v2 has 57,944 nodes / 1,321,374
  edges but dropped PMIDs and confidence scores, and would silently produce a different,
  provenance-poorer layer. Upstream has not changed since 2024-03-02.
- **Cite:** Schutte D et al., J Biomed Inform 2022;131:104120.

## 8. NaPDI (natural product to drug interactions)

- **Get it:** <https://repo.napdi.org/>, browsing Natural Products / Studies / Compounds
  and using the CSV Download button. Centre site: <https://napdicenter.org/>.
  Contact: info@napdi.org
- **Permission:** public browsing and export; no sign-in needed to export. Chemical
  characterisation data (certificates of analysis, MS and NMR spectra) are available to
  researchers on request.
- **Licence:** **no licence statement** on either site, and the repository banner describes
  itself as a work in progress. Terms are effectively **per contributing study**, each of
  which must be reviewed individually.
- **Availability warning:** on 2026-08-21 `repo.napdi.org` returned NXDOMAIN and
  `napdicenter.org` returned SERVFAIL from our network, although the Wayback Machine has
  successful snapshots from June 2026. This may be transient or local. **Re-verify before
  relying on these URLs.**
- **Snapshot used:** none recorded. The local export (`experiment-filtered-data.csv`,
  3,201 experiment rows) has no recorded export date or filter settings, so the exact
  export is **not reproducible** from these instructions.

## 9. iDISK 2.0 (supplement products and safety)

- **Get it:** <https://github.com/houyurain/iDISK2.0>. **Cloning is not sufficient.** The
  data files live in two Google Drive folders linked from the repository READMEs:
  - entities: `DSI.csv`, `DSP.csv`, `D.csv`, `Dis.csv`, `SS.csv`
  - relations: `dsp_dsi.csv`, `dsi_dis.csv`, `dsi_d.csv`, `dsi_ss.csv`
- **Permission:** no registration or agreement, though the Drive interface may ask for a
  Google sign-in.
- **Licence:** the repository is Apache-2.0, which covers **the code, not the data**. The
  underlying content is integrated from DSLD (NIH ODS), LNHPD/NHP (Health Canada) and
  MSKCC About Herbs, each with its own terms. MSKCC content in particular is not openly
  licensed.
- **Snapshot used:** none recorded; the Drive folders are unversioned. Downloaded circa
  2026-04-22. **Known drift:** our copies contain `dsi_ss.csv` 1,342 rows, `dsi_dis.csv`
  827, and `dsi_d.csv` 535, whereas the upstream README currently states 1,274 / 828 / 536.
  A reviewer downloading today will likely get different files, so verify against the
  per-file SHA-256 values in `REPRODUCIBILITY_MANIFEST.json`.
- **Cite:** Hou Y, Bishop JR, Liu H, Zhang R, JMIR 2025;27:e67677, and Rizvi et al. 2020
  for the original iDISK.

---

## Sources already included in this repository

Twelve of the seventeen layers ship in `data/layers/`, carrying 97.0 % of the graph's
edges: the open reference layers (FoodOn, ChEBI, NCBI Taxonomy, HGNC, MeSH), and the
conditionally-licensed evidence layers (KampoDB, CTD, iDISK products, GMRepo, Disbiome,
DrugBank). Each ships with its own `LICENSE.md`; see `data/layers/README.md` for the
conditions attached to each, and `NOTICE` for attribution requirements.

Disbiome is CC BY, but the Disease nodes it contributes are MedDRA-coded and MedDRA is
governed by a separate MSSO agreement, so that layer is withheld pending review. See
`docs/KNOWN_ISSUES.md`.

## For reviewers and editors

If you are assessing this manuscript and need the evaluated graph rather than the source
layers, please contact the corresponding author. Supplying the restricted snapshot
confidentially to editors and reviewers is being pursued separately from public deposit.
