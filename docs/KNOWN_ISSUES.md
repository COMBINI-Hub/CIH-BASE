# Known issues in CIH-KG v1.0

These defects are recorded here rather than silently patched, because v1.0 is a
**frozen, hash-pinned release**: the evaluation triples, the 90/5/5 split, and every
reported metric are derived from the exact byte content of `cih_kg_nodes.tsv` and
`cih_kg_edges.tsv`. Changing either file invalidates the split hashes recorded in
`REPRODUCIBILITY_MANIFEST.json` and requires regenerating all downstream results.

Each issue below therefore states its scope, its effect on reported results, and whether
the fix is scheduled for v1.1.

---

## 1. Placeholder identifier namespace (`example.org`)

**Scope.** 1,009 nodes carry identifiers under `http://example.org/...`:

| Node type | Count |
|---|---:|
| Acupoint | 361 |
| Disease (Disbiome-derived) | 273 |
| ActionTarget | 229 |
| Anatomy | 146 |

15,806 edges have at least one endpoint in this set.

**Why it matters.** `example.org` is an IANA-reserved documentation domain. Identifiers
minted under it are not resolvable and are not suitable for a published artifact that
claims identifier interoperability.

**Effect on results.** None. These are opaque identifiers; topology, counts, and all
reported metrics are unaffected by what the strings say.

**Status.** Scheduled for **v1.1**, not patched in v1.0. Re-minting 1,009 identifiers
rewrites 15,806 edges, which changes the de-duplicated triple set, the deterministic
90/5/5 split, and therefore every reported evaluation number. v1.1 should mint these
under a resolvable project namespace (or map them to canonical vocabularies where one
exists — UBERON for Anatomy, MeSH/MONDO for Disease) and regenerate the full result set.

---

## 2. Export-schema mismatch dropped Disbiome provenance — FIXED

**What happened.** The simplified v1.0 exporter looked up the fields `source_name` and
`sample_pubmed_ids`, but the combined microbe-disease relation stores `source` and
`pmid`. `Microbe_disease_association` was the only edge type affected. The lookup fell
through to the relation default, so all **24,487** microbe-disease rows were labelled
GMRepo — absorbing **10,717** Disbiome rows — and **10,474** populated PMID fields were
dropped.

**Fix.** The exporter now accepts both naming conventions
(`build_cih_kg_v1.py`). After re-export the rows carry their true attribution:

| Source | Rows |
|---|---:|
| GMrepo_v3 | 13,770 |
| Disbiome | 10,717 |
| **total** | **24,487** |

and 10,474 rows again carry PubMed identifiers.

**Verified not to affect any result.** The correction rewrote only the `source` and
`pubmed_ids` columns. Node count (111,940), edge records (963,789), and de-duplicated
triples (957,809) are unchanged, and the regenerated evaluation triple file still hashes
to `90d45e95d8cf9617875173762abbd7b25ef92f713c9456220e29a892de871d3f` — byte-identical to
the frozen `all_triples.tsv`. The 90/5/5 split and every reported metric are therefore
untouched. Only `cih_kg_edges.tsv` changed; its SHA-256 was refreshed in
`REPRODUCIBILITY_MANIFEST.json`, whose guard assertions were inverted to protect the
corrected state (a regression back to the fallback labelling now fails loudly).

**Effect on this repository.** The correction made the microbe-disease relation separable by
licence, which is what allows GMRepo and Disbiome to ship as distinct layers
(`data/layers/gmrepo`, 13,770 edges under CC BY-NC 3.0; `data/layers/disbiome`, 10,717 edges
under CC BY 4.0). Before the fix the two were indistinguishable in the release TSV and the
whole relation would have had to be withheld. Note that the Disbiome layer still carries the
MedDRA caveat described in issue 6.

## 3. Provenance spot-check findings

A bounded, deterministic screen of 20 release edges (10 SuppKG, 10 CTD; 34 distinct
PMIDs) found **4 clear concept/PMID mismatches**, all in the SuppKG stratum, plus
**4 unresolved-or-suspect** CTD cases. A separately identified SuppKG flaxseed–NOS2 edge
cites a *Magnolia fargesii* paper and was outside that sample denominator.

These are non-representative, single-auditor quality-control yields — **not** prevalence
estimates and not expert validation. See `PROVENANCE_SPOT_CHECK.md` and
`provenance_spot_check_v1.tsv` for the exact sampled rows, ordering hashes, and
classifications.

**Status.** The affected assertions remain in the frozen v1.0 graph to preserve reported
counts and split hashes. Repair is a **v1.1** item, and any change to a graph assertion
requires regenerating all counts and downstream results.

---

## 4. Upstream versions and retrieval dates not consistently recorded

Source-version identifiers and retrieval dates were **not captured consistently** during
the v1.0 build. `SOURCE_LICENSE_STATUS.md` requires the exact version, retrieval date,
authoritative terms URL, and local checksum per source before public deposit.

**Effect.** This cannot be retrofitted for the frozen snapshot; it is stated as a
limitation in the manuscript. It also means the licence assignments in `NOTICE` reflect
the terms the project recorded, and should be reconfirmed against the specific snapshot
before any DOI deposit.

**Status.** Prospective capture is a **v1.1** requirement.

---

## 5. Two-tier Biolink predicate mapping

Each native relation type carries two Biolink assignments: a refined predicate and a
coarser upper-level predicate used as the exchange default. The simplified TSV's
`predicate` column carries the **coarser** tier, which resolves to 12 distinct predicates
and differs from the refined assignment for **22 of the 29** relation types
(952,808 edges). Both tiers are recorded in `biolink_relation_mapping_active.csv`.

**Status.** Not a defect — documented behaviour. Recorded here because a reader comparing
the supplementary relation table against the shipped TSV will otherwise see a discrepancy.

---

## 6. Second-layer licence exposure not recorded in `SOURCE_LICENSE_STATUS.md`

Some nodes carry identifiers from vocabularies whose own terms are **independent of, and
additional to**, the licence of the source module that contributed them:

| Identifier vocabulary | Nodes | Node types | Contributed via | Additional terms |
|---|---:|---|---|---|
| SNOMED CT | 176 | Anatomy | AcuKG | SNOMED International affiliate licence (required in many jurisdictions) |
| UMLS CUI | 1,701 | Physiology (1,571), Supplement (130) | SuppKG | UMLS Metathesaurus Licence |
| MedDRA | 273 | Disease | Disbiome | MSSO subscription agreement |

**Why it matters.** `SOURCE_LICENSE_STATUS.md` reasons one row per *source module*. These
exposures cut across that model: obtaining redistribution permission from AcuKG or SuppKG
would be **necessary but not sufficient** for the affected nodes, because the identifier
vocabulary imposes a second, separate condition. The Disbiome row is the clearest case —
the module is CC BY, yet the nodes it contributes are MedDRA-coded.

**Current effect on this repository.** All three are live, because all three carrying layers
are shipped: `disbiome` (MedDRA), `suppkg` (UMLS CUI), and `acukg` (SNOMED CT). This is a
deliberate judgement call, and a reader may reasonably disagree with it.

The reasoning is that each layer's *own* licence permits redistribution — Disbiome is
CC BY 4.0, and the SuppKG and AcuKG authors have confirmed their resources may be shared —
but that permission does not extend to the third-party vocabulary embedded in the node
labels, which those parties do not own. What is shipped is therefore defensible for the
associations themselves and uncertain for the identifier labels.

Two practical mitigations:

1. **Exclude a layer at assembly time** if you or your institution prefer the stricter
   reading:

   ```bash
   python scripts/assemble_graph.py --layers data/layers --out assembled \
       --exclude disbiome suppkg acukg
   ```

   or set the layer's `status` to `withhold` in `scripts/build_layered_release.py` and
   regenerate.

2. **Ship identifiers without the encumbered labels.** The CUI, SCTID, and MedDRA codes act
   as references, whereas the preferred terms are the licensed editorial content. Dropping
   the `name` column for those specific nodes, and letting users who hold the relevant
   licence repopulate it locally, removes most of the exposure while keeping the graph
   joinable. This overlaps with issue 1: re-minting those nodes under unencumbered
   namespaces would resolve both at once.

The caveat is stated in each affected layer's `LICENSE.md`, in `data/layers/README.md`, and
in `NOTICE`.

**Status.** Recorded for the authors' source-by-source redistribution review. Any future
decision to include an AcuKG-, SuppKG-, or Disbiome-derived layer must clear the
identifier vocabulary separately, or re-mint those nodes under an unencumbered namespace
(which overlaps with issue 1).
