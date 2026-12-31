# -*- coding: utf-8 -*-
"""Build a clean, paper-matching CIH-KG v1.0 release from biocypher-out:
  CIH-KG-v1.0/cih_kg_nodes.tsv   (id, name, category, node_type, source)
  CIH-KG-v1.0/cih_kg_edges.tsv   (subject, predicate, relation, object, source, pubmed_ids,
                                  evidence_tier)
Nodes are restricted to those participating in >=1 edge, which excludes the 100,207
disconnected USDA branded-food stubs, yielding the paper's 111,893 nodes / 963,604 edges."""
import csv
from pathlib import Path
csv.field_size_limit(10 ** 7)
D = Path('biocypher-out')
OUT = Path('CIH-KG-v1.0'); OUT.mkdir(exist_ok=True)

NODE_CATEGORY = {
    'ActionTarget': 'biolink:NamedThing', 'Acupoint': 'biolink:NamedThing', 'Anatomy': 'biolink:AnatomicalEntity',
    'Chemical': 'biolink:ChemicalEntity', 'MedicinalHerb': 'biolink:NamedThing', 'Disease': 'biolink:Disease',
    'Food': 'biolink:Food', 'Gene': 'biolink:Gene', 'KampoMedicine': 'biolink:NamedThing',
    'Organism': 'biolink:OrganismTaxon', 'Physiology': 'biolink:BiologicalProcess',
    'SupplementIngredient': 'biolink:NamedThing',
    'SupplementProduct': 'biolink:NamedThing', 'Symptom': 'biolink:PhenotypicFeature'}


def cln(v):
    return '' if v is None else str(v).replace('\r', ' ').replace('\n', ' ').replace('\t', ' ').strip()


def clean_header(c):
    return c if c.startswith(':') else c.split(':', 1)[0]


def header(base):
    line = open(D / (base + '-header.csv'), encoding='utf-8-sig').read().splitlines()[0]
    return next(csv.reader([line], delimiter=';'))


def parts(base):
    return sorted(D.glob(base + '-part*.csv'))


def rows(base):
    for p in parts(base):
        with open(p, encoding='utf-8-sig', errors='replace', newline='') as f:
            yield from csv.reader(f, delimiter=';', quotechar="'")


mapping = {}
for r in csv.DictReader(open('biolink_relation_mapping_active.csv', encoding='utf-8-sig')):
    # Use the refined Biolink predicate (expert-reviewed, more specific than the
    # broad first-pass assignment); fall back to the broad one if it is blank.
    _pred = cln(r.get('refined_biolink_relation_type') or '') or cln(r['mapped_biolink_relation_type'])
    mapping[cln(r['original_relation_type'])] = (_pred, cln(r['original_source']))

# Evidence tier of each edge: what kind of claim its source makes. Every edge carries one,
# so literature-mined and computationally predicted assertions can be kept or set aside
# without consulting each source. Unknown combinations fail rather than defaulting.
TIER_BY_RELATION = {
    'Kampo_medicine_targets_gene': 'predicted',
    'Supplement_product_has_ingredient': 'composition',
    'Kampo_medicine_has_chemical': 'composition',
    'Medicinal_herb_has_chemical': 'composition',
    'Kampo_medicine_has_medicinal_herb': 'composition',
    'Is_a_relation': 'ontology',
    'In_taxon': 'ontology',
    'Derived_from': 'ontology',
    'Has_ingredient': 'ontology',
}
LITERATURE_MINED_SOURCES = {'SuppKG'}
CURATED_SOURCES = {
    'CTD_chem_gene_ixns', 'CTD_curated_genes_diseases', 'CTD_curated_chemicals_diseases',
    'DrugBank_v5.1', 'GMrepo_v3', 'Disbiome', 'AcuKG', 'NAPDI', 'MSKCC',
}


def evidence_tier(relation, source):
    if relation in TIER_BY_RELATION:
        return TIER_BY_RELATION[relation]
    if source in LITERATURE_MINED_SOURCES:
        return 'literature_mined'
    if source in CURATED_SOURCES:
        return 'curated'
    raise ValueError('no evidence tier for relation %r from source %r' % (relation, source))

node_types, edge_types = [], []
for h in sorted(D.glob('*-header.csv')):
    base = h.name[:-len('-header.csv')]
    if not parts(base):
        continue
    (edge_types if ':START_ID' in header(base) else node_types).append(base)

# ---- pass 1: edges (+ collect connected node ids) ----
connected = set(); ne = 0; tiers = {}
with open(OUT / 'cih_kg_edges.tsv', 'w', encoding='utf-8', newline='') as fo:
    w = csv.writer(fo, delimiter='\t')
    w.writerow(['subject', 'predicate', 'relation', 'object', 'source', 'pubmed_ids',
                'evidence_tier'])
    for base in edge_types:
        cols = header(base); nc = [clean_header(c) for c in cols]
        si, ei = cols.index(':START_ID'), cols.index(':END_ID')
        # Accept both field-naming conventions. The combined microbe-disease
        # relation stores 'source'/'pmid'; every other edge type uses
        # 'source_name'/'sample_pubmed_ids'. Matching only the latter silently
        # replaced the source on all 24,487 microbe-disease rows with the
        # relation default and dropped 10,474 populated PMID fields.
        src_i = next((nc.index(c) for c in ('source_name', 'source') if c in nc), -1)
        pm_i = next((nc.index(c) for c in ('sample_pubmed_ids', 'pmid') if c in nc), -1)
        pred, msrc = mapping.get(base, ('', ''))
        for row in rows(base):
            if len(row) <= max(si, ei):
                continue
            s, o = cln(row[si]), cln(row[ei])
            connected.add(s); connected.add(o)
            src = (cln(row[src_i]) if 0 <= src_i < len(row) else '') or msrc
            pm = cln(row[pm_i]) if 0 <= pm_i < len(row) else ''
            tier = evidence_tier(base, src)
            tiers[tier] = tiers.get(tier, 0) + 1
            w.writerow([s, pred, base, o, src, pm, tier]); ne += 1

# ---- pass 2: nodes (connected only) ----
nn = 0; per_type = {}
with open(OUT / 'cih_kg_nodes.tsv', 'w', encoding='utf-8', newline='') as fo:
    w = csv.writer(fo, delimiter='\t')
    w.writerow(['id', 'name', 'category', 'node_type', 'source'])
    for base in node_types:
        cols = header(base); nc = [clean_header(c) for c in cols]
        idi = cols.index(':ID')
        gi = lambda nm: nc.index(nm) if nm in nc else -1
        ni, syi, ci, ei2, srci = gi('name'), gi('symbol'), gi('code'), gi('english_name'), gi('source')
        cat = NODE_CATEGORY.get(base, 'biolink:NamedThing')
        for row in rows(base):
            if len(row) <= idi:
                continue
            nid = cln(row[idi])
            if nid not in connected:
                continue
            g = lambda i: cln(row[i]) if 0 <= i < len(row) else ''
            # Some upstream product records have no human-readable label. Retain a
            # stable identifier as the explicit fallback rather than emitting an
            # empty required name field.
            name = g(ni) or g(syi) or g(ci) or g(ei2) or nid
            w.writerow([nid, name, cat, base, g(srci)]); nn += 1
            per_type[base] = per_type.get(base, 0) + 1

print('EDGES: %d | NODES (connected): %d' % (ne, nn))
for k, v in sorted(tiers.items(), key=lambda x: -x[1]):
    print('   tier %-18s %d' % (k, v))
for k, v in sorted(per_type.items(), key=lambda x: -x[1]):
    print('   %-28s %d' % (k, v))
