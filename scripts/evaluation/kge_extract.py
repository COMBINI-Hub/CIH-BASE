"""Extract (head, relation, tail) triples from the BioCypher export for KGE link prediction.

BioCypher neo4j-admin CSV format:
  - delimiter is ';'
  - ':START_ID' is column 0, ':END_ID' is the column literally named ':END_ID'
  - relation label = edge-file base name (one file per relation type)
Entity ids are full URIs; relation labels are the 29 edge-type names.

We collapse duplicate (h, r, t) triples (the 5,980 multiply-asserted/corroborated
edges) to unique triples so that an identical triple cannot leak across the split.
Output: kge_eval/all_triples.tsv  (head <TAB> relation <TAB> tail), sorted for determinism.
"""
import glob, os, csv
csv.field_size_limit(10 ** 7)

D = 'biocypher-out'
OUT = 'kge_eval'
os.makedirs(OUT, exist_ok=True)


def edge_files():
    out = []
    for h in sorted(glob.glob(os.path.join(D, '*-header.csv'))):
        cols = open(h, encoding='utf-8').read().strip().split(';')
        if ':START_ID' in cols:
            base = os.path.basename(h)[:-len('-header.csv')]
            si = cols.index(':START_ID')
            ei = cols.index(':END_ID')
            out.append((base, si, ei))
    return out


triples = set()
raw = 0
per_rel_raw = {}
for base, si, ei in edge_files():
    n = 0
    for p in glob.glob(os.path.join(D, base + '-part*.csv')):
        with open(p, encoding='utf-8', newline='') as f:
            # BioCypher quotes fields with "'", and some of them (SemRep sentences,
            # PMID lists) contain the ';' delimiter, so rows must be parsed with a
            # real CSV reader; a naive split misaligns those columns.
            for parts in csv.reader(f, delimiter=';', quotechar="'"):
                if len(parts) <= max(si, ei):
                    continue
                h, t = parts[si], parts[ei]
                if not h or not t:
                    continue
                triples.add((h, base, t))
                n += 1
    per_rel_raw[base] = n
    raw += n

ents = set()
rels = set()
for h, r, t in triples:
    ents.add(h); ents.add(t); rels.add(r)

path = os.path.join(OUT, 'all_triples.tsv')
with open(path, 'w', encoding='utf-8', newline='\n') as f:
    for h, r, t in sorted(triples):
        f.write('%s\t%s\t%s\n' % (h, r, t))

print('raw edge records parsed :', raw)
print('unique (h,r,t) triples  :', len(triples))
print('duplicates collapsed    :', raw - len(triples))
print('distinct entities       :', len(ents))
print('distinct relations      :', len(rels))
print('written ->', path)
