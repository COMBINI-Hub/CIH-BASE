"""Shared loader/splitter + PyKEEN compatibility shim for the CIH-KG link-prediction
experiments. Both the benchmark and the ablation import from here so they operate on
the *identical* train/valid/test partition (deterministic given the input file + seed).

Compatibility shim: PyKEEN 1.11.0 annotates `FunctionResolver[Importer]` (one type arg),
but class-resolver >=0.5.1 (which PyKEEN itself requires) makes FunctionResolver a
2-parameter Generic, which Python 3.9's strict typing rejects at import time. The
subscription is a type hint with no runtime effect, so we neutralize __class_getitem__
before importing any pykeen module.
"""
import class_resolver.func as _crf
_crf.FunctionResolver.__class_getitem__ = classmethod(lambda cls, item: cls)

import os
import numpy as np
import torch
from pykeen.triples import TriplesFactory

DEVICE = 'cuda' if torch.cuda.is_available() else 'cpu'

# Resolve the triples file whether scripts live at the repo root (data under
# kge_eval/) or are packaged alongside the data in one directory.
_HERE = os.path.dirname(os.path.abspath(__file__))
_CANDS = ['kge_eval/all_triples.tsv',
          os.path.join(_HERE, 'all_triples.tsv'),
          os.path.join(_HERE, 'kge_eval', 'all_triples.tsv')]
ALL = next((p for p in _CANDS if os.path.exists(p)), 'kge_eval/all_triples.tsv')
DATA_DIR = os.path.dirname(ALL) or '.'
SEED = 42
RATIOS = [0.90, 0.05, 0.05]

# CIH-distinctive relations, surfaced separately so the per-relation breakdown is not
# drowned out by the four trivial composition relations (92% of edges).
CIH_RELS = [
    'Microbe_disease_association',
    'Supplement_physiology_association',
    'Gene_disease_association',
    'Acupoint_clinicaltrial_for_disease',
    'Supplement_gene_association',
    'Supplement_disease_association',
    'Supplement_adverse_reaction',
    'Acupoint_treats_disease',
    'Supplement_disease_effectiveness',
]

# PyKEEN metric keys (filtered, realistic, both head+tail)
MK = {
    'MRR': 'both.realistic.inverse_harmonic_mean_rank',
    'Hits@1': 'both.realistic.hits_at_1',
    'Hits@3': 'both.realistic.hits_at_3',
    'Hits@10': 'both.realistic.hits_at_10',
}


def metrics_dict(metric_results):
    return {name: float(metric_results.get_metric(key)) for name, key in MK.items()}


def load_array(path=ALL):
    rows = [ln.rstrip('\n').split('\t') for ln in open(path, encoding='utf-8') if ln.strip()]
    return np.array(rows, dtype=str)


def load_split(path=ALL, ratios=RATIOS, seed=SEED):
    arr = load_array(path)
    tf = TriplesFactory.from_labeled_triples(arr)
    train, valid, test = tf.split(ratios, random_state=seed)
    return tf, train, valid, test


if __name__ == '__main__':
    _, tr, va, te = load_split()
    print('train / valid / test :', tr.num_triples, va.num_triples, te.num_triples)
    print('entities / relations :', tr.num_entities, tr.num_relations)
