"""Pinned, relocatable five-seed evaluation of the final reviewed CIH-BASE graph.

Protocol as in the manuscript: comparators at training seed 42, RotatE at seeds 38-42,
paired microbe--disease ablations (DistMult, RotatE) at seeds 38-42, and registry
RotatE at seeds 38-42; split seed 42 throughout. Each model/seed is its own job.
Preparation (split, registry benchmark) and checks never fit a model.
"""
from pathlib import Path
import argparse
from functools import partial
import hashlib
import importlib.metadata
import importlib.util
import json
import math
import os
import platform
import subprocess
import sys
import zipfile

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'data'
RESULTS = ROOT / 'results'
TRIPLES = DATA / 'all_triples.tsv'
PREPARED = ROOT / 'prepared.json'
SEEDS = (38, 39, 40, 41, 42)
PREPARED_FILES = ('data/expected_split.json', 'data/entity_to_id.json', 'data/relation_to_id.json',
                  'data/train.npy', 'data/validation.npy', 'data/test.npy', 'registry/benchmark.json',
                  'registry/mapping_audit.tsv', 'registry/expected_eligibility.json')
sys.path.insert(0, str(ROOT))

def read(p):
    return json.loads(Path(p).read_text(encoding='utf-8'))

def write(p, data):
    Path(p).parent.mkdir(parents=True, exist_ok=True)
    with Path(p).open('x', encoding='utf-8', newline='\n') as f:
        json.dump(data, f, indent=2, ensure_ascii=False)
        f.write('\n')

def sha(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for block in iter(lambda: f.read(2**20), b''):
            h.update(block)
    return h.hexdigest()

def verify():
    manifest = read(ROOT / 'bundle_manifest.json')
    seen = set()
    for row in manifest['files']:
        p = ROOT / row['path']
        assert row['path'] not in seen and ROOT in p.resolve().parents
        assert p.is_file() and p.stat().st_size == row['bytes'] and sha(p) == row['sha256'], str(p)
        seen.add(row['path'])
    return manifest

def environment(gpu=False):
    assert sys.version_info[:2] == (3, 9), 'Use the pinned Python 3.9 environment'
    expected = read(ROOT / 'historical/environment.json')
    actual = {p: importlib.metadata.version(p) for p in expected}
    assert actual == expected, (actual, expected)
    if gpu:
        import torch
        assert platform.system() == 'Linux', 'Training is intended for the ICRN Linux server'
        assert torch.cuda.is_available(), 'GPU required; CPU fallback disabled'
        assert os.environ.get('CUDA_VISIBLE_DEVICES') or torch.cuda.device_count() == 1, 'Select only your allocated GPU'
        x = torch.ones((16, 16), device='cuda')
        assert float((x @ x)[0, 0]) == 16
    return actual

def compute_split(save=False):
    import kge_benchmark_v2 as b
    import kge_ablation_v2 as ablation
    stack = b.import_kge_stack()
    factory = stack['TriplesFactory'].from_labeled_triples(b.load_labeled_triples(TRIPLES, stack['np']))
    factories = factory.split([.9, .05, .05], random_state=42)
    train, valid, test = factories
    common = {'split_seed': 42, 'ratios': [.9, .05, .05],
              'entity_mapping_sha256': b.mapping_sha256(factory.entity_to_id),
              'relation_mapping_sha256': b.mapping_sha256(factory.relation_to_id)}
    for name, part in zip(('train', 'validation', 'test'), factories):
        common[name + '_triples'] = int(part.num_triples)
        common[name + '_sha256'] = b.mapped_triples_sha256(part.mapped_triples)
    relation = 'Microbe_disease_association'
    rid = factory.relation_to_id[relation]
    rt = train.mapped_triples[train.mapped_triples[:, 1] == rid]
    re = test.mapped_triples[test.mapped_triples[:, 1] == rid]
    batches = ablation.batches_per_epoch(int(train.num_triples), 8192)
    report = {'common': common, 'ablation_target': {
        'target_relation': relation, 'target_relation_id': int(rid),
        'target_relation_train_triples': int(rt.shape[0]), 'target_relation_test_triples': int(re.shape[0]),
        'target_relation_train_sha256': b.mapped_triples_sha256(rt),
        'target_relation_test_sha256': b.mapped_triples_sha256(re)},
        'ablation_budget': {'epochs': 100, 'full_batch_size': 8192,
            'relation_batch_size': ablation.batch_size_for_exact_batches(int(rt.shape[0]), batches),
            'batches_per_epoch': batches, 'optimizer_updates': 100 * batches}}
    sets = [set(map(tuple, part.mapped_triples.tolist())) for part in factories]
    assert not (sets[0] & sets[1] or sets[0] & sets[2] or sets[1] & sets[2]), 'Cross-partition leakage'
    assert sum(map(len, sets)) == len(set.union(*sets)) == factory.num_triples
    assert all(len(s) == f.num_triples for s, f in zip(sets, factories))
    train_entities = {x for h, r, t in sets[0] for x in (h, t)}
    assert all(h in train_entities and t in train_entities for h, r, t in sets[1] | sets[2])
    assert {r for _, r, _ in sets[1] | sets[2]} <= {r for _, r, _ in sets[0]}
    report['relation_test_counts'] = {
        r: int((factories[2].mapped_triples[:, 1] == rid).sum()) for r, rid in sorted(factory.relation_to_id.items())}
    report['leakage_checks'] = {'disjoint_partitions': True, 'no_duplicate_triples': True,
                                'held_out_entities_and_relations_seen_in_train': True}
    if save:
        write(DATA / 'entity_to_id.json', factory.entity_to_id)
        write(DATA / 'relation_to_id.json', factory.relation_to_id)
        for name, part in zip(('train', 'validation', 'test'), factories):
            stack['np'].save(DATA / (name + '.npy'), part.mapped_triples.cpu().numpy(), allow_pickle=False)
    return report

def registry_eligibility(factory, train, benchmark):
    """No-model replication of the original evaluator's eligibility and degree space."""
    entity_to_id, relation_to_id = factory.entity_to_id, factory.relation_to_id
    # This report is additionally verified against the evaluator after training.
    import csv
    with (DATA / 'nodes.tsv').open(encoding='utf-8') as f:
        genes = {r['id'] for r in csv.DictReader(f, delimiter='\t') if r['node_type'] == 'Gene'}
    gene_ids = {entity_to_id[g] for g in genes if g in entity_to_id}
    gd = relation_to_id['Gene_disease_association']
    diseases = {int(t) for h, r, t in train.mapped_triples.tolist() if r == gd}
    supported = {}
    for kind, rel in [('chemical', 'Chemical_gene_association'), ('supplement', 'Supplement_gene_association')]:
        rid = relation_to_id[rel]
        supported[kind] = {int(h) for h, r, t in train.mapped_triples.tolist() if r == rid}
    eligible = [(h, t) for h, t in benchmark['held_out'] if h in entity_to_id and t in entity_to_id
                and entity_to_id[h] in supported.get(benchmark['type'].get(h), set()) and entity_to_id[t] in diseases]
    return {'eligible_pairs': len(eligible), 'eligible_substances': len({h for h, t in eligible}),
            'eligible_diseases': len({t for h, t in eligible}), 'training_two_hop_disease_space': len(diseases)}

def prepare():
    verify()
    environment()
    assert not PREPARED.exists() and not any((ROOT / p).exists() for p in PREPARED_FILES), \
        'Already (partly) prepared; inspect instead of overwriting'
    split = compute_split(save=True)
    write(DATA / 'expected_split.json', split)
    import ctgov_benchmark as builder
    builder.build_benchmark(read(ROOT / 'registry/raw_trials.json'), ROOT / 'registry/raw_trials.json',
        ROOT / 'registry/mapping_catalog.tsv', TRIPLES, ROOT / 'registry/benchmark.json', ROOT / 'registry/mapping_audit.tsv')
    import kge_common as common
    factory, train, _, _ = common.load_split(str(TRIPLES))
    write(ROOT / 'registry/expected_eligibility.json', registry_eligibility(factory, train, read(ROOT / 'registry/benchmark.json')))
    write(PREPARED, {'files': {p: sha(ROOT / p) for p in PREPARED_FILES}, 'training_started': False})
    print(json.dumps({'prepared_without_training': True, 'split': split,
                      'registry_eligibility': read(ROOT / 'registry/expected_eligibility.json')}, indent=2))

def verify_prepared():
    assert PREPARED.exists(), 'Run bash run.sh --prepare first'
    for p, digest in read(PREPARED)['files'].items():
        assert sha(ROOT / p) == digest, 'Prepared file changed: ' + p

def check():
    manifest = verify()
    verify_prepared()
    environment()
    assert len(jobs()) == len(set(jobs())) == 23
    actual = compute_split()
    assert actual == read(DATA / 'expected_split.json'), 'Host split differs from frozen split'
    import numpy as np
    import kge_benchmark_v2 as b
    import torch
    for name in ('train', 'validation', 'test'):
        assert b.mapped_triples_sha256(torch.as_tensor(np.load(DATA / (name + '.npy'), allow_pickle=False))) == actual['common'][name + '_sha256']
    return {'status': 'passed', 'counts': manifest['counts'], 'jobs': jobs(), 'training_started': False}

def jobs():
    return ([f'benchmark_{m}_42' for m in ('TransE', 'DistMult', 'ComplEx')]
            + [f'benchmark_RotatE_{s}' for s in SEEDS]
            + [f'ablation_{m}_{s}' for m in ('DistMult', 'RotatE') for s in SEEDS]
            + [f'registry_RotatE_{s}' for s in SEEDS])

def parse_job(job):
    kind, model, seed = job.split('_')
    return kind, model, int(seed)

def check_factories(training, validation=None, testing=None):
    import kge_benchmark_v2 as b
    expected = read(DATA / 'expected_split.json')['common']
    for name, f in [('train', training), ('validation', validation), ('test', testing)]:
        if f is not None:
            assert b.mapped_triples_sha256(f.mapped_triples) == expected[name + '_sha256']
    assert b.mapping_sha256(training.entity_to_id) == expected['entity_mapping_sha256']
    assert b.mapping_sha256(training.relation_to_id) == expected['relation_mapping_sha256']

def save_model(model, factory, folder, filename, seed):
    import torch
    path = folder / filename
    assert not path.exists()
    torch.save({'model': model, 'entity_to_id': factory.entity_to_id,
                'relation_to_id': factory.relation_to_id, 'training_seed': seed,
                'split': read(DATA / 'expected_split.json'), 'triples_sha256': sha(TRIPLES)}, path)
    restored = torch.load(path, weights_only=False, map_location='cpu')
    assert all(torch.equal(v.detach().cpu(), restored['model'].state_dict()[k]) for k, v in model.state_dict().items())
    write(path.with_suffix('.verified.json'), {'sha256': sha(path), 'reload_all_parameters_equal': True})

def worker(job):
    verify()
    verify_prepared()
    environment(gpu=True)
    folder = RESULTS / job
    folder.mkdir(parents=True, exist_ok=False)
    kind, model, seed = parse_job(job)
    import kge_benchmark_v2 as b
    base_args = ['--triples', str(TRIPLES), '--output', str(folder / 'result.json'), '--models', model,
                 '--seeds', str(seed), '--device', 'cuda', '--split-seed', '42', '--ratios', '.9', '.05', '.05',
                 '--epochs', '100', '--embedding-dim', '128', '--learning-rate', '.005', '--negatives', '16']
    if kind == 'benchmark':
        original = b.import_kge_stack
        def stack_with_save():
            stack = original()
            base = stack['RankBasedEvaluator']
            pipeline = stack['pipeline']
            class Bounded(base):
                def evaluate(self, model, mapped_triples, batch_size=None, *a, **kw):
                    return super().evaluate(model, mapped_triples, min(16, batch_size or 16), *a, **kw)
            def wrapped(**kw):
                check_factories(kw['training'], kw['validation'], kw['testing'])
                result = pipeline(**kw)
                save_model(result.model, kw['training'], folder, 'model.pt', seed)
                return result
            stack.update(RankBasedEvaluator=Bounded, pipeline=wrapped)
            return stack
        b.import_kge_stack = stack_with_save
        b.main(base_args + ['--batch-size', '8192', '--relations', *read(DATA / 'expected_split.json')['relation_test_counts']])
    elif kind == 'ablation':
        import kge_ablation_v2 as a
        original = a.train_one_setting
        counter = []
        def wrapped(*args, **kw):
            import inspect
            values = inspect.signature(original).bind(*args, **kw).arguments
            factory = values['factory']
            if not counter:
                check_factories(factory)
            result = original(*args, **kw)
            filename = 'full_graph.pt' if not counter else 'relation_only.pt'
            save_model(result['model'], factory, folder, filename, seed)
            counter.append(filename)
            return result
        a.train_one_setting = wrapped
        a.main(base_args + ['--full-batch-size', '8192'])
    else:
        import kge_common as common
        import ctgov_benchmark_eval as e
        e.ALL = str(TRIPLES)
        e.load_array = partial(common.load_array, str(TRIPLES))
        def load_split():
            factory, train, valid, test = common.load_split(str(TRIPLES))
            check_factories(train, valid, test)
            return factory, train, valid, test
        e.load_split = load_split
        original = e.train_rotate
        def train(*args, **kw):
            result = original(*args, **kw)
            save_model(result, args[0], folder, 'model.pt', seed)
            return result
        e.train_rotate = train
        old = read(ROOT / 'historical/registry_protocol.json')
        e.parse_args = lambda: argparse.Namespace(benchmark=ROOT / 'registry/benchmark.json', nodes=DATA / 'nodes.tsv',
            output=folder / 'result.json', embedding_out=folder / 'embedding.pt', seeds=str(seed), epochs=old['epochs'],
            topk_genes=old['topk_genes'], embedding_dim=old['embedding_dimension'], batch_size=old['batch_size'],
            negative_samples=old['negative_samples'], learning_rate=old['learning_rate'])
        e.main()
    validate_job(job)
    write(folder / 'completed.json', {'outputs': {p.name: sha(p) for p in folder.iterdir() if p.is_file()}})

def validate_job(job):
    folder = RESULTS / job
    data = read(folder / 'result.json')
    kind, model, seed = parse_job(job)
    split = read(DATA / 'expected_split.json')
    if kind == 'registry':
        meta = data['_meta']
        old = read(ROOT / 'historical/registry_protocol.json')
        assert meta['training_seeds'] == [seed] and len(data['per_seed']) == 1 and data['per_seed'][0]['seed'] == seed
        for key in ('epochs', 'embedding_dimension', 'learning_rate', 'batch_size', 'negative_samples',
                    'topk_genes', 'split_seed', 'split_ratios', 'evaluator_sha256', 'kge_common_sha256'):
            assert meta[key] == old[key], key
        assert meta['triples_sha256'] == sha(TRIPLES) and meta['nodes_sha256'] == sha(DATA / 'nodes.tsv')
        assert meta['benchmark_sha256'] == sha(ROOT / 'registry/benchmark.json')
        for k, v in read(ROOT / 'registry/expected_eligibility.json').items():
            assert meta[k] == v, (k, meta[k], v)
        assert (folder / 'embedding.pt').is_file()
        models = ['model.pt']
    else:
        assert data['status'] == 'complete' and data['input']['sha256'] == sha(TRIPLES)
        assert data['environment']['packages'] == read(ROOT / 'historical/environment.json')
        for k, v in split['common'].items():
            assert data['split'][k] == v, k
        expected_file = 'kge_ablation_v2_results.json' if kind == 'ablation' else 'kge_benchmark_v2_results.json'
        expected = dict(read(ROOT / 'historical' / expected_file)['configuration'], models=[model], training_seeds=[seed])
        if kind == 'benchmark':
            expected['per_relation_targets'] = list(split['relation_test_counts'])
        assert data['configuration'] == expected, 'Protocol changed'
        assert data['script']['sha256'] == sha(ROOT / ('kge_ablation_v2.py' if kind == 'ablation' else 'kge_benchmark_v2.py'))
        if kind == 'benchmark':
            assert data['completed_runs'] == 1 and len(data['runs']) == 1
            run = data['runs'][0]
            assert run['model'] == model and run['training_seed'] == seed
            counts = {r: n for r, n in split['relation_test_counts'].items() if n}
            assert {r: x['test_triples'] for r, x in run['per_relation'].items()} == counts
            for m in ('MRR', 'Hits@1', 'Hits@3', 'Hits@10'):
                weighted = sum(counts[r] * x['metrics'][m] for r, x in run['per_relation'].items()) / sum(counts.values())
                assert math.isclose(weighted, run['metrics'][m], abs_tol=2e-6)
            models = ['model.pt']
        else:
            assert data['completed_settings'] == 2 and len(data['pairs']) == 1
            pair = data['pairs'][0]
            assert pair['model'] == model and pair['training_seed'] == seed
            assert len(pair['settings']) == 2
            for k, v in split['ablation_target'].items():
                assert data['split'][k] == v
            assert all(x['actual_optimizer_updates'] == split['ablation_budget']['optimizer_updates'] for x in pair['settings'].values())
            models = ['full_graph.pt', 'relation_only.pt']
    for model_file in models:
        info = read((folder / model_file).with_suffix('.verified.json'))
        assert info['reload_all_parameters_equal'] and sha(folder / model_file) == info['sha256']
    if (folder / 'completed.json').exists():
        for name, digest in read(folder / 'completed.json')['outputs'].items():
            assert sha(folder / name) == digest
    return data

def run():
    check()
    environment(gpu=True)
    RESULTS.mkdir(exist_ok=True)
    lock = RESULTS / 'run.lock'
    with lock.open('x') as f:
        f.write(str(os.getpid()))
    # Failed jobs and locks are deliberately retained; never automatically retrain.
    for job in jobs():
        if (RESULTS / job / 'completed.json').exists():
            validate_job(job)
            print('Verified completed job:', job, flush=True)
            continue
        assert not (RESULTS / job).exists(), 'Incomplete job exists; inspect before any restart: ' + job
        log = RESULTS / (job + '.log')
        print('Starting', job, '| log:', log, flush=True)
        with log.open('x', encoding='utf-8') as f:
            subprocess.run([sys.executable, '-u', str(Path(__file__).resolve()), 'worker', '--job', job],
                           cwd=ROOT, stdout=f, stderr=subprocess.STDOUT, check=True)
        print('Completed', job, flush=True)
    validate()
    lock.unlink()

def validate():
    verify()
    verify_prepared()
    results = {j: validate_job(j) for j in jobs()}
    report = {'status': 'passed', 'jobs': jobs(), 'training_seeds': {
                  'comparators': [42], 'RotatE': list(SEEDS), 'ablation': list(SEEDS), 'registry': list(SEEDS)},
              'split_seed': 42, 'split_fingerprints_match': True, 'all_relation_results_checked': True,
              'all_33_models_saved_and_reload_verified': True,
              'results_sha256': {j: sha(RESULTS / j / 'result.json') for j in jobs()}}
    if (RESULTS / 'validation_report.json').exists():
        assert read(RESULTS / 'validation_report.json') == report
    else:
        write(RESULTS / 'validation_report.json', report)
    summary = {j: (r['runs'][0] if j.startswith('benchmark') else r['pairs'][0] if j.startswith('ablation') else r['per_seed'][0]) for j, r in results.items()}
    if not (RESULTS / 'per_job_results.json').exists():
        write(RESULTS / 'per_job_results.json', summary)
    return report

def collect():
    validate()
    destination = ROOT / 'cih-base-final-results.zip'
    with zipfile.ZipFile(destination, 'x', zipfile.ZIP_DEFLATED) as z:
        for p in sorted(RESULTS.rglob('*')):
            if p.is_file() and p.name != 'run.lock':
                z.write(p, p.relative_to(ROOT))
        for rel in ('bundle_manifest.json', 'prepared.json', *PREPARED_FILES, 'audit/graph_report.json'):
            if not rel.endswith('.npy'):
                z.write(ROOT / rel, rel)
    print('Download:', destination)

if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('action', choices=['prepare', 'verify', 'check', 'run', 'worker', 'validate', 'collect'])
    parser.add_argument('--job', choices=jobs())
    args = parser.parse_args()
    if args.action == 'worker':
        assert args.job
        worker(args.job)
    else:
        result = globals()[args.action]()
        if result is not None:
            print(json.dumps(result if args.action != 'verify' else {'status': 'passed', 'files': len(result['files'])}, indent=2))
