"""Create a separate MeSH-padding-only graph and private ICRN transfer bundle."""
from pathlib import Path
import csv
import hashlib
import json
import shutil
import subprocess
import sys
import zipfile
import gc
from itertools import zip_longest

ROOT = Path(__file__).resolve().parents[2]
NAME = 'cih-base-mesh-only-20261030'
DEST = ROOT / 'artifacts' / NAME
GRAPH = ROOT / 'output/cih-base-supplement-canonical'

def sha(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for block in iter(lambda: f.read(2**20), b''):
            h.update(block)
    return h.hexdigest()

def read(p):
    return json.loads(Path(p).read_text(encoding='utf-8'))

def write(p, data):
    with Path(p).open('x', encoding='utf-8', newline='\n') as f:
        json.dump(data, f, indent=2, ensure_ascii=False)
        f.write('\n')

def rows(p):
    with Path(p).open(encoding='utf-8', newline='') as f:
        yield from csv.DictReader(f, delimiter='\t')

def table(p, fields, data):
    with Path(p).open('x', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fields, delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(data)

def main():
    assert not DEST.exists(), 'Refusing to replace an existing package'
    old_manifest = read(ROOT / 'evaluation/supplement-canonical-rerun/input_manifest.json')
    plan_path = ROOT / 'artifacts/acukg-deterministic-audit-20261014/FINAL_CHANGESET.json'
    decisions = [r for r in read(plan_path)['node_corrections'] if r.get('proposal_group') == 'padded_mesh']
    mapping = {r['source_id']: r['target_id'] for r in decisions}
    assert len(mapping) == len(decisions) == 368
    evidence = read(ROOT / 'artifacts/acukg-deterministic-audit-20261014/cross_source_and_mesh_id_audit.json')
    assert mapping == evidence['supported_padding_crosswalk']
    assert all(mapping.get(v, v) == v and k != v for k, v in mapping.items())
    protected = [ROOT / 'oup-authoring-template/main.tex', plan_path,
                 *[Path(x['path']) for x in old_manifest['graph'].values()],
                 Path(old_manifest['triples']['path'])]
    protected += list((ROOT / 'evaluation/supplement-canonical-rerun').glob('*results.json'))
    before = {str(p): sha(p) for p in protected}
    for entry in [*old_manifest['graph'].values(), old_manifest['triples'], *old_manifest['scripts'].values()]:
        assert sha(entry['path']) == entry['sha256'], entry['path']
    old_nodes = list(rows(GRAPH / 'cih_kg_nodes.tsv'))
    by_id = {r['id']: r for r in old_nodes}
    assert len(by_id) == len(old_nodes) == 151303
    assert all(k in by_id for k in mapping)
    assert sum(v in by_id for v in mapping.values()) == 58
    assert all(by_id[k]['node_type'] == 'Disease' for k in mapping)
    for old, new in mapping.items():
        assert old.rsplit('/', 1)[-1][1:].lstrip('0') == new.rsplit('/', 1)[-1][1:].lstrip('0')
        if new in by_id:
            assert by_id[new]['node_type'] == by_id[old]['node_type']
    DEST.mkdir()
    for name in ('data', 'audit', 'registry', 'historical', 'server/icrn'):
        (DEST / name).mkdir(parents=True)
    write(DEST / 'audit/approved_mesh_mapping.json', decisions)
    write(DEST / 'audit/mesh_vocabulary_evidence.json', {
        'graph_mesh_checks': [r for r in evidence['graph_mesh_checks'] if r.get('supported')],
        'source_vocabulary_hash': {k: v for k, v in evidence['input_sha256'].items() if k.endswith('desc2026.xml')},
        'audit_source_sha256': sha(ROOT / 'artifacts/acukg-deterministic-audit-20261014/cross_source_and_mesh_id_audit.json')})
    table(DEST / 'audit/original_mapped_nodes.tsv', list(old_nodes[0]),
          [r for r in old_nodes if r['id'] in set(mapping) | set(mapping.values())])
    groups = {}
    for r in old_nodes:
        groups.setdefault(mapping.get(r['id'], r['id']), []).append(r)
    nodes = []
    for target, members in sorted(groups.items()):
        row = dict(by_id.get(target, members[0]))
        row['id'] = target
        row['source'] = '|'.join(sorted({s for r in members for s in r['source'].split('|') if s}))
        nodes.append(row)
    table(DEST / 'data/nodes.tsv', list(old_nodes[0]), nodes)
    node_ids = {r['id'] for r in nodes}
    triples = set()
    counts = {'edge_records': 0, 'changed_edge_records': 0}
    first = next(rows(GRAPH / 'cih_kg_edges.tsv'))
    def remapped():
        for row in rows(GRAPH / 'cih_kg_edges.tsv'):
            old = dict(row)
            for key in ('subject', 'object'):
                row[key] = mapping.get(row[key], row[key])
                assert row[key] in node_ids
            triples.add((row['subject'], row['relation'], row['object']))
            counts['edge_records'] += 1
            counts['changed_edge_records'] += row != old
            yield row
    table(DEST / 'data/edges.tsv', list(first), remapped())
    assert counts['edge_records'] == 1112750
    # Independent conservation check against the written export, row by row.
    for old, new in zip_longest(rows(GRAPH / 'cih_kg_edges.tsv'), rows(DEST / 'data/edges.tsv')):
        assert old is not None and new is not None
        expected = dict(old, subject=mapping.get(old['subject'], old['subject']),
                        object=mapping.get(old['object'], old['object']))
        assert new == expected
    expected_triples = set()
    with Path(old_manifest['triples']['path']).open(encoding='utf-8') as f:
        for line in f:
            h, r, t = line.rstrip('\r\n').split('\t')
            expected_triples.add((mapping.get(h, h), r, mapping.get(t, t)))
    assert expected_triples == triples
    assert {x for h, r, t in triples for x in (h, t)} == node_ids
    with (DEST / 'data/all_triples.tsv').open('x', encoding='utf-8', newline='\n') as f:
        for triple in sorted(triples):
            f.write('\t'.join(triple) + '\n')
    counts.update(nodes=len(nodes), unique_triples=len(triples), relations=len({r for _, r, _ in triples}),
                  id_corrections=368, node_merges=58, rename_only=310,
                  edge_records_added=0, edge_records_removed=0,
                  collapsed_unique_triples=1106736-len(triples))
    assert counts['nodes'] == 151245 and counts['relations'] == 28
    write(DEST / 'audit/graph_validation.json', dict(status='passed', counts=counts,
          only_approved_endpoint_substitutions=True, edge_order_and_all_other_fields_preserved=True,
          source_assertions_excluded=False, added_acukg_edges=False,
          original_node_metadata_preserved_in_audit=True, original_hashes=before))
    # Keep the already-applied SupplementIngredient crosswalk, but add no new synonyms.
    supplement = dict((r['original_id'], r['canonical_id']) for r in rows(GRAPH / 'supplement_canonical_mapping.tsv'))
    catalog_path = ROOT / 'evaluation/tarkg-rerun/registry/ctgov_mapping_catalog_v3.tsv'
    catalog = list(rows(catalog_path))
    for r in catalog:
        original = r['id']
        r['id'] = mapping.get(original, supplement.get(original, original))
        if original in mapping and r['mesh_id'] == original.rsplit('/', 1)[-1]:
            r['mesh_id'] = mapping[original].rsplit('/', 1)[-1]
    table(DEST / 'registry/mapping_catalog.tsv', list(catalog[0]), catalog)
    shutil.copyfile(catalog_path, DEST / 'audit/original_registry_catalog.tsv')
    shutil.copyfile(GRAPH / 'supplement_canonical_mapping.tsv', DEST / 'audit/existing_supplement_mapping.tsv')
    shutil.copyfile(ROOT / 'kge_eval/ctgov_raw_v3.json', DEST / 'registry/raw_trials.json')
    for filename in ('kge_benchmark_v2.py', 'kge_ablation_v2.py', 'kge_common.py',
                     'ctgov_benchmark.py', 'ctgov_benchmark_eval.py'):
        shutil.copyfile(ROOT / filename, DEST / filename)
    for name in ('kge_benchmark_v2_comparator_results.json', 'kge_benchmark_v2_results.json',
                 'kge_ablation_v2_results.json'):
        # Configurations only; old metrics are not mixed into the new result set.
        write(DEST / 'historical' / name, {'configuration': read(ROOT / 'evaluation/supplement-canonical-rerun' / name)['configuration']})
    write(DEST / 'historical/registry_protocol.json', read(ROOT / 'evaluation/supplement-canonical-rerun/registry/ctgov_results_v3.json')['_meta'])
    write(DEST / 'historical/environment.json', old_manifest['environment_packages'])
    for src, dst in [('runner.py', 'run_experiments.py'), ('README.txt', 'START_HERE.txt'),
                     ('run.sh', 'run.sh')]:
        shutil.copyfile(Path(__file__).parent / src, DEST / dst)
    shutil.copyfile(ROOT / 'server/icrn/requirements-lock.txt', DEST / 'server/icrn/requirements-lock.txt')
    # Retain the tested environment installer; only the package identity/check changes.
    setup = (ROOT / 'server/icrn/setup_env.sh').read_text(encoding='utf-8')
    setup = setup.replace('cih-base-canonical', 'cih-base-mesh-only').replace('server_evaluation.py', 'run_experiments.py')
    setup = setup[:setup.index("printf '\\nEnvironment ready.")] + "printf '\\nEnvironment ready. Activate cih-base-mesh-only, then run bash run.sh --check-only.\\n'\n"
    with (DEST / 'server/icrn/setup_env.sh').open('x', encoding='utf-8', newline='\n') as f:
        f.write(setup)
    shutil.copyfile(__file__, DEST / 'audit/build_bundle.py')
    shutil.copyfile(Path(__file__).parent / 'test_runner.py', DEST / 'audit/test_runner.py')
    del triples, expected_triples, by_id, old_nodes, groups, nodes, node_ids, catalog, evidence
    gc.collect()
    subprocess.run([sys.executable, str(DEST / 'run_experiments.py'), 'prepare'], cwd=DEST, check=True)
    assert all(sha(p) == h for p, h in before.items())
    manifest = {'name': NAME, 'private_research_transfer': True, 'counts': counts,
                'training_seed': 42, 'split_seed': 42, 'training_started': False,
                'files': [{'path': p.relative_to(DEST).as_posix(), 'bytes': p.stat().st_size, 'sha256': sha(p)}
                          for p in sorted(DEST.rglob('*')) if p.is_file() and '__pycache__' not in p.parts]}
    write(DEST / 'bundle_manifest.json', manifest)
    subprocess.run([sys.executable, str(DEST / 'run_experiments.py'), 'verify'], cwd=DEST, check=True)
    archive_path = DEST.with_suffix('.zip')
    with zipfile.ZipFile(archive_path, 'x', zipfile.ZIP_DEFLATED, compresslevel=6) as z:
        for entry in manifest['files']:
            z.write(DEST / entry['path'], NAME + '/' + entry['path'])
        z.write(DEST / 'bundle_manifest.json', NAME + '/bundle_manifest.json')
    with zipfile.ZipFile(archive_path) as z:
        assert z.testzip() is None
        for entry in manifest['files']:
            assert hashlib.sha256(z.read(NAME + '/' + entry['path'])).hexdigest() == entry['sha256']
    archive_path.with_suffix('.sha256').write_text(sha(archive_path) + '  ' + archive_path.name + '\n', encoding='ascii')
    print(json.dumps({'zip': str(archive_path), 'bytes': archive_path.stat().st_size, 'counts': counts}, indent=2))

if __name__ == '__main__':
    main()
