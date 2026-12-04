"""Extract accession-level evidence for the molecular configurations."""
import argparse
import csv
import json
from pathlib import Path

from analysis.association.imex import records
from analysis.paths import output_dir
from analysis.profile_keys import profile_id


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('data', type=Path)
    args = parser.parse_args()
    root = output_dir('association') / 'imex_results'
    manifest = json.loads(Path(__file__).with_name('evidence_selection.json').read_text())
    profiles = {r['id']: r for r in map(json.loads, (root / 'profiles.jsonl').open())}
    evidence = {r['id']: r for r in map(json.loads, (root / 'evidence.jsonl').open())}
    for group, variants in [('configurations', manifest['configuration_profiles']),
                       ('convergence', manifest['convergence_profiles'])]:
        ids = [profile_id(profiles, *variant) for variant in variants]
        dest = output_dir(group)
        for kind, table in [('profiles', profiles), ('evidence', evidence)]:
            selected = [table[i] for i in ids]
            if group == 'configurations':
                (dest / f'selected_{kind}.jsonl').write_text(''.join(json.dumps(r) + '\n' for r in selected))
            else:
                (dest / f'selected_{kind}.json').write_text(json.dumps(selected, indent=2))
    by_feature = {}
    for r in map(json.loads, (root / 'annotations.jsonl').open()):
        by_feature.setdefault(r['feature'], []).append(r)
    annotations = [r for f in manifest['pathway_features'] for r in by_feature[f]]
    dest = output_dir('convergence')
    (dest / 'pathway_annotations.json').write_text(json.dumps(annotations, indent=2))
    for name, keys in manifest['feature_records'].items():
        keys = set(map(tuple, keys))
        with (dest / f'{name}_evidence.tsv').open('w', newline='', encoding='utf-8') as f:
            writer = None
            for r in records(args.data / f'{name}.tsv'):
                if (r['# Feature AC'], r['Interaction AC']) in keys:
                    if writer is None:
                        writer = csv.DictWriter(f, fieldnames=list(r), delimiter='\t')
                        writer.writeheader()
                    writer.writerow(r)
    third = [r for r in map(json.loads, (root / 'cooperative.jsonl').open()) if r['order'] == 3]
    if len(third) == 1 and {p['protein'] for p in third[0]['profiles']} == {'P31749', 'P19174', 'P63000'}:
        (root / 'akt1_plcg1_rac1.json').write_text(json.dumps(third[0], indent=2))


if __name__ == '__main__':
    main()
