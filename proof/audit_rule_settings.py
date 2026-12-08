"""Recalculate actual certificate rules covering every degree and every arithmetic configuration."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

from release_runtime import ROOT
from ledger_profile import modern
from verify_cover_dag import check, entries


def digest(value):
    payload = json.dumps(value, sort_keys=True, separators=(',', ':'), allow_nan=False)
    return hashlib.sha256(payload.encode('utf8')).hexdigest()


def plan(directory):
    chosen = {}
    by_hash = {}
    ledger_hashes = {}
    settings = set()
    totals = Counter()
    for degree in range(21, 81):
        source = directory / f'{degree - 1}.json'
        data = source.read_bytes()
        ledger = json.loads(data)
        if ledger['N'] != degree - 1 or ledger['target'] != [1, 1]:
            raise ValueError(('wrong degree or target', source))
        check(ledger, ROOT / 'slabs_duhamel_1_1_80_3')
        ledger_hashes[degree] = hashlib.sha256(data).hexdigest()
        for index, primitive in enumerate(ledger['primitive_rules']):
            row = primitive['record']
            if not modern(row):
                raise ValueError(('arithmetic configuration unavailable', degree, index))
            key = digest(row)
            cfg = digest(row['settings'])
            settings.add(cfg)
            totals[row['settings']['algorithm']] += 1
            labels = [('degree', degree), ('settings', cfg, bool(row['pending']))]
            for label in labels:
                if label not in chosen or key < chosen[label]:
                    chosen[label] = key
            by_hash.setdefault(key, (degree, index))
    representatives = sorted(set(chosen.values()))
    return dict(ledger_sha256=ledger_hashes, degrees=60, configurations=len(settings),
                rule_occurrences=sum(totals.values()), unique_transcripts=len(by_hash),
                by_algorithm=dict(totals),
                representatives=[[key, *by_hash[key]] for key in representatives])


def calculate_shard(inventory, directory, shard, dest):
    if (ROOT / 'release_driver.py').is_file():
        from release_driver import parameters, NATIVE
    else:
        from replay import parameters, NATIVE
    from replay_named_rules import calculate
    from proof_fingerprint import fingerprint
    raw = {n: entries(NATIVE / f'{n}.txt') for n in range(20, 80)}
    collars = parameters()
    inventory_sha = digest(inventory)
    version = fingerprint(ROOT, include_manifest=False)
    previous_degree = None
    with dest.open('w', encoding='utf8') as out:
        requests = sorted(inventory['representatives'][shard[0]::shard[1]], key=lambda entry: entry[1:])
        for key, degree, index in requests:
            if previous_degree != degree:
                data = (directory / f'{degree - 1}.json').read_bytes()
                if hashlib.sha256(data).hexdigest() != inventory['ledger_sha256'][str(degree)]:
                    raise ValueError(('changed ledger', degree))
                ledger = json.loads(data)
                previous_degree = degree
            row = ledger['primitive_rules'][index]['record']
            if digest(row) != key:
                raise ValueError(('changed rule', degree, index))
            nodes = calculate(row, raw, collars)
            report = dict(sha256=key, n=degree, index=index, nodes=nodes,
                          inventory=inventory_sha, version=version)
            print(json.dumps(report), file=out, flush=True)


def audit(inventory, logs):
    from proof_fingerprint import fingerprint
    inventory_sha = digest(inventory)
    version = fingerprint(ROOT, include_manifest=False)
    expected = {key: (degree, index) for key, degree, index in inventory['representatives']}
    found = set()
    nodes = 0
    for log in logs:
        for line in log.read_text(encoding='utf8').splitlines():
            row = json.loads(line)
            key = row['sha256']
            if (key in found or expected.get(key) != (row['n'], row['index'])
                    or row['inventory'] != inventory_sha or row['version'] != version
                    or type(row['nodes']) is not int or row['nodes'] < 0):
                raise ValueError(('invalid calculation', log, key))
            found.add(key)
            nodes += row['nodes']
    if found != set(expected):
        raise ValueError(('missing calculations', len(set(expected) - found)))
    return dict(degrees=inventory['degrees'], configurations=inventory['configurations'],
                recomputed=len(found), arithmetic_nodes=nodes, inventory=inventory_sha, version=version)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('stage', choices=['plan', 'run', 'audit'])
    parser.add_argument('inventory', type=Path)
    parser.add_argument('--ledgers', type=Path, default=ROOT / 'geometry_dags')
    parser.add_argument('--shard', type=int, nargs=2, default=(0, 1))
    parser.add_argument('--output', type=Path)
    parser.add_argument('--logs', type=Path, nargs='+')
    options = parser.parse_args()
    if options.stage == 'plan':
        inventory = plan(options.ledgers)
        options.inventory.write_text(json.dumps(inventory, indent=2) + '\n', encoding='utf8')
        print(json.dumps({k: v for k, v in inventory.items() if k not in ('representatives', 'ledger_sha256')}))
    else:
        inventory = json.loads(options.inventory.read_text(encoding='utf8'))
        if options.stage == 'run':
            if not 0 <= options.shard[0] < options.shard[1] or options.output is None:
                parser.error('run needs --output and 0 <= shard index < shard count')
            calculate_shard(inventory, options.ledgers, options.shard, options.output)
        else:
            if not options.logs:
                parser.error('audit needs --logs')
            print(json.dumps(audit(inventory, options.logs)))
