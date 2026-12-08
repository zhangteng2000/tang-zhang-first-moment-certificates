"""Match every primitive in the selected proof to its numerical generation transcript."""
import argparse
from collections import defaultdict
import hashlib
import io
import json
from pathlib import Path


def key(record):
    claim = {name: record[name] for name in ('root', 'band', 'settings', 'certified')}
    claim['pending'] = sorted(set(tuple(box[:8]) for box in record['pending']))
    for name in ('rational_certificate', 'partition_cut', 'methods', 'nodes'):
        if name in record:
            claim[name] = record[name]
    if 'arithmetic' in record:
        claim['arithmetic'] = [key(item) for item in record['arithmetic']]
    if 'underlying' in record:
        claim['underlying'] = key(record['underlying'])
    binary = json.dumps(claim, sort_keys=True, separators=(',', ':'), allow_nan=False).encode('utf8')
    return hashlib.sha256(binary).hexdigest()


def members(record):
    yield record
    for item in record.get('arithmetic', ()):
        yield from members(item)
    if 'underlying' in record:
        yield from members(record['underlying'])


def requirements(ledgers):
    required = defaultdict(set)
    occurrences = 0
    for ledger in ledgers:
        for rule in ledger['primitive_rules']:
            required[rule['origin']].add(key(rule['record']))
            occurrences += 1
    return required, occurrences


def prepare(ledgers, root):
    required, occurrences = requirements(ledgers)
    families = sum(map(len, required.values()))
    source_files = {}
    output = io.BytesIO()
    root = root.resolve()
    chosen_lines = 0
    for name, needed in sorted(required.items()):
        src = (root / name).resolve()
        if not src.is_relative_to(root) or src.suffix != '.jsonl':
            raise ValueError(('invalid generation source', name))
        fingerprint = hashlib.sha256()
        selected = 0
        line_count = 0
        with src.open('rb') as stream:
            for line_count, line in enumerate(stream, 1):
                fingerprint.update(line)
                if not needed or not line.rstrip().endswith(b'}'):
                    continue
                row = json.loads(line.decode('utf-8-sig'))
                if 'settings' not in row:
                    continue
                found = {key(item) for item in members(row)} & needed
                if found:
                    needed.difference_update(found)
                    output.write((json.dumps([name, line_count, row], separators=(',', ':'), allow_nan=False)
                                  + '\n').encode('utf8'))
                    selected += 1
        if needed:
            raise ValueError(('unmatched arithmetic generation record', name, len(needed), min(needed)))
        source_files[name] = dict(sha256=fingerprint.hexdigest(), lines=line_count, selected=selected)
        chosen_lines += selected
    index = dict(primitive_occurrences=occurrences, distinct_claims_by_source=families,
                 selected_lines=chosen_lines, source_files=source_files)
    return index, output.getvalue()


def verify(ledgers, index, lines):
    required, occurrences = requirements(ledgers)
    families = sum(map(len, required.values()))
    if set(index['source_files']) != set(required):
        raise ValueError('different set of source files')
    numbers = defaultdict(set)
    for line in lines:
        name, lineno, row = json.loads(line)
        src = index['source_files'][name]
        if (type(lineno) is not int or not 1 <= lineno <= src['lines']
                or lineno in numbers[name]):
            raise ValueError(('invalid source location', name, lineno))
        found = {key(item) for item in members(row)} & required[name]
        if not found:
            raise ValueError(('source line supports no outstanding claim', name, lineno))
        required[name].difference_update(found)
        numbers[name].add(lineno)
    if any(required.values()) or any(len(numbers[k]) != v['selected'] for k, v in index['source_files'].items()):
        raise ValueError('missing source rows')
    total = sum(map(len, numbers.values()))
    if (occurrences, families, total) != (index['primitive_occurrences'], index['distinct_claims_by_source'], index['selected_lines']):
        raise ValueError('incorrect generation totals')
    return dict(primitive_occurrences=occurrences, distinct_claims_by_source=families,
                source_lines=total, source_files=len(numbers), unmatched=0)


def ledgers(directory):
    sources = sorted(directory.glob('*.json'), key=lambda f: int(f.stem))
    for src in sources:
        yield json.loads(src.read_bytes())


if __name__ == '__main__':
    base = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--ledgers', type=Path, default=base / 'geometry_dags')
    parser.add_argument('--index', type=Path, default=base / 'generation' / 'index.json')
    parser.add_argument('--transcripts', type=Path, default=base / 'generation' / 'rows.jsonl')
    parser.add_argument('--sources', type=Path, help='build the index from the original generation logs')
    options = parser.parse_args()
    if options.sources:
        index, data = prepare(ledgers(options.ledgers), options.sources)
        options.index.write_text(json.dumps(index) + '\n', encoding='utf8')
        options.transcripts.write_bytes(data)
    with options.transcripts.open('rb') as stream:
        result = verify(ledgers(options.ledgers), json.loads(options.index.read_bytes()), stream)
    print(json.dumps(result), flush=True)
