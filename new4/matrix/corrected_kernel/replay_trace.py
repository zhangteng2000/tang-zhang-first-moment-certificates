#!/usr/bin/env python3
"""Independently replay every recorded contraction and every accepted leaf.

Closed-tree/source coverage is audited separately by verify_weighted_family.
This program never trusts a recorded integral upper bound. It recomputes a
proved upper bound on the whole post-contraction box with the Python kernel.
"""
from collections import Counter
from pathlib import Path
import argparse
import hashlib
import json
import math
import platform
import time

import gmpy2
import numpy
from checker_quartic_correction import upper, set_concentration_version
from verify_contract import verify_contraction, D
import gmpy2 as gp


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def positive(value):
    value=D(value)
    return D.endpoints(max(gp.mpfr(0),value.l),max(gp.mpfr(0),value.h))

def square_root(value):
    value=positive(value)
    with gp.context(gp.get_context(),precision=D.precision,round=gp.RoundDown):lo=gp.sqrt(value.l)
    with gp.context(gp.get_context(),precision=D.precision,round=gp.RoundUp):hi=gp.sqrt(value.h)
    return D.endpoints(lo,hi)

def canonical_reflection_gap(N,post):
    # Recompute rule 6 independently in 128-bit directed MPFR arithmetic.
    a,s,x=D(*post[:2]),D(*post[2:4]),D(post[5]);h=1-a.sq()
    tau=square_root((s-1)/(N-1));aa=a+h*(1-tau);bb=a+h*(1+(N-1)*tau)
    if (tau*bb-2*a*(1-x)).l>=0:
        s=D(s.l);tau=square_root((s-1)/(N-1))
        aa=a+h*(1-tau);bb=a+h*(1+(N-1)*tau)
        tt=bb.sq()-2*N*a*h*(1-x)
        if tt.l>0:
            return 2*(N-1)*aa.log()+tt.log()-2*(1+N*h*(1-a*x/2)).log()
    d=a.sq()+2*a*h*x+h.sq()*s;U=aa.sq()
    first=N*d.log();second=(N-1)*U.log()+(U+N*positive(d-U)).log()
    return D.endpoints(min(first.l,second.l),min(first.h,second.h))-2*(1+N*h*(1-a*x/2)).log()

def source_hashes():
    here = Path(__file__).parent
    return {name: sha(here / name) for name in
            ('replay_trace.py', 'binary_interval.py', 'checker_quartic_correction.py', 'verify_contract.py')}


def replay(options):
    start = time.monotonic()
    override = None
    if options.concentration:
        values = json.loads(options.concentration.read_text())
        override = {int(key): value for key, value in values.items()}
    set_concentration_version(options.version, override)
    fingerprints = source_hashes()
    trace_hash = sha(options.trace)
    parameters = dict(N=options.N, panels=options.panels, max_panels=options.max_panels,
                      version=options.version,
                      concentration_sha256=sha(options.concentration) if options.concentration else None)
    state = dict(last_verified_line=0, accepted_integral_leaves=0, nodes=0,
                 empty_configurations=0, baseline_only_leaves=0,
                 worst_independent_upper=0.0, rules={}, panels_used={})
    prior_seconds = 0.0
    if options.resume and options.output.exists():
        previous = json.loads(options.output.read_text())
        assert previous['source_sha256'] == fingerprints, 'changed arithmetic sources'
        assert previous['trace_sha256'] == trace_hash, 'changed trace'
        assert previous['parameters'] == parameters, 'changed replay parameters'
        state = previous['state']
        prior_seconds = previous['seconds']
    rule_counts = Counter({int(key): value for key, value in state['rules'].items()})
    panel_counts = Counter({int(key): value for key, value in state['panels_used'].items()})

    def save(status, error=None):
        state['rules'] = dict(rule_counts)
        state['panels_used'] = dict(panel_counts)
        result = dict(status=status, parameters=parameters, state=state,
                      trace_sha256=trace_hash, source_sha256=fingerprints,
                      seconds=prior_seconds+time.monotonic()-start,
                      environment=dict(python=platform.python_version(), numpy=numpy.__version__,
                                       gmpy2=gmpy2.version(), mpfr=gmpy2.mpfr_version()),
                      scope='All processed trace rows have independently validated contractions; '
                            'all processed rule-6 leaves have a 128-bit reflection rejection; '
                            'all processed rule-5 leaves have a freshly computed closed-box '
                            'Python upper bound below one. This report does not assert '
                            'closed-tree coverage or that unprocessed pending boxes are certified.')
        if error is not None:
            result['failure'] = error
        temporary = options.output.with_suffix(options.output.suffix + '.tmp')
        temporary.write_text(json.dumps(result, indent=2) + '\n')
        temporary.replace(options.output)
        return result

    last_message = time.monotonic()
    line_number = 0
    try:
        with options.trace.open() as stream:
            for line_number, line in enumerate(stream, 1):
                if line_number <= state['last_verified_line']:
                    continue
                if options.stop_after and state['nodes'] >= options.stop_after:
                    break
                fields = line.split()
                assert len(fields) == 20, ('incorrect trace width', line_number)
                rule = int(fields[4])
                assert rule in (0, 1, 2, 3, 4, 5, 6, 9)
                raw = [float.fromhex(value) for value in fields[8:14]]
                post = [float.fromhex(value) for value in fields[14:20]]
                assert all(map(math.isfinite, raw + post))
                classification = verify_contraction(options.N, raw, post, rule)
                empty = classification.startswith('empty_')
                if rule == 6:
                    assert canonical_reflection_gap(options.N, post).h < 0, 'unproved canonical reflection rejection'
                if rule == 5:
                    # Even an independently empty box receives a fresh integral
                    # evaluation when the trace claimed an integral leaf.
                    count = options.panels
                    while True:
                        rhs, profiles, endpoint = upper(options.N, post, count)
                        if math.isfinite(rhs) and rhs < 1:
                            break
                        assert count < options.max_panels, ('independent upper bound not below one', rhs, count)
                        count *= 2
                    state['accepted_integral_leaves'] += 1
                    state['baseline_only_leaves'] += profiles == 0
                    state['worst_independent_upper'] = max(state['worst_independent_upper'], rhs)
                    panel_counts[count] += 1
                state['empty_configurations'] += empty
                state['nodes'] += 1
                rule_counts[rule] += 1
                state['last_verified_line'] = line_number
                now = time.monotonic()
                if now-last_message >= 20:
                    save('RUNNING')
                    print(json.dumps(dict(line=line_number, integral_leaves=state['accepted_integral_leaves'],
                                          seconds=prior_seconds+now-start,
                                          worst_upper=state['worst_independent_upper'])), flush=True)
                    last_message = now
            else:
                assert fingerprints == source_hashes(), 'sources changed during replay'
                assert trace_hash == sha(options.trace), 'trace changed during replay'
                result = save('ALL_RECORDED_RULES_VALIDATED')
                print(json.dumps(result, indent=2), flush=True)
                return 0
        result = save('PREFIX_VALIDATED')
        print(json.dumps(result, indent=2), flush=True)
        return 1
    except Exception as error:
        save('REPLAY_FAILED', dict(line=line_number, error=repr(error)))
        raise


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--N', type=int, required=True)
    parser.add_argument('--trace', type=Path, required=True)
    parser.add_argument('--panels', type=int, default=256)
    parser.add_argument('--max-panels', type=int, default=4096)
    parser.add_argument('--version', choices=('v2', 'v3', 'v4','v5'), default='v5')
    parser.add_argument('--concentration', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--resume', action='store_true')
    parser.add_argument('--stop-after', type=int)
    options = parser.parse_args()
    assert 20 <= options.N <= 79
    assert 0 < options.panels <= options.max_panels <= 32768
    assert not (options.panels & (options.panels-1))
    assert not (options.max_panels & (options.max_panels-1))
    raise SystemExit(replay(options))


if __name__ == '__main__':
    main()
