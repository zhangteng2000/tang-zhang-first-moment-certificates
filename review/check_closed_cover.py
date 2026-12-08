"""Verify the finite covers directly from arithmetic records by an endpoint sweep."""
import argparse
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path


def intersection(first, second):
    bounds = []
    for k in (0, 2, 4):
        l, r = max(first[k], second[k]), min(first[k+1], second[k+1])
        if l > r:
            return None
        bounds.extend((l, r))
    return tuple(bounds)


def covers(target, boxes, axis=0):
    """Partition one coordinate at a time, checking all faces and intervening slabs."""
    if not boxes:
        return False
    for candidate in boxes:
        if all(candidate[k] <= target[k] and target[k+1] <= candidate[k+1]
               for k in range(axis, 6, 2)):
            return True
    l, r = target[axis:axis+2]
    cuts = {l, r}
    for candidate in boxes:
        cuts.update(t for t in candidate[axis:axis+2] if l < t < r)
    edges = sorted(cuts)
    faces = [(t, t) for t in edges]
    slabs = list(zip(edges, edges[1:]))
    for begin, end in faces + slabs:
        active = [b for b in boxes if b[axis] <= begin and end <= b[axis+1]]
        if not covers(target, active, axis+2):
            return False
    return True


def verify_degree(proof, n):
    N = n - 1
    native = (proof/"slabs_duhamel_1_1_80_3"/f"{N}.txt").read_bytes()
    ledger = json.loads((proof/"geometry_dags"/f"{N}.json").read_bytes())
    if (ledger["N"] != N or ledger["target"] != [1, 1] or
            ledger["native_sha256"] != hashlib.sha256(native).hexdigest()):
        raise ValueError(("input binding", n))
    roots = []
    for line in native.decode("ascii").splitlines():
        if line.startswith("GAP "):
            word = line.split()
            if len(word) != 6 or int(word[1]) != N:
                raise ValueError(("native rectangle", n, line))
            roots.append((*map(float.fromhex, word[2:]), -1, 1))
    if len(ledger["rectangles"]) != len(roots):
        raise ValueError(("root count", n))

    radius = Fraction(1667, 5000)
    moment = Fraction(21, 20)
    top = Fraction(N+3, 4)
    endpoints = {radius, moment, top, -1, 1}
    nodes = ledger["nodes"]
    for box, _, _ in nodes:
        endpoints.update(box)
    for box in roots:
        endpoints.update(box)

    # Use the actual arithmetic input and residuals. The separate parent
    # and holes fields used by the original geometry checker are unnecessary.
    rules = []
    residual_count = 0
    for entry in ledger["primitive_rules"]:
        record = entry["record"]
        domain, residual = record["root"], record["pending"]
        if (record["settings"]["target"] != [1, 1] or
                record["certified"] != (len(residual) == 0) or
                len(domain) != 8 or not domain[0] <= N <= domain[1]):
            raise ValueError(("arithmetic record", n))
        endpoints.update(domain[2:])
        active = []
        for box in residual:
            if len(box) != 8 or not domain[0] <= box[0] <= box[1] <= domain[1]:
                raise ValueError(("residual degree range", n))
            if box[0] <= N <= box[1]:
                active.append(box[2:])
                endpoints.update(box[2:])
        rules.append((domain[2:], active))
        residual_count += len(active)

    if not all(math.isfinite(x) for x in endpoints):
        raise ValueError(("nonfinite coordinate", n))
    # Fraction(float) represents the binary64 value exactly. Coordinate
    # order also distinguishes 21/20 from its nearest binary64 value.
    rank = {x: j for j, x in enumerate(sorted(endpoints, key=Fraction))}

    def encode(box):
        result = tuple(rank[x] for x in box)
        if len(result) != 6 or any(result[k] > result[k+1] for k in (0, 2, 4)):
            raise ValueError(("invalid coordinate range", n, box))
        return result

    rules = [(encode(domain), [encode(b) for b in residual]) for domain, residual in rules]
    certified = []
    for index, (coords, rule, children) in enumerate(nodes):
        if not isinstance(rule, int) or not 0 <= rule < len(rules):
            raise ValueError(("unknown rule", n, index))
        if any(not isinstance(j, int) or not 0 <= j < index for j in children):
            raise ValueError(("non-inductive edge", n, index))
        box = encode(coords)
        domain, residual = rules[rule]
        previous = [certified[j] for j in children]
        if not covers(box, [domain, *previous]):
            raise ValueError(("uncovered part outside rule domain", n, index))
        inside = intersection(box, domain)
        if inside is not None:
            for hole in residual:
                needed = intersection(inside, hole)
                if needed is not None and not covers(needed, previous):
                    raise ValueError(("uncovered arithmetic residual", n, index))
        certified.append(box)

    nonempty = 0
    for box, index in zip(roots, ledger["rectangles"]):
        l, r, m, M, _, _ = box
        l, m, M = max(l, radius), max(m, moment), min(M, top)
        if l > r or m > M:
            continue
        nonempty += 1
        if (not isinstance(index, int) or not 0 <= index < len(certified) or
                not covers(encode((l, r, m, M, -1, 1)), [certified[index]])):
            raise ValueError(("uncovered initial rectangle", n, index))
    return dict(n=n, nodes=len(nodes), rules=len(rules), roots=len(roots),
                nonempty_roots=nonempty, residuals_at_degree=residual_count)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("proof", type=Path)
    parser.add_argument("report", type=Path)
    options = parser.parse_args()
    by_degree = [verify_degree(options.proof, n) for n in range(21, 81)]
    totals = {k: sum(row[k] for row in by_degree) for k in by_degree[0] if k != "n"}
    options.report.write_text(json.dumps(dict(degrees=by_degree, totals=totals), indent=2)+"\n",
                              encoding="utf-8")
    print(json.dumps(totals))
