"""Reproduce the sixty initial partitions using the native interval program."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import subprocess
import sys


def verify(proof, output, workers):
    cover = json.loads((proof/"coverage.json").read_text(encoding="utf-8"))
    expected = {r["n"]: r["native_rectangles"] for r in cover["degree_records"]}
    if set(expected) != set(range(21, 81)):
        raise ValueError("the sixty consecutive degrees are required")

    def run(n):
        argv = [sys.executable, str(proof/"replay.py"), "native", "--degree", str(n)]
        child = subprocess.run(argv, check=True, capture_output=True, text=True)
        row = json.loads(child.stdout)
        if (child.stderr or row["n"] != n or row["raw_rectangles"] != expected[n] or
                row["exact_match"] is not True):
            raise ValueError((n, child.stdout, child.stderr))
        return row

    with ThreadPoolExecutor(max_workers=workers) as pool, output.open("w", encoding="utf-8") as out:
        for row in pool.map(run, sorted(expected)):
            print(json.dumps(row), file=out, flush=True)
    print(json.dumps(dict(degrees=len(expected), rectangles=sum(expected.values()))))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("proof", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    options = parser.parse_args()
    if options.workers < 1:
        parser.error("--workers must be positive")
    verify(options.proof, options.output, options.workers)
