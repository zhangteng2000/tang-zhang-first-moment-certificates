#!/usr/bin/env python3
"""Exact constants and source-region containment for the uniform corner lemma.

This verifies the numerical rational comparisons in regular_corner_replacement.tex
and verifies that every old low-degree analytic-corner branch is a subset of its
new general domain. It does not rerun or assert completion of the low-degree
interval certificates.
"""
import argparse
from fractions import Fraction as F
import hashlib
import json
from math import comb
from pathlib import Path


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--supplement", type=Path, default=Path("supplement"))
    ap.add_argument("--output", type=Path)
    args = ap.parse_args()
    source_cases = [
        ("degrees/finite/certified_audit.cpp", [10]),
        ("degrees/finite/certwater_audit.cpp", [11]),
        ("degrees/finite/certconcdual.cpp", [12, 13]),
        ("degrees/finite/certtranslated.cpp", [13, 14, 15]),
        ("degrees/allrange/nov26/moment_cert.cpp", [16, 17]),
        ("degrees/n18/sources/scaledprefix.cpp", [18]),
        ("degrees/n19/sources/scaledprefix.cpp", [19]),
        ("degrees/n20/sources/scaledprefix.cpp", [20]),
        ("degrees/n20/sources/tightfast.cpp", [20]),
    ]
    checks = {}

    def positive(name, value):
        assert value > 0, (name, value)
        checks[name] = str(value)

    positive("order3_square_margin", F(1, 625) - F(3, 1960))
    c45sq = F(9**9, 4**4 * 5**5 * comb(9, 4)**2)
    positive("orders4_5_square_margin", F(49, 1600) - c45sq)
    positive("segment_base_margin", F(11, 32) - F(687, 2000))
    positive("segment_square_root_margin", F(9, 25) - F(11, 32))
    coefficient_sum = (F(1, 8) + F(1, 25) + F(21, 800) + F(21, 2000)
                       + F(3, 80) + 12 * F(11, 32)**4)
    assert coefficient_sum == F(13330119, 32768000)
    positive("total_error_margin", F(5, 12) - coefficient_sum)
    log_bound = F(5, 12) + F(5, 12)**2 * F(3, 20)
    assert log_bound == F(85, 192)
    positive("log_entropy_gap_1", F(4, 9) - log_bound)
    positive("log_entropy_gap_2", F(1600, 3569) - F(4, 9))
    positive("S_bound_square_margin", F(43, 40)**2 - F(23, 20))
    positive("e_bound_margin", F(21, 1000) - F(121, 5940))
    positive("final_corner_gap", F(23, 20) * F(979, 1000)**2 - F(11, 10))

    sources = []
    for relative, degrees in source_cases:
        path = args.supplement / relative
        data = path.read_bytes()
        text = data.decode()
        assert "dl=I(1)-a" in text, relative
        hits = [(i, s.strip()) for i, s in enumerate(text.splitlines(), 1)
                if "g.dl.h<=" in s and "r.u.h<=.09999" in s]
        assert len(hits) == 1, (relative, hits)
        line, branch = hits[0]
        if "(N==9?.00999:.00499)" in branch:
            threshold_kind = "degree-dependent"
        else:
            assert "g.dl.h<=.00499" in branch, branch
            threshold_kind = "uniform .00499"
        containment = []
        for n in degrees:
            delta_upper = F.from_float(.00999 if n == 10 else .00499)
            u_upper = F.from_float(.09999)
            assert n >= 10
            assert n * delta_upper < F(1, 10)
            assert 1 + u_upper < F(11, 10)
            old_rational_width = F(1, 100 if n == 10 else 200)
            assert delta_upper < old_rational_width
            assert n * old_rational_width <= F(1, 10)
            containment.append({
                "degree": n,
                "binary_delta_upper": str(delta_upper),
                "binary_U_upper": str(u_upper),
                "old_rational_delta_width": str(old_rational_width),
                "new_ndelta_margin": str(F(1, 10) - n*delta_upper),
            })
        sources.append({
            "path": relative,
            "sha256": hashlib.sha256(data).hexdigest(),
            "line": line,
            "branch": branch,
            "threshold_kind": threshold_kind,
            "containment": containment,
        })

    result = {
        "status": "PASS",
        "theorem": "n>=10, 0<n*(1-a)<=1/10, E|q|=1 excludes E|q|^2<=11/10",
        "source_files": len(sources),
        "degrees": list(range(10, 21)),
        "all_original_regular_corner_regions_contained": True,
        "rational_margins": checks,
        "sources": sources,
        "scope": "Exact comparison and source containment only; no new low-degree interval replay.",
    }
    if args.output:
        args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({k: v for k, v in result.items() if k != "sources"}, indent=2))


if __name__ == "__main__":
    main()
