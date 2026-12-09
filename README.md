# Tang–Zhang first reciprocal moment

Source programs and certificate data for the polynomial first reciprocal moment inequality. Each script, input, and transcript has its own file. The family-to-appendix map is in [REPRODUCTION.tsv](REPRODUCTION.tsv). [INDEX.tsv](INDEX.tsv) resolves the manuscript's F-identifiers, including F002 (the small-radius jobs) and F005 (their verifier).

## Reproduce the checks

Use Python 3.12 with assertions enabled. Install SymPy for the exact symbolic checks. The weighted arithmetic also needs NumPy and gmpy2. [requirements.txt](requirements.txt) lists the versions for the arithmetic tools, including SciPy for the original linear programs.

```sh
python verify.py --integrity-only
python verify.py --output-dir reports
python verify.py --full-arithmetic --workers 4 --output-dir reports/full
```

The first command checks the deposited bytes against [SHA256SUMS](SHA256SUMS). The second runs the fixed comparisons and identities, reconstructs the six arithmetic tables, checks the Newton bands, the angular applications and their source roots, and verifies the 60 closed proof graphs. It checks the weighted trees against stored arithmetic reports. The third command additionally recomputes every contraction and accepted leaf in the 30 weighted degree families using the independent NumPy/MPFR implementation. Each command stops on failure. The run log for each step is written below the output directory.

The 89,472 rule entries in the original graphs include shared rules and several kinds of arithmetic. The graph verifier checks containment at each parent and child. Recomputing weighted arithmetic covers 4,382 uses of the weighted rule from 2,993 distinct source claims. Other local arithmetic has separate replay commands.

## Selected independent runs

```sh
python check_certificates.py --bin 13 27
python degrees/replay_bin.py 13 27
python check_certificates.py --rule 21 0
python new2/variance_direct/replay.py --output variance-local.json
python new/replacements/verify_boundary.py --proof proof
```

The first and third commands look up data. The second compiles the corresponding C++17 source and recomputes the dyadic interval. The fourth compiles the six-block real-segment verification with system GMP and MPFR, including their development headers. For a fresh run of the 36 small-radius jobs on a POSIX system with those libraries:

```sh
c++ -O3 -std=c++17 -ffp-contract=off radius/finite.cpp -lmpfr -lgmp -o radius-check
python radius/check_radius.py --binary ./radius-check
```

The [native build script](proof/build.py) compiles the original first-stage and local arithmetic checkers with a C++17 compiler and GMP/MPFR. Once the binaries are built, individual original rules can be replayed, for example:

```sh
python proof/build.py
python proof/replay.py native --degree 21
python proof/replay.py certificates --degree 21 --index 0 0 --out reports/native
```

The last command targets an original rule. Consult the Newton, angular and weighted replacement files for the final rule on a replaced domain. The [closed-cover checker](review/check_closed_cover.py), [weighted replay entry point](new4/matrix/verify_no_profiles.py), and [weighted leaf verifier](new4/matrix/midpoint_kernel/replay_trace.py) can also be inspected individually.

## Changes to checksum verification

1. The original bundle's checksum inventories included drafts, historical proof texts, HTML catalogue pages and prebuilt binaries. The release manifest covers each published file except the manifest itself. Git preserves certificate bytes without newline conversion. Run `python verify.py --integrity-only` from the repository root.
2. The six primitive manifests' checker and log digests are retained. The mathematical derivations are in the paper. The weighted run manifest refers to source code, input intervals, traces and independent arithmetic reports. Generator binaries can be built locally. The native executable's machine-specific digest is not part of this source distribution.
3. Regenerated tables and reports go in the chosen output directory when running `verify.py`. The freshly enumerated angular-application table is compared byte-for-byte to the deposited table. It uses LF on both Windows and POSIX. Run the wrapper in a clean checkout when comparing results.
4. The F-identifiers retain their original meaning. The appendix letters in the family map follow the submitted article, starting with B for R0 and ending with M for W.
5. In family R1, the transcript checker tests the strict numerical margin in each job as well as the reported number of failures. In native replay mode it also tests and reports the fresh maxima. The deposited 36 job outputs are unchanged.
6. [The rational check for R0](arithmetic/check_origin_negative.py) evaluates all 30 upper bounds in [the six final negative-m rows](arithmetic/origin-negative.tsv). It encloses exponential and logarithmic terms with rational Taylor bounds. The other R0 ranges use the analytic estimates in Appendix B. For G, the family index supplies the required high-degree transcript; the public verifier checks that all 6,543 scheduled additional calls occur.
