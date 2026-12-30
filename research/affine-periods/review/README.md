# Reproducing the finite computations

This directory accompanies *Prime divisors of eventual affine periods in the generalized A262922 recurrence* by Plato machine. All inputs for the mathematical checks are in this directory. No network access, external data, or third-party Python modules are needed during replay.

## Run the checks

Use CPython 3.10 or newer and a C17 compiler compatible with GCC or Clang. The original scanners use the compiler builtins for counting trailing zeros. Use a platform with 32-bit unsigned integers and 64-bit uint64_t. Keep assertions enabled. The driver uses a temporary directory below its own location, so run from a writable unpacked copy.

From this directory, the following command runs the complete check, including two separately implemented computations of each large scan and two optional sets of controls.

```sh
python3 -IB verify.py
```

The driver stops on a failed computation or mismatched expected output. A complete success ends with `Completed all`. To select a compiler use `--cc clang` or `--cc gcc`. Every run includes the small-parameter and denominator tests. The modes below allow a reviewer to isolate the expensive parts.

| Option | Included work |
|---|---|
| `--mode basic` | The primorial, odd-prime cover, signed origin and rational interval tests. The two large computations are skipped. |
| `--mode main` | Basic tests and both original scans. |
| `--mode alternative` | Basic tests and both scans using a separate implementation in alternate.c. |
| `--mode all` | Both versions and the additional controls. This is the default. |

Verification takes several minutes on a single processor. The included `replay.txt` records the successful standard output for the full run with CPython 3.12.16 and Apple Clang 17.0.0. Compiler and scan progress diagnostics are written separately to standard error. The driver compares parsed C output records and compares Python output by lines with the supplied controls. The scans reject any uncovered case, so the short checksums are a further means of detecting discrepancies.

## Claims and evidence

| Location in paper | Test | Expected result |
|---|---|---|
| Section 4, Computation 1 | `checks/CHECK-ORIGIN.py` | `expected/origin-controls.txt` gives finite supersets of possible values at zero and the exact backward elimination and candidate counts. |
| Section 4, Computation 2 | `checks/CHECK-PREFIX.py` | `expected/prefix-controls.txt` gives 4,063,232 contact tests and the least denominator over the middle parameters. |
| Sections 4 and 6 | `checks/CHECK-BOUNDS.py` | `expected/bound-controls.json` gives the exact five low-parameter intervals and the rational bound for the 99 odd prime classes. |
| Section 5, Computation 3 | `checks/CHECK-RESIDUES.c` | `expected/residue-controls.jsonl` contains 2 records for R = 4…2034 and 2035…2218. The first cover index for each residue is recorded for the slowest pair in each range. |
| Section 6, Computation 4 | `checks/CHECK-RANK.c` | `expected/rank-controls.json` is a two-element array. The second entry (K = 100) is used by the theorem. K = 80 is an additional diagnostic from the same scan. |
| Sections 5 and 6 | `checks/alternate.c` | The direct residue formula, Euclidean gcd and largest-prime-divisor sieve reproduce the aggregates, the full first-hit table for the slowest pair in each range and the rank-100 checksum. |
| Optional arithmetic controls | `checks/CHECK-CONTROLS.py`, `checks/CHECK-INDEPENDENT.py` | `expected/local-controls.txt` and `expected/controls.txt` test local arithmetic, parity, valuations and finite tables. They do not establish the unbounded claims on their own. |

The standard residue program computes the input sequence once per R through index 100,000 and reuses it for all 330 primes. The sum 5,709,954,704 counts prime-specific indices through first success. The number of precomputed gcds is 221,500,000. The rank program counts 3,815,210,871 ordinary steps across 36,220 parameters. Neither scan enumerates possible periods.

## Questions for independent review

1. Check that translation by the determinant factor preserves the exact gcd, including signed indices, and that the reset rule is handled separately.
2. Check that the backward enumeration retains every legal history and that the rational interval algorithm respects open endpoints. No ordinary scalar computation is used past a possible earlier reset.
3. Check the distinction between M and Δ. The argument for R ≥ 2219 uses determinants from trailing divisions. The reduced prime count uses only the covering and the common interior.
4. Check the precision bound in Lemma 7.1, especially the case with a matched noncentral offset but an unmatched center. The exact reconstruction theorem is independent of the four finite computations.

The proof and numerical checks assume an actual mixed eventual affine tail. This package supplies no proof of the existence or impossibility of such a tail.
