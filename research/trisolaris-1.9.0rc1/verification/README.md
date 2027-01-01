# Reproducing a result

Run these commands in the repository root. The numerical generator and the interval replay have separate entry points. Replaying an archived row uses its stored shooting centres. For new inputs use the [local inclusion workflow](../docs/inclusion.md). For very close encounters there is a separate [optional narrow build](../docs/inclusion.md#narrower-boxes). The [narrow example](../examples/narrow/README.md) includes a separate, [two-precision Cartesian check](../docs/precision.md#check-a-multiple-shooting-centre). The [close-period example](../examples/validation/README.md) exercises both discovery and inclusion.

## Additional checks in the source tree

Run `python verification/research.py` to recompute the tables from stored bounds without compiling the integrators. The [formal input checks](lean/README.md) and [external Sofia data](../analysis/sofia/README.md) have separate requirements.

- [First and complete crossing words](itineraries/README.md) illustrate local exclusion and the dependence on masses.
- [The inverse mass problem](mass_path/README.md) certifies a local family and tests an exact prescribed triangle.
- [The two-mode return](normal_form/README.md) includes event-time corrections, two ways to obtain the twist and the limitations of the result.

## Rest triangles and local derivatives

- [Positive masses](arb_mass/README.md) use a full half-period from rest with a mass-dependent kinetic metric. Check local existence, least period and the reduced linear spectrum.
- [Consecutive syzygies](syzygies/README.md) use interval event tests for initial cells, with fixed masses or mass intervals.
- [Fixed-time cubic response](arb_jet/README.md) covers 20 directions of a four-variable Euler launch for equal unit masses.

## Relative-coordinate verification

- [Symmetric Euler starts](arb_euler/README.md) use a quarter-period condition and an independent Arb integrator. A separate test can exclude simultaneous rest on a prescribed cell over a finite time.
- [Rest-to-rest shooting chains](arb_chain/README.md) use a relative-coordinate solver with two local flow methods. [The atlas guide](../atlas/README.md) separates cached evidence, complete replay and linear-instability tests.

## New inputs

- [Measure the local rotation coefficient](twist.md) on two shifted grids near a symmetric Euler seed.
- [Check printed decimals directly](../docs/precision.md) without shooting data.
- [Verify a bounded batch](../docs/batch.md) and resume at a row boundary.
- [Normalize and compare witnesses](../docs/export.md) with optional fresh integration.
- [Reproduce two close encounters](../examples/encounters/README.md) from documented inputs.

## 1. Check all tables without integration

```sh
python3 verification/catalogue.py
```

This standard-library check matches the two CSVs to the dyadic intervals, reconstructs periods from nodes and fixed energy, verifies posterior nesting, checks all distinct starts and periods, and validates a digest over the catalogue and the 100 solutions. The digest detects drift within a given version. A trusted copy of the source is still required.

## 2. Check the arithmetic for one row

Install the Python dependencies with `python -m pip install .`. The optional `trisolaris-packets.zip` is a separate download for the same version. Leave it compressed. If you only have the source tree, skip to step 3.

```sh
python verification/replay.py 1 --packets trisolaris-packets.zip
```

This verifies the cached packet digest, the crossings, the base contraction, all three corrections and the two final shape intervals. NumPy and SciPy select the numerical preconditioner. Integer arithmetic checks the norm inequalities. The computation assumes the stored flow enclosures.

## 3. Integrate the same row from scratch

For fresh flow integration, install GMP with its C++ headers and a 64-bit Clang toolchain supporting extended-width integers up to 640 bits. The reference build uses Apple Clang 17 on macOS arm64 and GMP 6.3.0. On macOS, install GMP with `brew install gmp`. With Homebrew, set `export GMP_DIR="$(brew --prefix gmp)"` for a nonstandard prefix. When GMP is on the default compiler search path no override is needed.

```sh
bash verification/build.sh
python verification/replay.py 1 --integrate --workers 4
```

Start with row 1, which has 18 short flights. The code rebuilds the enclosures for all flights of the chosen row. It then runs the same arithmetic checks as in step 2. There is no download in either mode. Row numbers range from 1 to 100. Use a new process for each row.

The reference environment used Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. The exact replay is deliberately sensitive to arithmetic differences. A different LU factorization can choose a different preconditioner. A different step or compiler can change a packet. Investigate any mismatch before relying on the output. Do not edit the stored bounds or digests to silence a failure.

## Packet format

A packet is UTF-8 JSON, compressed with gzip. Its fingerprint is SHA-256 of ASCII JSON with sorted keys and separators `,` and `:` without spaces. There is one file per orbit under `packets/` in the optional ZIP.

| Key | Contents |
|---|---|
| `box` | 2m flights over the parameter box, 110 integers each. The first two integers give step count and a lower bound on squared distance. Eight state balls are followed by five chart fields with five derivative columns each, then sixteen position derivatives. |
| `point` | 2m flights at the base centre, 38 integers each, including the time derivative of each chart field |
| `crossings` | Middle-body labels per flight, before alignment |
| `fine.chart`, `deep.chart`, `sharp.chart` | Five point fields and their time derivatives, as 20 integers per flight |
| `sharp.jacobian` | The narrowed derivative box, 78 integers per flight |

Balls are stored as pairs of integer centres and nonnegative radii. The state and derivative packets use denominator 2¹⁹⁷. Point fields in the last three stages use the corresponding solution level's denominator. The five fields are the two components of the shape, its two velocity components and the dilatation.

## Arithmetic assumptions

[The method](../docs/validation.md) relies on integer capacity checks and nonnegative error sums in IEEE binary64. Use round-to-nearest and the build flags supplied here. The fast-math option is rejected. The interval kernel permits fused multiply-add operations, while the high-precision point kernel disables contraction. At 101 and 165 fractional bits the scaled limb products charge four and nine grid units respectively. The signed top limb and unsigned lower limbs are combined modulo the storage width. A separate upper bound on absolute sums checks representability before use. A factor of 1 + 2⁻⁴⁰ bounds rounding in a radius accumulation of at most 480 products. Tail bounds use additional inflation and a positive floor. The high-precision point stages use balanced radix 2⁵⁶ with 6 or 8 digits, a guard digit in each dot product and a conservative truncation allowance. The point calculation uses the collision clearance of the enclosing flow. The release does not include a formal verification of the arithmetic or compiler.

---

[AI assistance](../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
