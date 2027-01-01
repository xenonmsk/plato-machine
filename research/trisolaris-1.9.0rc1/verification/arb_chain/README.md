# Verifying a rest-to-rest chain

This verifier works in pairwise relative coordinates. It accepts a planar Newtonian shooting record for three unit masses and unit gravitational constant. It proves a local root, positive mutual separation and the least period of the labelled motion when every bound succeeds. It also tests a sufficient condition for linear instability. Failed or inconclusive runs carry no negative existence claim.

The [original solver](../../docs/validation.md) uses a different Cartesian reduction and integer interval implementation. The two approaches share the mathematical shooting constraints and the physical model. The relative-coordinate implementation can evaluate the flow by one of two methods.

- **Arb Taylor–Lagrange** uses FLINT real balls throughout the flow and its derivative, with remainders on Picard tubes. It uses the [same physical engine as the Euler verifier](../arb_euler/README.md). It reads no coefficients, derivatives or error bounds from the original flow solver.
- **Scaled Taylor** uses fixed-point polynomial centres with inflated radii and analytic tails, plus Arb for the tubes, propagation of uncertainty, coordinate changes, preconditioning and contraction tests. The atlas uses this route. Its series majorants are related to those in the original solver. It is not a second all-Arb calculation of every entry.

A replay can start at the centre of a previous calculation. A new proof must reconstruct every flight. A stored-data inspection checks the reported arithmetic under the assumption that the stored enclosures are valid.

The [kernel comparison](../../performance/README.md) documents the default fixed-point convolution, the original loop and an optional Rust implementation. Historical receipts with a pinned executable digest still require the matching build. The atlas replay compares the complete numerical witness.

## Requirements and build

Use Python 3.10 or newer, Clang with support for the indicated extended integer sizes, and matching FLINT 3, MPFR and GMP headers and libraries. Install the Python bindings too. From the root of an extracted source tree run

```sh
python -m pip install '.[intervals]'
bash verification/arb_chain/build.sh --check
python verification/arb_chain/tests.py -v
```

Set `FLINT_PREFIX` when the C headers and libraries are outside the default search paths. On macOS the check script also accepts `FLINT_LIB_DIR` for the runtime library directory. Point the dynamic loader to the matching library directory when needed. The Python wheel alone need not provide development headers. The numerical reference platform used Clang on arm64, FLINT 3.6.0 and python-flint 0.9.0. Keep the compiler settings in the build script. The test binary compares signed products with Arb and checks overlapping state, derivative and vector-field enclosures for both time integration methods.

## Reproduce an A01 inclusion

```sh
python verification/arb_chain/prove.py data/solutions/9_5_1.json.gz --full-arb --workers 2 -o first.json
python verification/arb_chain/prove.py data/solutions/9_5_1.json.gz --replay first.json
```

The input contributes a dyadic numerical centre, energy and original uniqueness box. No earlier enclosure enters the new contraction. After an independent integration the program tests whether the entire new posterior lies strictly inside the original uniqueness box at the same energy. Conditional on the original uniqueness calculation, this identifies the same root. An overlap of intervals alone would be insufficient. The second command checks exact reproduction, including environment identifiers. To work on a different build create a fresh output and compare the enclosures and scope.

## Use a numerical shooting candidate

```sh
python verification/arb_chain/prove.py atlas/candidates.jsonl --row 2 --workers 2 -o proposal.json
python atlas/verify.py
python atlas/verify.py --replay S0068_7_3_1 --workers 2
```

The first command starts a new numerical correction and proof. A chosen profile can be inconclusive even when the stored centre succeeded. The second checks the packaged records without integrating the equations. The third re-integrates the named enclosed root using its own numerical centre, precision, step proposal and contraction. Use `--replay all` for a full multi-hour calculation. Each native process owns its own work buffers. The workers parameter bounds concurrent processes.

The initial search uses approximate fixed-time flights and iterative corrections. A derivative from this stage is never accepted as a proof. `--profile fine` uses a narrower box and smaller steps. `--profile deep` increases precision and the two series orders. A change of radius affects both the allowed residual and the required variation bounds. The profile in each successful witness is authoritative.

## What is enclosed

Each leg starts with two collinear relative vectors. Launch velocities are reconstructed at fixed energy and zero angular momentum on the positive square-root branch. The two directed legs have independent durations. At each joint we impose zero dilatation, match complex shape and reverse shape velocity. Both outer shape velocities vanish. For unit masses and fixed scale-invariant shape, the energy at scale s has the form A s² − B/s with A ≥ 0 and B > 0. Its strict monotonicity fixes the scale. This makes the joints physical up to the rotations, label changes and reversals in the construction.

On a successful interval evaluation the flow excludes collisions on every closed step. Simultaneous rest is excluded by a nonzero velocity component or by strict decrease of dilatation on a terminal suffix ending at its zero. The velocity at every interior joint must also exclude rest. The half motion thus contains no intermediate brake. Reflecting about the end brake gives a full return. A smaller labelled period would imply a brake at half that period by reversibility. Changes of frame, period normalization and the sufficient instability test are detailed in [the mathematical notes](bounds.md).

## Interpretation and attribution

The proof concerns a root near the final centre. The reported shooting input and computed root can differ. The checker binds the corrected coordinates and periods to the submitted numerical record. It does not prove a continuous branch from the named parent, a crossing word, nonlinear stability or priority. General unequal-mass starts require different equations.

Plato machine (by Konstantin Maltsev) · [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
