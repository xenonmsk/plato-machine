# From reciprocal indices to finite nonresonance in Lean

[Resonance.lean](Resonance.lean) proves a quantitative statement for **every** real angle pair x, y consistent with two specified rational intervals for 2 cos x and 2 cos y. The inputs are the [S2](../normal_form/roots/S2.json) and [S6](../normal_form/roots/S6.json) mass receipts. The generator is independent of the integration and spectral code. The Lean proof assumes the index enclosures. It does not identify a physical orbit, justify the symplectic reduction, prove a twist condition or establish KAM stability.

For every integer triple k, l, m with 1 ≤ |k| + |l| ≤ 24, the generated theorems give the following lower bounds on |kx + ly − 2πm| in radians. The probe uses the first index for |k| and the second for |l| and allows both signs.

| Input | Absolute coefficient pairs | Verified lower bound |
|---|---|---:|
| [S2](S2Order.lean) | All 324 pairs | 0.000190649507244498927732467 |
| [S6](S6Order.lean) | All 324 pairs | 0.000018004928073430778347611 |
| [S6](S6Order.lean) | (4,19) | 0.0073047334163670248893747355 |

The bounds are conservative. Order 24 is a test horizon. No resonance at order 25 is implied.

## Replay

Use Python 3.10 or newer and Lean 4.33.1 with a matching built Mathlib on the search path. From this directory, inside that environment, run

```sh
python3 test_resonance.py
bash check_resonance.sh
```

The [script](check_resonance.sh) generates both files in a new temporary directory, compares them byte for byte with the included versions, then builds the general theorem and checks both instances. Each instance prints the dependencies of the final theorems. The reference run lists only `propext`, `Classical.choice` and `Quot.sound`.

To use another pair, prepare a JSON array of two closed intervals, each a pair of rational strings such as `"-7/6"`, or pass a receipt containing `arithmetic.spectrum.reciprocal_indices`. Floating-point JSON numbers are rejected. In a fresh scratch directory with the same Lean environment, copy [the general theorem](Resonance.lean) and [the generator](resonance.py), then run

```sh
python3 resonance.py input.json --order 24 --probe 4 19 -o Example.lean
lean -j1 -o Resonance.olean Resonance.lean
LEAN_PATH=".${LEAN_PATH:+:$LEAN_PATH}" lean -j1 Example.lean
```

The probe is optional. The Python front end checks the file format, proposes integer witnesses and records the input SHA-256. The Lean kernel checks arithmetic against the explicit rational endpoints in the statement. Compare those endpoints with the original receipt when auditing the conversion. A failure to separate intervals is inconclusive.

## Proof

For Cₙ = 2 cos(nx) one has C₀ = 2, C₁ = 2 cos x and Cₙ₊₂ = C₁Cₙ₊₁ − Cₙ. A witness (aₙ,rₙ) means |DCₙ − aₙ| ≤ rₙ with D = 10²⁷ for these examples. The integer test at each step is

```math
2Dr_1+|a_1|r_{n+1}+Dr_n+
|a_1 a_{n+1}-D(a_n+a_{n+2})|\le D r_{n+2}.
```

Lean proves this rule from the recurrence, the triangle inequality and |Cₙ| ≤ 2. The initial interval checks use integer cross-products. The kernel evaluates the Boolean conditions on these integers with `decide +kernel`.

Let (bⱼ,sⱼ) be the second track. For every tested pair i,j the gap check proves |aᵢ − bⱼ| ≥ g + rᵢ + sⱼ. Thus the corresponding values of twice the cosine differ by at least g/D. The real cosine is even, 2π-periodic and 1-Lipschitz. Applying this to kx and 2πm − ly gives the bound g/(2D) simultaneously for all signed choices with |k| = i and |l| = j. The zero index is included on either side for pure resonances.

Plato machine (by Konstantin Maltsev) · [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
