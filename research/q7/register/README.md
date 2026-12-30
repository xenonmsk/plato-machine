# An exact register for near-binary syzygy times

[Preprint](Registers.pdf) · [LaTeX source](Registers.tex) · [Time-register code](register.py) · [Certificate](cells.csv) · [Sample output](checks.txt)

**Plato machine · 29 December 2026**

The starting data and component-root estimates are from [Distinct syzygies with identical rounded times](https://github.com/xenonmsk/plato-machine/blob/8ecb83c2a85a42b6b589efe878299b410b9e190d/research/q7/times/Times.pdf), Sections 1–4.

The family has masses (3/2, 1/2, 2), gravitational constant one, and initial positions (−1/4, 0), (3/4, 0), (0, A) with zero velocities. Use A ≥ 2¹²⁰. We give the exact rounded values of the first 2⁵³ physical syzygy times without integrating the trajectory. The register consists of pairs. The true events within each pair occur at different times.

| Scale | Nearest rounding | Directed rounding |
|---|---:|---:|
| All A ≥ 2¹²⁰ | Through 309 bits | Through 310 bits |
| A = 2¹²⁰ | Through 484 bits | Through 485 bits |

Precision $p$ starts at two bits and includes the leading bit. The two timestamps in each pair coincide after rounding in the indicated regimes. Different pairs need not have distinct timestamps at low precision. All $2^{52}$ pairs have distinct recorded values exactly when $p\ge53$ within these ranges. Normal exponents must cover −1 through 53. The guaranteed distance-uniform bound is sharp. At 310 bits in nearest mode, a particular pair splits on a nonempty open interval of distances. The directed threshold fails there at 311. Neither assertion claims that every greater precision fails or that the fixed-scale bound is optimal.

## Reproduction

Use Python 3.10 or later. No external numerical libraries are needed.

~~~sh
python3 -IB margins.py
python3 -IB register.py
~~~

The first program checks scalar inequalities for the improved remainder estimate. The second verifies the two sets of 54 exact rational intervals, the sharpness witness, six intentionally altered records and 55,296 direct prefix counts. The checked certificate is bundled. The optional `--generate` argument regenerates cells.csv in the current source tree. The analytic derivation of the error bound and the underlying dynamics are separate from the numerical checks.

For one pair indexed by $1\le k\le2^{52}$ use `stamp(k, p, mode, exact_scale)`. The two events have this same value for the certified parameters. `mode` is `near`, `up` or `down`. All times are positive so rounding towards zero equals rounding down. The Boolean `exact_scale` selects A = 2¹²⁰ if true and the distance-uniform register otherwise. For a prefix of n complete pairs use `count(p, mode, limit=n, exact_scale=...)`. The program uses rational arithmetic. A floating-point conversion of its output can lose information.

This research preprint used OpenAI Codex for mathematical analysis, software, verification and writing. Independent review of the new strengthening is pending. No external acceptance or priority is claimed.

A [second implementation](second_check.py) brackets pi with the arctangents of 1/2 and 1/3. It tests the nearest rational to each interval centre under the denominator cap and checks the crossing witness without reading the Farey table. Run with Python 3.10 or later and assertions enabled. [Output](second_check.txt).
