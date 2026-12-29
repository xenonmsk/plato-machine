# Reversible flights in the equal-mass three-body problem · Part I

[Brake orbits and exact counts in a binary subsystem](BrakeI.pdf) · [LaTeX source](BrakeI.tex) · [Sharp estimates](Bounds.tex) · [Independent physical enclosures](Geometry.tex)

For each positive integer *d* the construction gives exactly $C_d$ physical classes and $2C_d$ distinct brake triangles within one binary subsystem, with $7d$ transverse collinearities between consecutive simultaneous stops. The class count is a lower bound for the full Newtonian problem. The [survey](https://arxiv.org/html/2612.31057v1#S4) sets the question. The [public Coq result in Dubiel's project](https://github.com/Dubrzr/three-body-proofs/blob/fc1a01231f0d0351c6cc4f1a4572a57a63f215f7/results/09-dropped-at-rest/coq/ChuteLibre9.v) already addresses infinitude. Section 4 compares the particular families using the physical event record and the two stop triangles. Dubiel's [Theorem 2(b)](https://github.com/Dubrzr/three-body-proofs/blob/f164c54a080da9324e95b47043c8e85a886d0136/results/12-from-rest-to-rest/paper/brake.tex#L47-L51) also gives an exponential lower bound on a different progression. We make no priority claim for infinitude or exponential growth of orbit counts.

The time conversion in the [survey](https://arxiv.org/html/2612.31057v1#S8) matters for comparison. Its dimensionless period is the labelled period divided by the crossing time. At unit masses, unit gravitational constant and energy −1 this time is $\sqrt{243/8}$. Our three classes at 28 syzygies lie below the survey's cutoff of 14.52 crossing times. At 35 syzygies our six classes, giving twelve brake triangles, lie above it. No catalogue census or novelty of those six orbits is inferred.

## Files and claims

Keep this directory next to the shared [flights](../flights/README.md) directory. The PDF contains the mathematical arguments, the finite test specification and the references. The extra source files are included by the main LaTeX source. Typeset it here with `tectonic BrakeI.tex` or a compatible LaTeX installation with repeated passes for cross-references. The bibliography is embedded.

| Mathematical conclusion | Evidence needed |
|---|---|
| Infinitude | Sections 2–3 and 8–11. The shorter alternative in §4 needs the crossing record and signs, without a first-return assumption. |
| Exact counts in the subsystem | The bilateral match and both reflection axes in §§3–4. A class has two distinct normalized starts. |
| Hyperbolicity, entropy and mass continuation | Sections 5–7. The section has dimension four after reduction. The mass neighbourhood is qualitative. |
| Dimension and contraction refinements | Section 12 uses the four extra directional comparisons of [spectrum.hpp](../flights/spectrum.hpp), shared with Part II. It gives separate bounds for the X and Y brake sets, the full Y return set and the reduced flow. |
| Additional clearance, time and entropy bounds | Section 13 and the integer-arithmetic programs here. They are conditional on matched shooting zeros, whose existence uses the shared certificate. |

The companion manuscript *Reversible flights in the equal-mass three-body problem. II. Exponential growth of the least-period spectrum* studies distinct real time values. Part I does not assume any period-separation theorem from Part II.

## Reproduction

Use Python 3.9 or later and a supported C++17 compiler with the [specified arithmetic semantics](../flights/README.md). Run from the directory of this manuscript.

```sh
python3 -IB ../flights/run.py --controls
python3 -IB ../flights/run.py --alternate --sanitize --controls
python3 -IB checks.py --full
```

The first command verifies all eight shooting inclusions, including the derivative bounds. The second runs the same method with a diagnostic variant and requires sanitizer support. It reverses only the generic product convolutions, while the squared-norm and explicit conjugate-force sums keep their order. Both runs use supplied trial node boxes and recompute the interval enclosures. Require a zero exit status and the final line `eight-flight replay passed`. See [primary output](../flights/replay/default.txt) and [alternate output](../flights/replay/alternate.txt). The numerical inputs and source are pinned by the [shared manifest](../flights/SHA256SUMS).

The third command repeats the additional checks using only the Python standard library. Require a zero exit status and the final line `all additional checks passed for the eight matched flight boxes`. The [combined transcript](replay/checks.txt) is an example, never read by the programs. Without `--full`, [checks.py](checks.py) runs the elementary arithmetic and necklace tests alone.

| Program | Coverage |
|---|---|
| [finite.py](finite.py) | Rounding cells, physical endpoint order, shared shapes, transported masses, packet recognition, axis counts and all four truncation conventions |
| [geometry.py](geometry.py) | Fixed-point integer intervals, explicit second-order remainder, kinetic energy, distances and middle bodies from longest sides |
| [clock.py](clock.py) | Integration towards each regular midpoint from both supplied ends, independently implemented order-eight time enclosures |
| [challenge.py](challenge.py) | First- and second-derivative consistency tests, exact unequal-mass pairings, comparison constants and adverse cases |

No program uses a saved trajectory enclosure, compiler transcript or output file as proof input. The integer implementations do not re-establish existence or the derivative inclusions for the multiple-shooting system. The complete result is a computer-assisted mathematical argument with the trust assumptions in §11.
