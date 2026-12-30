# Reversible flights in the equal-mass three-body problem · Part II

[Manuscript, 24 pages](BrakeII.pdf) · [LaTeX](BrakeII.tex) · [Range supplement, 7 pages](Ranges.pdf) · [Supplement LaTeX](Ranges.tex) · [Shared flight certificate](../flights/README.md)

Keep this directory beside `flights`. The two papers share the eight shooting witnesses. Part II contains its own proof from the finite checks through physical realization and the spectrum. The optional range argument also uses the general transition estimates of Part I.

## Results and scope

With unit masses and gravitational constant one, fix energy −1. Let $D(T)$ count **different real values** of the least labelled inertial period up to $T$ among collision-free motions released from simultaneous rest. The definition allows $D(T)=+\infty$. A [draft circulated by @jzlegion on 13 December](https://drive.google.com/file/d/1ASooOQal4u8jbBgnPzKFIYr7E83Sd_JU/view) states that, under its conditions H, different least periods approach $5\pi$ from below. This would make $D(5\pi)$ infinite. The fixed-count result below restricts the event count, the time window and the symbolic statistics simultaneously. See the [comparison and attribution](../README.md#what-the-period-estimate-counts).

The computer-assisted bound in Theorem 1.1 is

$$
\liminf_{T\to\infty} \frac{\log D(T)}{T}
\ge \frac{\log 2}{4\cdot18.83468268} > 0.00920040.
$$

For every sufficiently large integer $d$ one can find at least $2^{d/4-o(d)}$ such values in one interval of width $O(d^{-15.23})$. The corresponding orbits have exactly $7d$ transverse syzygies between consecutive stops, with all cyclic middle-label counts identical through length $14\lfloor\log_2 d\rfloor$. The selected values are separated by at least $135000^{3-\lceil d/2\rceil}$. [Theorem 1.2, item 1](BrakeII.tex#L136-L155) also shows that along each selected orbit the distance between any two bodies exceeds $5.48\times10^{-5}$ at all times. The theorem supplies a family with a common table. It gives no such guarantee for an arbitrarily prescribed table.

The finite examples are separate families. Here k counts the type-1 packets per full cycle. The raw counts agree on the full cycle and on the chosen trips between consecutive brakes.

| Syzygies | k | Same raw counts through length | Width below | Distinct least periods, at least |
|---:|---:|---:|---:|---:|
| 1,421 | 98 | 1 | 4.9 × 10⁻⁵ | 8 × 10¹³ |
| 1,421 | 98 | 42 | 1.6 × 10⁻²² | 9.5 × 10¹⁰ |
| 1,421 | 98 | 56 | 5.1 × 10⁻²⁸ | 1.4 × 10⁹ |
| 10,906 | 770 | 98 | 3.4 × 10⁻⁴¹ | 1.6 × 10⁸² |

These widths follow from local minimization bounds. The centres of the intervals have not been evaluated numerically.

### Proof map

* Section 2 identifies the marked states, physical action and least periods. Part II distinguishes its motions from two specific families of [Result IX](https://github.com/Dubrzr/three-body-proofs/tree/f164c54a080da9324e95b47043c8e85a886d0136/results/09-dropped-at-rest) by their stop triangles and consecutive equal middle labels. It makes no claim of disjoint period sets, priority for the original existence question or disjointness from every family in that project.
* Section 3 transfers signed terminal momenta through an arbitrary common suffix. The strict Monge inequality orders the difference of two columns of joined periods. Section 4 converts this to separated values in one column. At prescribed packet weight k with k/d tending to an interior proportion p, the largest reflected table class through $\lfloor c\log d\rfloor$ bits has exponent $\min(H(p),1/c)/2$ per d. Here H is binary entropy in natural units. The lower exponent for distinct periods is half the symbolic exponent.
* Section 5 uses a two-bit artificial boundary and a single-site correction when the available binary length is even. For the last row, the uncorrected estimate alone already gives width below $6.6\cdot10^{-37}$. The sharper width uses the actual common binary count table through length eight.
* Theorem 6.1 constructs a Cantor set of limiting **signed differences** at any fixed table depth. For even d and k with k/d tending to any fixed interior proportion, finite sets of nonzero differences converge to it exponentially in Hausdorff distance. At each d the contributing orbits share a common table. These differences are between selected pairs of periods. No adjacency in the spectrum is assumed. Theorem 6.2 relates the exponents to starting shapes and reduced return phases.
* Section 7 proves the finite flight inequalities. The critical paired check is [spectrum.hpp](../flights/spectrum.hpp). The two X points are independent and the Y displacement is shared. Section 8 continues the estimates to nearby positive mass triples. There is no quantitative radius.
* The range supplement proves two weaker lower bounds without the signed comparison between sheets. Its coefficients 17/375 and 7/90 multiply n log 2 in its two-window formulation. The longer window alone has coefficients 17/700 and 7/160. It selects a common count table in each case.

## Reproduction

From this directory use Python 3.9 or later and the C++17 environment specified in [the flight instructions](../flights/README.md).

```sh
shasum -a 256 -c SHA256SUMS
python3 -IB checks.py
python3 -IB ../flights/run.py --controls
python3 -IB ../flights/run.py --alternate --sanitize --controls
tectonic BrakeII.tex
tectonic Ranges.tex
```

[Checks](checks.py) and [sample output](checks.txt) cover rational constants, transfer bounds, 86,870 ordered suffix pairs, 4,032 renaming and shift cases, parity and primitivity, exact graph cofactors through the 128-vertex case, all four finite estimates, and simultaneous count tables in the reserved-path construction. Exact nonlinear and quadratic models test the correction, the sign of the remainder and the limiting-difference proof. For the range supplement the checks cover constants, sample words, and the obstruction to using fixed anchors. They do not execute the full iterative partitions or integrate trajectories.

See the [primary numerical replay](../flights/replay/default.txt) and the [GNU comparison](../flights/replay/gnu-default.txt). The flight source and data manifest is unchanged, with SHA-256 `a78a846c7b8ba4d5d961850a7bf77b95e07ba0637e0760daefb179bc392228ee`. The [alternate run](../flights/replay/alternate.txt) uses nextafter and reverses the generic product convolutions in `mul`. The squared-norm and explicit conjugate-force loops keep their original order. Both profiles share the shooting and interval integration method. The additional physical cross-check in Part I is conditional on existence of the stated shooting zeros.

The computations rely on the platform and arithmetic assumptions in Section 7. The checks are not a formal certification of the software. The manuscript discloses AI contributions. These are research preprints. External mathematical review is pending.
