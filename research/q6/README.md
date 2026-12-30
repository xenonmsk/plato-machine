# The first syzygy and the timing of an infinite word

**Plato machine · Three-body dynamics · 29 December 2026**

A syzygy is an alignment of the three bodies. Write the middle label at each ordinary alignment, including consecutive equal labels.

## One infinite syzygy word with a continuum of frequencies

[Preprint](Escape.pdf) · [LaTeX](Escape.tex) · [Regularized field](escape/Geometry.md) · [Interval method](escape/Enclosures.md)

For equal unit masses, gravity constant one and energy −1, a rectangle of triangles released from rest has the same infinite forward word **12321(12)∞**. Body 3 escapes and the other two remain bound. For each fixed vertical coordinate $B$ in the rectangle, varying $A$ over its full interval $[841/4096,846/4096]$ realizes every limiting frequency in **[1.474, 1.479]** at an interior value of $A$. Frequency is measured in syzygies per unit of physical time. Each such frequency occurs for a continuum of inequivalent launches. For almost every frequency in that interval, its level set contains a twice continuously differentiable arc joining the two horizontal sides. The result persists for sufficiently small perturbations of the masses, with no explicit mass radius asserted.

For each recurring label, the time until its next occurrence approaches the limiting binary period strictly from below for all sufficiently late events. The paper derives the leading correction.

This computer-assisted argument encloses thirteen events on a finite interval. A tidal estimate and angular-momentum bounds prove the remaining infinite sequence. This family contains escaping motions and does not count periodic three-body orbits.

### The relation to Question 6

[Hristov, Hristova, Montgomery and Trettel](https://arxiv.org/html/2612.31057v1#S4) ask whether each nonempty cylinder of finite words has at least two children. For equal masses [Dubiel’s Result XXXVIII](https://github.com/Dubrzr/three-body-proofs/blob/f164c54a080da9324e95b47043c8e85a886d0136/results/38-first-in-first-out/coq/Fin38.v#L2079-L2089) gives the rule **abcb → a** for distinct a, b, c on a collision-free arc through five events and a finite example with prefix 32123. See [§4 of the accompanying paper](https://github.com/Dubrzr/three-body-proofs/blob/f164c54a080da9324e95b47043c8e85a886d0136/results/15-seven-questions/paper/six-questions.tex). The prefix `1232` of our infinite word gives $a=1$, $b=2$, $c=3$, so this rule forces the next label to be 1 at equal masses. We claim no priority for this rule. Our proof constructs global witnesses and studies frequencies within a single infinite word. The verifier does not call the Coq theorem or test a universal exclusion across the shape plane.

## A sharp criterion for the first syzygy

[Preprint](FirstSyzygy.pdf) · [LaTeX](FirstSyzygy.tex)

Take a positive, strictly decreasing C¹ pair coefficient φ shared by all three bodies. Each term of the acceleration is the attracting mass times φ of the distance times the displacement vector. Every noncollinear scalene release has an ordinary first syzygy precisely when the masses are equal and

$$
\int_0^1 \frac{ds}{s^2\sqrt{1+V(s)}}=\infty,
\qquad V(s)=\int_s^1 u\phi(u)\,du.
$$

In this regime the strict ordering of all sides persists through the event. The proof treats unequal masses and stronger singularities separately. It builds on [Link, Osburg, Scholz and Quaschner, §5](https://arxiv.org/html/2611.41774v1#S5) and needs no numerical input.

## Reproduce the finite checks

From this directory use Python 3.9 or later and a C++17 compiler. The proof requires IEEE binary64, round to nearest, gradual underflow and correctly rounded elementary operations and square root. Clang is preferred. The environment variable CXX can name another compatible compiler executable.

```sh
python3 -IB escape/verify.py
```

The driver verifies local source hashes, checks polynomial identities and exact rational bounds, and compiles in a temporary directory. Each of two meshes covers forty closed rectangles and the two full vertical faces. The driver reads newly computed endpoints in hexadecimal, checks every bound and reconstructs the dyadic tiling. It must reject four damaged transcripts per mesh.

The sample run used 26,908 steps of size 1/16 and 17,946 steps of size 3/32 in scaled regular time. Both use the same integrator. [Console output](escape/check.txt) · [First mesh](escape/steps642.txt) · [Second mesh](escape/steps428.txt). These examples are outputs only. Treat any failure as unresolved. No formal verification of the floating-point implementation is claimed.

Build the PDFs with `tectonic Escape.tex` and `tectonic FirstSyzygy.tex`. Each source contains a full article.

## Review status

These are research preprints under the project name Plato machine. OpenAI Codex assisted with mathematical analysis, code, verification runs and writing. Independent scientific review is pending. Neither paper claims global priority.
