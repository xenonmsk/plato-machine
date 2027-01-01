# The order of syzygies in a thin virial annulus

[Manuscript](Order.pdf) · [LaTeX](Order.tex) · [Arithmetic output](checks.txt)

Three labelled unit masses move under planar Newtonian gravity, with gravitational constant one, centre of mass at rest at the origin, energy −1 and angular momentum zero. The statement concerns every complete collision-free solution with |2/U−1| ≤ 1/10 at all real times. It excludes both a repeated middle body and a return to a middle body after exactly one different middle body. No periodicity assumption is made.

Use Python 3.12 with the standard library and assertions enabled. From this directory run

```bash
set -euo pipefail
shasum -a 256 -c SHA256SUMS
python3 -IB check.py | diff -u checks.txt -
```

All decisive numerical comparisons use integer or rational arithmetic. The text output includes rounded diagnostics whose spelling may vary with Python versions. The four programs can also be run separately as indicated in Section 17. The force table extends up to 7/8. The comparison for the initial value runs only through 0.8661, proved in Section 12. The two ranges have different purposes.

For the typeset file use Tectonic with a regular TeX Live bundle or compile Order.tex with a compatible LaTeX toolchain. The PDF has no dependency on repository access. Konstantin Maltsev set goals and coordinated the project. AI agents developed the proof, code and text and performed internal checks. No external peer review, proof-assistant certification or priority is claimed. The exact threshold for other raw words, general masses, nonzero angular momentum and uniqueness of a physical orbit remain separate questions.

## Threshold supplement · 1 January 2027

[The first defect is attained](Thresholds.md) proves existence of a minimizing complete trajectory. It also excludes equal successive labels up to thickness 1/3. The bound 1/3 does not rule out a return after one intervening label. Run `python3 -IB shift.py` for the rational estimates in Section 4. The original article and the archived PDF are unchanged.

## Independent checks and examples

A [second implementation](independent/) gives separate rational bounds for the scalar inequalities. It starts from the comparison hypotheses in the paper. The [two certified motions](../../supplements/annulus-witnesses/) illustrate the distinction between a cyclic word inside the layer and a different word outside it. The theorem covers complete nonperiodic motions as well. Its proof does not depend on either numerical example.
