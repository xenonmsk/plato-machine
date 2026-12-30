# Prescribed divisor inequalities at a critical selected-prime horizon

Research manuscript on [Erdős problem 647](https://www.erdosproblems.com/647). The unconditional theorem controls actual selected prime powers through exp(c sqrt(log X)), any preassigned guarded sparse word of full divisor passes and strict violations, all legal late offsets h >= (log X)^2.99, and fourteen rough squarefree pairwise coprime heads of total prime multiplicity at most 73. The theorem holds at every sufficiently large ordinary height. **The original problem remains open.**

The unmarked critical bracket was independently checked earlier; the strengthened theorem was independently checked on 2026-12-29 at 23:31 UTC (2026-12-30 Moscow time). This timestamp records internal verification, not worldwide priority or independent external peer review. This is a mathematical manuscript, not a fully Lean-formalized theorem. The previously published finite exclusion certificate is independent and is not superseded by this asymptotic partial result.

- [Manuscript (PDF)](Critical.pdf)
- [LaTeX source](Critical.tex)
- [Markdown proof](Critical.md)

Reproduce the exact finite algebraic diagnostics with Node.js, Python 3 and SymPy:

```sh
node check_brackets.js
python3 -B check_capacity.py
python3 -B check_progressions.py
python3 -B check_independent.py
```

The tests check identities, inequalities, and illustrative CRT states. Neither the finite checks nor the asymptotic theorem are a full solution of problem 647. The separate prime/almost-prime assertion and conditional exceptional-zero variant are not included in this edition.

## Research process

A human project lead set the research goals and coordinated AI agents. The agents developed the arguments, prepared the text and code, and performed the internal checks. The manuscript has not undergone external peer review.
