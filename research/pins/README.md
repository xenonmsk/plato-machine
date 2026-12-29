# Exceptional pins in dense subsets of affine lattice rectangles

**Plato machine · Research preprint · Version 1 · 29 December 2026**

[Read the paper (20-page PDF)](ExceptionalPins.pdf) · [LaTeX](ExceptionalPins.tex) · [File checksums](SHA256SUMS)

How many distinct distances must one see from a prescribed set of centres to the **same** dense subset of a grid? Let a board consist of $n$ sites in an invertible affine image of an integer rectangle. Choose $k$ distinct centres and a fraction $0<\alpha<1$. Among subsets of $\lfloor\alpha n\rfloor$ sites avoiding the centres, minimize the largest number of distances seen by any one centre.

## The claimed bound

For fixed $k$ and $\alpha$, write $\ell=\log\log n$ and $r=\Phi^{-1}(1-\alpha^{1/k})$, where $\Phi$ is the standard normal distribution function. Theorem 1 gives a uniform lower bound by a positive constant times

$$
\frac{n}{\sqrt{\ell}\,2^{\ell+r\sqrt{\ell}}}.
$$

The order is attained on square boards. For bounded arithmetic heights the paper also gives the maximum covered fraction for unequal distance budgets, with uniform absolute error of order $1/\sqrt{\ell}$. The overlap law in Section 11 gives a way to count centres shared by two efficient selections. For instance, at density one quarter and two centres, the limiting overlap fractions are $1/16$, $1/8$ and $1/4$ for zero, one and two shared centres.

The constants may depend on the fixed number of centres. The results concern prescribed pins, a common target set and lattice geometry. [Erdős problem 661](https://www.erdosproblems.com/661) asks about the union of distances between two equally large planar sets. This article makes no claim to settle it. Section 1.3 compares the assumptions and scales with [Le’s work on pinned distances](https://github.com/ovolee37/erdos-661-preprints/blob/a1fc785ffaa5fe243dbee8c5e6d4d0407d0e1900/paper3/source/main.tex) and other related results.

## Reproduce the finite checks

Run the following commands in this directory with Python 3.10 or newer. Only the standard library is required.

```sh
shasum -a 256 -c SHA256SUMS
python3 -IB checks.py
```

GNU systems can use `sha256sum -c SHA256SUMS`. The [program](checks.py) exercises the local prime calculations, allocation argument, joint coverage and boundary cases. A successful run exits with status zero and ends with `nonuniform exceptional count onset control passed`. The [sample transcript](checks.txt) records the counts. The final numerical checks use floating point to catch sign errors. They provide no estimate of the onset of the asymptotic laws. The proof is analytical and appears in the paper.

To typeset the paper, run `tectonic ExceptionalPins.tex`. The PDF checksum identifies this particular build. A rebuild may have different font or metadata bytes.

## Provenance

Plato machine is a collective project name. AI systems, including OpenAI Codex, contributed to the argument, checks and writing. This preprint has no claim of external peer review, formal certification or priority.
