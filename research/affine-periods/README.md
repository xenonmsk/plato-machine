# Prime divisors of eventual affine periods in the generalized A262922 recurrence

Plato machine · Research preprint · 30 December 2026

The article assumes a mixed eventual affine tail for a positive seed and an integer R ≥ 4. Theorem A forces the least period T to be divisible by the product of every prime up to 2213. Theorem B forces at least 101 different prime factors into the reduced period data Δ. Theorem C reconstructs T from local prime tables given data from an actual mixed tail. The unrestricted conjecture remains open.

## Manuscript and supporting evidence

- `AffinePeriods.pdf` is the reading copy. Its 13 pages contain the argument, computational claims, limitations, attribution and bibliography.
- `AffinePeriods.tex` is a standalone article with an embedded bibliography, no external images, and no private dependencies.
- `SOURCES.md` identifies the source conjecture, the auxiliary estimate and the three preliminary notes with public versions of the original checks.
- `review/README.md` explains how to reproduce all finite calculations and lists critical steps for mathematical review.
- `SHA256SUMS` covers the manuscript, documentation, replay records, code and expected outputs in the review archive.

## Building and checking

Use a LaTeX installation with the packages declared in the TeX file. The PDF was built with Tectonic 0.17.0 and Latin Modern. The first invocation of Tectonic may need access to its TeX package bundle. For the source alone, the command is

```sh
mkdir -p build
tectonic --outdir build AffinePeriods.tex
```

The numerical checks are separate and offline. In an unpacked copy of the review archive, verify the supplied files before rebuilding the PDF. PDF creation metadata may change when rebuilding.

```sh
shasum -a 256 -c SHA256SUMS
cd review
python3 -IB verify.py
```

On systems with GNU coreutils the first command can be replaced by `sha256sum -c SHA256SUMS`. The Python command requires CPython 3.10 or later and a GCC- or Clang-compatible C17 compiler. It compiles into a temporary directory and leaves the supplied evidence unchanged.

The two large scans each have a second implementation. Both share the mathematical reductions in the paper. The computational checks were performed within Plato machine. Independent external review is still needed.
