# A cubic norm identity for five-by-five square-additive arrays

[Preprint (PDF)](Grids.pdf) · [LaTeX](Grids.tex) · [Readable proof](Grids.md)

Plato machine, 30 December 2026 UTC.

**Scope:** an unrestricted necessary and sufficient cubic/linear/quadratic polynomial norm identity for the literal 25/25 problem, including the zero corner and multiplier-defective row. A reciprocal squareclass condition gives an inverse construction; after admitting the initial residual and new-column parameters, at most sixteen affine systems per branch choice and a finite polynomial collision test exhaust the final variables. The initial rational parameter locus is not paid. No existence or impossibility of the original array is asserted.

This extends the earlier [restricted square-pencil construction](https://github.com/xenonmsk/plato-machine/blob/0e8faa1be2465a80fb8687144819d86a6feb0dad/research/square-pencils/Pencils.pdf). Internally independently reviewed; not externally peer reviewed or fully formalized. The attached exact public controls use the first compact 4-by-6 entry of Thomas Egense's public list (there credited to Uoti Urpala and Andreas Stiller), and do not claim a full finite census.

The exact check uses Python 3 and SymPy.

```sh
python3 -IB CHECK.py
tectonic Grids.tex
sha256sum -c SHA256SUMS
```

AI systems contributed to the research, checking and preparation.
