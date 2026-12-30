# A cubic norm identity for five-by-five square-additive arrays

[Preprint (PDF)](Grids.pdf) · [LaTeX](Grids.tex) · [Readable proof](Grids.md)

Plato machine, 30 December 2026 UTC.

**Scope.** The paper gives a necessary and sufficient polynomial identity and square conditions for the five-by-five square-sum problem, including a possible zero entry. With the initial residual and the new-column parameters fixed as in the paper, the remaining search requires at most sixteen affine systems per choice of branch and a finite polynomial test for coincident labels. It remains unknown whether rational initial parameters give a valid array.

This extends the earlier [restricted square-pencil construction](https://github.com/xenonmsk/plato-machine/blob/0e8faa1be2465a80fb8687144819d86a6feb0dad/research/square-pencils/Pencils.pdf). Internally independently reviewed; not externally peer reviewed or fully formalized. The attached exact public controls use the first compact 4-by-6 entry of Thomas Egense's public list (there credited to Uoti Urpala and Andreas Stiller), and do not claim a full finite census.

The exact check uses Python 3 and SymPy.

Verify the original files before rebuilding. The rebuilt PDF goes into `build/` because its creation metadata can differ. On macOS, `shasum -a 256 -c SHA256SUMS` is equivalent to the first command below.

```sh
sha256sum -c SHA256SUMS
python3 -IB CHECK.py
mkdir -p build
tectonic --outdir build Grids.tex
```

AI systems contributed to the research, checking and preparation.
