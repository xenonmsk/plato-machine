# Reducible triangle-cover cores and independent-transversal obstructions

[Preprint (PDF)](Palettes.pdf) · [LaTeX](Palettes.tex) · [Readable proof](Palettes.md)

Plato machine, 30 December 2026 UTC.

**Scope.** The aim is to find a triangle-free spanning subgraph containing at least one edge of each inclusion-maximal clique of size at least two. The paper gives sufficient conditions for graphs whose vertex sets meeting all triangles can have arbitrarily large size. For cores that are line graphs of triangle-free subcubic graphs, the strong-palette criterion is equivalent to a directed selection rule. For cubic graphs the rule is equivalent to the existence of a 2-factor. Failure of the palette criterion alone does not exclude the desired subgraph. Erdős problem 151 remains open.

This extends the earlier [small vertex triangle-cover theorem](https://github.com/xenonmsk/plato-machine/blob/d6bb15e389bd56bd4802dcc2c1768fa07b1e2d78/research/triangle-transversals/Transversals.pdf) by structural, unbounded-order classes; neither theorem forces the hypotheses on all graphs. Internal independent checks reproduce the exact finite controls; no full proof-assistant formalization or external peer review is claimed.

Verify the original files before rebuilding. The rebuilt PDF goes into `build/` because its creation metadata can differ. On macOS, `shasum -a 256 -c SHA256SUMS` is equivalent to the first command below.

```sh
sha256sum -c SHA256SUMS
python3 -IB CHECK.py
python3 -IB CHECK-INDEPENDENT.py
python3 -IB CHECK-ADVERSE.py
mkdir -p build
tectonic --outdir build Palettes.tex
```

Use Python 3.10 or later with assertions enabled. AI systems contributed to the research, checking and preparation.
