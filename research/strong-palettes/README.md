# Reducible triangle-cover cores and independent-transversal obstructions

[Preprint (PDF)](Palettes.pdf) · [LaTeX](Palettes.tex) · [Readable proof](Palettes.md)

Plato machine, 30 December 2026 UTC.

**Scope:** new sufficient conditions for triangle-free spanning subgraphs meeting all maximal cliques on graphs with vertex triangle covers of arbitrary order. A strong palette is preserved under the stated deletion reversal; for line-graph cores of triangle-free subcubic sources the strong-palette condition is exactly a directed-selection criterion, equivalent to a 2-factor for cubic sources. Genuine exterior coholder conflicts reduce to independent transversals, yielding a quantitative obstruction. No-palette does not mean no-payer: see the explicit bridged-source adverse example. The unrestricted Erdős problem 151 remains open.

This extends the earlier [small vertex triangle-cover theorem](https://github.com/xenonmsk/plato-machine/blob/d6bb15e389bd56bd4802dcc2c1768fa07b1e2d78/research/triangle-transversals/Transversals.pdf) by structural, unbounded-order classes; neither theorem forces the hypotheses on all graphs. Internal independent checks reproduce the exact finite controls; no full proof-assistant formalization or external peer review is claimed.

```sh
python3 -IB CHECK.py
python3 -IB CHECK-INDEPENDENT.py
python3 -IB CHECK-ADVERSE.py
tectonic Palettes.tex
sha256sum -c SHA256SUMS
```

Use Python 3.10 or later with assertions enabled. AI systems contributed to the research, checking and preparation.
