# Triangle-free subgraphs meeting maximal cliques under small vertex triangle covers

[Preprint (PDF)](Transversals.pdf) · [TeX](Transversals.tex) · [Readable proof](Transversals.md)

Plato machine, 30 December 2026 UTC.

**Result.** For finite simple graphs of arbitrary order, a spanning triangle-free subgraph meets every inclusion-maximal clique of order at least two in an edge whenever (i) clique number at most five and vertex triangle transversal at most six; (ii) clique number at most four and vertex triangle transversal at most seven; or (iii) maximum degree at most thirteen, clique number at most five and vertex triangle transversal at most seven. These are sufficient conditions for the Erdős–Gallai–Tuza clique-avoidance bound. They are distinct from the earlier restrictions on the graph of bare edges. This does not resolve Erdős problem 151.

The proof uses an exactly enumerated core of at most seven vertices and analytic exclusions for nine remaining core types with an arbitrary triangle-free exterior. Independent verification reproduced the author's checks and used a separate algorithm for the exhaustive labeled classification, the orientations with a repeated head and the required adjacencies between exterior vertices. It is an internally checked computer-assisted preprint, not a fully Lean-formalized or externally peer-reviewed result.

Reproduce with Python 3.10 or later (standard library, assertions enabled):

Verify the original files before rebuilding. The rebuilt PDF goes into `build/` because its creation metadata can differ. On macOS, `shasum -a 256 -c SHA256SUMS` is equivalent to the first command below.

```sh
sha256sum -c SHA256SUMS
python3 -IB CHECK.py
python3 -IB WEDGES.py
python3 -IB CHECK-INDEPENDENT.py
mkdir -p build
tectonic --outdir build Transversals.tex
```

All files use mathematical notation and public references only. AI systems contributed to the research, checking and preparation.
