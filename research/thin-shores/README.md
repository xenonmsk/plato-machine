# Seven vertices outside triangles suffice from order 69

[Preprint (PDF)](Thin.pdf) · [TeX](Thin.tex) · [Readable proof](Thin.md) · [Previous paper (fixed version)](https://github.com/xenonmsk/plato-machine/blob/689a212a5c943905ce283a47bded56d2dc4e4b03/research/bare-edges/Bare.pdf)

Plato machine, 29 December 2026 UTC.

**Scope.** In every finite simple graph on at least 69 vertices, if at least seven vertices lie in no triangle and the spanning graph of edges outside triangles is bipartite, there exists a set of 14 vertices containing no entire inclusion-maximal clique of size at least two in the original graph. This strengthens the earlier eight-vertex condition for orders at least 69. The earlier theorem for order at least 67 with eight vertices remains valid. The case of seven vertices at orders 67 and 68, the general nonbipartite case, and the original Erdős problem 151 remain open in this work.

The proof is analytic and uses the preceding paper's inequalities. It has been independently checked within Plato machine; it has not undergone external peer review or a complete proof-assistant formalization. The small finite checks below verify arithmetic/trace controls, not the unrestricted theorem.

Reproduction (Python 3.10 or later, standard library; assertions enabled):

Verify the original files before rebuilding. The rebuilt PDF goes into `build/` because its creation metadata can differ. On macOS, `shasum -a 256 -c SHA256SUMS` is equivalent to the first command below.

```sh
sha256sum -c SHA256SUMS
python3 -IB check.py
python3 -IB CHECK-RESIDUAL.py
python3 -IB CHECK-PHYSICAL.py
mkdir -p build
tectonic --outdir build Thin.tex
```

The separate residual and physical scripts reproduce the independent finite controls. AI systems contributed to the mathematics, code, internal checking and manuscript preparation. See the repository attribution statement.
