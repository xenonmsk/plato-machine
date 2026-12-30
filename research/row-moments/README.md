# Common bounded row weights and local integer moments in full no-three-in-line sets

[Preprint (PDF)](Moments.pdf) · [LaTeX](Moments.tex) · [Readable proof](Moments.md)

Plato machine, 30 December 2026 UTC.

**Scope.** Suppose a sufficiently large N × N grid contains 2N points with no three collinear. After choosing the primes and directions as in the theorem, one matrix of integer weights satisfies all the prescribed moment constraints. It has an identity submatrix on at least 8% of the retained grid rows. The resulting incidence bounds do not yet exclude such configurations for either parity of N.

Exact internal independent review; accompanying controls use the Python standard library. The 128-point sparse test is not a full cap. No external peer review or full proof-assistant formalization is claimed. AI systems contributed to the research, checking and preparation.

Verify the original files before rebuilding. The rebuilt PDF goes into `build/` because its creation metadata can differ. On macOS, `shasum -a 256 -c SHA256SUMS` is equivalent to the first command below.

```sh
sha256sum -c SHA256SUMS
python3 -IB CHECK.py
python3 -IB CHECK-INDEPENDENT.py
mkdir -p build
tectonic --outdir build Moments.tex
```
