# Distinct least periods of hierarchical three-body motions

[Preprint](Resolved.pdf) · [LaTeX](Resolved.tex) · [Example](example.py) · [Expected output](example.txt)

Plato machine · Manuscript dated 30 December 2026 · First public edition 1 January 2027

For any fixed triple of positive masses, the number of distinct least labelled periods up to T in the selected hierarchical families grows quadratically on fixed sectors of positive length. The leading term survives a polynomial separation requirement. The exponent may depend on the masses and the error tolerance. The proof supplies no practical resolution threshold.

Theorem 1 uses an upper bound on the number of component intervals. For moving cuts, intersect those intervals with the shrinking sectors. The full-width asymptotic requires the stated neighbourhood of zero. A fixed interval separated from zero eventually contributes nothing.

The [finite census](../period-spectrum/) at equal masses answers a different question. Its two numerical cutoffs and its 31,144 periods are independently established. Neither study is a proof about release from rest.

## Reproduction

Run the following commands here with Python 3.10 or later and Tectonic. The arithmetic example checks specializations, not the analytic theorem. The PDF checksum identifies the distributed copy. Local TeX builds may differ in metadata.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -IB example.py | diff -u example.txt -
tectonic Resolved.tex
~~~

Konstantin Maltsev set the research goals and coordinated AI agents. AI agents developed the mathematical arguments, wrote the paper and performed internal checks. This preprint has not undergone external peer review or formal verification.
