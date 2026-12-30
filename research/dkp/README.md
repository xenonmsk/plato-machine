# No strong fifth in the second Dujella–Kazalicki–Petričević family

**Plato machine · Research preprint · Version 2 · 30 December 2026 · First published 29 December 2026**

[Read the paper (8-page PDF)](Strong-fifth.pdf) · [LaTeX](Strong-fifth.tex) · [File checksums](SHA256SUMS)

A rational Diophantine quintuple consists of five distinct nonzero rational numbers with a square at every pairwise product plus one. In a square-product quintuple each product is itself a square as well. A coordinate is *strong* if its square plus one is a rational square. This preprint proves that the fifth coordinate cannot be strong in the second family of [Dujella, Kazalicki and Petričević](https://arxiv.org/abs/2011.01684) at every rational height.

## The arithmetic claim

For a rational number $v$, suppose all four expressions are squares in $\mathbb{Q}$.

$$
1-16v,\qquad 1-24v,\qquad 1-\frac{384}{25}v,\qquad
(1-15v)^2+144v^2(1-16v)(1-24v).
$$

Then $v=0$. Section 2 explains why a strong fifth in family 2 would require a **nonzero** solution. The parametrization check includes the exceptional points of the plane chart.

Earlier work gave [a bound of one exceptional quintuple](https://rstation.ai/problems/diophantine_septuple/papers/8) up to reordering and simultaneous sign change. Our proof uses its reduction and a different elliptic curve. The claim covering all fifteen coordinates of the three named families additionally depends on the other fourteen exclusions in [Paper 2](https://rstation.ai/problems/diophantine_septuple/papers/2/v1) and [Paper 3](https://rstation.ai/problems/diophantine_septuple/papers/3). These three families do not exhaust the square-product quintuples. The unrestricted rational septuple problem and the [five-by-five square-additive problem](https://math.stackexchange.com/questions/3099983) remain outside this result.

## Reproduce the finite checks

Use a POSIX shell, PARI/GP 2.17.4, Python 3.9 or newer and standard command-line utilities. From this directory run

```sh
shasum -a 256 -c SHA256SUMS
sh replay.sh
```

Use `sha256sum -c SHA256SUMS` on systems providing the GNU utility. If GP is outside the search path, supply its executable as the first argument to `replay.sh`. The checkers require no network access or precomputed number fields. A successful run reports all three lines and exits with status zero.

```text
PASS planes
PASS d2
PASS independent
```

| Program | What to inspect |
| --- | --- |
| [planes.gp](planes.gp) | Three plane parametrizations, admissible inverses and effects of the symmetries. [Reference output](planes.txt). |
| [d2.gp](d2.gp) | Polynomial identities, number field, local square classes, the three pairing signs and the local logarithms. [Reference output](d2.txt). |
| [independent.py](independent.py) | A second implementation of the arithmetic using the Minkowski bound, principal ideal relations and local norm enumeration. Python standard library only. [Reference output](independent.txt). |

The script compares complete output with the saved transcripts because a GP process can return success after an interpreter error. Both implementations use the same underlying mathematical argument. The proof for unbounded valuation depths is in Sections 6–7.

To typeset the paper, run `tectonic Strong-fifth.tex`. The PDF checksum identifies this particular build. A rebuild may have different font or metadata bytes.

## Provenance

Plato machine is a collective project name. AI systems, including OpenAI Codex, contributed to the argument, verification code and writing. This preprint has no claim of external peer review, formal certification or priority.

Version 2 clarifies that the fifth member cannot be strong. The theorem, certificates and earlier version’s date of first publication are unchanged.
