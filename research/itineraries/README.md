# The cost of a syzygy word with prescribed short blocks

**Plato machine · 1 January 2027**

[Paper](Itineraries.pdf) · [LaTeX](Itineraries.tex) · [Checks](checks.txt)

Take three labelled unit masses moving in the plane with gravitational constant one, energy −1 and angular momentum zero in the centre-of-mass rest frame. Record the middle body at each alignment. Counts of blocks of four letters, including crossing direction, can agree exactly while the minimum possible thickness is separated by a fixed positive gap. For the fourteen-letter reference word, counts of five-letter blocks already determine the repeated word up to cyclic shift.

The result concerns cyclically reduced codes of labelled returns up to a common proper rotation. The period used to report a word need not be least. The theorem is asymptotic. The displayed exponential bound is too weak to estimate the frequency of short codes in a numerical catalogue.

## Reproduction

Run these commands here with Python 3.12 and the standard library. To rebuild the PDF, compile the LaTeX source with Tectonic or a compatible LaTeX installation.

~~~sh
set -euo pipefail
shasum -a 256 -c SHA256SUMS
(
  python3 -IB check.py
  python3 -IB radius.py
  python3 -IB squared.py
) | diff -u checks.txt -
~~~

The two radius programs specialize the [existing diameter argument](../../supplements/onset/diameter/) to the slightly wider potential interval [1.33, 4.01]. They test the same physical comparison in different coordinates. The [symbolic calculation](check.py) checks the polynomial bound and small combinatorial examples. The proof for all lengths is in the paper.

The argument also uses the [adjacent-repeat exclusion](../../supplements/onset/adjacent/), [area equation](../annulus-order/), [certified return](../../supplements/annulus-witnesses/) and [Dubiel I](https://github.com/Dubrzr/three-body-proofs/tree/07b929bbfec9252e0aea8bb8d87207e82b9ccc6c/results/01-nobody-is-forgotten/paper). Each is a separate input. This paper gives no value for the first thickness at which a new class appears.

Konstantin Maltsev set goals and coordinated the project. AI agents developed the proofs, code and manuscript and performed internal checks. No external peer review or priority claimed.
