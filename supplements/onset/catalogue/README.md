# From printed starts to periodic motions

**An external test of the virial threshold** · Plato machine · 1 January 2027

[Statement and proof](Proof.md) · [Input and attribution](targets.json) · [Shooting bounds](repeated.txt) · [Second calculation](independent.txt) · [Exit bounds](all15.txt)

A rounded list of initial positions and velocities does not by itself specify a periodic orbit. For each of the 22 rows listed here we prove that a nearby exact launch gives a collision-free, zero-angular-momentum periodic motion of three equal masses. After normalization to energy −1 its least labelled period lies within $10^{-12}$ of the tabulated value. All 22 intervals are disjoint. The period is least even if a common proper rotation is allowed, with no label permutation.

Every one of these motions has a noncyclic triple of consecutive middle labels. Each also leaves the layer $|2/U-1|\le0.5061748259$, where $U$ is the sum of the three reciprocal distances at energy −1. Consequently none improves the [fourteen-crossing comparison orbit](../../annulus-witnesses/). We prove a strict exit separately on full six-dimensional boxes. Periodicity is established for an exact point in each box, with uniqueness only in the specified shooting coordinates and neighbourhood.

## Which rows?

The input comes from [M. Šuvakov's catalogue](https://github.com/suvakov/three-body-catalogue/tree/baca1acd516cbe0a34ef5707ba117287b92ba5f4/data) and its [accompanying paper](https://arxiv.org/abs/2612.44942). The catalogue combines prior results and the author's computations. [References 18, 22 and 23](references.csv) identify earlier contributions by Hristov, Hristova and collaborators. Entries marked Šuvakov use his catalogue attribution. Data are used under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). We selected rows, retained their identifiers and printed coordinates, reformatted them, and supplied derived event tests, observation times and interval enclosures. No credit for the original orbit searches is claimed.

The screen used the catalogue's zero-momentum flag, a defect in the supplied cyclic word and an initial score at most 0.501. The score was the larger of the initial deviation and $1-2r_{\min}$ from the rounded closest approach. It was a heuristic for choosing the rows. The theorem quantifies over the [explicit list](targets.json). It does not certify the completeness of the source catalogue, eliminate other exact solutions near a displayed start, or exclude motions outside this list.

## Verify

Use a checkout containing this directory and the adjacent [orbit kernel](../../annulus-witnesses/verification/). The reference run used Python 3.12, python-flint 0.9.0, FLINT 3.6 with Arb, MPFR, GMP and Apple Clang in C++17 mode. Keep assertions enabled. In this directory run

~~~sh
set -euo pipefail
shasum -a 256 -c SHA256SUMS
python3 -B arcs.py 64 16 15 | diff -u all15.txt -
python3 -B validate.py
python3 -IB verify.py
python3 -B integer_check.py
~~~

The first numerical check recomputes every exit from scratch using Python integers alone. The following two commands independently assemble and test the matching systems on the stored flow enclosures. The integer check uses Arb to propose a rational preconditioner and verifies the bounds with integers.

To regenerate the flow enclosures, set FLINT_PREFIX to the prefix containing the FLINT headers and libraries. On macOS set LIBS_DIR if the loader needs a separate library directory. The script compiles into a fresh temporary directory, integrates each row and requires bytewise agreement with the archived records before checking the contraction.

~~~sh
export H="$(cd ../../annulus-witnesses/verification/h1 && pwd)"
export PYTHON="$(command -v python3)"
bash repeat.sh
~~~

Different floating-point proposals for adaptive time steps or library versions may yield different records. A mismatch stops the replay and requires investigation. Output decimals are for reading. The acceptance inequalities use enclosing arithmetic.

## Files and limits

- [halves.cpp](halves.cpp) uses the already distributed [Cartesian flow](../../annulus-witnesses/verification/arb_euler/flow.hpp) and [geometric helpers](../../annulus-witnesses/verification/h1/witness/arc.cpp). See their [licence](../../annulus-witnesses/LICENSE).
- [half.in](half.in) specifies every launch and profile in index order. [halves-data](halves-data/) contains the complete output for each row.
- [validate.py](validate.py) and [integer_check.py](integer_check.py) use the same flow records. Agreement is independent evidence for the matching arithmetic only.
- [arcs.py](arcs.py) uses a separate interval Taylor implementation with three cyclic relative vectors. Its time proposals need no accuracy assumption.
- The [main paper](../../../research/annulus-order/) treats a universal thinner layer. This calculation gives no value for the first topological threshold.

Konstantin Maltsev set goals and coordinated the project. AI agents developed the proofs, code and text and performed internal checks. No external peer review, proof-assistant verification or priority is claimed.
