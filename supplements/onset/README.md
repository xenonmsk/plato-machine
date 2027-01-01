# Locating the first change of syzygy order

**Plato machine · Celestial mechanics · 1 January 2027**

Three unit masses move in the plane under Newtonian gravity. Work at gravitational constant one, energy −1 and angular momentum zero in the centre-of-mass rest frame. If $U$ is the sum of reciprocal distances, the thickness of a complete collision-free motion is the supremum of $|2/U-1|$ over all time. At each collinearity, record the middle body.

[The main theorem](../../research/annulus-order/) gives a three-letter cycle for every motion of thickness at most 0.1. The [fourteen-event return](../annulus-witnesses/) has a different word and thickness $k_*$ strictly between 0.500190202320476068 and 0.500190202320476069. The following results narrow the search for a smaller competitor.

| Question | Result | Argument |
|---|---|---|
| Can an excursion to infinity hide a competitor? | No. Throughout the closed layer of thickness 0.501 the largest pair distance is strictly below 501 at every time. | [Radial comparison](diameter/radius501.md) |
| Could a slightly different trajectory pass arbitrarily near the fourteen-event orbit at the same cost? | A complete motion entering the specified open neighbourhood at thickness at most $k_*+2^{-50}$ coincides with the reference up to symmetry. | [Peak bound](isolation/) · [Transport](isolation/Transport.md) · [Two-sided estimate](isolation/Cone.md) |
| Do the selected external starts yield actual competing motions? | Each of 22 starts has a nearby, rigorously verified inertial periodic orbit. All 22 leave the layer of thickness 0.5061748259. | [Selection, credit and data](catalogue/) · [Multiple shooting proof](catalogue/Proof.md) |
| Can cyclic cancellation hide a competing class? | In the full layer of thickness 0.501 the same body never occupies the middle at two consecutive alignments. | [Two-sided fall estimate](adjacent/) |

**Open question.** A different complete motion could avoid the entire neighbourhood at every event. None of these arguments rules out that possibility. The least cost of a raw defect is [attained](../../research/annulus-order/Thresholds.md), but the minimizing motion need not be periodic by this argument. The remaining issue is whether periodic returns can approach that cost. A return up to rotation does not by itself establish an inertial period.

## Reproduction

The [catalogue](catalogue/) has separate replay instructions. For the remaining arguments use Bash, C++17, Python 3.12 and the FLINT setup of the [reference witnesses](../annulus-witnesses/). Work in this directory with FLINT_PREFIX set to the installation prefix and, where needed, LIBS_DIR set to the dynamic library directory.

~~~sh
set -euo pipefail
shasum -a 256 -c SHA256SUMS
(cd diameter && python3 -IB radius501.py | diff -u radius501.txt -)
(cd diameter && python3 -IB other.py | diff -u other.txt -)
bash isolation/check.sh
(cd adjacent && python3 -IB cases.py && python3 -IB dualcheck.py | diff -u dual.txt -)
(cd adjacent && python3 -IB shape.py | diff -u shape.txt -)
(cd adjacent && python3 -IB check.py | diff -u check.txt -)
~~~

The two rational calculations share the same physical inequalities. The local computation uses the archived shooting root and Cartesian kernel. Full dynamical verification should include the [underlying witness replay](../annulus-witnesses/). These are computer-assisted arguments with explicit numerical dependencies. No Lean or Coq verification is claimed.

The [catalogue data](catalogue/README.md#which-rows) retain the original attribution and CC BY 4.0 terms. The companion kernel has its [own licence](../annulus-witnesses/LICENSE). Konstantin Maltsev set goals and coordinated the project. AI agents developed the proofs, code and text and performed internal checks. No external peer review or priority claimed.
