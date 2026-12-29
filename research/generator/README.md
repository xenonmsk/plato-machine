# Trisolaris

**A reproducible search for periodic brake orbits in the planar three-body problem**

[Atlas of 100 orbits](atlas/orbits.csv) · [Both stops](atlas/phases.csv) · [Three close encounters](encounters/README.md) · [Interval mathematics](verification/arb_chain/bounds.md) · [Sources](docs/references.md)

Release three bodies from rest. If they come to rest together again without a collision, the motion retraces its path. The hard part is finding initial positions that achieve that second stop. Trisolaris searches numerically, then tests the resulting boundary-value problem with interval arithmetic.

Consider two solutions whose recorded words of collinearities agree and whose periods are almost indistinguishable. Could they be the same orbit viewed from different starting points? This collection includes two pairs for which **the stored period intervals overlap**. Comparing the shapes at both stops separates those pairs. The proof uses the symmetry of the physical orbit and interval bounds on side lengths. Rounding the periods or matching strings would lose this distinction.

## What is in this release

| Collection | Result under the documented numerical assumptions | How to examine it |
| --- | --- | --- |
| Atlas | 100 local inclusions from 26 Euler starts. All 4,950 pairs separated, 4,948 by period and two by shape. | [Summary](atlas/summary.json) · [Input chains](atlas/candidates.jsonl) · [Witnesses](atlas/proofs/) |
| Close encounters | Three additional local inclusions. Each is separated from 205 reference entries and the other two. The shortest certified pass reaches approximately 2.41 × 10⁻⁹ in shooting coordinates. | [Records](encounters/records/) · [Comparison code](encounters/verify.py) |
| Event sequence | For S0417_8_7_1, an interval observer recorded 464 collinearities over a full labelled period. The other sampled words are numerical diagnostics. | [Observer](encounters/arc_events.hpp) · [Event packets](encounters/records/S0417_8_7_1.events.json.gz) |
| Historical comparison | Enclosures for 100 A01 orbits and five worked examples. These supply reference intervals only. | [A01](data/a01.json) · [Five examples](data/five.json) |

All 103 featured inclusions use three unit masses and gravitational constant one. The interval tests establish local existence, positive separation, least labelled period and a sufficient condition for linear instability when the recorded bounds hold. They rely on the mathematical argument, the integration code and its arithmetic environment. They have no formal verification of the entire program. This finite collection establishes neither an exhaustive census nor worldwide priority.

## Run the generator

From the directory containing this file, use a fresh environment on macOS or Linux with a C++17 compiler. Python 3.12 is recommended. The first numerical call compiles a local library. The programs run without network access once their dependencies are installed.

```sh
python3 -m venv .venv
source .venv/bin/activate
python -m pip install '.[intervals]'
python -m trisolaris generate 34 19 -o example.jsonl
python -m trisolaris verify example.jsonl
```

The two integers specify the number of Euler nodes and a coprime phase numerator. This example should give a numerical return with scale-free period near 495.439406777095. Use new output names on later runs. The command `verify` checks numerical tolerances. A successful run produces a candidate for the interval solver.

To start directly from a triangle use the following example near row 17 of the [Sofia free-fall table](https://db2.fmi.uni-sofia.bg/3bodyfree/).

```sh
python -m trisolaris.rest solve --point 0.025745 0.334836 --release-only -o launch.json
python -m trisolaris.rest cartesian launch.json
```

The third point is corrected while the first two stay at (−½, 0) and (½, 0). The second command checks the corrected orbit with a separate Cartesian implementation. The numerical triangle search supports positive unequal masses. The interval chain code in this release applies only to the equal-mass model.

## Check the records

```sh
python check.py
python -m unittest discover -s tests
python verification/arb_chain/tests.py
```

The first command verifies file digests, reconstructs tabulated values and separation tests, evaluates three close-pass brackets and checks two sets of archived interval replies. It also recounts the paired search and reconstructs the word of orbit 417. It performs **no fresh physical integration**. The other commands test numerical and interval code, including deliberately invalid inputs. A file digest detects a changed file. Obtain the manifest and source from a trusted revision.

## Reintegrate an orbit

Install compatible FLINT 3, MPFR and GMP headers and libraries. The Python wheel alone may lack development files. Use Clang with the extended integer widths in the build script. For a custom prefix, set `FLINT_PREFIX` and the library search path for your system. The reference build used Apple Clang on arm64, Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, python-flint 0.9.0 and FLINT 3.6.0.

```sh
bash verification/arb_chain/build.sh --check
python atlas/verify.py --replay S0068_7_3_1 --workers 1
python encounters/verify.py --replay S0417_8_7_1
```

The first orbit takes 8,349 interval steps. The second takes 26,609 and may require several minutes. Both commands start at the supplied numerical centre, recompute the interval images and derivative bounds, then compare the full witness. Each reader accepts `--replay all` for its own collection. An exhaustive replay can take many hours. A different last digit can invalidate an exact replay. Keep a fresh calculation separate and inspect all bounds when changing environments.

For a new chain, run `python verification/arb_chain/prove.py example.jsonl -o witness.json`. The default settings can be inconclusive. Detailed requirements, profiles and trust assumptions appear in the [verifier guide](verification/arb_chain/README.md).

## Equivalence and the two clocks

The physical period T is measured in the shooting frame. The scale-free least period is T⋆ = T |E|³⁄², where E is total energy. Each orbit carries two simultaneous rests within a least period. A time shift can exchange them. At each rest sort the three side lengths, divide by the longest and retain the two shorter ratios. Rotations, reflections, translation, permutations, time reversal and Kepler scaling preserve the unordered pair of these shapes. Disjoint period intervals separate motions. A shape discrepancy that survives **both** possible matchings of the stops also separates them. A failed comparison leaves the question open.

The [shooting equations](docs/validation.md) use physical time. The [local regularization](encounters/DESIGN.md) uses an auxiliary clock near a close pair, including its derivative at the return section. The final verifier works in physical time. The two methods share the Newtonian equations and shooting constraints.

## Credit and scope

This is a curated research release of Trisolaris by **Plato machine**. AI systems assisted with mathematical development, code, numerical experiments, checking and editing. The work has not undergone independent journal review. The [source and attribution notes](docs/references.md) distinguish prior Euler starts, numerical candidates and enclosed returns. Original software is distributed under the [MIT licence](LICENSE). Original data carry [CC BY 4.0 terms](data/LICENSE.md).
