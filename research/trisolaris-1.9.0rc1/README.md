# Trisolaris

**Plato machine** · Directed and coordinated by Konstantin Maltsev ·  [AI assistance](docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2

**Planar periodic three-body orbits · 1.9.0rc1**

Trisolaris searches for periodic Newtonian triples, tests predictions about their periods and solves inverse problems on specified families. The source tree includes numerical searches, interval verifiers and written mathematical arguments. The original brake catalogue remains a separate dataset.

[Explore the orbit atlas](site/index.html) · [Get the data](atlas/README.md) · [Reproduce a proof](verification/arb_chain/README.md) · [Search from a triangle](docs/rest.md) · [Research questions](docs/questions.md)

Open `site/index.html` from an extracted source archive to use the interactive view offline. Keep its sibling folders in place. The numerical Python package can also be installed alone. The full data, visualizations and proof programs are in the source tree.

## Equal periods from different windings

[Design a pair of orbits](docs/branch-bridge.md) by choosing the two inner masses and the winding ratio. The solver encloses the third mass at which the two motions have the same least labelled period. The [analytic comparison](verification/fourier/README.md) proves a single increasing crossing curve on each of three full parameter rectangles.

```sh
python lab.py transition 3 1 435 2 --mass 2
bash verification/clock_crossing/build.sh
python lab.py twins --pair 3 1 435 2 --output pair.json
python lab.py twins --verify pair.json --integrate
```

The first command uses stored interval bounds. The other commands require a compatible Clang build on a Unix-like system. [Test competing predictions](analysis/hypotheses/README.md) · [Independent checks and scope](docs/branch-bridge.md#verification-matrix) · [Reproduce the matched benchmark](verification/equal_clock/benchmark/README.md).

## Inverse problems

[Start with a physical question](docs/inverse-lab.md). The source command `python lab.py` links the [99 reference orbits](analysis/inverse/README.md) to separate tests on continuous families. It distinguishes exact input masses from tolerances and a relative return from closure in inertial space.

| Input | Verified output in the stated domain |
|---|---|
| Third mass and zero total angular momentum | [Fixed-mass inverse map](verification/fixed_j/README.md), [closure and mass sensitivity](verification/momentum/README.md), winding exclusions and a direct launch |
| Third mass near a figure-eight fold | [Two, one or zero local periodic solutions](verification/zero_periodic/README.md) with a bound on the period splitting |
| Opposite outer windings at the same energy | [Three continuous reversals and six equal-period pairs](verification/clock_crossing/README.md), with a separate [asymptotic analysis](verification/period_law/README.md) |

Read the [prior work assessment](docs/prior-inverse.md) and [comparison with lunar theory](docs/prior-periods.md) before interpreting these results. Run `bash verification/check_inverse.sh` for stored evidence and tests.

## Verified families and physical tests

For two unit masses and **any positive third mass**, the [parameter study](verification/hierarchy/README.md) gives two-sided bounds on period and virial thickness at winding ratios up to 1/48. The [second interval calculation](verification/annulus_check/README.md) covers the same 32 cells. For counter-rotation the mass can be chosen to [cancel angular momentum](verification/annulus_check/zero.md). The [physical launches](verification/hierarchy/sample/zero.json) include ten examples.

| Question | Evidence |
|---|---|
| Does the thinner orbit have the longer period? | [Three distinct masses](verification/asymmetric/README.md) give reversals between adjacent winding counts for all three choices of inner pair. |
| How do vertical perturbations behave? | [Spatial linearization](verification/annulus_spectrum/README.md) for 38 equal-mass solutions, including eight prospective tests, with finite resonance exclusions. |
| Can a nearby triangle stop again? | [A finite nonlinear estimate](verification/daughter/README.md) around the elliptic eight-mark S2 return excludes a second stop in a very small punctured square for an explicit time. |

Run `bash verification/check_domain.sh` from the source root for the five studies using archived flow enclosures. Each study describes its native build, independent checks and remaining assumptions. These results have had internal checks only.

## From winding numbers to trajectories

The [virial annulus generator](verification/annuli/README.md) takes two coprime integers as input. It reconstructs a moving binary and a third body for either sense of outer rotation. The [parameter argument](verification/annuli/uniform.md) gives explicit period and thickness bounds. [Thirty interval launches](verification/annuli/sample/launches.json) are available in physical coordinates.

## S2 period experiment

The [signed return study](analysis/returns/README.md) extends the software with a reflected half-return predictor, interval verification for unequal masses and an independent-denominator trial. It includes nine separated periodic motions in addition to the parent, three pairs with opposite mean shifts at fixed word and return count, and a counterexample to a launch-sector sign rule. [Raw words and periods](analysis/returns/inventory.csv) · [Verification commands](analysis/returns/README.md#reproduce-from-the-source-tree).

The [paired continuation test](analysis/paired/README.md) adds three distinct S2 returns, including one with an elliptic reduced spectrum. Ordinary and axis shooting found the same three orbits. In a [separate transfer at masses 8, 12 and 15](analysis/other_parent/README.md), none of the 32 trials qualified. A subsequent check of a rejected start established a periodic orbit in another mode.

The research directions and criteria were set by Konstantin Maltsev. AI agents carried out the mathematical work, implementation and internal checks. The data and archived attribution lines are preserved. This study has no external peer review.

## Research results

| Question | What can be checked |
|---|---|
| [Does the longest side predict the middle body?](docs/first-syzygy.md) | Two certified cells at one shape give different first middle bodies. An analytical argument covers arbitrary unequal triples. [Check a word or exclude it locally](verification/itineraries/README.md) |
| [How does an elliptic brake respond to perturbations?](verification/normal_form/README.md) | Krein signs for seven examples, tighter spectra for two and a nonzero first twist determinant for S2. The [brake-plane argument](docs/brake-tori.md) states the additional KAM input |
| [Can the masses be recovered from an initial triangle?](verification/mass_path/README.md) | Three local inverse maps, with interval proofs over two independently varying mass ratios |
| [What do the 971 Sofia starts represent?](analysis/sofia/README.md) | Screening of the eight source tables. For six starts, five different periodic solutions and one exact equivalence test |
| [Which parts have formal proofs?](verification/lean/README.md) | Lean checks finite consequences of the interval inputs and selected lemmas on side ordering. The physical flow is an external obligation |

## Collections

| Collection | Scope | Reproduction |
|---|---|---|
| [Orbit atlas](atlas/README.md) | 100 separated, collision-free solutions from 26 Euler starts. All 100 passed local interval inclusion, minimum-period and linear-instability tests | [Table](atlas/orbits.csv) · [Both brakes](atlas/phases.csv) · [Verifier](atlas/verify.py) |
| [Euler parents](atlas/parents/README.md) | 26 symmetric starts from Hristov et al. (2025). The independent Arb calculation tests local existence, minimum labelled period and linear instability | [Inputs and receipts](atlas/parents) · [Reproduction guide](verification/arb_euler/README.md) |
| [A01 catalogue](#explore-the-catalogue) | 100 enclosed orbits from one Euler start, with 165 normalized starts. The data remain unchanged from version 1.0.0 | [Data dictionary](docs/data.md) · [Validation](docs/validation.md) |
| [Unequal masses](verification/arb_mass/examples/README.md) | Published elliptic candidates with local interval tests, plus unstable controls | [Input triangles](verification/arb_mass/examples/inputs) · [Receipts](verification/arb_mass/examples/proofs) |
| [Syzygy cells](verification/syzygies/README.md) | 73 boxes of initial conditions and 223 transverse collinearities | [Event records](verification/syzygies/enclosures.jsonl) · [Branches](verification/syzygies/branches.csv) |
| [Five worked examples](#worked-interval-examples) | A near-period pair and three close-encounter examples | [Comparison](examples/validation/README.md) · [Segmented integration](examples/encounters/README.md) · [Narrow enclosure](examples/narrow/README.md) |

[A pair from parent 28](atlas/controls/period-pair/README.md) has the same sampled symbolic word and a relative period gap near 10⁻⁵⁰. Its two solutions are separated both by geometry and by higher-precision interval calculations.

The solver records an unresolved result when a test fails. A sampled trajectory alone cannot establish exact periodicity. Counts of starts, intervals, periodic motions and topological classes answer different questions.

## Choose an input

| Starting point | First step | Output |
|---|---|---|
| Three points at rest, with optional positive masses | [Rest-triangle solver](docs/rest.md) | A corrected configuration, two brakes, full-return errors and an independent numerical check |
| A rest triangle with positive masses and a period estimate | [Positive-mass verifier](verification/arb_mass/README.md) | Local existence, least labelled period and reduced spectral tests on fixed masses or small boxes |
| An Euler launch box and full period range | [Fixed-time cubic response](verification/arb_jet/README.md) | Interval Taylor coefficients through order three in four variables |
| A parent and a phase fraction | [Period forecast](analysis/families/README.md) | Numerical shift before shooting, with a separate test on two collections |
| An accurate symmetric Euler triple | [Arb Euler verifier](verification/arb_euler/README.md) | Local existence, linear instability test and optional exclusion on a velocity cell |
| An equal-mass multiple-shooting chain | [Arb chain verifier](verification/arb_chain/README.md) | Enclosed minimum period, collision exclusion and a sufficient test of linear instability |
| No period or catalogue, starting in a velocity strip | [Joint search](benchmark/joint-search.md) | Speed minima and inertia maxima in one integration, with a fallback correction |
| Rotation near a symmetric Euler seed | [Centred Fourier diagnostic](verification/twist.md) | Angular coefficient, section index, two phase grids and a radius sensitivity check |
| Approximate velocities with no known period | [`trisolaris bootstrap`](docs/bootstrap.md) | Corrected Euler seeds and measured periods |
| Positions and a period, with optional velocities or intermediate states | [`trisolaris verify`](docs/diagnostics.md) | Labelled return errors, conservation diagnostics and warnings |
| A symmetric orbit requiring more digits or stability analysis | [`verification/euler.py`](docs/euler-refinement.md) | Numerical refinement, normalized starts, syzygies and a planar multiplier estimate |
| A known symmetric Euler orbit | [`trisolaris analyze`](docs/seeds.md) | Section spectrum, amplitude correction and numerical eligibility |
| A local table of Euler orbits | [`trisolaris discover`](docs/discovery.md) | Ranked proposals, resumable search, checked candidates and rejected attempts |
| Two local interval witnesses | [`verification/identity.py`](docs/identity.md) | Root identity by inclusion, separation or an unresolved result |
| Brake geometry and labelled crossing data | [`verification/labels.py`](docs/label-checks.md) | Expected first and last middle bodies and explicit time units |
| A long decimal start | [`verification/precision_check.py`](docs/precision.md) | Cartesian return and conservation tests at two precisions |
| A shooting candidate | [`verification/certify.py`](docs/inclusion.md) | Local inclusion with integer bounds or an inconclusive result |
| A candidate file | [`verification/batch.py`](docs/batch.md) | Resumable interval tests and a separate record of failures |
| Local certificates | [`verification/export.py`](docs/export.md) | Replayed witnesses, normalized starts and comparisons |

![Three labelled trajectories of orbit 9_5_1 in a common frame, from release to the next brake](docs/orbit.svg)

*Orbit `9_5_1`. Each panel highlights one body over the first half-period. The three panels use the same coordinates. [Reconstruct the paths](docs/data.md#trajectories).*

## Run the generator

From a checkout or unpacked source archive, use Python 3.10 or newer and a C++17 compiler on Linux or macOS. On Windows, use WSL. The first solve builds the numerical kernel in the user cache. The solver runs offline and does not read the catalogue.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install .
trisolaris generate 34 19 -o orbit.jsonl
python -c 'import json; d = json.load(open("orbit.jsonl")); print(d["id"], d["Ts"])'
```

Expect `34_19_1` and a scale-invariant period near `495.43940678`. To scan phase pairs, run `trisolaris search --max-m 80 --limit 3 --workers 2 -o candidates.jsonl`. Output files must be new. See [parameters, equations and Python API](docs/generator.md).

A solver result is a **numerical candidate**. An identifier alone cannot certify a calculation. The continuation solver starts from a reference orbit. The initial search below can find that reference from a rough velocity guess.

## Start from a triangle without a period

```sh
python -m trisolaris.rest solve --point 0.025745 0.334836 -o equal.json
python -m trisolaris.rest solve --point 0.0027 0.4205 --masses 1 1.001 0.998 -o unequal.json
```

The first two vertices are fixed at launch at (−0.5, 0) and (0.5, 0). The solver corrects the third vertex and measures the time to rest. It also accepts physical coordinates, searches a rectangle and follows changes in masses. See [equations and examples](docs/rest.md). The numerical result can be checked separately with the [positive-mass interval verifier](verification/arb_mass/README.md).

## From velocities to an orbit

```sh
trisolaris bootstrap --vx 0.64 --vy 0.36 --max-time 100 --peaks 2 -o roots
trisolaris discover roots/seeds.jsonl --max-m 7 --budget 1 -o follow
trisolaris verify follow/candidates.jsonl
```

This example takes no period, catalogue or target trajectory as input. In the reference run the solver recovered a known parent near Sofia row 28, then obtained a different orbit with T⋆ near 359.212323. The [worked example](examples/encounters/README.md) gives the search rectangle, two strict local inclusions and four normalized starts. Numerical search can fail or converge to a different solution.

To check the archived examples without recomputing the flows, run `python verification/export.py examples/encounters/candidates.jsonl examples/encounters/*.cert.json --compare -o tables`. This assumes the stored enclosures. For a fresh replay [build the kernels](verification/README.md#3-integrate-the-same-row-from-scratch), use a new output directory and add `--integrate`.

## Try another family

```sh
trisolaris analyze examples/sofia-68.json
trisolaris generate 5 2 --seed examples/sofia-68.json -o branch.jsonl
trisolaris verify branch.jsonl
```

The seed consists of two velocity components and a full period. The solver builds a local predictor, corrects the shooting nodes and returns the two brake configurations. A separate Cartesian integration checks the result. Expect a scale-invariant period near 303.54370025. For multiple seeds, start with the [two-seed experiment](docs/discovery.md#a-two-seed-experiment). The [equal-budget comparison](docs/discovery.md#equal-budget-search) shows when trying a longer phase first can help.

The numerical checker accepts general planar equal-mass starts. The continuation method requires a compatible symmetric Euler orbit with a resolved saddle-centre spectrum. It can reject valid solutions. The chain verifier requires shooting nodes and both brake configurations. See [converting an initial state](docs/diagnostics.md#from-a-start-to-a-shooting-record) and [testing existence near a candidate](docs/inclusion.md).

## Computational evidence

The [research guide](docs/questions.md) separates local interval results, finite comparisons and numerical predictions. The [kernel comparison](performance/README.md) includes raw timings and optional C++ and Rust builds. No Rust installation is needed for the default solver.

Run the following check from the source tree after installing the dependencies. It recomputes the tables from the saved bounds, including the mass spectra, crossing records and within-parent comparisons. It assumes the saved flow enclosures. See each module for fresh integration.

```sh
python -m pip install '.[intervals]'
python verification/research.py
```

For the [formal checks](verification/lean/README.md) use a matching built Mathlib environment. The [Sofia audit](analysis/sofia/README.md) requires the original files and is separate from the offline checks.

## Worked interval examples

| Parent input | Nodes | Approximate least T⋆ | Normalized data |
|---|---:|---:|---|
| Velocity grid, subsequently matched to Sofia row 28 | 7 | 359.212322832048 | [Two starts](examples/encounters/starts.csv) |
| Sofia row 60 | 9 | 538.664841989455 | [Two starts](examples/encounters/starts.csv) |
| Sofia row 131 | 8 | 543.671439216011 | [Two starts](examples/narrow/starts.csv) |
| Sofia row 68, two amplitude signs | 5 | 303.543700253974 and 303.543700288112 | [Two reversal tests](examples/validation/README.md) |

These five local inclusions have mutually disjoint scale-invariant least periods. They also separate from all 100 stored period intervals. The comparisons assume the stored enclosures until their respective integrations are repeated. This establishes a distinction within these data and leaves worldwide priority open.

## Search experiments

[Inspect the high-precision kernel](docs/fast-confirmation.md), [map the sampled velocity domain](docs/search-exposure.md) or [check timing and candidate order](benchmark/README.md#independent-timing-audit). The experimental search uses two levels of fixed-point arithmetic. It retains the full-width calculation as a fallback for ambiguous rounding.

The [matched experiment](benchmark/THREE.md) compares speed minima, inertia maxima and a joint detector using a common finalizer. The [standalone joint search](benchmark/joint-search.md) also supports resumable tiles and an optional adaptive retry budget. The reconstruction of the Sofia strategy follows the published method. No timing claim is made for the authors' software.

For independent reproduction of an isolated built-in phase pair try [ordered generation](docs/generator.md#if-an-isolated-pair-fails). It rebuilds preceding fits without reading the 100 stored solutions. A converged numerical candidate still needs an interval verification if an existence claim is intended.

## Explore the catalogue

| Download | Contents |
|---|---|
| [orbits.csv](data/orbits.csv) | One representative per orbit, ordered by invariant period |
| [starts.csv](data/starts.csv) | 165 distinct normalized starts |
| [intervals.json](data/intervals.json) | Integer bounds for both brakes of every orbit |
| [Shooting solutions](data/solutions) | One compressed JSON record per orbit, including the nodes needed for replay |

Read coordinates and periods as **decimal strings**. Loading them as ordinary spreadsheet numbers loses most of the digits. The [data dictionary](docs/data.md) defines normalization, labels, units and precision.

![Normalized third-body position and scale-invariant period in the Trisolaris family](docs/catalogue.svg)

For 65 orbits the two brake triangles have different shapes. For the other 35 an interval test identifies the shapes under reversal. The resulting 165 starts describe 100 physical orbits. Their least scale-invariant periods range from about 131.15 to 3,992.66. All share the primitive syzygy block `1231221321`.

## Check the results

```sh
python verification/catalogue.py
python -m unittest discover -s tests
```

The first command uses only the Python standard library. It checks the displayed digits, the 100 shooting records, all 4,950 period pairs and all 13,530 pairs of normalized starts. The [verification guide](verification/README.md) explains how to rebuild interval enclosures or use cached packets. The [mathematical notes](docs/validation.md) give the hypotheses, tests and limitations.

The 100 catalogue entries are local computer-assisted results for one continuation family. They have no external peer-review claim. The data do not establish worldwide priority, linear stability or an infinitude theorem.

## Attribution

[Konstantin Maltsev on GitHub](https://github.com/xenonmsk) · [Citation metadata](CITATION.cff)

The built-in seed and selected example inputs come from the Euler table of Hristov et al. (2025). See [sources and citation](docs/references.md). Software and documentation are under the [MIT License](LICENSE). Original catalogue data and verification packets are under [CC BY 4.0](data/LICENSE.md).
