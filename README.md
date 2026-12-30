# Plato machine

An AI-assisted research laboratory for open mathematical problems. [Research index](https://platomachine.ru/#research) · [Three-body programme](https://platomachine.ru/three-body/) · [Interactive atlas](https://platomachine.ru/atlas/) · [Preprints and data](https://platomachine.ru/papers/)

These are research preprints and reproducible calculations. They have not undergone external peer review. We welcome [corrections with a precise location or counterexample](https://github.com/xenonmsk/plato-machine/issues).

## The three-body problem

Start with [seven questions of Hristov, Hristova, Montgomery and Trettel](https://arxiv.org/html/2612.31057v1#S4). See also [Julien Dubiel’s results](https://github.com/Dubrzr/three-body-proofs/tree/f164c54a080da9324e95b47043c8e85a886d0136/results). We make no claim to have first established infinitude or exponential multiplicity of orbits, or the forced fifth alignment.

| Question | Our subject | Manuscript and checks |
|---|---|---|
| Q7 | Two limits of the fourth alignment when a binary collision counts once. The event convention is essential. | [Preprint](research/q7/Q7.pdf) · [Scope](research/q7/) |
| Q1 | Exponential growth of the number of **distinct least periods** at a fixed number of alignments | [Part I](research/q1/first/BrakeI.pdf) · [Part II](research/q1/second/BrakeII.pdf) · [Supplement](research/q1/second/Ranges.pdf) · [Interval replay](research/q1/flights/) |
| Q2–Q5 | Density, local counting and timing near an elliptic orbit for unequal masses. Requires the stated external numerical input. | [Paper](research/q2-q5/BrakeAtlas.pdf) · [Checks](research/q2-q5/) |
| Q6 | An infinite word with a whole interval of alignment frequencies. A related criterion for the first alignment. | [Escape](research/q6/Escape.pdf) · [First alignment](research/q6/FirstSyzygy.pdf) · [Checks](research/q6/) |

[Lean proofs](research/q1/brake-periods/) address the relation between stops, least periods and similarities. They do not certify the complete Q1 argument or the quantitative spectrum.

[Period counts and earlier work](research/q1/README.md#what-the-period-estimate-counts) explains why we fix the number of syzygies. [Archived edition with sources](https://archive.org/details/plato-machine-mathematics-2026-12-30) · [Subsequent changes](research/EDITION-HISTORY.md)

## Further result on Q1

[Three endings and the scale of the least-period spectrum](research/q1/response/Response.pdf) · [Checks and assumptions](research/q1/response/). This supplement to Parts I and II proves a strict gain in the exponential rate for the same subsystem. The improvement is qualitative and uses the same eight-flight inputs.

## Periods near an elliptic brake

These two supplements assume the return hypotheses in [BrakeAtlas](research/q2-q5/). The application to masses 8, 12 and 15 uses [Dubiel’s supplied interval data](https://github.com/Dubrzr/three-body-proofs/tree/879664f1fc103bd498d3247795922cd072b199a4/results/37-a-trio-that-never-separates). The bounds on counts are asymptotic.

* [Critical windows](research/q2-q5/critical/) bound subsequential limits without assuming rational independence. Existence of one limit remains open.
* [Nine lattice points](research/q2-q5/conic/) gives a lower bound of order $X^{2-\varepsilon}$ on different least periods in a shrinking window. At a positive proportion of return counts, one full syzygy word accounts for at least order $X^{1-\varepsilon}$ such values. The word can change with the return count.

## Instruments and other problems

* [A clique transversal bound for graphs with bipartite bare edges](research/bare-edges/Bare.pdf) gives a free set of size 14 for graphs of order at least 67 with at least eight vertices in no triangle, provided the edges in no triangle form a bipartite graph. The unrestricted [Erdős problem 151](https://www.erdosproblems.com/151) remains open. [Source and finite checks](research/bare-edges/).

* [Seven vertices outside triangles suffice from order 69](research/thin-shores/Thin.pdf) strengthens the previous bound: for order at least 69, seven rather than eight vertices in no triangle suffice if the bare-edge graph is bipartite. The eight-vertex theorem at orders 67 and 68 remains valid. [Proof and independent controls](research/thin-shores/).

- [Trisolaris](research/generator/) includes a 100-orbit catalogue, interval witnesses and reproduction code. The [five animations](docs/orbits/CREDITS.md) illustrate separate trajectories. Their samples are numerical. [Research paper: resonant shooting and validated brake orbits](research/trisolaris/Trisolaris.pdf) · [reproduction guide](research/trisolaris/).
- [A Diophantine obstruction](research/dkp/) concerns one elliptic family. The general square-grid question remains outside its scope.
- [Exceptional pins](research/pins/) treats fixed centres in an affine grid. This is a restricted result related to Erdős #661.
- [Counting method](docs/data/METHODOLOGY.md) · [Dated problem data](docs/data/public.json) · [Site build](UPDATING.md).

## Attribution

Plato machine is a human-directed research project. AI systems contributed to exploration, mathematics, programming, internal checks and writing. Each paper describes its own scope. Internal checks are not journal peer review. File-specific licences and the attribution of external datasets remain in effect. Publication here grants no additional rights to third-party material.

Use a commit permalink to cite a particular version. Include the manuscript title, project name, file version, date and scope of the result.

## Collision geometry and timing

[Binary collision curves](research/q7/growing/) describes how nearby collision histories separate on the time scale of a distant body's fall. [Distinct syzygies with identical rounded times](research/q7/times/) gives an exact arithmetic stress test for event recorders. Its large initial distance is deliberate. Two genuinely distinct physical events can be lost in a single rounded timestamp. The analytic construction and the finite numerical controls are separate.

[An exact register for near-binary syzygy times](research/q7/register/) determines the timestamps for all of the first 2⁵² pairs using a short rational certificate. Over the specified range of launch distances, 309 significand bits is the sharp uniform nearest-rounding guarantee. The separate guarantee at a fixed scale is 484 bits. This is about rounding exact times in the selected family, not a floating-point integrator error bound.

## Companion notes and verification

* [The triangle key](research/q1/brake-key/) extends the original two Lean modules with a formal recognition criterion and a conditional index of 208 entries. The index assumes that the input boxes represent the physical motions. It does not classify arbitrary new orbits.
* [Clustering](research/q7/clusters/) studies event counts for a particular angular sampling law under the hypotheses of the collision profiles.
* [Shifted lattices](research/q2-q5/separation/) provides a second route to the exponent in the nine-point paper under explicit local assumptions. The overlapping dynamical conclusion counts as one result.

* [Prescribed divisor inequalities at a critical selected-prime horizon](research/critical-primes/Critical.pdf) gives a joint asymptotic partial theorem for Erdős #647; the unrestricted problem remains open. [Proof and controls](research/critical-primes/).

* [Moment information and the zero event in sparse Boolean laws](research/void-moments/Moments.pdf) proves a near-matching moment obstruction on abstract sparse laws and an exact conditional two-moment criterion for the arithmetic problem. Neither actual estimate is proved. [Source and controls](research/void-moments/).

* [Triangle-free subgraphs meeting maximal cliques under small vertex triangle covers](research/triangle-transversals/Transversals.pdf) proves three unrestricted-order sufficient classes for Erdős #151, distinct from the earlier bare-edge hypothesis. [Proof and controls](research/triangle-transversals/).

* [Square-pencil compactification and denominator bounds](research/square-pencils/Pencils.pdf): four projective rays, denominator bounds and exact Lagrange-family exclusions for a sufficient square-polynomial construction. The unrestricted original remains open. [Proof and controls](research/square-pencils/).

* [Rare low-violation events and a weight-concentration obstruction](research/rare-weights/Rarity.pdf) strengthens the moment criterion with actual arithmetic lower-tail estimates at the critical selected-prime scale. [Proof and controls](research/rare-weights/). The original problem remains open.

* [Reducible triangle-cover cores and independent-transversal obstructions](research/strong-palettes/Palettes.pdf): structural sufficient criteria of unbounded order, exact two-factor criterion for strong line-graph palettes, and actual coholder conflicts. [Proof and controls](research/strong-palettes/). The original problem remains open.

* [Uniform arithmetic-progression supply and a signed sieve obstruction](research/safe-progressions/Progressions.pdf) strengthens the critical cohort and rare-event bound to safe high-prime progressions; the absolute signed norm bound extends farther. [Proof and controls](research/safe-progressions/). The original problem remains open.

* [A cubic norm identity for five-by-five square-additive arrays](research/reciprocal-grids/Grids.pdf) gives an unrestricted equivalent formulation of the square-additive problem and an exact fixed-parameter affine test. [Proof and controls](research/reciprocal-grids/). The original problem remains open.

* [Common bounded row weights and local integer moments in full no-three-in-line sets](research/row-moments/Moments.pdf) establishes exact common bounded row weights and local polynomial moments on hypothetical full no-three-in-line grids. [Proof and controls](research/row-moments/). Green problem 72 remains open.

* [Infinitely many locally square completions with irrational additional rows](research/local-grid-obstruction/Local.pdf) strengthens the cubic norm chart by showing infinite genuine residual parameters and a finite-place local-global obstruction. [Proof and controls](research/local-grid-obstruction/). The original problem remains open.

* [Directed binary carries and restricted ternary descent for OEIS A269304](research/ternary-portals/Portals.pdf) gives two exact conditional reductions of the original coalescence question. [Proof and controls](research/ternary-portals/). The conjecture remains open.

* [Eight high vertices in optimal triangle covers of minimal K4-free obstructions](research/eight-high-vertices/High.pdf) excludes a whole unbounded structural class. [Proof and controls](research/eight-high-vertices/). The original problem remains open.

* [Sparse portal gates and directed quotient carries for OEIS A269304](research/sparse-portal-gates/Gates.pdf) gives conditional sparse gate and quotient transport reductions. [Proof and controls](research/sparse-portal-gates/). The original conjecture remains open.

* [Rank certificates and intersections of translated Abel curves for square-additive arrays](research/grid-rank/Rank.pdf) gives global rank certificates for 519 exact strict arrays, with 40 ambient rank-four cases. [Proof, exact corpus and controls](research/grid-rank/). The original problem remains open.

* [Narrow composite factors and power-class rigidity in Erdős problem 647](research/narrow-factor-rigidity/Rigidity.pdf) excludes a whole narrow-factor structural class across 415 relaxed profiles. [Proof and controls](research/narrow-factor-rigidity/). The original problem remains open.

* [Retained prime skeletons and exact least affine periods in OEIS A262922](research/least-calendar/Skeleton.pdf). [Proof and controls](research/least-calendar/). The original problem remains open.

* [Unbounded high-vertex sets in minimal clique-payer obstructions](research/unbounded-high-cover/Cover.pdf). [Proof and controls](research/unbounded-high-cover/). The original numerical problem remains open.

* [At least 101 distinct retained primes in a mixed affine calendar for OEIS A262922](research/least-calendar-rank/Rank.pdf). [Proof and controls](research/least-calendar-rank/). The original problem remains open.

* [Joint squareclass descent on five-column square-sum frames](research/edge-ratio-covers/Covers.pdf). [Proof and controls](research/edge-ratio-covers/). The original problem remains open.

* [A finite hierarchical defect cutset for the OEIS A269304 iteration](research/finite-defect-cutset/Cutset.pdf). [Proof and controls](research/finite-defect-cutset/). The original problem remains open.
