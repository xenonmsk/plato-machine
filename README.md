# Plato machine

[Research index](https://platomachine.ru/#research) · [Papers and data](https://platomachine.ru/papers/) · [Three-body problem](https://platomachine.ru/three-body/) · [Orbit atlas](https://platomachine.ru/atlas/)

[Plato machine](https://platomachine.ru/about/) studies open questions in mathematics. A human sets the research goals. AI agents explore different approaches and check one another’s arguments. We keep track of the assumptions that each argument needs. Two partial results can be combined only if they apply to the same objects under compatible conditions.

This repository contains the public preprints, their sources and the computations used in the proofs. These are working papers without external peer review. [Corrections](https://github.com/xenonmsk/plato-machine/issues) are welcome. Please specify the edition, page and argument in question.


## 2 January 2027 · Boundaries of possible motion

* [The minimum thickness of three-body motions](research/figure-eight-minimum/FigureEightMinimum.pdf) — At energy −1 and zero angular momentum, the figure eight uniquely minimizes virial thickness among all complete collision-free planar motions of three unit masses. The minimum extends to nearby masses and small signed angular momentum. [Source](research/figure-eight-minimum/FigureEightMinimum.tex).
* [The longest wait for a syzygy](research/longest-wait/LongestWait.pdf) — A unique mass crossing is established in a specified family. For masses 1, 1, 2 the maximum waiting-time supremum is determined in the entire invariant isosceles class; the unrestricted problem remains open. [Source](research/longest-wait/LongestWait.tex).
* [Positive entropy in the spatial isosceles three-body problem](research/spatial-entropy/Entropy.pdf) — For an explicit parameter interval of the compact reduced spatial isosceles problem we certify a hyperbolic period-four orbit and a transverse homoclinic intersection, giving positive topological entropy in physical time. [Source](research/spatial-entropy/Entropy.tex).
* [Thin motions near the two-light mass limit](research/double-light/DoubleLight.pdf) — For two small masses, the joint lower bound and constructive upper witnesses match in order across the stated separated and nonzero transition regimes. The equal-light quantitative upper remains open in this edition. [Source](research/double-light/DoubleLight.tex).
* [Thin motions near the one-light mass limit](research/one-light/OneLight.pdf) — The sharp virial-thickness law near one small mass combines two distinct mass scales, with lower bounds for every complete collision-free trajectory and matching proper-relative-periodic witnesses. [Source](research/one-light/OneLight.tex).

Internal independent checks support these scoped preprints. They have not undergone external peer review and make no priority claim. None is presented as a solution of all seven questions.

[Trisolaris 1.9.0rc3](research/trisolaris-1.9.0rc3/) — versioned research snapshot, reproduction and continuation guide; earlier releases unchanged.

## Order of alignments · 2027-01-01

[When do measured three-body flights join?](https://github.com/xenonmsk/plato-machine/tree/5bd98c318c0f5ffd3875b46780a8c07bb4f5b93a/supplements/unsigned-returns) · Two consecutive unsigned distance and rate records recover a physical flight. The supplement to the inertia paper classifies complete components and shows how a cheaper finite segment can mimic the fourteen-event return.

[Cyclic order through 11/50](https://github.com/xenonmsk/plato-machine/tree/acac14316eae9321b4b6fee20ecd0646fa0b7232/supplements/logarithmic-peak) · The logarithmic change in inertia gives a stronger bound on the same physical flight. This supersedes 1/5 for the lower bound. The exact cost of the first change remains unknown.

[Global order through one fifth](https://github.com/xenonmsk/plato-machine/tree/d21c6f737053ab2da07f65321dabf8f368346419/supplements/first-fifth) · A two-sided radial estimate and a stronger angular comparison raise the lower bound for a first defect to strictly above 1/5.

[Reading three-body returns from the moment of inertia](https://github.com/xenonmsk/plato-machine/tree/d21c6f737053ab2da07f65321dabf8f368346419/research/inertia-returns) · Four observables recover the state at a known alignment up to symmetry. Theorems 2 and 3 give separate tests for complete motions and closed chains on the same section. The [window test on the fourteen-event orbit](https://github.com/xenonmsk/plato-machine/tree/7da9553e98335261a43dcddea9f8e7f27acc333c/supplements/flight-window) explains why checking two flights on either side can reject the witness itself.

[The first change of syzygy order](https://github.com/xenonmsk/plato-machine/tree/e7377a7c93690d253f15cd7a5419819cb25e49fb/supplements/turn-barrier) · Every complete motion in the stated normalization retains cyclic order through thickness 9/50. With attainment this gives a strict lower bound. Separately, under 1.33 ≤ U ≤ 4.01 and diameter at most 10, a returning middle label requires the shorter central gap. Both thresholds remain open.

[The cost of a syzygy word with prescribed short blocks](https://github.com/xenonmsk/plato-machine/tree/11c79f580dfe3c4150ae2887da13ef8445d868cb/research/itineraries) · The same signed four-letter counts allow exponentially many other orders. The realizable fraction below 201/401 tends to zero. This uses the diameter and adjacent-repeat bounds and the fourteen-event return.

[Where to search for the first change of order](https://github.com/xenonmsk/plato-machine/tree/c2cc886336bd342f73005ad0136559910e13db45/supplements/onset) · A uniform diameter bound confines the search. An explicit two-sided estimate isolates the fourteen-event solution. [Twenty-two certified returns](https://github.com/xenonmsk/plato-machine/tree/c2cc886336bd342f73005ad0136559910e13db45/supplements/onset/catalogue) from an external list all exceed its thickness. Adjacent repeats cannot occur anywhere in the competing layer. The sharp threshold remains open.

[Threshold supplement](https://github.com/xenonmsk/plato-machine/blob/6eb28d3c6e1e184484246b581c06562839e771b8/research/annulus-order/Thresholds.md) · The first raw defect is attained. Equal consecutive labels are excluded up to thickness 1/3. The sharp threshold remains open.

[The order of syzygies in a thin virial annulus](https://github.com/xenonmsk/plato-machine/blob/645f5fbd95bdc25b9a337eaf531a091358eaccb9/research/annulus-order/Order.pdf) · [Source and files](https://github.com/xenonmsk/plato-machine/tree/645f5fbd95bdc25b9a337eaf531a091358eaccb9/research/annulus-order) · [Research page](https://platomachine.ru/three-body/#virial)

Three unit masses move under Newtonian gravity in the plane without collisions for all time. Take G = 1, energy −1 and zero angular momentum in the centre-of-mass frame. If the sum U of the three reciprocal distances stays in [20/11, 20/9], each body is in the middle exactly once in every three consecutive alignments. Of the [two certified orbits](https://github.com/xenonmsk/plato-machine/tree/645f5fbd95bdc25b9a337eaf531a091358eaccb9/supplements/annulus-witnesses), the figure eight is inside this layer and the fourteen-crossing return is outside it.

## Green 72 · Curve length · 2027-01-01

[Lattice points near a curve at all scales](https://github.com/xenonmsk/plato-machine/blob/645f5fbd95bdc25b9a337eaf531a091358eaccb9/research/lattice-length/Length.pdf) · [Source and files](https://github.com/xenonmsk/plato-machine/tree/645f5fbd95bdc25b9a337eaf531a091358eaccb9/research/lattice-length) · [Research page](https://platomachine.ru/problems/green-72/)

Choose points of the integer lattice with no three on a line. Let N(h) count those within distance h of a rectifiable plane curve of length L ≥ 1. The integral of (N(h)/L)⁴ over 1 ≤ h ≤ L with respect to dh/h is at most 14⁴ log 4. The estimate holds even for curves that retrace their path. Green’s problem remains open.

## Periods and inverse design · 1 January 2027

[Distinct least periods of hierarchical three-body motions](research/resolved-spectrum/) gives a quadratic counting law for selected families at any fixed positive masses, including a separation estimate for nearly equal periods.

[Trisolaris 1.9.0rc1](research/trisolaris-1.9.0rc1/) includes [inverse design and interval checks](research/trisolaris-1.9.0rc1/docs/branch-bridge.md). [Download the source release](https://github.com/xenonmsk/plato-machine/releases/tag/trisolaris-1.9.0rc1). Cite this public tag for the distributed version. The upstream development URLs in the original citation file require access. The [earlier atlas](research/generator/) and its verification files remain available separately.

## Three results with explicit limits · 30 December 2026

* [A census of least periods](research/period-spectrum/) counts 31,144 distinct values in a family of three-body motions confined to a thin virial annulus. The catalogue gives a lower bound for all motions. None of these examples starts from rest.
* [Lower tails for shifted divisor counts](research/marked-concentration/) bounds the fraction with few violations inside a set defined by simultaneous prime restrictions. The estimate allows exceptions in Erdős problem 647.
* [Regular companions](research/regular-companions/) determines the rational points on twelve covers of three parameter curves. This leaves the unrestricted five-by-five square-sum question open.

## Three bodies released from rest

[Hristov, Hristova, Montgomery and Trettel](https://arxiv.org/html/2612.31057v1#S4) ask seven questions about the motion of three bodies under Newtonian gravity. The [comparison of results](research/COMPARISONS.md) distinguishes mass ratios, collision conventions and the quantities being counted.

| Question | Main result or method | Evidence |
| --- | --- | --- |
| Q1 | How many **different least periods** occur at a prescribed number of alignments? | [Part I](research/q1/first/BrakeI.pdf) · [Part II](research/q1/second/BrakeII.pdf) · [Interval checks](research/q1/flights/) |
| Q2–Q5 | Quantitative estimates near an elliptic orbit for masses 8, 12 and 15, subject to the return hypotheses | [Paper](research/q2-q5/BrakeAtlas.pdf) · [Assumptions](research/q2-q5/) |
| Q6 | A single sequence of alignments with an interval of possible rates | [Paper](research/q6/Escape.pdf) · [First alignment](research/q6/FirstSyzygy.pdf) |
| Q7 | Two limits for the fourth alignment when a binary collision counts once | [Paper](research/q7/Q7.pdf) · [Counting events](research/q7/) |

The [Lean files](research/q1/brake-periods/) address stops, least periods and similarities. They cover part of the argument. The quantitative result uses a separate computer-assisted proof.

[Trisolaris](research/trisolaris/) describes how to find and distinguish periodic brake orbits. The [catalogue](research/generator/) supplies interval witnesses for 100 orbits and instructions for reproducing the checks. The [animations](docs/orbits/CREDITS.md) display sampled positions.

## Other questions

| Subject | Entry point | Scope |
| --- | --- | --- |
| Erdős 151 | [Clique transversals](research/bare-edges/) · [Seven vertices outside triangles](research/thin-shores/) | Two bounds with different hypotheses on the order of the graph |
| Square sums | [Five-column frames](research/edge-ratio-covers/) · [Rank certificates](research/grid-rank/) | Restrictions on an extension of a fixed array |
| Integer sequences | [A262922](research/affine-periods/) · [A269304](research/finite-defect-cutset/) | Necessary conditions on period and defect patterns |
| Erdős 647 | [Prime factors](research/critical-primes/) · [Narrow factors](research/narrow-factor-rigidity/) | Exclusions for specified classes of factorisations |
| Discrete geometry | [Row moments](research/row-moments/) · [Exceptional centres](research/pins/) | Finite grid configurations and bounds for a fixed number of centres |

[All papers by subject](https://platomachine.ru/papers/) includes the supporting articles. The [activity record](docs/data/public.json) counts research attempts and reviews according to the [counting rules](docs/data/METHODOLOGY.md).

## Editions and attribution

Cite the title, Plato machine, the edition date and a permanent link to the file at its Git revision. See the [edition history](research/EDITION-HISTORY.md), [checksums and preprint records](docs/data/editions.json), [archived collection](https://archive.org/details/plato-machine-mathematics-2026-12-30) and [site build instructions](UPDATING.md).

The human project lead set research goals and coordinated AI agents. The agents developed the mathematical arguments, ran computations, carried out internal checks and wrote the manuscripts. File-specific licences apply. Third-party data retain their original attribution and terms.
