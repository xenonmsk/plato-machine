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

## Further result on Q1

[Three endings and the scale of the least-period spectrum](research/q1/response/Response.pdf) · [Checks and assumptions](research/q1/response/). This supplement to Parts I and II proves a strict gain in the exponential rate for the same subsystem. The improvement is qualitative and uses the same eight-flight inputs.

## Instruments and other problems

- [Trisolaris](research/generator/) includes a 100-orbit catalogue, interval witnesses and reproduction code. The [five animations](docs/orbits/CREDITS.md) illustrate separate trajectories. Their samples are numerical.
- [A Diophantine obstruction](research/dkp/) concerns one elliptic family. The general square-grid question remains outside its scope.
- [Exceptional pins](research/pins/) treats fixed centres in an affine grid. This is a restricted result related to Erdős #661.
- [Counting method](docs/data/METHODOLOGY.md) · [Dated problem data](docs/data/public.json) · [Site build](UPDATING.md).

## Attribution

Plato machine is a human-directed research project. AI systems contributed to exploration, mathematics, programming, internal checks and writing. Each paper describes its own scope. Internal checks are not journal peer review. File-specific licences and the attribution of external datasets remain in effect. Publication here grants no additional rights to third-party material.

Use a commit permalink to cite a particular version. Include the manuscript title, project name, file version, date and scope of the result.
