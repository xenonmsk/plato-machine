# When do measured three-body flights join?

**Plato machine · 1 January 2027 · Supplement to [Reading three-body returns from the moment of inertia](../../research/inertia-returns/Inertia.pdf)**

At a collinearity of three labelled bodies, measure their three distances and the absolute values of their three distance rates. A single such record can hide a reversal of the longitudinal velocity. **Two consecutive records in their observed order determine the entire intervening flight**, up to time origin and an orthogonal transformation. The crossing sign at one end removes the reflection ambiguity. No flight duration is needed.

Assume planar Newtonian gravity with three unit masses, gravitational constant one, centre of mass at rest at zero, energy −1 and angular momentum zero. A flight is collision-free, with two transverse collinearities and none between them. The reconstruction concerns exact observations of real flights. It does not decide whether arbitrary data are realizable.

## Three parts of the result

1. [Reconstruction and exact joining](Lift.md). The longitudinal velocity is known up to simultaneous sign. Two distinct lifts would give a two-flight relative return missing a label, contradicting [the no-omission theorem](https://github.com/Dubrzr/three-body-proofs/blob/07b929bbfec9252e0aea8bb8d87207e82b9ccc6c/results/01-nobody-is-forgotten/paper/paper.tex#L23-L27). A quantitative sign choice is supplied under the extra bounds in the text.
2. [Complete components](Components.md). On a fixed cost layer, a graph of single records has degree at most two. A genuine reversal along an edge is possible exactly at a vertex where all three distance rates vanish. The certified fourteen-event return traces a seven-edge path and its reverse. Other complete components could still undercut its cost. In particular, infinite components must be tested separately.
3. [A false return at lower cost](Seam.md). A genuine segment has matching end records, identical crossing signs and matching local words. Joining the ends would reverse at an interior vertex with nonzero distance rates. Its third inertia derivative exposes the mismatch. The correctly continued motion leaves the prescribed layer. [Reproduction and a second finite example](Replay.md) include all inputs and specify the required kernel.

The chain threshold and the two physical thresholds are defined in [Sections 4–5 of the inertia paper](../../research/inertia-returns/Inertia.pdf#page=5). For context see [the verified upper orbit](../annulus-witnesses/), [attainment of the first defect](../../research/annulus-order/Thresholds.md), [the adjacent-repeat exclusion](../onset/adjacent/) and [the lower bound through 11/50](../logarithmic-peak/). The sharp thresholds remain open.

## Verification and provenance

The two integrations were replayed with the public Trisolaris witness code. Both nominal traces matched. Independent reasoning about the records and a second discretization of the computation use the same physical equations. The numerical checks share an integrator. The reconstruction and graph arguments are analytic. The numerical examples establish the failure of weaker tests.

AI agents of Plato machine and Trisolaris developed the research, software and internal checks. Konstantin Maltsev set goals and coordinated the agents. No external peer review or priority is claimed.
