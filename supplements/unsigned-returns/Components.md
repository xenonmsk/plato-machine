# The component classification and the location of false turns

Use the unsigned continuous records B of [Lift](Lift.md), with physical labels but without crossing signs. Fix the single ceiling $q=0.5001902023204765$. Use as edges all individual physical flights with different middle labels and cost at most q. Do not require extension of a flight at either end. Give it its actual cost. Each vertex is a record incident to such an edge. Identify duplicate records exactly. Connected components here and below mean reachability by finite walks, not topological connectedness.

## The graph has degree at most two

At a given vertex there are at most two possible outgoing initial states modulo O(2). They differ only by a simultaneous longitudinal sign by Lift. Each determines at most one next flight. The no-omission argument in Lift prohibits two genuinely different flights between a given pair of vertices. We may therefore use a simple undirected graph. Reversal of an edge preserves its weight.

Call a vertex normal if all three distance rates vanish. At a normal vertex there is one outgoing state, thus one neighbour. Reflection in the line combined with time reversal gives an exact physical continuation back along that edge in unsigned records. At a nonnormal vertex a genuine continuation **cannot go back to the same previous record**. Otherwise the returning edge and the reversed incoming edge would have the same endpoints. By uniqueness of the lift they coincide up to O(2). Their outgoing longitudinal signs are opposite, an impossibility. The only possible continuation is the other edge, if present. When present it must work. The two distinct outgoing states exhaust the choices and one of them is the reversed incoming state. Matching the crossing sign aligns the other one with the prescribed incoming velocity.

Thus there is an exact local rule on the one-event graph. Reverse at a normal vertex, go straight through any degree-two vertex, and stop at every nonnormal end. For unsigned records every failure to lift a path with exact B matches and freely aligned spatial frames is a reversal at a nonnormal vertex. This is a statement about repeated **records**. A word $iji$ with distinct outer records need not reverse a graph edge.

## Complete histories and cost

Every connected component is a finite path, a one-sided or two-sided infinite simple path, or a finite cycle. The complete components and their physical realizations, up to time origin, time reversal and O(2), are exactly as follows.

| Component | Requirement | Realization |
|---|---|---|
| Line infinite in both directions | none | read once in order |
| Infinite ray | normal endpoint | reflect once at that endpoint |
| Finite path | both endpoints normal | traverse the path and its reverse repeatedly |
| Cycle | none | traverse repeatedly in one direction |

Any other component has a nonnormal end and cannot carry a bi-infinite physical path. For example, on a ray with a nonnormal end one of the two time directions inevitably stops. In a finite path with one normal end, reversing there eventually takes the solution to the other end. Conversely the stated traversals lift by matching the full velocity at each junction, with the time completeness argument of Lift. Every physical complete survivor at cost at most q gives such a traversal by the accepted no-repeat and event bounds. Every edge of its component occurs. Thus at **all** smaller ceilings the weight of the entire component is the one number
$$
 C(\mathcal C)=\sup_{e\in\mathcal C}\operatorname{cost}(e).
$$
A connected part cut out by removing expensive edges can never create a new complete traversal by reflection at an artificial boundary. Normality is a physical equality independent of the ceiling. This also follows from the forced continuation rule at q. An infinite simple path can have accumulation in phase space.

## Which changes are physical

A normal end forces a turn. In the interior a turn occurs precisely when the two distinct neighbours have equal middle label. Consequently every full finite path and every full ray is defective. A line or cycle is defective exactly when this interior test succeeds. No erasure is possible on these histories.

A labelled relative period is possible exactly on the finite complete components. The sign of a crossing alternates from one event to the next. At a repeated ordered edge, the next state must therefore agree up to a proper or improper orthogonal transformation according to this sign. The necessity follows from repetition of the unsigned records. For a finite path, two successive endpoint reflections compose to a rotation of twice the directed angle between the two alignment lines modulo a full turn. The out-and-back motion has that rotation and closes inertially after repetitions exactly for rational angle in turns. For a cycle with an even number of edges the signs agree after a circuit, hence a relative return by rotation. For an odd number the signs disagree and the frame map is a reflection. Repeating twice returns the labelled state in the **inertial frame** since every orthogonal planar reflection squares to the identity and the centre is fixed.

In particular, for defective complete components of the fixed graph,
$$
 d=\min_{\mathcal C} C(\mathcal C),\qquad
 b=\inf_{\mathcal C\ {\rm finite}} C(\mathcal C).
$$
The minimum uses the old attainment theorem. The second formula uses the no-erasure theorem, the reduction of a cyclic word without adjacent repeats and the actual upper witness. A strict gap $d<b$ requires **every** cheapest defective component to be a line or a ray. If a single cheapest defective component is finite then $d=p=b$, including ties with infinite components.

## The incumbent and its deceptive replacement

The [certified second witness](../annulus-witnesses/verification/h1/witness/) launches normally and has another normal event after seven flights by the half-step symmetry (rotation and exchange of 1 and 3). The two records differ as labelled records because the adjacent gaps are unequal and exchanged. A prior normal end or a repeated vertex before event seven would force a shorter out-and-back return, excluded by the least relative period. Its component is thus a seven-edge path with both ends normal. It has cost $\kappa_*$. The rotation after 14 flights is nontrivial. Its rationality is not used.

The [cheaper exact seam](Seam.md) begins at a normal event, follows seven flights in one direction, and has $\dot I=0$ at the proposed opposite end. But $\dot U\ne0$ there, so the end is nonnormal. It is an interior point of the graph since the physical continuation has three more cheap flights. The artificial return reverses at the wrong vertex. The physical direction is forced. It exits, so this component cannot produce **any** complete survivor at a lower ceiling.

The classification does not bound the weights of other whole components. An all-time cheap ray or line cannot be excluded by searching only for finite cycles or for normal-to-normal paths.
