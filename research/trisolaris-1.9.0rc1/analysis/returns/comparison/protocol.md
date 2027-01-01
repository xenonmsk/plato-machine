# S2 proposal comparison

This is a replay comparison selected after observing the original direct trials. It uses the same parent and two denominators. The original q = 22 holdout had already been examined. Neither denominator is an independent test family. No child coordinates enter proposal generation or selection.

## Budget and design

Each method runs on one worker for q = 14 and q = 22 with 42 process seconds per method, denominator and accounting mode. The cap includes CPU consumed by descendants. Each attempt crossing the cap is retained as censored and receives no credit. Arms run sequentially in opposite orders at the two denominators, reversed again on the repeat. Platform and executable hashes are recorded. No cache flush or system isolation is assumed. Cold includes reading the pinned input, regenerating the normal form predictions where used, and setting up scoring. Warm repeats the run with this preparation timed separately. Both start with built numerical workers and the stored S2 root and jet evidence. Compilation, interpreter startup, parent integration and certificate replay are outside both search budgets.

Every arm alternates intended positive and negative windows in [the same modal domain](../protocol.md). A start must be inside the same open radial bounds. A trial can miss its target window. The corrector may leave the initial square. All methods use the same Newton code and at most 32 accepted updates across two precisions.

- Ordinary shooting uses the parent, modal frame, common energy scaling and no twist information. Radical inverse sequences cover logarithmic radius and both angular regions of the modal square.
- Forecast shooting uses the frozen physical lifts in their original order. After a complete sweep, reduce physical displacements by a factor 2^(−1/4) per sweep and rescale the leading period correction by its fourth power.
- Adaptive shooting uses the forecast rule, with one immediate retry after each miss at 65% of the current displacement and the corresponding fourth-power period correction.

The target metric counts a numerical proposal only after a second flight gives a velocity norm below 10⁻¹⁵, all sampled letters match the repeated parent half word, the final launch lies in the target cone and the normalized mean-time shift exceeds 10⁻¹³ in the requested direction. No inference about a primitive period, an exact orbit or winding follows. Distinct launch counts use a greedy separation of 10⁻¹⁰ in maximum norm on x,y within each sign and run. This can merge close solutions or split equivalent starts. Report certificate links separately, conditional on their stored enclosures and the corresponding high-precision refinement. No throughput claim about certified discoveries follows from a numerical search cap.

Plato machine (by Konstantin Maltsev) · AI assistance by Astra 6.2 / Astra 6.3 / Sol 6.2.

