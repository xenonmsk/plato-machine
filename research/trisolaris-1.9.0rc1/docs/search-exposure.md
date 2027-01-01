# Where a velocity-grid search looked

A failed Newton iteration can come from a poor initial approximation, a change of event or insufficient precision. A count of discovered orbits alone cannot tell these cases apart. The exposure report compares a completed search journal with a locally supplied reference table. It retains failures and unfinished proposals.

## Reproduce

Use the [paired experiment](../benchmark/README.md). After both clocks stop, pass the same four-column [Sofia Euler table](references.md#origin-of-the-seed) to the numerical audit and to this report. These tools take the catalogue only after the search.

```sh
python benchmark/audit.py trial --reference euler_100_4860.txt --workers 4 -o checked
python benchmark/reach.py trial checked --reference euler_100_4860.txt -o coverage
```

Open `coverage/index.html` locally. Switch between equal elapsed time and the tiles completed by both methods. Select a dot to inspect a recorded velocity pair. Rings show corrected solutions that passed the subsequent numerical checks. Their positions can differ from the initial grid dots. Use `exposure.csv` to locate reference rows for further study. The JSON also reports counts by bands of scale-invariant period with width 20.

## What can be inferred

A successful timed result must lie within 0.06 of its initial guess in Euclidean velocity distance. A numerical table match requires discrepancies below 10⁻¹⁵ in both velocity components and relative period. Therefore a matching proposal would have to start within 0.06 + 10⁻¹⁴ of the printed velocity, allowing slack for final binary64 conversion. The index rounds down to a grid with denominator 2⁶⁰ and expands this radius by two grid units. Distances are compared as squared integers. Borderline cases stay in the neighbourhood.

The report uses six mutually exclusive categories, in priority order.

1. A numerically checked result matched one printed row unambiguously.
2. At least one completed proposal was nearby but the reference was not recovered.
3. A nearby proposal remained pending at the time limit.
4. There was a successful scan nearby, with no nearby proposal.
5. The only nearby recorded grid integrations failed.
6. No logged site lay within the expanded radius.

A scan is counted even if it served only as a neighbour for local minimum detection. One location can have several candidate events. The results distinguish a point that was visited from a proposal that was actually corrected. Numerical matches to multiple rows are recorded as ambiguous. A completed correction in the neighbourhood supplies no evidence that the iteration could reach a particular solution. No claim about all starting velocities in a grid cell follows. Nothing here excludes an orbit outside the sampled points.

## Research use

For a follow-up experiment, lock a held-out collection of rows and compare the number recovered at a fixed time and at a fixed set of input sites. Treat changes in reference density, repeated solutions and unresolved integrations separately. The [survey of brake orbits](https://arxiv.org/html/2612.31057v1) discusses searches from the full brake triangle in Appendix A.4. That domain has different coordinates and return equations. This Euler-plane neighbourhood test cannot be applied there without a change of variables and a new displacement bound.

---

[AI assistance](references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
