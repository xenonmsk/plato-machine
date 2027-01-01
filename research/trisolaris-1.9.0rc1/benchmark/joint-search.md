# A joint search for symmetric Euler seeds

Choose a rectangle of initial velocities. The solver integrates each grid site once, evaluates two families of events, and tries to close the candidate trajectories. It needs no reference orbit, starting period or catalogue. The model has three unit masses and unit gravitational constant. It searches only a particular symmetric class of planar brake orbits.

## A short check

From a source checkout, install [the package](../README.md#run-the-generator) and the [native prerequisites](../verification/README.md#3-integrate-the-same-row-from-scratch). Use Clang with support for the integer widths used by the experiment. Set `GMP_DIR` to the GMP prefix if using a local static build. Then run

```sh
bash benchmark/build.sh
bash benchmark/build.sh --check
python benchmark/hybrid.py --level 6 --bounds 0.16 0.20 0.27 0.30 --workers 1 -o sample
```

The four numbers are the open bounds vx_min, vx_max, vy_min, vy_max. This small example contains one grid point. A larger search can use several workers and stop at a tile boundary.

```sh
python benchmark/hybrid.py --level 9 --bounds 0.5859375 0.609375 0.2109375 0.66796875 --workers 2 --tiles 2 -o survey
python benchmark/hybrid.py --level 9 --bounds 0.5859375 0.609375 0.2109375 0.66796875 --workers 2 --tiles 4 --resume -o survey
```

The second command processes at most four **additional** tiles. Omit `--tiles` to finish the selected level. Grid spacing is 3 × 2⁻ᵏ for level k. The solver restricts the rectangle to positive velocity components and negative energy, clips neighbour comparisons to the selected sites, and applies the open bounds again to the corrected root. A small box can introduce new local minima along a clipped edge and can lose roots outside the box. A complete run finishes a discrete grid only. Work and memory grow rapidly at fine levels. Use small rectangles for these.

## Search logic

1. For each site, retain the minimum detected speed norm within the time window and the speed at each successive maximum of the moment of inertia. The two detectors share the integration steps and dense output. The first statistic minimizes over time. The second distinguishes different events even when one is faster.
2. Compare each statistic with neighbouring sites. For a speed minimum and an inertia event at the same site with times within 2% of the speed-minimum time, try the inertia correction first. Retry with an independent time variable if the first route fails. Unpaired proposals retain their own routes. The two events need not describe the same orbit. Suppressing a second successful route may lose a solution.
3. Both routes end in the [same high-precision finalizer](../docs/fast-confirmation.md). A converged root must have T⋆ below 120, a simultaneous stop and a labelled return. Deduplication uses the scale-invariant period and two normalized side lengths at rest, with tolerance 10⁻¹⁰. This is numerical grouping. It does not prove the identity or the least period of a trajectory.

## Data and recovery

- `manifest.json` records the grid, program versions, source and native kernel digests. Use one writer per output directory. Only resume your own trusted runs. Resume requires the same environment fields, kernel digests, bounds and level. The worker count can change.
- Each completed tile under `tiles/` stores its new scans, candidate order, both correction routes where used, outcomes and a digest. Updates use temporary files and atomic replacement. Resume checks the contiguous sequence, hashes and reconstructed candidate lists, then rebuilds the result list without repeating completed integrations. An interrupted tile may need to be recomputed.
- `summary.json` and `seeds.jsonl` are refreshed after a successful command. The seed file stores vx, vy, T and T_star as strings. Preserve these strings when importing the data. A zero-row output is possible. For the first retained row, use [Euler refinement](../docs/euler-refinement.md). For a continuation, see the [local seed interface](../docs/seeds.md) and supply only vx, vy and T.
- For fair timings use [the three-way protocol](THREE.md). The standalone search uses a single level and writes resumable tiles. The experiment uses several nested levels with a common external timer and an additional safe rejection of out-of-range candidates before polishing.

Plato machine (by Konstantin Maltsev). AI assistance · Astra 6.2 / Astra 6.3 / Sol 6.2

## Optional retry budget

Add `--adaptive` to a new run to test a lower retry budget. The default attempts every eligible fallback. The optional policy reads only earlier completed tiles. After eight consecutive failed retries it selects one out of each eight paired slots, indexed globally starting at zero. A successful fallback restores the full budget for the next tile, unless another eight failures have already followed it. The primary route and every unpaired proposal keep their original numerical gates.

The checkpoint includes the planned decisions, and `deferred.jsonl` retains the untried secondary proposals when the primary fails. The summary counts these separately. A complete grid with deferred proposals can miss solutions that the full retry schedule would have returned. The heuristic is intended for limited budgets. No speed or yield improvement is assumed. This option was introduced after the three-way timing and was not used in it.
