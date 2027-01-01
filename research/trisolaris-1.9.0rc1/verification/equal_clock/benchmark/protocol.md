# Three matched inverse designs

30 December 2026, before the new flights. This internal protocol has no outside timestamp. The three previously studied rectangles are known. The new tasks take one third of the width of each ratio range. No point from these tasks has been solved for this test. This measures cost at new inputs on known sheets, with one run per seed choice.

| Inner masses | P | N | Order |
|---|---:|---:|---|
| 3, 1 | 652 | 3 | midpoint then theory |
| 2, 1 | 2935 | 3 | theory then midpoint |
| 3, 2 | 8152 | 3 | midpoint then theory |

**Seed choices.** The baseline is the arithmetic midpoint of the verified third-mass interval. The other arm solves the [order-six contrast equation](../../period_law/README.md) for the mass on that interval, with coefficients from [the rational calculation](../../period_law/series.py), decimal precision 65 and 125 bisections. No endpoint orbit records, measured mass roots, fitted parameters or prior flight outputs enter either seed. Round both to the nearest multiple of 2⁻²⁰² before correction. If the contrast equation is not bracketed, record an unresolved trial. Do not substitute a different law.

**Common procedure.** Use the Newton procedure of [the equal-clock solver](../solve.py) unchanged after seeding. Each outer evaluation uses two separate solves from the circular estimate. Each orientation has five rough steps, one slope step and two refinements from [the same trajectory function](../../clock_crossing/discover.py). Stop at the first absolute trial update below 10⁻³¹ or fail after seven evaluations. Each arm must separately run local interval inclusion, orientation checks, affine membership, common-period certification and state export using the original profiles. Each success has four validated flights. Require mass width below 10⁻³⁰ and positive common least period. Require paired mass and period enclosure overlap. Record every failure. No timing-based selection.

**Measurements.** Run sequentially on one low-priority worker. Time both parent and waited-for child CPU, and monotonic wall time. Count rough, slope, refinement, centre and box worker calls. Primary metric is total CPU including seed generation, all corrections and local certification. Record setup for the shared parent rectangle replay separately, once. Exclude imports, compiler, writing reports and subsequent arithmetic replay. No concurrent benchmark arms, warm start from a previous trajectory or reuse of a computed trajectory. Other unrelated tasks on the laptop can affect timing. Report separate totals, individual ratios and discrepancy of each seed from its certified mass. No conclusion about other domains, faster hardware, Sofia's search, or the speed of the interval worker itself.

The [source records](sources.sha256) identify the starting implementation. The midpoint comparison does not measure the performance of the original fixed-mass starting guess.
