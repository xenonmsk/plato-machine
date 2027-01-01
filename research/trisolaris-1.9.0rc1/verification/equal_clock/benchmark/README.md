# Does the period law improve an inverse solve?

Across three new equal-period targets, solving the order-six prediction for an initial mass reduced total measured CPU cost by **24.51%**. The midpoint and theory starts both reached all three certified mass roots. The local interval checks alone took slightly longer in the theory arm. The saving came from fewer mass corrections.

## Measurements

The [protocol](protocol.md) selected one rational ratio inside each known continuation rectangle. Both arms solved for exactly the same masses of the inner pair and the same two opposite winding triples. Each certified the common mass and least period afresh. The input mass error below is the absolute difference between the selected initial mass and the certified root, rounded for display. Steps are outer Newton evaluations including the final stopping test.

| Inner pair | P/N | Initial mass rule | Mass error | Steps | Native calls | CPU s | Wall s |
|---|---|---|---:|---:|---:|---:|---:|
| 3, 1 | 652/3 | Midpoint | 0.00441679 | 5 | 84 | 10.155 | 10.183 |
| 3, 1 | 652/3 | Order six | 5.27047 × 10⁻⁷ | 4 | 68 | 8.366 | 8.389 |
| 2, 1 | 2935/3 | Midpoint | 0.00101311 | 5 | 84 | 9.807 | 9.833 |
| 2, 1 | 2935/3 | Order six | 1.89477 × 10⁻⁹ | 3 | 52 | 6.822 | 6.839 |
| 3, 2 | 8152/3 | Midpoint | 0.000361615 | 5 | 84 | 9.803 | 9.833 |
| 3, 2 | 8152/3 | Order six | 4.09660 × 10⁻¹⁰ | 3 | 52 | 7.281 | 7.299 |

| CPU seconds | Midpoint | Order six |
|---|---:|---:|
| Initial mass | 0.000093 | 0.037086 |
| Corrections | 22.826282 | 15.250066 |
| Local inclusion and physical export | 6.938300 | 7.182436 |
| Total, including metering overhead | 29.764784 | 22.469709 |

The ratio of CPU totals is 1.325. Elapsed totals were 29.8494 and 22.5264 seconds. Replaying the pre-existing parent rectangles took another 2.8982 CPU seconds once. Charging that full cost to each arm gives a CPU ratio of 1.288 for two separate three-target batches. The order-six guess is a truncated expansion, with no requirement that its initial error obey a rigorous bound.

The [saved data](results.json) include every trial, correction trace in units of 2⁻²⁰², all local certificates and outward mass and period intervals. Each mass interval has width below 10⁻³⁰. For each target both mass enclosures lie strictly inside each other's local uniqueness slabs. Since both solutions are bound to the same parent affine sheets, the two arms locate the same root. Overlap alone would be insufficient. Their common exterior masses are approximately 1.998583208634296, 3.000536887278398 and 0.999788385117392 respectively.

## Reproduction and limitations

One sequential run on Apple M4, using a single worker at niceness 18, 30 December 2026. The protocol and input profiles were recorded locally before correcting any of the three new targets. A Python import-order error occurred before the first timing run or native call and was resolved without changing the experiment. Each arm was measured once. No target was replaced. The baseline uses a rectangle midpoint, which can already be a strong guess. A continuation predictor using previous root measurements may perform differently.

Run in this directory with Python 3.10 or later on macOS or Linux. A new measurement uses the [native worker](../../clock_crossing/README.md#reproduction-and-inverse-query).

```sh
python report.py
python tests.py
bash ../../clock_crossing/build.sh
nice -n 18 python run.py fresh.json
python report.py fresh.json
```

The audit checks the inputs, work counts, stopping arithmetic, corrected centres, mass and period bounds, and replays the stored interval inequalities. It takes the timing records and flight enclosures as inputs. A new run repeats the numerical solves and the local interval integrations. The common parent cover is checked from its stored data by both commands. The benchmark does not test a second integrator, cold compilation, broad search throughput or other teams' algorithms.

Plato machine. Research direction by Konstantin Maltsev. Mathematics, software and internal checks by AI agents. [AI assistance](../../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
