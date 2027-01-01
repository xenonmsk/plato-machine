# How the period changes near an Euler orbit

This study compares the [A01 series](../../docs/data.md) and the [atlas](../../atlas/README.md) with their Euler parents from [Hristov et al.](../../docs/references.md#origin-of-the-seed). A parent is the orbit used to generate a starting guess. The name does not imply a proved bifurcation or a classification by topology.

## Reproduce the study

Run from the repository root with Python 3.10 or newer. Use a new directory for each report. The first two commands require only the standard library. The last two also require the [generator dependencies](../../docs/generator.md#running-the-solver).

```sh
python analysis/families/tests.py
python analysis/families/report.py -o ../period-study
python analysis/families/report.py --action -o ../period-model
python analysis/families/forecast.py examples/seeds.jsonl 5 2 --id S68
```

The forecast takes one [Euler input](../../docs/seeds.md#input-convention) and a reduced fraction ℓ/m, with m first on the command line. It estimates a period **before** any child is shot. It reads no child data. For S68 at 2/5 the expected relative shift is about −2.56 × 10⁻⁹. Both predictor signs get the same forecast. A successful estimate gives no guarantee of a return or two distinct solutions.

The reports are conditional on the stored enclosures. To verify those separately, follow the [A01](../../docs/validation.md), [atlas](../../atlas/README.md), [parent](../../atlas/parents/README.md) and [refinement](../../atlas/controls/period-pair/README.md) instructions. The analysis does not replay the child flows.

## What the enclosures show

Write $P$ for the parent's scale-invariant period, $T_\star=T|E|^{3/2}$ for the child's, and $m$ for its node count. At each recorded collinear node the positions are $a_j,-a_j-b_j,b_j$ in increasing order. Compare the relative period shift $D$ with a geometric statistic $U$.

```math
D=\frac{T_\star}{mP}-1,\qquad
U=\frac{1}{m}\sum_{j=1}^m\left(\frac{-3(a_j+b_j)}{2(b_j-a_j)}\right)^2 .
```

The quantity squared is the displacement of the middle body from the outer midpoint divided by the outer separation. It vanishes at the symmetric Euler start. The statistic uses only the selected nodes. It does not bound the distance between whole trajectories.

| Data | Positive / negative D | Pairs at different fractions | Opposite signs at one fraction |
|---|---:|---:|---:|
| A01, one parent | 100 / 0 | 4,950 | 0 |
| Atlas, 26 parents | 26 / 74 | 286 | 18 |

Within each parent, every one of these 5,254 comparisons gives the same strict ordering by $U$ and $|D|$. The [refined witnesses](../../atlas/controls/period-pair/README.md) matter for the closest pairs. Simply increasing $m$ gives a larger $U$ in 2,673 comparisons and a smaller one in 2,563. The sample has only 14 parents with multiple fractions. Pair counts reuse the same objects and most pairs come from A01. No random sampling or independent validation set was used.

The program bounds each squared displacement from the coordinate box and rounds out to a grid of step $2^{-256}$ before averaging. It checks the printed period interval against the squared duration sum with the posterior error propagated to all $2m$ legs. Refined boxes must lie inside the original uniqueness box at the same energy. When comparing $A=T_{\star,1}/m_1$ and $B=T_{\star,2}/m_2$, the sign of $(A-B)(A+B-2P)$ orders their absolute deviations while preserving the shared uncertainty in $P$.

## Finite coverage of rest shapes

Normalize each rest triangle with the longest side from (−½, 0) to (½, 0) and the third vertex in the positive quadrant. Both rest phases enter, even when equivalent. Greedy selection from 400 outward-rounded boxes gives these lower bounds on the number of sets of a given maximum diameter required to cover the represented points in the maximum norm.

| Maximum diameter | Required sets, at least |
|---:|---:|
| 2⁻⁸ | 74 |
| 2⁻¹⁰ | 162 |
| 2⁻¹² | 262 |
| 2⁻²⁰ | 315 |

Each selected box is strictly farther than the threshold from all earlier selections. This gives a reproducible target for a search in the same chart. A finite packing can neither establish infinitude nor positive Hausdorff measure of the closure, as asked in [questions 1 and 5 of Hristov et al.](https://arxiv.org/html/2612.31057v1#S4).

## Testing the fourth moment

The [conditional asymptotic argument](asymptotics.md) suggests replacing the squared second moment by two thirds of the fourth moment W. Run `python analysis/families/moments.py -o moments.csv` from the root. The program bounds the fourth powers individually, before averaging. It uses the [saved mode parameters](parameters.json) from the action calculation. The errors below use numerical coefficients and interval midpoints. They measure the error in the small relative period shift.

| Sample | Median error using U² | Median error using 2W/3 | Smaller error using 2W/3 |
|---|---:|---:|---:|
| A01 | 2.27% | 3.21% | 0 of 100 |
| Atlas | 1.95% | 1.52% | 81 of 100 |

The worst W error in the atlas is 31.01%. These comparisons are retrospective. Both estimates use the solved nodes. The forecast from a parent alone is a different experiment.

## Files and interpretation

- `inputs.json` records SHA-256 hashes. `exact.json` and `parents.json` preserve rational bounds as strings. `controls.json` keeps the two [five-node examples](../../examples/validation/) outside the counts.
- `orders.csv` lists all within-parent comparisons. `period-pairs.json` gives exact bounds for the [splitting test](model.md#opposite-signs). `packing.json` stores integer boxes, their common denominator and selection order. `summary.json` reports the counts.
- `--action` adds `modes.json` and `estimates.csv`. The [local action model](model.md) gives a falsifiable numerical prediction for each row, including the two extra controls. No model estimate enters a rational bound.

Plato machine (by Konstantin Maltsev) · [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
