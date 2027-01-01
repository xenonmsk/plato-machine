# A prospective test of opposite period predictions

Can the [asymptotic period law](../../verification/period_law/README.md) predict the sign on new, deliberately difficult inputs? In particular, does adding formal terms always help?

**No.** The forecast through order ten got seven signs right in eight comparisons. It also strictly improved on order six in seven. The same case defeated both predictions. A follow-up through order twelve recovered the missed sign. This last calculation used the same inputs after seeing the outcomes.

## Evidence

The [forecast file](plan.json) was fixed in commit `0cf14739436c230fe96988719f10ab967435cd29` before integrating any of these sixteen motions. It contains the inputs, the five forecasts through order ten, the solver profile and the failure rule. The [launches and scores](results.json) are reproduced from [all sixteen half-turn records](receipts.json). There were zero unresolved pairs. Integer masses are ordered with the close pair first. G = 1, energy = −1, and the three inertial windings are (p,n,n) or (p,−n,−n). Plus means the counter-rotating orbit took longer.

| Masses | p / n | Orders 0, 4, 6, 8, 10 | Observed | Relative error at 10 | Relative error at 18, after inspection |
|---|---|---|---|---:|---:|
| 129,52,57 | 16399 / 53 | − − − − + | + | < 9.922% | < 0.494% |
| 121,5,294 | 4096 / 53 | + + + − − | − | < 97.77% | < 0.00331% |
| 43,7,25 | 801 / 11 | − − − − + | + | < 12.41% | < 0.00184% |
| 32,2,51 | 5861 / 89 | + + + + + | − | < 121.94% | < 0.00494% |
| 130,23,17 | 1004 / 17 | − + − − − | − | < 5.74% | < 0.000126% |
| 2688,389,969 | 400 / 7 | − − + + + | + | < 0.582% | < 0.000083% |
| 61,11,8 | 301 / 5 | − + + + + | + | < 1.035% | < 0.000022% |
| 56,18,37 | 17860 / 89 | + − − − − | − | < 0.050% | < 0.000062% |

The errors divide the absolute discrepancy in the **scaled mean action difference** by the observed magnitude, using its certified lower endpoint for upper bounds. The signs are those of the full physical period differences. See [normalization and derivation](jet.md). Before inspection the sign totals by order were 1, 2, 4, 5 and 7 out of eight. Orders 12, 14, 16 and 18 gave eight of eight retrospectively. The [additional forecasts](extension.json) are not part of the original registration. They have no fitted coefficients, but the choice to extend the series was motivated by the miss.

Two cases are particularly informative.

* For (32,2,51), order ten predicts +6.57951 × 10⁻⁶. The measured value lies in [−2.998998, −2.998997] × 10⁻⁵. The twelfth-order term alone is about −3.63431 × 10⁻⁵. A finite sign check based solely on the order-ten truncation would reject the true order. The separation of terms also rules out monotone improvement on this sample. At order sixteen this example has more error than at order fourteen.
* For (129,52,57), the outer mass fraction is exactly 57/238. In the threshold expansion, the first correction vanishes at this fraction **on the leading equality curve**. The finite input is slightly offset from that curve. Orders through eight predict a negative sign. Order ten predicts a positive sign. A [112-step repeat](repeat.json) around the same two roots confirms a scaled gap in [1.605927, 1.605929] × 10⁻⁷ and an order-eighteen relative error below 0.000061%. This extra precision was obtained after inspecting the first results. The table retains the original 80-step result.

The [Cartesian control](physical.py) reconstructs both motions in physical coordinates, scales the mass sum to one by Newtonian similarity and gives both senses the **same initial period estimate**. It recomputes the signed difference after one numerical Newton correction per sense. All eight signs agree. The maximum scaled endpoint residual was below 1.2 × 10⁻²⁷. This control shares starting data and uses a different numerical integration. It does not provide an interval proof.

## Reproduction

From this directory, Python 3.10 or later suffices for the stored checks and formal calculation. The optional fast rational backend requires python-flint. Reintegrating trajectories requires the [native half-turn build](../../verification/asymmetric/README.md#run-and-inspect).

```sh
python study.py
python tests.py
python physical.py
python study.py --derive --fast
bash ../../verification/asymmetric/build.sh
python study.py --integrate
```

The default check assumes the stored flow and formal-series inputs. It verifies pair identity, inclusion, geometry, physical normalization, two evaluations of the action difference, the repeat and all scores. Use --derive to recompute the formal coefficients and --integrate to repeat all 18 interval flights. The latter checks nested root identity. The two options can be combined.

## Design another experiment

```sh
python study.py --design --range 70 500
python study.py --predict 43 7 25 801 11 --fast
python study.py --trial 43 7 25 801 11 --fast --output trial
```

The [screen](design.py) scans primitive integer mass triples in six outer mass fractions, solving approximately for the critical inverse slope. For a fraction w/b the total mass is bh and h runs from one up to but excluding min(45, floor(250/b)+24). For each allowed split the ten trial outer counts are 1,2,3,5,7,11,17,31,53,89. The inner count is rounded from the predicted transition and reduced pairs are retained. The default leading threshold range is 57 to 900.

A marks a change at order four retained at six. B marks a change at six. Each group maximizes the smallest of the three absolute margins. C ranks other candidates by the smallest magnitude of the order-six prediction divided by the eighth power of the expansion parameter. The tag sign is the sign at order six. These floating-point ranks select experiments only. The eight reported slots were chosen from the ranking after examining formal predictions, without inspecting any new flows. They are a stress test, so hit fractions have no interpretation as population rates.

The last two commands take positive integers a,b,c,p,n, with unequal inner masses, coprime windings and the [half-turn profile limits](../../verification/asymmetric/README.md#run-and-inspect). A trial writes predictions into a new directory before running the two orientations. A failed attempt is retained as unresolved. A new trial is an experiment, not an external timestamp. For a prospective study preserve the plan before measuring the outcome.

The verified signs apply to the returned shooting boxes. Using the formal expansion as an infinite-series theorem at a finite input requires both branch identification and a remainder bound for that input. Neither is inferred from agreement. A mismatch here falsifies a finite prediction, not the local asymptotic theorem.

Plato machine. Research direction by Konstantin Maltsev. Mathematics, software and internal checks by AI agents. [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
