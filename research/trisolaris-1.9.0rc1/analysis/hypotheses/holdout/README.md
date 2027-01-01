# Can the correction survive new inputs?

**Four new pairs, four correct signs at order eighteen.** In the [first experiment](../README.md) this order was evaluated only after observing the trajectories. Here all nine forecasts for every pair were fixed before any of these eight flights. The [plan](plan.json) is in commit `171bb800e1770f223fe39c26acd93374ca218d0d`. The challenge uses the [same normalized action difference](../jet.md), with positive sign when counter-rotation gives a longer least labelled physical period at energy −1.

## Results

| Masses | Inner turns / absolute outer turns | Signs at orders 10, 12, 14, 16, 18 | Measured sign | Error at 10 | Error at 18 |
|---|---|---|:---:|---:|---:|
| 73,5,39 | 23608 / 575 | + − − + + | + | < 2580% | < 2.034% |
| 335,27,114 | 83503 / 2154 | + − − − − | − | < 199.53% | < 0.090% |
| 37,1,57 | 84453 / 1588 | + − − − − | − | < 106.78% | < 0.0111% |
| 138,15,17 | 66093 / 1697 | + − − + − | − | < 17382% | < 1.291% |

The exact comparisons use the original [224-bit interval receipts](receipts.json). All eight motions were enclosed on the first registered profile. [Launches, objective intervals and every score](results.json) retain all orders. The relative error is measured against the magnitude of the observed **scaled action gap**. It is not a relative error in the individual orbit period.

All three prespecified criteria pass in each row. The order-eighteen sign agrees with the disjoint physical clock intervals. The upper bound on its absolute error is strictly below the lower bound at order ten. Its relative error is less than 10%. The sign totals at orders 10, 12, 14, 16 and 18 were respectively 1, 3, 3, 3 and 4 out of four. At (138,15,17), order sixteen loses the correct sign from fourteen. In the first row order twelve loses the correct sign from ten. Successive truncations need not improve monotonically.

## Selection

The masses were chosen by a theory-only screen at lower inverse slopes. Three mass triples came from the C groups of `python ../study.py --design --range 36 56`. One more uses an outer mass fraction 1/10. All four triples are distinct even after common scaling and permutation, including comparisons against the earlier eight, (5,1,10) and (1,2,3). All four ratios lie below 57, outside the earlier leading-threshold search band.

For each mass triple we solved for the zero of the sixth-order estimate in a 7% bracket around the leading threshold using bisection. We used a nearby rational slope with outer winding limited by the integer part of 96000 divided by the estimated inverse slope. At those seed fractions we computed all forecasts through order eighteen, without integrating. The third row already discriminated between orders ten and eighteen. In rows one, two and four we added a constant shift to the sixth-order estimate, equal to the average correction of orders (12,18), (10,18) and (16,18) respectively at the seed. We repeated the bisection and rational approximation once. The [unscored seed forecasts](seeds.json) are saved separately. The [selection script](select_cases.py) reconstructs the inputs. Only the final exact expansions are scored. Binary arithmetic during selection has no role in the sign proof.

These are four selected near-cancellations. The hit rate is not a population accuracy estimate. The new comparison tests the extension on different data. The coefficient generator, solver, error conventions and arithmetic audit are shared with the first experiment. This agreement gives no general upper bound on the series remainder. Physical inclusion applies to each enclosed root. A link to a specific asymptotic germ requires a separate proof.

## Reproduction

From this directory, run

```sh
python verify.py
python tests.py
python select_cases.py --derive --fast
python verify.py --derive --fast
bash ../../../verification/asymmetric/build.sh
python verify.py --integrate
```

Default verification assumes the stored trajectory and formal inputs. The selection and derivation commands use python-flint for exact rational arithmetic with `--fast`. Omitting it uses the standard library. The final command repeats the actual interval flights on the same profile and checks containment in a common uniqueness box. No external review or second validated flow implementation is assumed.

Plato machine. Research direction by Konstantin Maltsev. Mathematics, implementation and internal checks by AI agents. [AI assistance](../../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
