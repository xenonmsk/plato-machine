# Testing the reflected clock on three further S2 returns

The [previous experiment](../returns/README.md) found opposite signed shifts at the same return count. A sector assigned at only one stop can change at the other stop of the **same** orbit. Here selection uses both stops. The [protocol](protocol.md) and [plan](plan.json) fixed the targets and launch sets before the corrections. The trials share one parent. A separate [transfer to another parent](../other_parent/README.md) failed its prospective selection criterion.

Use the ordered masses (1, 0.7886, 0.4065) and G = 1. P is the least labelled period at energy −1, q counts the primitive reflected marks, and χq counts the marks on the physical orbit. The predicted quantity is Δ = P/(χq) − P₀/2 relative to the S2 parent. [Full results](results.json) give outward integer endpoints with denominator 10²⁸ for P and Δ. Error columns below are upper bounds rounded up from the two separate ratios. The displayed shifts are approximate.

| q | Mode | χ | P | Predicted Δ × 10⁹ | Measured Δ × 10⁹ | Error / measured magnitude | Error / forecast magnitude | Syzygies | Reduced linear spectrum |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 10 | 2 | 1 | 111.3926402504 | −0.870081 | −1.027401 | 15.3124% | 18.0811% | 170 | unstable |
| 8 | 2 | 1 | 89.1141121695 | −3.796869 | −4.873250 | 22.0876% | 28.3492% | 136 | simple elliptic |
| 3 | 1 | 2 | 66.8355841572 | +0.305503 | +0.136215 | 124.2795% | 55.4128% | 102 | unstable |

All signs and both stopping windows passed. The acceptance band allowed error up to 75% **of the forecast**. At q = 3 the error exceeds the measured shift. This is a poor magnitude prediction even though it passed. The observed discrete windings are (8,1), (6,1) and (2,1) in row order. They use the [fixed lift on the marks](../../verification/return_events/README.md). Only the target mode was specified. The full raw word is the block `32121212121212123` repeated χq times.

## Matched cost

Each arm used eight launches per target, one worker, one selected inclusion, the same solver and a ceiling of 105 CPU seconds per target. Both arms paid for common scoring. Costs include setup, trials, refinement and primary validation. Controls and research time are excluded. Search logs are observations from one execution. Each cell reports numerical convergence, eligible candidates and total CPU seconds.

| q | Ordinary | Axis |
|---:|---:|---:|
| 10 | 6 / 6 / 27.83 | 8 / 8 / 28.28 |
| 8 | 7 / 6 / 23.35 | 8 / 7 / 22.63 |
| 3 | 8 / 7 / 17.97 | 8 / 4 / 17.51 |

The two arms reached the **same three roots** by strict interval containment. No speed advantage is established. The three periods are pairwise separated and disjoint from the [previous ten](../returns/inventory.csv). The signed prediction came from the axis model alone. The numerical ordinary arm also used the target when ranking solutions.

## What the controls establish

* **Before correction.** The [first-launch test](../../verification/first_pass/README.md) excludes a simultaneous stop in a square of radius 2⁻⁹⁰ about each uncorrected first axis launch for the specified time range. At q = 3 the raw zero of dilatation has a negative time shift. The corrected periodic orbit has a positive one. A section time cannot stand in for a period.
* **Odd q.** For q = 3, an initial attempt to enclose the reflected endpoint at radius 2⁻⁹⁸ failed contraction (upper bound about 32.52). A [separate box](data/q3-envelope.json) at radius 2⁻¹¹² encloses both transformed launches strictly. The [fold test](../../verification/return_events/README.md#odd-reflected-returns) identifies the two reflected shapes. The physical period still uses six flights.
* **Elliptic q = 8.** The [alternative Arb flight](data/q8-arb.json) at fixed masses used 5,483 steps. An [interval mass check](data/q8-mass.json) with independent half-widths 2⁻³¹⁰ used 4,873. Both contain the same central solution as the primary calculation. Both reciprocal pairs are simple elliptic in the reduced planar system. In the project's mode order the Krein signs are (+,−). The integer tests exclude resonances through total order 256. The physical conventions, event logic and parts of the proof code are shared. The mass interval is tiny. No nonlinear stability claim follows.

## Reproduction from the source root

Use the [interval environment](../returns/README.md#reproduce-from-the-source-tree). The stored checks need Python and the interval dependencies. Native integration also needs Clang, FLINT, MPFR and GMP.

```sh
bash analysis/paired/check.sh
bash analysis/paired/check.sh --s2
```

The first command assumes stored numerical enclosures. It includes the other parent and the [equal-mass family](../../verification/annuli/README.md). The second command rebuilds the S2 workers and repeats the three uncorrected and nine corrected flights. It checks their identity and recomputes the marks, windings, shifts and spectra. Reproducing the predictor and the physical search can be done separately.

```sh
bash analysis/returns/numerical/build.sh
bash verification/return_proof/build.sh
python analysis/paired/run.py 8 ordinary q8-ordinary
python analysis/paired/run.py 8 axis q8-axis
```

Use new output directories. Machine-dependent timings can change the outcome of a capped run. See [the full-return transfer](../other_parent/README.md) for replay of the separate (8,12,15) study and the post-trial discovery.

Plato machine. Research direction and coordination by Konstantin Maltsev. Mathematics, implementation and internal checks by AI agents. [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
