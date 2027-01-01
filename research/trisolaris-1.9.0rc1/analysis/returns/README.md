# From the S2 brake orbit to signed period shifts

**Scope.** Planar Newtonian gravity with ordered masses (1, 0.7886, 0.4065). At fixed energy −1, two periodic motions can have the same least number of marked returns and the same complete labelled crossing word, yet have mean times on opposite sides of the parent clock. The initial sector of the linearized return can even change when the same motion is started at its other brake.

[Ten verified motions](inventory.csv) · [All pair comparisons](inventory.json) · [Frozen forecasts](plan.json) · [Second-mode holdout](axis-protocol.md) · [Error bounds](bounds/README.md) · [Search trials](comparison/README.md)

## Reproduce from the source tree

Use Python 3.10 or newer with NumPy and python-flint 0.9. The default calculations run offline. From the repository root install the dependencies with `python -m pip install '.[intervals]'`. Use a new output path.

```sh
python analysis/returns/forecast.py -o forecast.json
bash analysis/returns/check.sh
```

The first command reads only the parent records and cubic jets. It reconstructs the frequencies, the modal projection and the original proposed launches. The second checks both forecasts, shooting inclusions, time bounds, events, phase reversal, geometric minima, trial logs and all 45 period comparisons. It assumes the stored continuous flow bounds. [Projector-only calculation for q = 12](axis.py) runs with `python analysis/returns/axis.py`.

To repeat the interval integrations without using the numerical search code, install the [native dependencies](../../verification/return_proof/README.md#reproduction). Run `bash analysis/returns/check.sh --fresh-q14` for S2 and the primary pair, or `bash analysis/returns/check.sh --fresh-all` for the complete child and control set. Both commands build the necessary integration kernels. The original S2 jet and existence inputs are separate [parent calculations](../../verification/normal_form/README.md#reproduce). Replay them separately to remove reliance on those records. The full calculation can take many minutes.

To export the [first series](table.csv) with time enclosures for every event run `python analysis/returns/verify.py -o checked`. The JSON scale is the positive denominator of all listed integer endpoints. For another launch use the [local root verifier](../../verification/return_proof/README.md), [event checks](../../verification/return_events/README.md) and [geometric controls](../../verification/approach/README.md). Each module describes which conditions remain outside its check.

## Claim and conventions

Start all velocities at zero. In the auxiliary unit-base coordinates the left vertex is (−½,0), the right vertex (½,0) and the apex (x,y). Remove the centre of mass and take G = 1. In apex-first order the masses would be (0.4065,1,0.7886). We retain the base-first convention of the [source data](../../verification/arb_mass/examples/README.md#source-adaptation-and-credit). The parent is Maissouradze's S2.

A unit-base release has energy −e, where e is its positive potential. To reach energy −1 multiply positions by e, velocities by 1/√e and time by e³ᐟ². Apply this separately to every release. Define P as the least period of the **labelled physical motion** in the rescaled units. Let P₀ be the corresponding S2 period.

Use the local section of zero dilation with negative crossing derivative and the shape patch in [events.py](../../verification/return_events/events.py). Reflect after every mark to recover the orientation of the launch. At S2 the reflected terminal shape and rescaled half-time lie strictly inside the original uniqueness cube. Thus the two parent brakes agree up to reflection. The reduced half-map squared is the full return. Its trace selects the two half frequencies (in turns) as (0.6730921306…, 0.0770426096…). The first branch adds a half turn to the principal half-angle. The twist in radians is half the full twist on the same eigenlines.

Reversal at a physical brake retraces the incoming arc in the inertial frame. The two reflections in time therefore close the physical orbit without imposing a residual rotation. For a primitive marked cycle of length q the brake indices satisfy 2i = 0 modulo q. With reflection attached to each mark, an even q gives χ = 1 and an odd q gives χ = 2. S2 has q = 1 and χ = 2. For the children the two marked brake shapes are disjoint, all intermediate rests are excluded, and the two arcs together give q with χ = 1. These are physical checks. A greatest common divisor of measured windings cannot establish primitivity.

The comparison uses Δ = P/(χq) − P₀/2. Write W = `32121212121212123`. A letter names the middle body at a simple collinearity. Repetitions are retained. The complete time-ordered word of each motion below is W repeated q times. The parent word is W twice.

| q | Physical motions | Complete word length | Enclosed shifts, displayed in units of 10⁻⁹ |
|---:|---:|---:|---|
| 12 | 2 | 204 | −0.069077, +1208.196175 |
| 14 | 3 | 238 | +8.646684, −8.054924, +5.968571 |
| 22 | 2 | 374 | −6.249514, −13.543970 |
| 26 | 2 | 442 | +3.448233, −9.692204 |

The values in this table are rounded. The [first seven records](observations.json) and [holdout records](holdout/score.json) give outward integer bounds. The nine children are all linearly unstable on the reduced section. They are local returns near S2. The computation does not prove continuous descent from a specified bifurcation, exhaust the region, or determine priority. Different normalized least periods separate all 45 pairs among S2 and these nine solutions. Each pair is also separated by its minimum inertia and by the minima of the shortest and second shortest distances.

The original q = 14 pair has an additional uniform statement. For **every** mass triple within ±2⁻³¹⁰ independently in each component, at energy −1 there are two collision-free, least-period motions with these same 238 letters and opposite signs. For the positive member the minimum second distance is smaller, while minimum inertia is larger. The parameter range is tiny. The two computations with different step profiles and the separate all-Arb calculation identify the same local roots at the central masses. They share parts of the physical and interval code.

## Forecast and falsification

For half-step frequencies f in turns, twist T in radians and parent binding energy e in the unit-base chart, the leading model solves

```math
 I=T^{-1}2\pi(k/q-f),\qquad m=-\sqrt{e}\, I^{\mathsf T}T I/4.
```

Both signed actions are positive in the S2 convention. The linear launch modes are u. The quartic in these coordinates uses (u₁²,u₂²) in place of I. These two substitutions need not agree at a finite return. The [pre-search plan](protocol.md) specified |u₂| < 0.50 |u₁| and |u₂| > 0.54 |u₁|, with a gap. Its sectors give strict signs for the quartic. They were not proved to give the physical signs. All reported winding numbers use the discrete lift nearest the parent frequency. We bound the distance from the cut and repeat the calculation at the other brake. A continuous lift on a whole normal-form chart requires additional estimates.

| Case | Requested k | Measured lift | Launch / opposite sector | Sign test |
|---|---|---|---|---|
| 14-positive-0 | (9,2) | (9,2) | + / − | Correct at launch |
| 14-negative-6 | (9,3) | (10,2) | − / − | Correct sign, missed winding |
| probe-223 | (9,3) | (9,3) | − / + | Wrong sign, matched winding |
| 22-control | (15,3) | (16,3) | − / − | Correct sign, missed winding |
| 22-counter | (15,3) | (17,3) | + / − | The solver left the requested sector |
| 26-positive-307 | (17,3) | (17,2) | + / − | Radial follow-up, missed winding |
| 26-negative-5 | (18,5) | (18,4) | − / − | Correct sign, missed winding |

A single physical motion with two opposite sector predictions rules out a uniform sign guarantee on the declared finite windows. This happens in four of seven examples. In particular the obstruction for 14-positive-0 survives the entire tested mass cube. The extra search for (9,3) also found a positive shift where the lattice model gave a negative one. For this example the model error exceeds 10.48218 × 10⁻⁹. The two primary q = 14 absolute errors are below 2.684 × 10⁻⁹ and 3.542 × 10⁻⁹. Only the positive result also matches its requested winding. These are after-the-fact bounds on particular roots. The [finite error analysis](bounds/README.md) shows a further obstruction even for some launches with a correct sign. No asymptotic law is refuted here.

## An untouched denominator

After the first trial, the [axis rule](axis-protocol.md) selected q = 12 and second winding 1 without using any q = 12 correction. Only the second action is retained at leading order. The predicted amplitude is about 0.0000671621. The two launch boxes are tested as an unordered pair, with opposite phases. The model predicts −6.53304744 × 10⁻¹¹. Its predeclared 75% tolerance is a test criterion. It is not a Taylor remainder proved on a neighbourhood.

The [certified shift](holdout/score.json) is about −6.90769752 × 10⁻¹¹. The relative error on the shift is below 5.424%. Both brakes pass the joint test and the second discrete winding is 1. The first winding, which was not prescribed, is 10. A separate Arb enclosure identifies the same root. The other two-mode solution has a positive shift. Its first brake falls in the negative cone, its other brake leaves the original small modal window, and its winding differs from the target. This is a failed forecast.

| Method | CPU seconds used | Common axis target recovered | Signed forecast confirmed |
|---|---:|---:|---:|
| Ordinary | 30.55 | 1 | No forecast |
| Previous two-mode | 32.75 | 0 | 0 |
| Second mode | 33.17 | 1 | 1 |

The cap was 92 CPU seconds per method, eight trials each and one interval inclusion. That gives 39.13 common-target recoveries per allocated CPU hour for each successful method, based on a single success. Ordinary shooting reached the same root in less CPU time. The axis predictor added a successful forecast here. No speed advantage, typical hit rate or generalization to an independent parent follows. See [the score checker](score.py) for the strict containment test that removes the duplicate.

## Repeating searches

The [original trial](numerical/README.md) keeps all failures. [The 42-second comparison](comparison/README.md) was retrospective and concerns proposal generation only. For the separate radial probe, run the following from this directory after building the numerical kernel. The two halves of the index range were interleaved by parity.

```sh
for q in 22 26 38
do
  for i in 0 1
  do
    python radial.py "$q" --stride 2 --offset "$i" -o grid
  done
done
python refine.py 26-positive-307 -o selected.json
python holdout.py ordinary ordinary-run
python holdout.py two-mode two-mode-run
python holdout.py axis axis-run
```

[The radial log](rays.json.gz) contains all 924 trials including rejected screens. Only index 307 at q = 26 passed the positive numerical screen. The q = 22 test did not recover a positive return. Failure to find one does not exclude it. [The phase audit](phase.py) starts the word at either brake and checks reversed momenta, cyclic order and the lifted increments. For q = 12, `python score.py --integrate --control` repeats the three interval checks and the all-Arb control.

## Separate check of the parent 28 period gap

For the [near-period pair](../../atlas/controls/period-pair/README.md), the [Cartesian control](cartesian_pair.py) independently evolves all three positions and velocities. It uses the saved shooting positions, velocity parameters and energy. Only 31 places after the decimal point are retained in the flight-time hints. The dilation residual supplies one additional Newton step in time. The two calculations agree at 2.15409270425724663207 × 10⁻⁴⁷ to the displayed precision. Each falls inside its archived interval. This is a numerical check with independent flight recurrences. The interval claim still depends on the original certificates.

From the source root run

```sh
bash verification/build.sh --cartesian-only
python analysis/returns/cartesian_pair.py -o first.json
python analysis/returns/cartesian_pair.py --second --digits 72 --factor .129 -o second.json
```

The [two stored controls](cartesian.json.gz) contain every time hint, corrected duration, energy drift and the source identifiers.

## Attribution

Plato machine · Research direction and coordination by Konstantin Maltsev. AI agents developed the mathematics, implementation and internal checks. [AI disclosure and prior sources](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2. Historical credit strings are retained for reproducibility. No independent external review is claimed.
