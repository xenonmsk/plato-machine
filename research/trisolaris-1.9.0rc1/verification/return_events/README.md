# Physical returns and the reflected S2 clock

A syzygy records the **label of the middle body** when the triangle is collinear. A mark records a particular downward crossing of zero dilatation near S2. A syzygy need not be a mark. The program retains both event streams. Labels refer to the left endpoint, right endpoint and vertex, in that order, at the initial brake. No body permutation, cyclic shift, cancellation or rounding of a period enters the count.

## Results

Use the [S2 release and attribution](../arb_mass/examples/README.md#source-adaptation-and-credit) with the ordered masses (1, 0.7886, 0.4065). Let W be the raw block `32121212121212123`. The marks at both brakes are included in the output, while the count of flights between them excludes the initial mark.

| Sample | Flights from rest to rest | Interior zeros of D | Least marked period q | Factor χ | Syzygies over the least physical period | Discrete winding |
|---|---:|---:|---:|---:|---:|---|
| S2 | 1 | 3 | 1 | 2 | 34 | central orbit |
| 14-positive-0 | 7 | 27 | 14 | 1 | 238 | (9, 2) |
| 14-negative-6 | 7 | 27 | 14 | 1 | 238 | (10, 2) |
| 22-control | 11 | 43 | 22 | 1 | 374 | (16, 3) |
| 22-counter | 11 | 43 | 22 | 1 | 374 | (17, 3) |
| 26-negative-5 | 13 | 51 | 26 | 1 | 442 | (18, 4) |
| 26-positive-307 | 13 | 51 | 26 | 1 | 442 | (17, 2) |
| probe-223 | 7 | 27 | 14 | 1 | 238 | (9, 3) |

Each first-half block in these records is W. The second half retraces the first. W happens to be palindromic. Every digit, including repetitions across the join, is retained. Different least periods can coexist with identical words.

The [S2 box](comparisons/parent-box.txt) and the two q = 14 mass-variation receipts cover each of the three masses independently within ±2⁻³¹⁰. The conclusions concern the solution in each specified shooting box at each admissible mass. Coordinates, energy normalization and physical period may vary. The additional all-Arb controls in [comparisons](comparisons) for the two q = 14 daughters and probe-223 use only the central mass triple. The parent control is included twice, at fixed masses and over the mass box.

## Run from the repository root

Use Python 3.10 or later and python-flint. All source paths below are relative to the repository root. Use a new path for each output.

```sh
v=verification/return_events
d=analysis/returns/examples/14-positive-0
python "$v/review.py" --q 1 --control "$v/comparisons/parent.txt"
python "$v/review.py" "$d/launch.json" "$d/proof.json" --q 14 \
    --control "$v/comparisons/14-positive-0.txt" -o events.json
python "$v/review.py" "$d/launch.json" "$d/mass.json" --q 14 -o box.json
python "$v/tests.py"
```

Use `--word` to require an exact full word. Failure is inconclusive. To check the original scaled solution and event pass from the launch, rebuild [the positive-mass worker](../return_proof/) with both monitors and follow its replay instructions. To compute an extra event pass, build with the same FLINT 3, GMP and MPFR dependencies as [the mass verifier](../arb_mass/README.md).

```sh
bash verification/return_events/build.sh
python verification/return_events/review.py --integrate
python verification/return_events/review.py "$d/launch.json" "$d/proof.json" --integrate
```

This extra pass checks the same shooting box using a different step sequence and all-Arb Taylor series. It assumes the linked existence result. The two programs share the equations, Picard construction and event monitor. A stored report checks arithmetic and input consistency under the supplied continuous-flow bounds. A malicious replacement of an entire computation requires fresh integration to detect.

## Coverage of a flight

The monitor in [events.hpp](events.hpp) receives a validated entrance, a Picard tube, an exit and a clock for every accepted step. The physical vectors are r = q₁ − q₃ and s = q₂ − q₃. For each of the functions A = det(r,s) and D = Σ mᵢ(qᵢ − qCM) · vᵢ, the full tube must exclude zero or the derivative must have a strict sign. In the latter case strict opposite endpoint signs imply a unique simple zero, while equal signs exclude a zero. Unresolved signs trigger subdivision or failure. The two streams are sorted separately because a syzygy and a dilatation zero may coincide.

For an isolated zero, a Taylor evaluation at an interior time uses the original Picard box to enclose its remainder. Interval Newton contracts the time window, with a new tube over the entire interval between the evaluation time and every possible zero. Every middle label is obtained by strict positivity of the negative dot product of the two edges leaving that body. A derivative interval excludes zero at every event. Positive pairwise distances follow from the flight enclosures.

At release, D = 0 and D′ < 0 isolate the starting brake. The last step starts at D > 0. It and the terminal two-sided time tube have D′ < 0 and exclude collinearity. The true end brake supplied by the existence proof is their unique dilatation zero. Each interior dilatation zero has a nonzero relative velocity component. An earlier rest is therefore impossible. Time reversal gives a physical inertial period twice the rest-to-rest time. A smaller labelled period would give an earlier rest at its midpoint.


## Least marked period

Write d = s − r using complex notation. Set x + iy = −(r+s)/(2d). A mark requires D = 0, D′ < 0, |x − 0.118347823| < 1/64 and ||y| − 0.208817553| < 1/64. Every other downward zero must strictly miss the patch. Mark orientations alternate. Conjugate the shape and its momenta at each odd visit.

For the parent the reflected opposite shape and the time divided by |d|³ᐟ² are strictly inside the original uniqueness cube of the same shooting problem. Therefore the reflected root is the original one, and |d| = 1. This proves a single marked step for S2, although two such steps are needed for an inertial period. The computation checks the narrow and wide enclosures from the mass verifier.

For the even daughters in the table the two rest shapes are separated even after the prescribed reflections. Let n be the number of flights to the second rest. Reversal gives exactly 2n flights per physical period, and the initial marked phase returns after them. Any earlier return of this phase would have to be a rest. Indeed, the reduced momenta vanish there, the dilatation and angular momentum are zero and the shape is noncollinear. In this chart all physical velocities then vanish in the centre-of-mass frame. The only other rest is the one at flight n, and its shape differs. Hence q = 2n and χ = 1. If those two shapes cannot be separated, this daughter test abstains. It does not classify arbitrary odd-q returns.

## Odd reflected returns

The optional fold argument requires an independently checked uniqueness box for the same masses, supplied by the [paired experiment](../../analysis/paired/README.md). Let n be odd. At the second stop rotate the directed base into the positive horizontal direction, reflect to the original orientation and divide by the base length l. The reversed trajectory gives another shooting zero with time divided by l to the power 3/2. Both triples of coordinates and half-time must be strictly inside the same uniqueness box. By uniqueness they agree, so l = 1 as the half-time is positive. The reflected start returns at n, and no intervening mark can be a rest by the validated rest exclusion. Thus q = n and χ = 2. For the lifted increments the program also requires agreement of the two halves and sums only the first n. Nearly coincident endpoint plots alone do not pass this test.

## Modal convention

[events.py](events.py) uses the exact mass metric. In complex notation the shape momentum is −conj(d) times the sum of the two relative canonical momenta. Conjugation on odd visits acts on the momentum as well as the position. The marker chart reports this momentum after rescaling to E = −1. A solution with unit-edge binding energy e has lengths multiplied by e, momenta in the shape chart multiplied by √e and durations multiplied by e³ᐟ².

Let L be the real shape-to-mode matrix in the frozen [forecast](../../analysis/returns/plan.json), e₀ the unit-edge parent binding energy, and p the reported shape momentum at E = −1. The dimensionless complex modes have real part L times the displacement from the parent shape and imaginary part L⁻ᵀp/(2√e₀). This follows by pulling the canonical form back to the two signed actions. The normalization is needed even though the shape itself is scale free.

For a mode z and its parent frequency f in turns the increment from z to w is

$$
 f + \frac{1}{2\pi}\operatorname{Arg}(\bar z w\exp(-2\pi i f)).
$$

Each mode modulus and each distance from the branch cut in turns has a positive lower bound. The program reconstructs the second half by conjugation and reversal, checks agreement of the lifted increments in reverse order and isolates one integer for each total. The convention measures a polygon of **linear** modes on the marked return section. It makes no assertion about a continuous lift between marks or a nonlinear angle coordinate on a whole neighbourhood. In particular the second q = 14 example has gcd(14,10,2) = 2. The marker argument still proves q = 14. The winding test does not turn that example into a hit of a different proposed winding.

## Output and controls

The JSON scale is the common positive denominator of every printed time, derivative and chart interval. The mass edges and patch definition use exact fractions. The separate `mode_lift` has its own integer scale. Each syzygy gives a bracket in the original and energy-normalized times, a signed area derivative in the original units and a positive label margin. Relative velocities at interior dilatation zeros have the lower bound `velocity_floor` in maximum norm, in the original units. Reversing the motion reflects times across the second brake, negates the area derivative and preserves the middle label.

The [raw all-Arb logs](comparisons) have an initial and final state, interior event lines, and the half-time box. Each ball is m e r f in signed hexadecimal for midpoint m·2ᵉ and radius r·2ᶠ. The header gives format version, number of steps, number of subdivisions and number of interior event records. An event line starts with its type and step index, then time, derivative and eight state components. The extra pass uses [trace.cpp](trace.cpp). Its two profiles in [review.py](review.py) specify the launch half-width exponent, optional mass exponent, working bits, two Taylor orders and step proposal. The positive-mass root and its initial time and position intervals must fit inside the event pass. The extra pass can fail for wider or ill-conditioned inputs.

Plato machine (by Konstantin Maltsev) · [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
