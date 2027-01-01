# Testing the raw S2 launch before correction

**Question.** Does the first, uncorrected second-order axis prediction already give a return to rest in a very small square about the launch? The [protocol](protocol.md) fixes both the square and a symmetric interval of possible times. The calculation never reads a corrected daughter position, flight time or itinerary.

Use Newtonian gravity with G = 1 and ordered masses (1, 0.7886, 0.4065). The first two vertices are (−½, 0), (½, 0). All velocities vanish. For each row take the printed x and y of axis seed zero from the [plan](../../analysis/paired/plan.json). Allow each coordinate to vary independently by ±2⁻⁹⁰. This is an extremely small part of each search region.

## Result

Let −e be the energy of each launch at unit base. Write P₀ for the normalized S2 period and n = qχ/2. Use χ = 1 at the even orders and χ = 2 at order 3. Define the normalized time difference at elapsed time t by δ(t) = e³ᐟ² t/n − P₀/2. The prescribed window is |δ(t)| ≤ 2m, where m is the larger absolute endpoint of the leading prediction. It contains both signs. The axis seed's suggested flight time is ignored.

| q | n | Validated steps | First component of relative velocity over the prescribed window | δ at the dilation zero, in units of 10⁻⁹ |
|---:|---:|---:|---|---|
| 10 | 5 | 4,262 | [−0.000377725, −0.000377715] | [−0.959151, −0.959150] |
| 8 | 4 | 3,409 | [−0.004730037, −0.004730030] | [−5.111585, −5.111584] |
| 3 | 3 | 2,558 | [0.000335859, 0.000335862] | [−0.330541, −0.330540] |

All three windows **exclude a simultaneous rest**. Each contains a transverse zero of dilation with strictly positive kinetic energy. That zero lies in the S2 shape patch after the prescribed reflection. Its time is an observable of the raw flight. It is neither a daughter period nor evidence of a primitive return count. In particular, the sign of this time difference at q = 3 cannot be substituted for the model's sign on a periodic solution.

The velocity exclusion is the preregistered test. A subsequent argument on the same archived flights extends the exclusion to |δ(t)| ≤ 1/32 for the **same launch squares**. Neither result excludes solutions outside those squares. A Newton correction can easily leave them.

## Reproduction

The Python checks use only the standard library and the supplied receipts. From the source root run

```sh
python verification/first_pass/tests.py
python verification/first_pass/gate.py -o stored.json
```

To reintegrate, use the [native dependencies](../return_proof/README.md#reproduction), then run

```sh
bash verification/first_pass/build.sh
python verification/first_pass/gate.py --integrate -o fresh.json
```

Add `--q 10`, `--q 8` or `--q 3` to run a single case. The [manifest](examples/pre-search.sha256) binds the archived endpoint and derivative balls. The time conversion assumes the [enclosed parent period](../normal_form/roots/S2.json). Its shooting arithmetic is checked in both modes. The first-pass kernel has no correction routine.

## Why the tests work

The launch centre, shape radii, time centre and time half-width are stored on the grid with denominator 2¹⁶⁴. The domain is rounded **outward**. One extra grid unit in the shape radius covers rounding of the printed centre. The time conversion uses the entire interval of launch energies.

The [worker](flight.cpp) propagates a point, enclosure errors and the derivative using the [weighted Taylor series](../return_proof/weighted.hpp). A Picard tube and positive distance bound are required on every step. A terminal tube covers both signs of the departure from the central time. If the full vector field derivative on this tube has norm at most B, and the terminal half-width h satisfies Bh < 1/2, a tangent column of initial norm c changes by at most 2cBh. The matrix U encloses all such columns. Independent rational interval evaluations at the central time check the energy, angular momentum and forces. The shape derivatives are the negative sums of the two like position columns, because both relative vectors depend on the same apex. The [rational endpoint check](../../analysis/returns/bounds/tube.py) tests velocity exclusion and, if needed, a local contraction.

For the additional time test write K for kinetic energy, D for dilation relative to the centre of mass, and t₀ for the central time. From D′ = K − e, a strictly negative rate interval J and strict inclusion of −D(t₀)/J in (−h,h) give a unique zero tₘ for every launch in the square. The enclosure follows from the mean-value theorem. The signs at t₀ ± h are opposite by the same rate bound. We intersect direct substitution with the identity

```math
 e^{3/2}t_m=\sqrt e\left(e t_0+D(t_0)+\int_{t_0}^{t_m}K(t)\,dt\right).
```

For the wider exclusion use H = 1/16 in unit-base time. Let d₀ be a lower bound on the smallest distance at t₀ and let V bound all relative speeds above there. While all pair distances are at least d = 1/3, any relative acceleration has norm at most A = (M + maxᵢ mᵢ)/d², where M is total mass. The two mutual terms contribute at most (mᵢ + mⱼ)/d² and the third body contributes at most 2mₖ/d². On all three archived boxes the checker verifies

```math
 d_0-VH-AH^2/2>d,\qquad
 \frac{\sum_{i<j} m_i m_j}{2M}(V+AH)^2<e.
```

The first strict inequality rules out a first exit at separation d in either direction. Therefore the solution extends over the whole segment. By the centre-of-mass kinetic identity the second inequality entails D′ < 0 there. Any simultaneous rest would be another zero of D, impossible because K is positive at the only zero. The final interval calculation checks that the window |δ(t)| ≤ 1/32 fits inside the segment for all allowed launches.

Plato machine · Research direction by Konstantin Maltsev. Mathematics, software and internal checks by AI agents.
