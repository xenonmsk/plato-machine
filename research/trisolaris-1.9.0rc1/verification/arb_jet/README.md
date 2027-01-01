# Cubic response at a fixed quarter period

For three unit masses, perturb four coordinates at an Euler launch while keeping energy fixed and angular momentum zero. This program encloses all Taylor coefficients through degree three at time T/4. To obtain a return map one must still adjust the hitting time and project onto the chosen section.

## Reproduce

Install the [interval dependencies](../arb_chain/README.md#requirements-and-build) and a C++17 compiler. Set `FLINT_PREFIX` if needed. Use new output paths.

```sh
bash verification/arb_jet/build.sh
python verification/arb_jet/tests.py
cd verification/arb_jet
python transport.py example.json -o first.json --workers 2 --trace steps
python transport.py example.json -o second.json --workers 2 --repeat
python audit.py first.json --compare second.json -o polynomial.json
```

[The example](example.json) expresses the [rounded Euler example](../arb_euler/seed.json) as three rational points. It tests the flow at the given decimals. To draw conclusions about a periodic orbit, supply an enclosing box for that same root and period. The program never infers periodicity.

Give a positive common integer denominator `scale` and pairs of integer numerators for `vx`, `vy` and the **full** period `T`. All lower endpoints must be positive. Each parameter can vary independently. Require negative energy at each base point. Large boxes, near collisions or long flights can defeat the enclosure. A failure is inconclusive.

## Coordinates

The first two positions are (a,0) and (b,0), with velocities (u,v) and (x,w). The third position and velocity make the corresponding sums zero. At the base, (a,b,u,v) = (−1,1,vx,vy) and (x,w) = (u,v). Evaluate the four variables at base + z/256. For each base point hold its energy E and final time fixed as z varies.

```math
E=3(v_x^2+v_y^2)-5/2,\quad
U=\frac1{b-a}-\frac1{2a+b}+\frac1{a+2b},\quad
w=-\frac{(2a+b)v}{a+2b},\quad
x=\frac{\sqrt{4(E+U)-3u^2-4(v^2+w^2+vw)}-u}{2}.
```

The signs in U hold near the base. At the base the square root is 3u. This isolates the local branch.

For each sorted triple i ≤ j ≤ k of zero-based variable indices take the direction eᵢ if all coincide, eᵢ + eₖ if only i = j, eᵢ − eₖ if only j = k, and eᵢ + eⱼ + eₖ otherwise. Substitute z = t times this direction. The output lists four orders in t, each with the four position components followed by the four velocity components. The coefficient of order n is the directional derivative divided by n!. Endpoint pairs are integers on the reported scale. The scale controls storage precision. The interval width controls uncertainty.

## Flow enclosure

Use separate series in t through degree three and in normalized time on each integration step. The 32 directional coefficients obey a closed system away from collisions. For each relative displacement r put D = r·r and B = D⁻³ᐟ². The identity 2DB′ + 3D′B = 0 gives the recurrence, first in t at the start of a step and then in time with coefficients in the truncated t series. Products include the mixed terms. Positive separation along a base flight ensures smooth local dependence on initial conditions.

For each duration h the worker requires strict inclusion of the Picard image in a box for all 32 variables over [0,h]. Each squared mutual distance must be strictly positive throughout this tube. The endpoint is the time polynomial through order N−1 with an error bounded by the absolute order-N coefficient evaluated on the tube, including hᴺ. This is the time Taylor remainder for the coefficient ODE. It gives no bound on fourth and higher powers of the launch increment.

The two profiles use (bits, N, step factor) of (380, 88, 0.048) and (426, 94, 0.043). They share the same implementation. Floating-point proposals affect mesh selection only. The final interval step includes the time uncertainty.

## Audit and trace

The audit checks that the conserved energy and angular momentum agree through cubic order at launch and arrival. Polarization recovers the 35 monomials of degrees 0 to 3 in four variables for each of eight outputs. Re-evaluation checks overlap on all rays. Repeated variable indices denote powers. The optional comparison checks the seed, differing step factors and overlap of every stored interval. These are consistency checks on supplied bounds. Fresh ODE validation requires rerunning the worker.

Each optional gzip trace stores the input line, then 97 lines per step and the native response. A step records h, 32 Picard intervals in component-major order, then 32 pairs of time remainder and outgoing interval in the same order. Each value is four signed hexadecimal integers m, e, r, f for m·2ᵉ ± r·2ᶠ. The response gives step count, a lower bound on minimum distance and 32 intervals in order-major order. Each ray records the SHA-256 digest of the uncompressed trace.

Plato machine (by Konstantin Maltsev) · [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
