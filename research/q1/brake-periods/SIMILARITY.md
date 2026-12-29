# A two-stop test for distinguishing orbits

[Lean supplement](ClockSimilarity.lean) · [Axiom report](ClockSimilarity.log) · [Kernel replay](ClockSimilarity.check)

The motion of three labelled unit masses is compared in a single inertial frame. The equivalence in `BrakeClock.Same` permits a fixed permutation of the masses, a fixed similarity of length ratio *s*², time reversal and any initial time shift. It rescales time by *s*³. In particular, it does not permit choosing a different labelling or rotation on each lap.

For a collision-free triangle *x*, let U(*x*) be the sum over its three pairs of reciprocal distances. For a released orbit *q* of least labelled period *T*, compute these two quantities.

$$
J_0(q) = T^2 U(q(0))^3, \qquad J_1(q) = T^2 U(q(T/2))^3.
$$

**Separation criterion.** If another released orbit *p* has a value of J₀ different from both values for *q*, the two orbits are inequivalent. With rigorous interval data one can use this test by exhibiting disjoint enclosures. Overlap gives no affirmative conclusion. Every period in this test must be the least positive labelled period. An arbitrary return time can give the wrong answer.

The theorem `least_scale` proves the exact ratio of least periods. By `shift_rest`, the matching phase is itself a simultaneous brake instant. The lattice theorem in [BrakePeriods](BrakePeriods.lean) reduces it to one of the two arguments above. The potential at the aligned instant scales by 1/*s*², cancelling the change in squared time. This proves `either_end` and `separate` without requiring an energy-conservation hypothesis.

At a brake, all kinetic terms vanish, so this quantity is the square of the familiar normalized period $T |E|^{3/2}$. If energy is known to be conserved, both endpoints give the same value. The formal proof uses the potential at the actual endpoints and does not assume or prove conservation of energy. It neither supplies enclosures for a particular catalogue nor proves that the periods of two arbitrary motions differ.

## Reproduce

Compile [BrakePeriods.lean](BrakePeriods.lean) first using the pinned environment in [the instructions](README.md). Then run from the same Mathlib root with the same absolute `SUPPLEMENT` path.

```sh
lake env sh -ec '
  cd "$1"
  export LEAN_PATH="$PWD:$LEAN_PATH"
  lean -j1 -t0 -DwarningAsError=true -DElab.async=false -o ClockSimilarity.olean ClockSimilarity.lean
  leanchecker -v ClockSimilarity
' sh "$SUPPLEMENT"
```

Both commands must succeed. The axiom report for all six printed declarations contains only propositional extensionality, classical choice and the quotient axiom. This is an elementary verification aid.
