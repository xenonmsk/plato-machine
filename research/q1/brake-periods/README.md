# Brake instants and the least labelled period

[Lean source](BrakePeriods.lean) · [Axiom report](BrakePeriods.log) · [Kernel replay](BrakePeriods.check)

For the planar Newtonian problem with three unit masses, consider a collision-free solution on the entire real line, with all velocities zero at time zero. A brake instant is a time at which all three velocities vanish. A period requires equality of every labelled position in the same inertial frame at every time.

**Criterion.** A positive number *b* is the first subsequent brake instant exactly when 2*b* is the least positive period. In particular, any positive period admits a least positive period *T*. All periods form the lattice *T*ℤ, and all brake instants form (*T*/2)ℤ.

The proof uses uniqueness away from collisions. Time reversal about a brake instant reflects the positions and reverses the velocities. Composing reflections at zero and at *b* yields period 2*b*. Conversely, a period 2*b* makes the velocities at *b* and −*b* equal, while reversal at zero makes them opposite. At any simultaneous stop some acceleration is nonzero, so stops are isolated. This gives the first positive stop for a periodic solution. Integer division by its doubled value then gives the full period lattice.

The code imports only Mathlib. Its main statements are in the namespace `Trisolaris.BrakeClock`, beginning with `rest_iff`. Use `first_return` only after establishing the absence of intermediate stops. The file does not establish any shooting enclosure, construct a particular orbit, prove infinitude, or count distinct numerical period values. The elementary period criterion is included as a verification aid without a priority claim.

## Reproduce

Use Lean 4.33.1 with a built [Mathlib checkout](https://github.com/leanprover-community/mathlib4/tree/0df444a360eaa60ab8c11dca51a86af692955474) at revision `0df444a360eaa60ab8c11dca51a86af692955474`. Run from the Mathlib root with the absolute path to this directory in `SUPPLEMENT`.

```sh
lake env sh -ec '
  cd "$1"
  export LEAN_PATH="$PWD:$LEAN_PATH"
  lean -j1 -t0 -DwarningAsError=true -DElab.async=false -o BrakePeriods.olean BrakePeriods.lean
  leanchecker -v BrakePeriods
' sh "$SUPPLEMENT"
```

Require both commands to exit successfully. All six printed axiom lists contain only propositional extensionality, classical choice and the quotient axiom. The plain text reports are included for comparison. Both checks use the standard Lean implementation.
