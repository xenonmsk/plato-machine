# What the Lean kernel checks

The formal files have two entry points. They require Lean 4.33.1 with the corresponding built Mathlib available on the Lean search path. Use the repository Python environment with the intervals extra for the input checks. From this directory run

```sh
bash check_all.sh
```

The script fails on a mismatch with the archived numerical inputs. It uses a temporary directory for compiled modules and prints the axiom dependencies. The reference run used only the standard Lean axioms of propositional extensionality, choice and quotient soundness. It did not use native decision procedures, extra axioms or proof placeholders.

## The first crossing

[SideOrder.lean](SideOrder.lean) verifies parts of the [general side-order argument](../../docs/first-syzygy.md). They include the initial squared-distance acceleration, the strict scalar barriers, the obstruction to staying in the comparison interval until time 3, the sign at alignment and persistence under perturbation given appropriate continuity and derivative hypotheses.

The proof of existence and continuation of the Newtonian flow, its relation to the scalar variables, closure of the first-exit argument and verification of the continuous dependence hypotheses remain in the mathematical argument. There is no end-to-end Lean theorem of the physical claim.

## From interval output to inequalities

The [resonance generator](resonance.md) accepts signed rational intervals. It generates two proof files, each checked by the kernel against its exact rational inputs. [S2Twist.lean](S2Twist.lean) combines the S2 conclusion with a determinant test valid throughout four integer intervals. [The adapter](twist.py) reconstructs these bounds from the wider of the two archived cubic calculations and verifies that they match the Lean hypotheses.

The files establish implications from specified bounds. Input parsing, FLINT arithmetic, the time integration and remainders, symplectic reduction, normal-form computations and the external KAM argument are outside the Lean kernel. The files are useful precisely because a tighter enclosure can be checked without changing the resonance theorem or reintegrating the orbits.

Plato machine (by Konstantin Maltsev) · [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
