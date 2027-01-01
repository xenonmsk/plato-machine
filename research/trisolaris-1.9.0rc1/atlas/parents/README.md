# Euler parent orbits

The numerical continuation seeds come from [Hristov, Hristova, Puzynina, Sharipov and Tukhliev (2025)](https://arxiv.org/abs/2503.00432). Row numbers refer to their [Euler velocity table](https://db2.fmi.uni-sofia.bg/3bodysym4860/), ordered by scale-invariant period. The identifiers use one-based rows. The parent starts are prior work. Please cite the authors when using these data.

[The parent table](summary.csv) lists 26 interval calculations in the normalization with bodies at (−1,0), (1,0), (0,0) and velocities v, v, −2v. The solver uses the recorded decimal values of vx, vy and the full period. No supplied multiplier or reference period bound enters the proof. A separate numerical comparison adds four unit multipliers to the real parts of the published four nontrivial multipliers. The resulting sum lies inside each of the enclosed traces. This comparison is not part of the instability proof.

All 26 local calculations enclosed a nonconstant collision-free return. Each proved its least labelled period and gave a trace lower bound exceeding eight. The [summary](summary.json) records the separation of all 325 pairs by invariant period. Existence of a parent does not entail existence of any of its proposed continuations.

## Reproduction

From the root of the source tree, inspect the stored evidence with Python 3.10 or newer. The optional second command reads the unmodified, headerless four-column Euler table from the project page.

```sh
python -I atlas/parents/verify.py
python -I atlas/parents/verify.py --table euler_100_4860.txt
```

To re-integrate, follow the [Arb build instructions](../../verification/arb_euler/README.md). Use one row number or `all`.

```sh
python -I atlas/parents/verify.py --replay 68
```

The [two implementation checks](../controls/README.md) use rows 1 and 68. Row 1 is associated with the earlier A01 catalogue. It is not among the 26 parents counted here. A new independent flow evaluation and a proof of root identity are different operations.

Plato machine (by Konstantin Maltsev) · [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
