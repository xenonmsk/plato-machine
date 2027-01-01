# A local brake return from an approximate release

For the planar Newtonian equations with $G=1$, supply three positive masses and a triangle at rest with vertices $(-1/2,0)$, $(1/2,0)$ and $(x,y)$ in body order. The input field T is the **full physical period** at that scale. The [input format](../arb_mass/README.md#supply-another-release) is shared with the positive-mass verifier.

## Reproduction

Use the [chain build dependencies](../arb_chain/README.md#requirements-and-build) and a new output path. From the repository root run

```sh
bash verification/return_proof/build.sh
v=verification/return_proof
input=verification/arb_mass/examples/inputs/S2.json
python "$v/proof.py" "$input" -o parent.json
python "$v/proof.py" "$input" --inspect parent.json
python "$v/proof.py" "$input" --replay parent.json
python "$v/tests.py" --receipt parent.json
```

The first Python call computes fresh enclosures. Inspection binds the input bytes and recomputes rational consequences of stored flow bounds. Replay requires an identical executable digest and identical calculation. A different build can produce a fresh certificate with a separate root identity test.

```sh
bash verification/return_proof/build.sh --arb
python "$v/proof.py" "$input" --monitors arb --profile lagrange -o control.json
python "$v/match.py" "$input" parent.json control.json
```

[The identity check](match.py) uses exact fractions. It first audits both receipts and then requires strict containment of one shooting box or its posterior enclosure in the other's uniqueness box at the same input. If the mass domains differ the conclusion applies to their intersection.

## API

- `--profile` selects the precision, state and variational cutoffs, default radius and mesh factor in [proof.py](proof.py). The scaled profiles are compact, standard, fine, exact and deep. The name exact identifies a profile only. All require strict inequalities.
- `--radius-bits r` sets the independent shooting half-widths in $x,y,T/2$ to $2^{-r}$.
- `--mass-bits b` with positive b covers the closed cube obtained by extending **each** of the three input masses by $2^{-b}$. The default 0 keeps all masses fixed. The initial triangle and period can depend on the masses.
- `--iterations k` proposes k numerical Newton updates with k between 0 and 4. The default is zero. The direct Arb backend requires zero. All validated integrations start afresh.
- The default monitors write separate raw records for [crossings](../return_events/events.py) and [encounter bounds](../approach/check.py). Inspect their mathematical conditions with the corresponding tools. The core receipt checks their framing and hash only. An unresolved word can accompany a valid existence result. For diagnostics, builds with `--events` and `--bare` take the matching options `--monitors events` and `--monitors bare`.

A successful inclusion proves a locally unique collision-free rest-to-rest root with least labelled period. The reported invariant period $T^*=T|E|^{3/2}$ is the physical period after scaling to $E=-1$. The initial unit-edge periods of different releases need not use the same energy. No statement about a marked period, winding vector, prediction window or enumeration follows automatically. Failure is inconclusive.

## Arguments shared by both backends

The [shooting and terminal tests](../arb_mass/README.md#what-is-checked) apply unchanged. For every fixed admissible mass triple, the centre defect encloses the trajectory of that triple, and the full variational step encloses the derivative over the input box. All force coefficients, Jacobians, error bounds and terminal projections use the mass interval. A fixed numerical step proposal can be used for the whole cube.

The first tube has strictly negative derivative of dilation and a simultaneous rest at its initial endpoint. On every subsequent interior step the worker halves the trial time until a velocity component excludes zero on the entire tube. The final step must also exclude rest by velocity or have strictly negative dilation derivative throughout. The two-sided terminal time tube uses strict decrease of dilation. The three terminal velocity conditions suffice by angular momentum conservation and a nonzero lever for the remaining component. Time reversal at both brakes supplies the full physical return. A smaller labelled period would imply an intermediate simultaneous rest.

For $r=q_1-q_3$, $s=q_2-q_3$ and $w=r-s$, put $F(z)=z/|z|^3$. The three rows of acceleration in this order are given by the following matrix on $F(r),F(s),F(w)$ with masses $a,b,c$.

```math
\begin{pmatrix}
 -a-c & -b & -b\\
 -a & -b-c & a\\
 -c & c & -a-b
\end{pmatrix}
```

Only r and s are independent initial coordinates. The column of the augmented tangent matrix that represents the step-centre error is transported by the same mean-value bound as the launch uncertainty.

## Two integration routes

1. [Scaled coefficients](weighted.hpp) use the pairwise Taylor recurrence, fixed-point centres and [absolute tail majorants](../arb_chain/bounds.md). The state recurrence applies the displayed mass matrix to the three normalized pair series. The two independent rows of the variational recurrence use the derivative of those same accelerations with $dw=dr-ds$. The state and Jacobian tail bounds use absolute upper bounds on the corresponding mass coefficients. Consecutive augmented matrices are multiplied in balanced blocks to limit interval inflation.
2. [Direct Arb integration](frame.hpp) uses the independent two-vector Taylor recurrence from [flow.hpp](../arb_euler/flow.hpp) with Taylor remainders on Picard tubes. In normalized coordinates the local Jacobian generator has norm at most one when $h^2\|D_q a_{\rm phys}\|_\infty<1$, so the normalized tangent column has norm below three. At every step write the accumulated derivative and error as $K Z$, where K is a point basis with an identity affine row and column. For an augmented local step M take the new basis H from the midpoint of the linear part of $M K$. Verify invertibility of H. Then enclose
   $$
   Z_{\rm new}=\bigl(I+H^{-1}(M K-H)\bigr)Z .
   $$
   This is an exact change of basis before outward rounding. It keeps the coordinate change on a small defect.

Both routes share Arb enclosures of the Picard tubes, the physical model, boundary conditions, monitor logic and final contraction test. Agreement checks different representations of the flow, truncation errors and tangent transport. It cannot rule out a shared modelling or verification error.

Plato machine (by Konstantin Maltsev) · [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
