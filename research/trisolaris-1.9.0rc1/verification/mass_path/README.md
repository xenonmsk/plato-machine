# Recovering masses from a release shape

Newtonian gravity, three labelled planar bodies, zero launch velocities, $G=1$. Fix $q_1=(-1/2,0)$, $q_2=(1/2,0)$ and $q_3=(x,y)$ with $y>0$. Write the ordered masses as $(1,b,c)$. Multiplying all masses by the same positive factor merely rescales time. Here **both mass ratios vary independently**.

## What this calculation establishes

On each of the following closed parameter squares there is a real analytic branch of collision-free periodic brake orbits, locally unique in the stated shooting neighbourhoods. Each has a least labelled period $T$. The release map $X:(b,c)\mapsto(x,y)$ is injective there. Its inverse is analytic in the interior of its image. Each image contains a full closed square of the indicated radius in the maximum norm.

| Anchor | Mass ratios $(b,c)$ | Mass radius | Shape radius | Minimum slope | $\det DX$ | Separation |
|---|---|---|---|---|---|---|
| [s01](examples/s01.json) | (1, 1) | 2⁻³⁴ | 2⁻³⁹ | > 0.047 | (0.00782, 0.01071) | > 0.00941 |
| [unequal](examples/unequal.json) | (1.001, 0.998) | 2⁻³⁴ | 2⁻³⁹ | > 0.049 | (0.00798, 0.01085) | > 0.00920 |
| [target](examples/target.json) | (1.1, 0.9) | 2⁻⁴⁰ | 2⁻⁴⁴ | > 0.086 | (0.01110, 0.01179) | > 0.00388 |

The exact centre of the guaranteed shape square is the first two rational entries of `result.center` in each receipt. Minimum slope means a lower bound on $\|X(m)-X(m')\|_\infty/\|m-m'\|_\infty$ for distinct mass pairs in that square. The physical period decreases strictly with c at fixed b on each patch. At the first patch the enclosure for $\partial T/\partial c$ lies in (−0.852, −0.599).

The unit edge stays strictly longest and the other two lengths are distinct throughout each patch. Folding x to its absolute value therefore preserves injectivity on each patch. The three y ranges are disjoint. In the normalized release plane the three squares together give area at least $2^{-75}+2^{-86}$ **when masses may vary**. No positive area at fixed masses follows. The squares are small. They do not establish one connected branch between the three centres, stability throughout each square, global mass uniqueness for any given triangle or an amplitude estimate for an elliptic island.

The centres are identified with the [existing single-shooting examples](../arb_mass/examples/README.md) by strict inclusion at the nominal masses. For the target, the earlier result had independent half-width 2⁻⁷⁰ in each mass. On the slice $m_1=1$ the new half-width is larger by $2^{30}$.

## An inverse problem with an exact rational release

From the repository root, the following command uses the stored derivative bounds.

```sh
python verification/mass_path/infer.py s01 0.0026853656888 0.42051392341346
```

These terminating decimals specify the third vertex exactly. There is a pair of mass ratios on the verified branch giving this particular triangle a collision-free periodic return. The output encloses $b-1$ in $[-9.23,-8.89] \times 10^{-12}$ and $c-1$ in $[-5.70,-1.37] \times 10^{-12}$, hence $b<c<1$. Even the order of the masses is determined locally. The mass ratios themselves need not be rational. The conclusion relies on the measured shape being an exact input, with no tolerance for measurement error.

For any point z in a guaranteed square, [the inverse solver](infer.py) first checks the stored arithmetic and the domain. The argument below guarantees a unique mass displacement p on this branch. It then intersects the starting square repeatedly with the interval enclosure of $N(z-X(m_0))+(I-NDX)p$. The derivative box also encloses the Jacobian averaged over the straight segment in parameter space. The solver rounds the enclosure outwards to a grid of step $2^{-200}$ before each intersection. Thirty-two iterations refine the result. The number of iterations affects tightness only.

## Reproduction

Use the [Arb installation](../arb_mass/README.md#try-a-known-solution) and Python 3.10 or later. From the repository root run

```sh
bash verification/mass_path/build.sh
cd verification/mass_path
python tests.py
python certify.py ../arb_mass/examples/inputs/s01.json ../arb_mass/examples/proofs/s01.json --inspect examples/s01.json
python certify.py ../arb_mass/examples/inputs/s01.json ../arb_mass/examples/proofs/s01.json -o fresh.json
python certify.py ../arb_mass/examples/inputs/s01.json ../arb_mass/examples/proofs/s01.json --repeat -o second-mesh.json
python certify.py ../arb_mass/examples/inputs/target.json ../arb_mass/examples/proofs/target.json --mass-bits 40 -o wider.json
```

For another anchor provide a release record and a successful single-shooting receipt at the same input. The first mass must equal one. Choose the exponent with `--mass-bits`. Increase it to try a smaller mass square. A failed enclosure is inconclusive. The implementation conservatively requires a unique longest base and distinct other side lengths. `--replay examples/s01.json` repeats the patch integration and requires the same binary digest and stored result. Rebuilds can differ across toolchains. For new builds use `-o` and check the resulting bounds.

[The second mesh](examples/s01-repeat.json) uses 249 arcs instead of 224 and the same method. `python secants.py` checks two [additional single-shooting controls](checks) at mass displacements 2⁻⁵⁶. For each displacement the period and position predicted by integrating the derivative bounds lie inside the new single-shooting uniqueness box. The secant then uses the sharper posterior bounds. This comparison changes the shooting system and shares the Arb flow implementation. To regenerate both controls, build `verification/arb_mass/build.sh` with Bash from the repository root, then run `python secants.py new-controls` from this directory.

The tests and `--inspect` take the stored interval flow, derivative and operator bounds as hypotheses. They check exact rational consequences, identity with the anchor, the input bindings and examples. Fresh validation of the dynamics requires running the C++ worker. Recheck the anchor separately with the [single-shooting verifier](../arb_mass/README.md).

## Why the bounds suffice

### Short arcs and mass derivatives

All computations use relative positions $r=q_1-q_3$, $s=q_2-q_3$ and their velocities. The [mass-dependent equations](../arb_mass/README.md#enclosing-a-family) are integrated on a fixed dyadic mesh. A nominal state is stored at each endpoint. Its forward defect at the centre masses includes the time Taylor remainder of order 88 on a Picard tube and all rounding. New Picard tubes cover the full input box at every node and the entire mass square. The trajectory need not close at the nominal values.

Let $F(u)=u/|u|^3$. At fixed state the acceleration derivatives for b and c are respectively

```math
(-F(s)-F(r-s),-F(s)),\qquad(-F(r),-F(s)).
```

Use normalized variables (position, h times velocity) and time divided by the step length h. Enforce $h^2\|D_q a\|_\infty<1$ on the tube for the acceleration a. Then the normalized generator has norm at most one. Each homogeneous tangent column has norm less than three. Each mass column at fixed initial state starts at zero and has norm at most $3h^2\sup\|D_m a\|_\infty$ with the corresponding column norm. The Taylor remainder of order 24 for a mass column uses its order-24 coefficient at zero tangent on the tube, enlarged by the absolute homogeneous coefficient row sum times the latter bound. This follows from linearity of the inhomogeneous variational equation in its initial tangent. Undo the velocity scaling only after adding the remainders.

### Linear boundary problem

Let $u=(\Delta x,\Delta y,\Delta\tau)$ be the release and half-time correction and $z_i$ the state correction at node i. Set $z_0=L u$ by the affine launch relation. Actual rest is tested after a small signed flow of duration $\Delta\tau$ from the last node. The projection P keeps three terminal velocity coordinates. A fourth coefficient of angular momentum stays strictly away from zero there, so angular momentum conservation forces the omitted velocity to vanish.

Write $A_i,H_i$ for dyadic point approximations to the local state and mass derivatives. Let d be the nominal terminal vector field rounded to a point in the projected rows. The reference linear boundary system with seam sources $e_i$ and terminal source $e_N$ is

```math
 z_{i+1}=A_i z_i+e_i,\qquad
 P(z_N+d\Delta\tau+e_N)=0.
```

Its inverse G is computed in blocks. For $U_{j:i}=A_{j-1}\cdots A_i$ and unit vector $e_3$ in the half-time coordinate, enclose the inverse of $J=P(U_{N:0}L+d e_3^\top)$. Its existence is mandatory. A seam source contributes $-J^{-1}P U_{N:i+1}e_i$ to u. A terminal source contributes $-J^{-1}P e_N$. Propagating each contribution forward and adding the identity at its seam gives the other blocks. Arb encloses every multiplication. This avoids the large cancellations encountered when a single initial rectangle is propagated for the full half-period.

### Uniform contraction

With mass displacement $p=(b-b_0,c-c_0)$ of maximum norm at most w, the exact nonlinear equations have the fixed point form

```math
 Z=S p + G R(Z,p),\qquad S=G H,
```

where Z stacks u and all free nodes. The terminal row of H vanishes. R is the true flow residual after subtracting the reference linear terms. Its value at zero is bounded by the nominal defect vector D. With positive component weights W from the row sums of S, work on $|Z|\le w W$. Using componentwise absolute bounds, compute

```math
 E=D/w+|D_Z R|W+|D_p R|\mathbf 1,\qquad B=|G|E.
```

In the terminal shift let $t=wW_\tau$, $a=t\max(1,\sup\|D_q a_{\rm phys}\|_\infty)<1/2$. The derivative of the signed short flow differs from the identity by at most $e^a-1\le2a$ in operator norm. Each mass column is bounded by twice t times the supremum of its forcing. The time derivative is the vector field on the terminal tube.

The worker requires every entry of $|S|\mathbf 1+B$ to be strictly less than W. This gives a self-map with weighted contraction ratio at most $k=\max_j B_j/W_j<1$. At the nominal masses the weighted root displacement is at most $\max_j (|G|D)_j/W_j$ divided by $1-k$. The resulting release and half-time enclosure must lie strictly inside the old uniqueness cube.

The fixed point depends real analytically on masses by the implicit function theorem, since all arcs exclude collisions and the linearization of the fixed point equation is invertible. For each mass column its derivative Y satisfies
$Y=S_{:j}+G(D_Z R\,Y+D_{p_j}R)$.
The affine contraction on the right preserves $|Y|\le W$. Thus $|Y-S_{:j}|\le B$, giving the reported derivatives. This argument includes time variation at the final brake.

Strict decay of the mass-weighted dilation isolates launch. Subsequent tubes exclude simultaneous rest by velocity or form a final suffix on which dilation decreases strictly. This suffix contains the last whole arc and both signs of the time adjustment. Hence no brake occurs before the terminal one. Time reversal gives least labelled period $2\tau$ as in the [least-period argument](../arb_mass/README.md#least-period).

### Inverting the shape map

Let N be the exact inverse of the midpoint of the enclosed derivative of X. Check $k_X=\|I-N DX\|_\infty<1$ uniformly. The mean value inequality gives a minimum slope $(1-k_X)/\|N\|_\infty$. For a prescribed shape z the map $m\mapsto m-N(X(m)-z)$ contracts on the mass square. It maps that square into itself whenever the distance of z from $X(m_0)$ is less than w times the minimum slope. The code subtracts the error between the printed centre and $X(m_0)$ and rounds down to a strictly smaller dyadic radius. This proves the asserted coverage and uniqueness on the branch. The [rational calculation](certify.py) uses exact fractions for this step.

Plato machine (by Konstantin Maltsev) · [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
