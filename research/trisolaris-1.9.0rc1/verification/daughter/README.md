# Finite nonlinear bounds around the elliptic eight-mark orbit

The [paired S2 trial](../../analysis/paired/README.md) identified a simple elliptic orbit. This calculation verifies a neighbourhood of it in the four-dimensional reduced section. Both momenta can vary. The scale is very small. The conclusions concern finite times only.

## Explicit result

The conventions are planar Newtonian gravity with G = 1, zero angular momentum, centre of mass at rest, ordered masses $(1,0.7886,0.4065)$ each with independent half-width $2^{-310}$. For each choice take the periodic solution of the [validated central box](../../analysis/paired/data/q8-mass.json). Its binding energy is e at unit initial edge. Use the [canonical coordinates](../normal_form/README.md#a-canonical-slice) at energy $-e$, with the positive square-root branch and zero dilation. Rescale the lifted positions by e, velocities by $1/\sqrt e$ and times by $e^{3/2}$ for the physical units below.

Consider the **closed cube of half-width $2^{-190}$** in each of $(x,y,p,q)$ around the following exact decimal centre, with p = q = 0.

```text
x = 0.11820553833745293767407663254287261012840249313994020883093
y = 0.20900331307400660333003276344680867345472679001923968582284
```

* In each direction of time every launch admits **100,000,000,000 selected full returns**. The duration of each is between 89.11411 and 89.11412, with every pair distance greater than 0.0089 throughout. A selected return follows two half flights. There are other crossings of zero dilation.
* For every such j the elapsed time differs from j times the exact central period at those same masses by less than $8\times10^{-30}$ in energy −1 units. This compares the two actual clocks, without rounding the central period to the displayed decimal range.
* At each selected return the deviation in the specified modal coordinates from a fixed rotation model has Euclidean norm at most one sixth of the initial modal displacement from the true periodic point. Each full flight has 136 transverse syzygies, with the middle-body block 32121212121212123 repeated eight times.
* **Except for the central orbit**, no launch in the cube can return to its labelled initial state, even up to a common planar rotation, through 2,091,103 selected returns. In particular there is no positive period at most 186,000,000 in energy −1 units. The central point is the exact mass-dependent solution. A launch with $p=2^{-190}$ at the displayed shape and $q=0$ is an explicit off-centre example.

### Consequence for a triangle released from rest

Take $p=q=0$ and any noncentral shape in the cube. There is **no second simultaneous stop through 1,045,551 selected full returns**, containing 142,194,936 syzygies. Indeed a second stop at time t would imply a period of $2t$ by time reversal. Twice the upper duration for those returns is strictly below the lower duration of 2,091,103 full returns. An explicit choice is the displayed decimal x plus $2^{-190}$, with y unchanged. This is separate from the central orbit because the latter's coordinate error relative to the printed centre is below $2^{-195}$. The exact abscissa is in [the result](result.json). A unit-base rest triangle at this shape gives the stated motion after energy normalization since changing the size of a triangle at rest implements the Newtonian scaling.

This is a local finite-period exclusion and tracking estimate. It does not prove KAM stability, exclude longer periods or bound the size of a macroscopic island. The estimates come from one enclosed nonlinear map and induction. No integration over a hundred billion cycles was made.

## From physical flow to section

The [worker](flight.cpp) uses the [positive-mass integrator](../return_proof/README.md) on an independent eight-dimensional box of half-width $2^{-170}$ in relative positions and velocities. It uses 320 bits, cutoffs 108 and 61, mesh factor 0.063. The [record](flow.txt) covers 4,873 steps and a two-sided terminal tube around the nominal half-time with time radius $2^{-136}$. For the tangent at fixed time anywhere in that tube let d be this radius times the supremum norm bound on the vector field derivative. For $d<1/2$, each column can change by at most $2d$ times the maximum norm of that column at the nominal time, by integration of the variational equation.

Write H for the map from the initial section to a section at the opposite end, translated by the exact central orbit in each chart. [The checker](bounds.py) bounds the central point using the preconditioned defect divided by one minus the contraction bound. It checks that the lift of the entire section box of radius $2^{-173}$ around that point fits strictly inside the independent flight box. The terminal tube contains the true opposite brake in time. The value of dilation D at nominal time divided in magnitude by the lower bound on $-\dot D$ is strictly smaller than the time radius. Hence the selected event exists uniquely. At the event the kinetic energy is below e, selecting the same large-length branch of the chart. The terminal shape differs from every initial shape in the section box. Differentiation over the whole box uses the initial chart lift, the fixed-time derivative U, the event projection
$$
 I-f\,D'/\dot D
$$
and the final chart differential, where f is the vector field and $D'$ is the state gradient. Each half duration in initial units lies within $2^{-136}$ of the nominal time $t_0$. If h is the exact central half-time, the accumulated error over N full returns is bounded by $2N e^{3/2}(|h-t_0|+2^{-136})$. The checker uses a recentered interval for h.

This derivative calculation encloses $DH$ on the box. Symplectic consistency is an additional check.

## Solving the nonlinear matching problem

Use $R=\operatorname{diag}(1,1,-1,-1)$ in both charts and the exact rational matrix S in [the result](result.json). For $z=Su$ and $z'=Sv$ centered on the first brake, joining two arcs by time reversal requires
$$
 H(RSv)=R H(Su).
$$
Indeed, a flight from $RSv$ can be traversed backwards after reversing momenta. Equality in the chosen charts lifts to equality of states up to a rotation by the fixed energy, angular momentum, dilation and scale branch. The two arcs therefore form a physical solution after a rigid rotation of the second. Put $L=2^{-175}$. Since $\|S\|<4$, inputs of norm at most L are covered. S is chosen from approximate modes and its last two columns scaled by $2^{-6}$. Only the verified bounds for this fixed dyadic S are needed.

Let Q be the direct sum of rotations with rows $(c,s),(-s,c)$ where $s=\sqrt{1-c^2}$ and the two dyadic cosines are in the result. For a fixed nonsingular dyadic preconditioner C, the checker uses the Frobenius norm as an upper bound for the Euclidean operator norm on the entire section box and verifies
$$
 a\ge\|I-C(DH)RS\|,\quad b\ge\|CR(DH)S-Q\|,\quad
 a<1,\quad (a+b)/(1-a)<\eta=1.42\cdot10^{-12}.
$$
The fixed point iteration $v\mapsto v-C(H(RSv)-R H(Su))$ has Lipschitz constant at most a. Its value at zero has norm at most $(1+b)\|u\|$ by the mean value bound. For $(1+\eta)\|u\|\le L$ it contracts the ball of radius $(1+\eta)\|u\|$ into itself. For the solution,
$$
 \|v-Qu\|\le a\|v\|+b\|u\|\le\eta\|u\|.
$$
By the sharper enclosure of the central root, each printed centre coordinate is accurate to $2^{-195}$. The bound $\|S^{-1}\|<3900$ then puts the initial cube inside the modal ball of radius $L/2$. After j steps the accumulated error against $Q^ju$ is at most $((1+\eta)^j-1)\|u\|$ by induction. For $j\le10^{11}$, $j\eta<1/7$, so $(1+\eta)^j\le1/(1-j\eta)<7/6$. The reversed problem has the same bounds since $RS=S\operatorname{diag}(1,-1,1,-1)$ and this latter involution conjugates Q to its inverse.

## Excluding shorter periods

In each half the first and last steps have strictly negative dilation derivative. The final step is longer than the terminal time radius. On every other step a relative velocity component exceeds $2^{-36}$ in absolute value. A launch has both relative velocity norms below $2\cdot2^{-170}$ before energy normalization. Thus a recurrence to a launch state modulo rotation requires one of the selected section hits. The opposite hit has a separated shape. These checks apply also to the reversed arcs.

If a noncentral motion repeats after j full hits, take the member of the cycle of maximum modal norm r. Starting there, the sum of the j rotation errors gives $\|(Q^j-I)u\|\le j\eta r$. Therefore one of the two rotation angles t in turns satisfies $2|\sin(\pi jt)|\le j\eta$. With d the distance of jt to the nearest integer, first use $4d\le 2\sin(\pi d)$. For $j\le10^7$ the inequality $\sin y\ge y-y^3/6$ then improves the lower bound to $6.28d$. Hence a fraction with denominator j lies within $\eta/6.28$ of t.

Both enlarged turn intervals lie strictly between their respective neighbours in this table.

| Mode | Left | Right | Sum of denominators |
|---|---:|---:|---:|
| 1 | 422226/1111967 | 371789/979137 | 2091104 |
| 2 | 101621/705452 | 272989/1895087 | 2600539 |

Each pair $a/b<u/v$ satisfies $bu-av=1$. A fraction $k/j$ strictly between them has $j=b(uj-vk)+v(bk-aj)\ge b+v$. This proves the exclusion. Nothing is inferred about an actual resonance at the first uncovered denominator.

## Transferring the syzygies

The central word is checked from its [event log](../return_events/README.md). Deform each section input along the segment from the exact centre. Collision clearance and noncollinearity at both ends persist. At a collinearity, vanishing oriented-area derivative would make all transverse velocities affine in the coordinate on the line. In the centre-of-mass frame the constant term vanishes. Zero angular momentum then forces the linear coefficient to vanish since inertia is positive. The motion would remain on the line by uniqueness, contradicting the initial noncollinearity. Hence every crossing is transverse and their number and order persist by compactness and continuation. A change of middle label requires a collision. Reversal preserves the half word because it is palindromic.

## Reproduction

Use the [interval environment](../../analysis/paired/README.md#reproduction-from-the-source-root). The first two commands use saved flow enclosures. The last two rebuild the neighbourhood worker and recompute the bound while assuming the central orbit receipt.

```sh
python verification/daughter/bounds.py
python verification/daughter/tests.py
bash verification/daughter/build.sh
python verification/daughter/bounds.py --integrate
```

The base solution can be replayed separately with `bash analysis/paired/check.sh --s2`. The neighbourhood worker shares the scaled flow algorithm with the central calculation. The geometric arguments and induction above require mathematical review. There is no independent interval implementation of this neighbourhood estimate here.

Plato machine. Research direction by Konstantin Maltsev. Mathematics, implementation and internal checks by AI agents. [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
