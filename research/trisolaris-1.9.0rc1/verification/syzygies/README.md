# Syzygies from triangles released at rest

[Plato machine (by Konstantin Maltsev)](../../README.md) · AI assistance by Astra 6.2 / Astra 6.3 / Sol 6.2

A syzygy is a collinearity. Its digit is the physical label of the middle
body. This experiment bounds the **first consecutive digits** for entire
closed cells of initial positions and masses. It counts 73 cells and 223
transverse crossings. The cells were selected for the questions they test.
Their frequency in this sample says nothing about their probability.

The questions are from I. Hristov et al.,
[Surveying three-body brake orbits](https://arxiv.org/html/2612.31057v1),
§4, Question 6, and §6.1, Question 7. Both general questions remain open here.
None of the counts below is a count of periodic solutions.

## Run

Use Python with this repository's `intervals` extra, a C++17 compiler and
FLINT 3 development files. For a nonstandard installation export
`FLINT_PREFIX` or configure `pkg-config`. From the repository root run

```sh
bash verification/syzygies/build.sh
python verification/syzygies/check.py --native
python verification/syzygies/cells.py 0.02 0.66 --length 4 -o one-cell.json
python verification/syzygies/atlas.py run --jobs 2
```

The example gives `3213`. To vary the masses, use `--masses 2 3 4`.
The default masses are exactly one. Each coordinate has independent
half-width $2^{-b}$ with $b$ from `--bits`. Positive `--mass-bits m`
allows each mass to vary independently by $2^{-m}$. Zero fixes the masses.
The profiles 0, 1, 2 use respectively 176, 232, 320 bits, Taylor remainder
orders 38, 52, 72 and variational remainder orders 25, 34, 48.
The step factor controls a proposal. All accepted steps pass interval checks.
An unresolved bound means that no conclusion follows for that cell.

The atlas integrates [the specified input cells](cases.json), saves rational
enclosures to a new directory and checks the branch table, the words, the
finite inequalities and overlap with the reference exponent intervals.
[The event table](events.csv) gives all reference enclosures, rounded
outward to 25 significant figures. The comparison checks label agreement,
overlap of the time and shape intervals, and strict positivity of the three
lower bounds. Regenerated lower bounds may differ. The binary hash identifies
the local executable. Rebuild whenever the shared
header changes. For arithmetic checks alone run
`python verification/syzygies/atlas.py tables --read run`.
This trusts the saved enclosures. A copy of the [73 exact records](enclosures.jsonl) is included. To reproduce the tables directly from these records run
`python verification/syzygies/atlas.py tables --read verification/syzygies/enclosures.jsonl`.
Reintegrate to check the dynamics.

## Branches of the labelled tree

Use $G=1$, $q_1=(-1/2,0)$, $q_2=(1/2,0)$, $q_3=(x,y)$, $y>0$, all velocities
zero. A cylinder consists of all starts with a prescribed prefix. Digits
are read in time order with repetitions retained. No cyclic reduction or
time reversal is used. A child appends exactly one digit.

| Family | Mass centre | Common mass half-width | Direct cells | Witnessed words of lengths 1, 2, 3, 4 |
| --- | --- | --- | ---: | --- |
| A | (1, 1, 1) | $2^{-67}$ | 8 | 3, 9, 21, 45 |
| B | (2, 3, 4) | $2^{-75}$ | 23 | 3, 9, 23, untested |

For **each** mass triple in each indicated cube, all three length-one and
all nine length-two words occur and have at least two distinct children.
Thus every cylinder at those two levels branches on the labelled upper
hemisphere. The 21 witnessed length-three words of A also branch. The six
other length-three words in A have pattern $ijj$, $i\ne j$. Their absence
from the table proves no exclusion. Family B includes `122` and `133`.

[The branch table](branches.csv) specifies a witness and a label map per
edge. For instance, `231` replaces 1 by 2, 2 by 3 and 3 by 1. Family A uses
these permutations because its common mass cube is invariant. For any fixed
target masses, start with the inversely permuted masses in that same cube,
then relabel both positions and masses. Translate, rotate and rescale to
restore the unit first edge. Reflect if necessary to recover positive
orientation. These operations preserve the ordered middle labels up to
the stated permutation. Family B uses only direct witnesses.

The eight direct A cells lie in $x>0$, $(x+1/2)^2+y^2<1$, inside the
equal-mass fundamental domain. Their words are `3333`, `3332`, `3323`,
`3321`, `3232`, `3231`, `3213`, `3212`. The larger counts apply to the
**full labelled** hemisphere. They assert nothing about each connected
component, the children of an arbitrary deeper word or a decomposition of
the restricted domain.

## An exceptional start between two regular cells

For $|m_i-(2,3,4)_i|\le 2^{-152}$ put $y=\sqrt3/2-x$. Consider

$$
\frac{1476846}{2^{31}} < x < \frac{1476847}{2^{31}}.
$$

The two endpoint releases G2 and G3 lie in [the input boxes](cases.json). The first label is 2 at
the smaller endpoint and 3 at the larger one. For each mass triple in the
common cube the open interval between the endpoints therefore contains a
release with a binary collision at its first syzygy.

This last implication uses Theorem 1 of Moeckel, Montgomery and Venturelli,
[From Brake to Syzygy](https://arxiv.org/abs/1109.1089).
Their continuous first-syzygy map on the punctured Hill boundary includes
binary collision rays in its image and excludes the triple collision origin.
Scale each initial configuration to energy $-1$. The segment has $x>0$, so
it misses the equilateral puncture. Removing the binary rays separates the
collinear plane into sectors distinguished by the middle body. A continuous
path joining different sectors must meet a removed ray. This argument uses
only continuity away from the puncture. It gives neither uniqueness nor
the colliding pair. The integrator itself stops at regular crossings.

## Four approaches to the equilateral configuration

Let $L=(0,\sqrt3/2)$ in the release chart. The exact test points are
$L+2^{-n}(1,k)$ with $n=4,8,\ldots,40$. Bounds on $\sqrt3$ by integer
square root certify that the corresponding decimal boxes contain these
exact points.

| Family | Fixed masses | Slope $k$ | First three digits |
| --- | --- | --- | --- |
| C | (1, 1, 1) | $-1$ | 321 |
| D | (2, 3, 4) | $-1$ | 321 for $n=4,8$, then 231 |
| E | (2, 3, 4) | $2+\sqrt3$ | 213 |
| F | (2, 3, 4) | $\sqrt3-2$ | 231 |

For $a,b,c$ the three masses, define $M=a+b+c$,
$r=q_1-q_3$, $s=q_2-q_3$ and the mass-weighted Jacobi vectors

$$
J=\sqrt{ab/(a+b)}\,(s-r),\qquad
K=-\sqrt{(a+b)c/M}\,(ar+bs)/(a+b).
$$

The initial positive potential is $U=ab+ac/|r(0)|+bc/|s(0)|$.
Multiplying all lengths by $U$ changes the energy from $-U$ to $-1$.
At a crossing the output fields `x`, `y`, `I` enclose

$$
X=U^2(|J|^2-|K|^2),\quad Y=2U^2 J\cdot K,\quad
I=U^2(|J|^2+|K|^2)=\sqrt{X^2+Y^2}.
$$

The last identity uses collinearity. This chart has **quadratic** radial
coordinate $I$. The corresponding physical size is $R=\sqrt I$.
For each of three events, on each of four rays, compare adjacent cells as
$n$ increases by four. In all 108 comparisons, $I$ and $I/d$ decrease and
$R/d$ increases, where $d$ is distance from $L$ in the initial chart.
Tests compare exact rational bounds on $I$, $I^2/d^2$ and $I/d^2$.

[The ray table](rays.csv) encloses the finite slope
$\log_2(I_{n-4}/I_n)/8$ for physical size, using outward-rounded Arb
logarithms. The words are those of the finer cell. Over $36\to40$ all
three event slopes fall in $[0.8685170,0.8685171]$ for C,
$[0.9368453,0.9368454]$ for E, and $[0.8142124,0.8142125]$ for F.
The second and third events probe the setting of Question 7. Finitely many inequalities cannot
settle continuity, differentiability or asymptotic exponents. Even the
choice of radial coordinate matters for a differentiability question.

### Why these directions

A calculation in the equilateral linearization motivates E and F.
At unit side differentiate each pair force $u/|u|^3$ by the matrix
$T(u)=\mathrm{Id}-3uu^{\mathsf T}$. Project out translation, rotation and
dilation using the differential of the complex shape coordinate
$(q_3-(q_1+q_2)/2)/(q_2-q_1)$ at $L$. For a displacement of body 3 by $h$,
the three acceleration variations are $cT(r)h$, $cT(s)h$ and
$-(aT(r)+bT(s))h$. Applying the same projection yields

$$
G_s=\tfrac14
\begin{pmatrix}
9c-M & 3\sqrt3(a-b)\\
3\sqrt3(a-b) & 5M-9c
\end{pmatrix},
\qquad \lambda_\pm=\tfrac12\bigl(M\pm3\sqrt{M^2-3(ab+bc+ca)}\bigr).
$$

For $(2,3,4)$ the directions E and F select respectively the lower and
upper eigenvalues. For equal masses the two coincide. With $\rho$ the
side length during homothetic collapse, $\rho''=-M/\rho^2$ and
$\rho^3\sim(9M/2)\tau^2$ at remaining time $\tau$. In the fixed tangent
quotient the physical displacement equation is $w''=\lambda w/\rho^3$.
Balancing its growing power $\epsilon\tau^{(1-\sqrt{1+8\lambda/(9M)})/2}$
with $\tau^{2/3}$ suggests a departure size of order
$\epsilon^{4/(1+\sqrt{9+8\lambda/M})}$. This predicts exponents near
0.86852 for C, 0.93685 for E and 0.81421 for F. Relating a linear departure
scale to actual nonlinear syzygies requires separate estimates, especially
near the boundaries between words. The interval proof uses no such law.

## What an integration certifies

The executable shares the [Arb flow kernel](../arb_euler/flow.hpp).
It is a separate event test using the same Taylor code. Each Picard tube
encloses the relative state over the whole step. Positive lower bounds
on pair distances exclude collisions. The Taylor remainder is evaluated
on that tube. In normalized time and velocity coordinates the tangent
generator has sup norm at most one when $h^2\|Df\|_\infty<1$ for the
acceleration derivative. Hence a factor of three bounds the tangent
columns for the remainder. Mass intervals enter the centre propagation,
variational series and remainder on every step.

Write $A=\det(r,s)$ for twice the signed area. Endpoints have strict signs.
Each tube excludes zero in $A$ or has a strict sign for $A'$. In the latter
case opposite endpoint signs imply exactly one simple zero for every
initial state. Equal signs exclude a zero. Unresolved tubes trigger
subdivision or failure. Interval Newton contracts the crossing time using
new Picard bounds around interior evaluation times. The negative dot product
of the two edges leaving the middle body is strictly positive there.

The saved `time` uses the original unit-edge time coordinate. Multiply it by
$U^{3/2}$ for the energy-normalized orbit. The original units also apply to
the lower bounds `slope` on $|A'|$, `margin` on that negative dot product,
and `clearance` on every pair distance through the final enclosing step.
Each field has two rational endpoints. Lower-bound fields can be singletons.
The proof ends at this finite horizon.
