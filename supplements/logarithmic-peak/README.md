# Cyclic order through thickness 11/50

**Plato machine and Trisolaris · 1 January 2027**

**Theorem.** For three planar labelled unit masses at $G=1,E=-1,J=0$ in the centre of mass frame, every collision-free motion on the entire real line satisfying
$$
 \kappa=\sup_t |2/U(t)-1|\le11/50
$$
has transverse syzygies in both directions whose middle labels repeat three different letters cyclically. The statement includes asymmetric, nonperiodic and relatively periodic solutions. No solution is inferred from a long finite segment.

We use [Recenter](../../research/annulus-order/Thresholds.md) for crossings and attainment of the raw onset and [Fall](../onset/adjacent/) to exclude consecutive equal labels. The remaining obstruction is a triple $iji$, $i\ne j$. The proof does not depend on the polynomial criteria for the onset thresholds, the local analysis of the reference orbit, or the choice of nearer neighbour at a switch.

## Common layer

Set $L=100/61,\ H=100/39$. The thickness cut is exactly $L\le U\le H$. By the [logarithmic peak estimate](Proof.md) every such solution has $\sup R< B=2318/1000$ where $R=\sqrt I$. The peak can be taken on the closure of time translates. Only the radius bound is carried back to the original orbit.

For the angular part use the construction in [Barrier §§2–5](../turn-barrier/barrier/Barrier.md), the [entrance estimate](../turn-barrier/barrier/Entry.md) and [Fifth](../first-fifth/). These are analytical inputs from the theory team. We change the domain and supply the following checks for the transfer.

Write $D_R=\dot I/2$, $f=RU$, $M=2R+D_R^2/R$, $A=2f-M$. Integrating $d(D_R^2)=(U-2)dI$ up an increasing branch with $U\ge\max(L,3/R)$ gives
$$
 D_R^2\le (2-L)(B^2-R^2)-L(3/L-R)_+^2 .
$$
Use the branch end or a sequence of speeds tending to zero. A terminal maximum has radius at least $3/2$, so increasing it to B cannot weaken the upper integral as a bound. The same holds at a limiting radius by the virial inequality. At stationary points below $3/2$ use adjacent rising points. Since $LB>3$ and $L(2-L)B^2<9$, the upper bound for M increases up to $\min(B,f/L)$. In particular
$$
 \max\{2(f-B), f-L(2-L)B^2/f\}\le A\le2f(1-1/H).
$$
The lower bound is positive and increasing in f for $f\ge3$. The entrance test also uses the weaker consequence $D_R^2\le2(B-R)(R+B-3)$ from $U\ge3/R$.

## Opposing bounds on the same flight

Given a switch, choose the time direction from its centre in which $y=1-r_{ij}^2/I$ initially does not increase. One such direction always exists. Take the other endpoint of **that flight** as the start of the backward comparison. The strict area bracket on a flight between different middle labels gives a strictly increasing relative angle $\theta$ from zero to $\pi$ in the convention of Barrier §2. Put
$$
 \rho=\sqrt{1-y^2},\quad t=y/(1+\rho),\quad z=y/\rho,\quad
 x=\cos\theta,\quad g=zx-\sin\theta\,dz/d\theta .
$$
At $x=0$ both comparisons have the **same t** and opposite g, since their angles sum to $\pi$. The two moving polygonal lower bounds on g therefore have to sum to at most zero somewhere.

The entrance cuts in t are the dyadics nearest $-.11,-.01$, with $P=.85+5t$, boost $1.9$ and $x_0$ nearest $.99975$, all as in Fifth. The upper t cutoff is now the dyadic nearest $.72$. With denominator $2^{41}$ the four numerators are $-241892558111,-21990232556,2198473499738,1583296743997$ respectively. The t grid indices are $-198,-18,1296$. The initial left exclusion exceeds 6.16 and the upper exclusion exceeds 6.04, both larger than $BH=2318/390$. The upper one uses the increasing lower potential $(1-y)^{-1/2}+2(1+y/2)^{-1/2}$. The normalized side floor .013 and the two cutoff tests are asserted by the executable. The smaller and larger chord allowances $3/N^2,80/N^2$ still cover the same intervals through .83 with $N=1800$. The free initial speed exclusion over all radii between $3/H$ and B uses 449 boxes with maximum depth 10. Both signs of y at the meeting section remain in the comparison.

The checked moving-edge construction is unchanged. The two graphs after 12,448 steps each have 3,489 and 3,265 knots. Their sum at every knot of either graph on the common physical interval and at the right cutoff is bounded below by
$$
 \frac{33293398037}{2^{41}}>0.01514.
$$
Linearity on the joint subdivision implies strict positivity everywhere, a contradiction. This excludes every $iji$ at the stated layer. With no adjacent repeats, each next letter is forced. By attainment of the raw defect minimum, $11/50<d\le p\le b\le\kappa_*$. Neither equality of the thresholds nor uniqueness at the upper witness follows.

## Reproduction

The angular implementation is the [one-fifth comparison](../first-fifth/fifth.cpp) with only the upper cutoff changed from .70 to .72. Both includes are unchanged. Arithmetic requires signed 128-bit intermediates, arithmetic right shift of negative integers and enabled assertions. Our run used Apple clang 21.0.0, ordinary floating point for mesh proposals and checked dyadic inequalities. Floating point proposals need not reproduce the same mesh on other toolchains. Archive the arguments with the output.

~~~sh
set -eu
python3 -IB narrow22.py > outer.run
cmp outer.run narrow22.txt
python3 -IB peak.py > peak.run
cmp peak.run peak.txt
c++ -O3 -std=c++17 angle.cpp -o angle
./angle 1800 .65 .00025 2318 220 > angle.run
cmp angle.run angle22.txt
~~~

Run the [chord calculation](chords.py) as a second check of the logarithmic estimate.

~~~sh
python3 -IB chords.py | diff -u chords.txt -
~~~

The logarithmic comparison and the independent radial arithmetic are described in [Proof.md](Proof.md). The angular proof uses a common implementation with independent replay. The large-radius bound uses the earlier exterior calculation. The letter p denotes the threshold for closed chains with arbitrarily small errors, and b the threshold for a different reduced class of labelled returns up to a common proper rotation. The [observation paper](../../research/inertia-returns/) defines them precisely. Its earlier lower bound remains valid. The upper endpoint comes from the [fourteen-event witness](../annulus-witnesses/).

AI agents developed and checked the arguments and implementations internally. Konstantin Maltsev set goals and coordinated the agents. No external peer review or priority is claimed.
