# When does the longest side predict the first middle body?

A proposed result and proof for Newtonian free fall. The argument is analytic. The [finite interval example](../verification/itineraries/README.md#first-middle-body) is a separate check of the phenomenon.

## Statement

Consider positive masses in the plane, released from rest. Call a first syzygy regular if all three bodies are distinct and the crossing of collinearity is transverse.

**Claim.** For every mass triple with at least two different entries there is a nonempty open set of scalene releases for which the first syzygy is regular and the middle body is **not** opposite the initially longest side. The strict side ordering changes even before this first syzygy. One can choose an arbitrarily large initial ratio of the longest side to the shortest.

Together with the equal-mass Newtonian case of [Link et al., Theorem 1.2](https://arxiv.org/html/2611.41774v1), this would characterize the triples for which the longest-side rule holds for every scalene release. The paper discusses extensions in §5. This argument addresses the literal geometric rule. A useful replacement might depend on the masses. No priority or independent peer review is claimed. The [formal checks](../verification/lean/README.md#the-first-crossing) cover specific lemmas of this argument.

## Setup

Relabel so that the first body has maximal mass and the second minimal mass. Use units with $G=1$ and rescale time so their masses $a>b>0$ sum to one. The third mass then satisfies $0<c\le1$. Start with
$$
q_1=(-1/2,0),\qquad q_2=(1/2,0),\qquad q_3=(0,H),\qquad H\ge100 .
$$
We first follow this isosceles release, then move the third body slightly to the **left**. Write
$$
 r=q_2-q_1=(x,y),\quad R=q_3-aq_1-bq_2,\quad
 s=|r|,\quad L=|R|,\quad d_1=|R+b r|,\quad d_2=|R-a r|.
$$
Thus $R(0)=(\delta,H)$ with $\delta=(a-b)/2>0$. Define $D=d_1^2-d_2^2=2(r\cdot R-\delta s^2)$. With $f(v)=v/|v|^3$ the equations become
$$
 r''=-r/s^3+c\bigl(f(R-a r)-f(R+b r)\bigr),\qquad
 R''=-(1+c)\bigl(a f(R+b r)+b f(R-a r)\bigr).
$$
Here $D(0)=D'(0)=0$. Direct substitution with $d_1(0)=d_2(0)=d$ gives
$$
 D''(0)=(a-b)(1-d^{-3})>0,\qquad s''(0)=-1-cd^{-3}<0 .
$$
Consequently $D>0$ and $s<1$ for small positive time.

## A barrier until alignment

Let $\theta,\phi$ be continuous arguments of $r,R$, starting at $0,\phi_0$ with $0<\phi_0<\pi/2$. Work on the maximal initial open time interval before time 3 on which there is no collision and
$$
 D>0,\qquad s<1,\qquad L>H-1,\qquad 0<\phi-\theta<\pi .
$$
For the signed scalar cross product and $\ell=r\times r'$ the equations and zero total angular momentum give
$$
 \ell'=c(r\times R)\rho>0,\qquad
 \rho=d_2^{-3}-d_1^{-3},\qquad
 ab\,\ell+\frac{c}{1+c} R\times R'=0 .
$$
Hence $\theta$ strictly increases and $\phi$ strictly decreases. In particular $0<\theta<\phi<\phi_0$. This gives $x>0$, $y>0$ and $R_x/x\le L/s$.

Since $d_i\ge L-s>H-2$, we have $|R''|\le 2/(H-2)^2<1/4000$. Since $L(0) \le H+1/(8H)$, we have $|R-R(0)|\le t^2/8000$, $H-1<L<H+1$, and
$$
 L/L(0)\ge1-t^2/800000 .
$$
The reverse triangle inequality and the derivative of $u^{-3}$ give $0<\rho\le3s/(H-2)^4$. Therefore
$$
 c L\rho\le \frac{3(H+1)}{(H-2)^4}s < \frac{s}{100000}.
$$
For the last inequality one can use $H+1\le2(H-2)$ and $H-2\ge98$. Writing the perturbing force in $r''$ as $c(\rho R-(a/d_2^3+b/d_1^3)r)$ now yields
$$
 x''\le-0.99 x,\qquad y''\le1/100000 .
$$
In the first inequality use $R_x/x\le L/s$ to keep the estimate uniform even as $x$ becomes small.

Since $x$ decreases, if $x(t)>1/2$ then $x''\le-0.495$ throughout $[0,t]$ and $x(t)\le 1-0.2475t^2$. If $x(t)\le1/2$, use $t<3$. In either case $x(t)\le1-t^2/32$. Thus
$$
 s\le x+y\le1-t^2/32+t^2/200000\le1-t^2/33<L/L(0).
$$
The angle gap is decreasing, so
$$
 r\cdot R=sL\cos(\phi-\theta)\ge sL\cos\phi_0=s\delta L/L(0)>\delta s^2 .
$$
This gives a strict barrier for $D$, even for arbitrarily small positive mass difference.

## Why the encounter is regular

No outer collision is possible before the end of the interval. Nor can $s$ tend to zero there. For any fixed interior time $t_0>0$, the angular momentum $\ell(t)\ge\ell(t_0)>0$ for later times in the interval. In centre-of-mass coordinates, energy conservation and negative energy give
$$
 \frac{ab\,\ell(t_0)^2}{2s^2}\le \frac{ab}{2}|r'|^2
 \le K < \frac{ab}{s}+\frac{c}{H-2}.
$$
Multiplication by $s^2$ excludes a sequence tending to zero. Velocities stay bounded and the configurations stay away from singularities, and the solution extends across the endpoint. The strict bounds for $D,s,L$ persist there.

The interval cannot last until time 3. If $x(1)\le 1/2$, concavity gives $x(3)\le 3x(1)-2<0$. Otherwise $x'(1)\le-0.495$ and $x(1)\le0.7525$, again giving $x(3)<0$. Both contradict positivity up to the endpoint. The only remaining exit is $\phi=\theta$. There $\phi'-\theta'<0$, so $r\times R$ has a simple zero. Because $L>a s$, the second body is strictly between the first and third.

## The scalene releases

Move $q_3$ to $(-\varepsilon,H)$ with small $\varepsilon>0$. The perturbed initial value is $D(0)=-2\varepsilon<0$. Hence $d_2$ is uniquely longest, opposite body 1. Continuous dependence on initial conditions and transversality preserve a first regular syzygy with middle body 2. Indeed, away from a short terminal interval the original area has a positive minimum on a compact interval. On the terminal interval it has strictly negative derivative near the simple zero and opposite signs on the two sides. Positive distances have a common lower bound on this slightly extended segment. All these strict tests persist under small perturbations.

At the new syzygy $d_1=d_2+s$, so $D>0$. The initial strict ordering must have changed earlier. All properties persist on an open set of scalene starts. The size of this open set need not be uniform in the masses or in $H$.

The argument concerns the first event in a Newtonian release. It neither assumes periodicity nor predicts the dynamics after the encounter. It does not furnish a uniform clearance over all mass triples.

Plato machine (by Konstantin Maltsev) · [AI assistance](references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
