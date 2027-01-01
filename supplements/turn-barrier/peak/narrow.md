# A fixed upper bound on the size at thickness 0.18

Use three planar unit masses, G=1, barycentre at rest at zero, E=−1 and J=0. Let a complete collision-free trajectory stay in $L=100/59\le U\le H=100/41$ throughout. This is exactly the layer of thickness at most $9/50$. Then
$$
 \sup_t\sqrt{I(t)}<2.63,\qquad I=\sum |q_i|^2 .
$$
No boundedness, periodicity or syzygy assumption is needed. This is an interior bridge for an angular comparison with a prescribed size cap. It does not assert the angular conclusion.

## Selecting a peak without assuming compactness

Let x be any shortest-pair vector at the proposed starting instant, y the vector from the pair midpoint to the third mass, $a=|x|$, $R=|y|$. Keep the labels fixed while following a radial arc. With $b=x\wedge\dot x$, $j=y\wedge\dot y=-3b/4$, let
$$
 E_b=1/a-|\dot x|^2/4=1-V+\dot R^2/3+j^2/(3R^2),
 \qquad V=|y+x/2|^{-1}+|y-x/2|^{-1}.
$$
For $R>a/2$ one has
$$
 2/\sqrt{R^2+a^2/4}\le V\le V_+(R,a)=2R/(R^2-a^2/4).
$$
These are the extremal orientations by convexity. At the starting instant $a\le3/L=1.77$. If $R\ge3.10$, the potential floor and $1/1.2+V_+(3.10,1.77)<L$ give $a<1.2$. While $R\ge2.5$ on this component it cannot reach $A_0=1.2$ by $1/A_0+V_+(2.5,A_0)<L$.

For $R\ge r\ge2.5$, $a\le A_0$, the following elementary estimates suffice:
$$
 -R^2\ddot R\ge k(r):=3-\frac9{16r(1-V_+(r,A_0))}-\frac{9A_0^2}{8r^2}>0 .
$$
Indeed $b^2\le4(a-E_b a^2)\le1/E_b$, $E_b\ge1-V_+(r,A_0)>0$. The inward gravitational term in $-R^2\ddot R$ before subtracting $j^2/R$ is three times the average at $\pm z$ of $(1+z)(1+2z+s)^{-3/2}$ with $s=a^2/(4R^2)$ and $z=x\cdot y/(2R^2)$. Its second derivative has numerator $9+3z-6s>0$ over $(1+2z+s)^{7/2}$, so the average is at least $1-3s/2$. The function k increases. Also, by the sum of magnitudes at the collinear endpoint, if $a\le A$,
$$
 \ddot R\ge -3(R^2+A^2/4)/(R^2-A^2/4)^2 .                  \tag{1}
$$

## The large end

No instant with a shortest pair has $R\ge5.6$. Otherwise choose the decreasing time direction, permitting zero initial derivative. The strictly negative acceleration on every compact subinterval of $[2.5,R_{\rm initial}]$ ensures descent to 2.5 in finite time. Beginning at $R=5.6$ with $Z=0$, a lower bound for $\dot R^2$, update it across each tenth $[l,u]$ by
$$
 Z\gets Z+2 k(l)(1/l-1/u).
$$
This follows by integrating the radial inequality. The time from 3.5 to 2.5 is at most the sum of $(u-l)/\sqrt Z$ on its ten strips, using the lower bound **before** each update. The included rational check gives less than 1.154.

On the other hand $I=a^2/2+2R^2/3$, $I\ge I_*=9/H^2$ by Jensen, and $\ddot I=2(U-2)\le2(H-2)$. Minimizing the quadratic upper bound for $I(t+s)$ over signed s gives $|\dot I|^2\le4(H-2)(I-I_*)$. Thus $\sqrt{I-I_*}$ is Lipschitz with constant $\sqrt{H-2}$, also at zeros by adding a positive constant under the radical and passing to the limit. At $R=3.5$ the potential ceiling gives $a>.53$. Hence its drop exceeds
$$
 \sqrt{2(3.5)^2/3+.53^2/2-I_*}-\sqrt{2(2.5)^2/3+A_0^2/2-I_*}
 >.769>1.154\sqrt{H-2},
$$
a contradiction.

The pair remains shortest whenever $R\ge2.5$ on the selected component because $R-a/2>a$. Thus an initial $R\ge3.10$ must lead, in the rising time direction, to a stationary peak $M\in[3.10,5.60]$. Indeed it cannot cross 5.60 and the negative upper acceleration is bounded away from zero up to that level. This argument also handles the case of a zero starting derivative. On both legs the radius then falls to 2.5.

## The remaining peaks by a quarter of the inner oscillation

For a bracket $[m,n]$ containing M, take $r=m-\delta>2.5$. On its two legs above r, start with $A=A_0$ and tighten the bound on a six times by
$$
 A\gets\min(A,1/(L-V_+(r,A)))
$$
with upward rounding to four decimal places. Put $c=A^2/4$. Integration of (1) from the stationary peak gives $\dot R^2/3\le V_+(R,A)-V_+(M,A)$. Therefore
$$
 1+\dot R^2/3-V\le q:=1-V_+(n,A)+V_+(r,A)-2/\sqrt{r^2+c},
$$
since $V_+(R,A)-2/\sqrt{R^2+c}$ decreases with R. To make the angular estimate sharper use $j^2/(3R^2)\le3(a-E_b a^2)/(4r^2)$. Thus
$$
 E_b\le q+\gamma/(4E_b),\qquad
 E_b\le(q+\sqrt{q^2+\gamma})/2,\qquad \gamma=3/(4r^2).
$$
In the inner equation $\ddot x=-2x/a^3+F$, $x\cdot F\ge-a^2 r/(r^2-c)^2$. Indeed the tidal matrix is the negative derivative of $y/|y|^3$ integrated along the segment $y+tx$, $|t|\le1/2$. Its least eigenvalue before integration is minus the inverse cube. The integral of that cube is maximal at collinearity and bounded by $r/(r^2-c)^2$.

The two strict tests on every bracket are
$$
 \frac{q+\sqrt{q^2+\gamma}}2+\frac{cr}{(r^2-c)^2}<\frac1{2A},
 \qquad
 \frac{3(r^2+c)}{(r^2-c)^2}\frac{\pi^2 A^3}{16}<\delta .      \tag{2}
$$
Put the origin of time at the peak. With $d\tau=dt/a$ and $\nu^2=2/A$ the exact oscillator satisfies
$$
 a'=a\dot a,\qquad a''=2-4E_ba+a\,x\cdot F,\qquad a''+\nu^2 a>2 .
$$
Choose either time direction with $a'(0)\ge0$. The available interval contains $0\le\tau\le\pi/(2\nu)$, because its required physical time is at most $A\pi/(2\nu)$, and (1) and the second test in (2) prevent reaching r this soon from zero radial velocity. By the positive sine kernel, at that quarter period
$$
 a(\pi/(2\nu))>a(0)\cos(\pi/2)+a'(0)/\nu+2/\nu^2\ge A .
$$
This contradicts the cap and excludes the entire remaining peak range. The phase choice is essential. It does not require either endpoint of the component to be a syzygy. Choosing an unrelated quarter oscillation would lose the sign of the initial velocity.

The script narrow.py uses 125 closed brackets of width .02, with $\delta=.35,.26,.15,.08$ on the consecutive ranges separated at 3.20, 3.80 and 4.40. It uses $22/7$ as an upper bound on $\pi$. The lower margins in (2) exceed .0105 and .0191, respectively. All inequalities are checked with integer fractions and directed square roots.

## Conversion to inertia

At each time choose a shortest pair afresh. We now know $R<3.10$. For $R<2.8$ use $a\le1.77$. For $2.8\le R<3$ use $a<1.06$, obtained by two potential-floor bounds, first with 1.77 and then with 1.2. For $3\le R<3.10$ the same comparison with 1.06 gives $a<1$. Substitution of the three upper corners into $I=a^2/2+2R^2/3$ gives a uniform maximum strictly below $(2.63)^2$, hence the strict bound for the supremum.
