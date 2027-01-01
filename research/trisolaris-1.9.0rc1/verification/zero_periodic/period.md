# Why the period difference scales with the three-halves power

The following calculation concerns precisely the [validated local graph](README.md). It relies on the interval data for the broad box, including the first four partial derivatives of the final state, and the narrow inclusion for the critical mass. No identification with another numerical family is assumed.

## First variation

Use relative coordinates $\rho=(r+s)/2,\ \ell=(r-s)/2$ and their canonical momenta. The kinetic energy is $m|\dot\rho|^2/(m+2)+|\dot\ell|^2$. The positive potential is $m/|r|+m/|s|+1/|r-s|$. For each member of the *full shooting box*, including non-roots, normalize its energy to −1 and denote the endpoint coordinates by Q and momenta by P. Thus
$$
 Q=(e\rho,e\ell),\qquad
 P=\left(\frac{m(u+w)}{(m+2)\sqrt e},\,\frac{u-w}{\sqrt e}\right).
$$
The abbreviated action W of the half flight is the line integral of the canonical one-form. Its differential on the parameter space is
$$
 dW=P\cdot dQ+I\,dm,\qquad
 I=\sqrt e\int_0^h \left[\frac{|u+w|^2}{2(m+2)^2}+\frac1{|r|}+\frac1{|s|}\right]dt .
$$
Indeed, variation of the Hamilton action gives the two endpoint terms, the negative energy times the time change, and the integral of $-\partial_m H$ at fixed canonical variables. Adding energy times duration cancels the time change. The initial boundary term vanishes identically since $\rho=0$ and $P_\ell=0$ there. The mass integral follows by differentiating the kinetic and positive potential terms of the Lagrangian at fixed velocity. In the displayed integral all variables are back in the unscaled frame.

On the graph the same boundary term vanishes at the second endpoint. Periodicity and the virial identity give mean kinetic energy one after normalization. The two halves have the same kinetic integral by the reversor. Thus $W=T$ on the graph and $dT=I\,dm$. Each regular branch has increasing period as a function of mass. In particular the linear period shift cancels between them at the fold.

## A derivative of the mass integral

Let $\xi=(1,y',m',h')$ be the graph tangent and $\eta=\partial_m$ with the other shooting parameters held constant. Taking the exterior derivative of the first-variation identity on the full box, then restricting to the graph, gives
$$
 I_\xi=P_{\ell,\eta}\cdot Q_{\ell,\xi}
       -P_{\rho,\xi}\cdot Q_{\rho,\eta}+m'I_\eta .
$$
This uses $P_{\ell,\xi}=Q_{\rho,\xi}=0$. The [rational calculation](audit.py) evaluates the two products from the endpoint jets. It uses $|m'|\le 5.64\cdot 2^{-46}$, with the tighter unrounded bound from the graph test. The products include derivatives of e and of the kinetic metric.

Here is a coarse bound for the off-graph derivative. Throughout this box $1\le m<1.01$, $1<e<4$, $|e_m|<4$, $h<3.16$, and all distances exceed $a=0.62$. In the maximum of the two Euclidean relative-vector norms the acceleration is bounded by $4.01/a^2$. Its position derivative has norm at most $2(5.01)/a^3<49$ and its explicit mass derivative at most $1/a^2<3$. The mass derivatives of the initial relative coordinates and velocities vanish. Comparison of the position and velocity variations with the positive system $z''=49z+3$ gives respective bounds $3\exp(7h)/49$ and $3\exp(7h)/7$. The rational check bounds the exponential by five billion using $(1-7\cdot3.16/10000)^{-10000}$. Both relative speeds are at most $V=5+4.01h/a^2$. For $L=(u+w)/(m+2)$ use $|L|\le 2V/3$ and $|L_\eta|\le 2\cdot3\exp(7h)/21+2V/9$. Applying these inequalities to the integral yields $|I_\eta|<10^{12}$. Even this coarse estimate leaves the derivative strictly positive.

## Integration over both sides of the fold

Put $u=m_c-m$ and let $x_-<x_c<x_+$ be the two solutions at mass m. If $[a_0,b_0]$ encloses $-m'(x)/(x-x_c)$ with $a_0>0$, then
$$
 2\sqrt{2u/b_0}\le x_+-x_-\le2\sqrt{2u/a_0}.
$$
Write $[c_0,d_0]$ for the positive enclosure of $I_\xi$. The derivative of $T_--T_+$ with respect to u equals $I(x_+)-I(x_-)$. Integration from zero gives
$$
 \frac43 c_0\sqrt{2/b_0}
 \ \le\ \frac{T_--T_+}{u^{3/2}}
 \ \le\ \frac43 d_0\sqrt{2/a_0}.
$$
This gives the finite bounds 5.23 and 6.52 throughout the declared subcritical domain. The limiting coefficient is $(4/3)I_\xi(x_c)\sqrt{2/(-m''(x_c))}$. For the fixed rational nearest the fold, the independent three-variable shooting calculations give a period gap between $2.07018$ and $2.07036$ times $10^{-43}$ and a quotient enclosed in [5.854, 5.873]. Both runs share the same interval arithmetic library. This cross-check is internal.
