# Local binary encounters in the Euler shooting generator

We take all masses and the gravitational constant equal to one. The physical section and coordinates follow the [shooting equations](../docs/validation.md).

## Launch and return

The first two bodies start at real $a,b$ with $a<-a-b<b$. Their velocities are $u+iv,x+iw$. Momentum and centre of mass fix the third body. The angular momentum equation gives $w=-(2a+b)v/(a+2b)$. With U the sum of inverse separations, the selected energy branch has

$$
  2x+u=\sqrt{4(E+U)-3u^2-4(v^2+w^2+vw)}>0.
$$

The second flight starts at $(-b,-a)$ with velocities exchanged. This is time reversal, rotation by $\pi$ and transposition of the first two labels. Every flight targets the first detected decreasing zero of $D=\sum q_i\cdot\dot q_i$ in $[0.94,1.10]$ times the source quarter-period. This is a numerical window. The enclosure subsequently solves for both times at each node, imposing $D=0$ without assumptions about the window's event count.

Use $z=-3(q_1+q_2)/(2(q_2-q_1))$. Reverse the sign of $\dot z$ when joining the flights. A vanishing chart velocity at $D=L=0$ implies full rest. Equal shape and matching velocity, after reversal, determine the physical state up to rotation since the energy at scale $s$ is $A s^2-B/s$ with $A\ge0,B>0$. Thus orientation, permutation and opposite-rest transport must be undone as in the pinned physical stitch. A time reversal about the second rest recovers the original labels. Ruling out collisions and every intermediate simultaneous rest gives the least labelled period. Any shorter labelled period would force rest at its half by reversal of the initial state.

## Local blow-up

Relabel cyclically to use a close pair $(a,b)$ and outside body $c$. In this paragraph letters $a,b$ are indices. Identify the plane with $\mathbb C$. Define

$$
 d=q_b-q_a,\qquad R=q_c-(q_a+q_b)/2,\qquad V=\dot R,
 \qquad g(Y)=Y/|Y|^3 .
$$

The pair and outer equations have the form

$$
 \ddot d=-2d/|d|^3+f,\quad
 f=g(R-d/2)-g(R+d/2),\qquad
 \dot V=-\tfrac32\bigl[g(R-d/2)+g(R+d/2)\bigr]=G.
$$

Use $d=w^2$, $r=|w|^2$, $dt/ds=r$, $p=dw/ds$, $H=|\dot d|^2/4-1/r$. Then $p=\dot d\bar w/2$, $|p|^2-1=Hr$ and

$$
 w'=p,\quad p'=Hw+\tfrac12 r\bar w f,\quad H'=\operatorname{Re}(\overline{wp}f),
 \quad R'=r V,\quad V'=rG,\quad t'=r.
$$

Indeed, differentiating $\dot d=2p/\bar w$ and multiplying by $\bar w/2$ gives $p'=(|p|^2-1)/\bar w+r\bar w f/2$. Differentiating the binary energy leaves $r\,\dot d\cdot f/2$. These formulae have no negative powers of $w$. Negating $w,p$ leaves the physical state and clock unchanged. Exit uses $d=w^2,\dot d=2pw/r$ only after separation recovers. The original bodies are $q_c=2R/3$, $q_a=-R/3-d/2$, $q_b=-R/3+d/2$, with the same linear reconstruction for velocities.

The extension preserves the constraint
$|p|^2-1-Hr=0$ since differentiation gives
$2H\operatorname{Re}(\bar p w)+r\operatorname{Re}(\overline{wp}f)-r H'-H r'=0$.
Thus $|p|=1$ at any isolated binary collision with $R\ne0$. Writing $U_o=|R-d/2|^{-1}+|R+d/2|^{-1}$ gives the smooth expressions

$$
 E=H+|V|^2/3-U_o,\qquad D+iL=\bar w p+\tfrac23\bar R V.
$$

In particular the identity
$\tfrac12d\cdot f+\tfrac23R\cdot G=-U_o$
shows directly, without dividing by $r$, that

$$
 \frac{dD}{ds}=1+r(2E+U_o).
$$

Whenever $r|E|<0.40$ the right hand side is strictly above $0.20$, even at $w=0$. A decreasing event therefore cannot hide on an exact local arc satisfying that bound. The continuation would still require a separate interpretation at a collision. Every claimed physical periodic solution here must exclude it.

The implementation uses a Taylor expansion of order 22 in each chart. The binary chart opens when $r<0.12\min(r_{ac},r_{bc},1/|E|)$. It closes upon reaching $0.22|R|$ or $0.24/|E|$. Inside it we estimate $r|E|<0.40$ and $r<0.40|R|$ over each step by polynomial sums. Where these estimates hold on the true trajectory $D'=2E+U>0$ in physical time, so a decreasing event cannot be missed there. The sums lack a rigorous tail bound. The independent enclosure must always integrate in physical time, check the physical equations, exclude collisions and prove the asserted period directly.

Each local collinearity has either $\operatorname{Re}(w/\sqrt R)=0$, giving middle label $a$, or $\operatorname{Im}(w/\sqrt R)=0$, giving $b$. Use a continuous square-root branch through the step and order the two tests by fictitious time. This avoids collapsing the pair of crossings around a rapid turn to one physical sample. The estimated periapsis uses $\operatorname{Re}(\bar w p)=0$ and the clock at that root. Neither a sampled word nor a minimum sampled radius certifies the trajectory. An unresolved turn is reported explicitly.

## The clock correction

During local differentiation fix each accepted chart increment, regardless of the adaptive rule selecting the value. At the last physical step let $T,X$ denote accumulated physical time and current state, both depending on the launch. For $\tau$ the remaining time to the section, put $Y=\Phi_\tau(X)$. The fixed-duration tangent is $B=\partial_X\Phi_\tau\,\delta X$. The final derivatives are

$$
 \delta\tau=-D_X(Y)B/(2E+U(Y)),\quad
 \delta Y=B+F(Y)\delta\tau,\quad
 \delta t_\mathrm{event}=\delta T+\delta\tau .
$$

Here $F$ is the physical vector field. The term $\delta T$ accumulates all earlier regularized time derivatives. In a fixed-physical-time representation one would instead propagate $\delta X-F(X)\delta T$. Flow equivariance sends the extra term to $-F(Y)\delta T$, so the projected state derivative agrees and the local time derivative acquires $\delta T$. This proves independence of the artificial chart-time convention for the exact flow on any smooth branch. The method applies away from true collisions and requires $2E+U(Y)\ne0$.

The tests in [derivatives.py](adapter/derivatives.py) compare all four launch directions on both legs, vary both chart threshold and step scale, and omit the accumulated clock deliberately as a negative control. The proof stage uses independent physical durations and the terminal vector field as its time column. No part of the interval proof depends on these numerical sensitivities.
