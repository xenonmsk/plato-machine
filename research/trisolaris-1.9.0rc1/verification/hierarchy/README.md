# Two equal inner masses and any positive third mass

Let $G=1$, masses $(1,1,\mu)$, $\mu>0$, centre of mass at rest and energy −1. Take coprime integers $p>0$, $0<|n|\le p/48$ and put
$$
 r=n/p,\quad \alpha=\mu/(2+\mu),\quad d^3=(1-\alpha)r^2,\quad
 S=\frac{\alpha r^2}{1+2\mu d},\qquad T_0=\frac{\pi p}{2}(1+2\mu d)^{3/2}.
$$
The construction gives a planar motion with least labelled period T and inertial pair windings $(p,n,n)$. For the selected branch the virial thickness k and period satisfy
$$
 1.26 < k/S < 2.64,\qquad 0.91 < T/T_0 < 1.10 .
$$
The bounds for $k/S$ tend to 7/4 as the slope cap shrinks, uniformly in the third mass. The factor $1+2\mu d$ matters for uniformity. This does not exclude thinner competitors. For $\mu=1$ the asymptotic coefficient of $r^2$ is 7/12.

## Numerical part

Use [the normalized quarter flight](../annuli/design.md), $X=q_2-q_1$, $Y=\varepsilon(q_3-(q_1+q_2)/2)$ in time $\sqrt2\,t$, $F(z)=z/|z|^3$, $F_\pm=F(Y\pm\varepsilon X/2)$. Use unknowns $v,W,M,\tau$ as in [the original slab](../annuli/uniform.md). Put $\varepsilon=dM$, $\beta=M^3r^2$, $s=\alpha\beta=\mu\varepsilon^3/2$. Subtracting accelerations gives
$$
 X''=-F(X)+sG,\quad G=-\int_{-1/2}^{1/2}DF(Y+t\varepsilon X)X\,dt,\qquad
 Y''=-\beta(F_++F_-)/2 .
$$
Integrating along the segment removes the unbounded mass from the force evaluation. [The Taylor recurrence](tide.hpp) encloses the integral coefficient by coefficient with t constant under differentiation and unit integration length. For $Z=Y+t\varepsilon X$ the integrand is $3Z(Z\cdot X)|Z|^{-5}-X|Z|^{-3}$. Compute the inverse fifth power by series division. The [tube and remainder method](../annuli/README.md#what-is-trusted) is unchanged.

[The worker](region.cpp) takes eight equal intervals for r and four for α covering $[-1/48,1/48]\times[0,1]$. On each cell d ranges from zero through the cube root of $(1-\alpha_{\min})\sup r^2$. Unknowns have centre $(1,1,1,0)$ and radii $(214,1830,3280,350)/65536$. Integrate 68 steps to $h_b=\pi/(2(1-r_b))$ at the cell midpoint $r_b$. Cover remaining times by a symmetric tube of half-width $\sup|\phi-\phi_b|+350/65536$, with $\phi=\pi r/(2(1-r))$. Use the simultaneous angle and time change from $(\phi_b,h_b)$ for the centre residual and $\sup|\phi|$ as the cosine Lipschitz constant. All contraction rows are below 0.903. The uniqueness boxes agree across cells. Positive angular rates (outer divided by r), orientation, lift bounds and the reversing symmetries give windings and minimality as in [the equal-mass case](../annuli/uniform.md). The exchange is always of the equal masses.

Throughout the flight for $a=0.958,b=1.042$,
$$
 a<R=|X|<b,\quad a<|Y+t\varepsilon X|<b\quad (|t|\le1/2).
$$
Write $\rho=|Y|$, $L=X\wedge X'$, $J=Y\wedge Y'$. Upper bounds replace variables in [the rational computation](law.py) where indicated. A bar denotes time average over a quarter.

## Radial bounds

Set $h=\pi/(2(1-r))+\tau$, $c=\pi/(2h)$. Use $H\ge h$, $\eta\ge|h-\pi/2|$ and $K=1+4\eta^2/(1-\eta^2/2)$ for the Neumann inverse of $\partial_t^2+1$ as [derived previously](../annuli/uniform.md#a-radial-estimate-using-the-two-ends). The bounds $\|D^jF(z)[e^j]\|\le(j+1)!/|z|^{j+2}$ for unit e and j = 1,2,3 follow by differentiating and squaring. On the unit sphere the squared norms for j = 2 and 3 are $9-18x+45x^2$ and $576-(1-x)(495+90x+1575x^2)$, respectively, where $x=(e\cdot z)^2$.

Taylor expansion gives $Y''=-\beta F(Y)+g$ with $|g|\le G_0\beta\varepsilon^2$, $G_0=3b^2/(4a^4)$. Hence $|J'|\le b|g|$. Since $\rho''=J^2/\rho^3-\beta/\rho^2+\hat Y\cdot g$ and both endpoint derivatives vanish, $\|\rho''\|\le\operatorname{osc}\rho''$ and $\operatorname{osc}\rho\le H^2\|\rho''\|/2$. Bounding the variation in J separately gives
$$
 \|\rho''\|\le Z\beta\varepsilon^2,\quad
 Z=\frac{(2+2J_*bH/a^3)G_0}{1-(3J_*^2/a^4+2\beta/a^3)H^2/2},\quad
 J_*=|r|W_{\max}+bHG_0\beta\varepsilon^2 .
$$
Thus $|\rho-1|\le\delta_o=ZH^2\beta\varepsilon^2/2$.

Start with $\delta=b-1$ bounding $|R-1|$, put $P=1+\delta$, $A=2P/a^3$, $D=PA$, $L_*=v_{\max}+HD\beta$, $\gamma=(1-\delta)^{-3}-1$. Then $|G|\le A$, $|L'|\le Ds$, $|L|\le L_*$. The same Neumann estimate applied to R minus the midpoint of the range of $L^2$ gives
$$
 |R-1|\le\operatorname{osc}R\le2sK(A+HDL_* /(1-\delta)^3)/(1-K\gamma).
$$
Use the smaller bound three times, rounding upwards. At some point $R''=0$, so $|L^2-1|\le B=\delta+P^3A\beta+2L_*DH\beta$ throughout the quarter.

## The second harmonic

The relative angle ψ goes from 0 to π/2. Its deviation from ct is bounded by h/4 times the oscillation of $L/R^2-J/\rho^2$ by comparing the mean derivatives before and after each point. In **phase** the code bounds this oscillation by varying each numerator and denominator separately. Let $D_i$ bound $|R^i/\rho^3-1|$ using the two radii. Taylor expansion along X with odd cancellation gives $|G+DF(Y)X|\le e=\varepsilon^2P^3/a^5$. Therefore
$$
 |\hat X\cdot G-1/2-(3/2)\cos(2ct)|\le e_f=e+2D_1+3\,\mathrm{phase}.
$$
In the torque the leading term is $-(3/2)R^2\sin(2\psi)/\rho^3$. Using $(L^2)'=2Ls X\wedge G$ yields
$$
 L^2=C_0+s\lambda\cos(2ct)+s e_1(t),\quad\lambda=3/(2c),\quad
 |e_1|\le e_l=\tfrac H2[2L_*Pe+3(\min(L_*-1,B)+L_*D_2+2\,\mathrm{phase})].
$$
Choose the constant by centring the range of the integrated derivative error. Here $|L-1|\le L_*-1$ also uses the lower initial velocity and the integral torque bound.

Set $C=C_0+s/2$, $A_2=(\lambda+3/2)/(4c^2-1)$. The equation $R''+R=L^2+s\hat X\cdot G+(R^{-3}-1)(L^2-R)$ with Neumann endpoints gives
$$
 \|R-C+sA_2\cos(2ct)\|\le s E,\quad
 E=\frac{K[e_f+e_l+\gamma(\lambda+e_l+1/2+A_2)]}{1-K\gamma}.
$$
Indeed subtract the displayed particular solution and absorb the unknown error in the last term. Bounds on c use both τ and $c=(1-r)\overline{L/R^2}$.

## Energy and physical period

For $U=1/R+\mu\varepsilon\sum_\pm|Y\pm\varepsilon X/2|^{-1}$ one obtains, for a constant C′,
$$
 \|U-C'-s(A_2+3/4)\cos(2ct)\|\le s E_U .
$$
In **potential**, $E_U$ starts with E. Replacing $1/R$ by a constant minus R costs at most $s(A_2+E)\sup|1-R^{-2}|$, by centring the range of $1/R+R$. The outer quadrupole is $s R^2(3\cos^2\psi-1)/(2\rho^3)$ with errors bounded by $s(D_2+1.5\,\mathrm{phase})$. Its Taylor remainder is at most $s\varepsilon^2P^4/(4a^5)$ from the fourth directional derivative of inverse distance. The variation of $2\mu\varepsilon/\rho$ costs at most $2sZH^2\beta/a^2$.

The mean potential is twice the binding energy by periodicity. Consequently $k=\max|\bar U/U-1|$. The half-range of U is at least $s(A_2+3/4-E_U)$ by the two endpoints. The maximum deviation from the mean is at most $s(A_2+3/4+2E_U)$ by zero mean of the cosine. For $\sigma=\max(\delta,\delta_o+\varepsilon P/2)$,
$$
 1-\sigma\le(1+2\mu\varepsilon)/U\le1+\sigma .
$$
The ratio $M^3(1+2\mu d)/(1+2\mu d M)$ is between the smaller of 1 and the lower bound on $M^3$ and the larger of 1 and its upper bound. The period ratio is $(\bar U/(1+2\mu d))^{3/2}/\overline{L/R^2}$.

Finally $\overline{J/\rho^2}=r\,\overline{L/R^2}$. At a point with this mean outer rate, multiply the outer radial equation by $\rho^3/\beta$ to get
$$
 |\rho^4(\overline{L/R^2})^2/M^3-\rho|\le(1+\delta_o)^3(Z+G_0)\varepsilon^2 .
$$
This sharpens the bounds on $M^3$. As the slope cap u tends to zero, take the d cap tending to zero too. The rational bounds send $B,\delta,\delta_o,E_U$ to zero and c, M and $A_2$ to one. Upward grid rounding of δ can be omitted in this limit since the same inequalities hold before rounding. All bounds are independent of μ.

## What the two bounds count

For each rational slope cap u, the checker returns certified factors $C_k(u), C_T(u)$ above $k/S,T/T_0$. For a prescribed mass μ, period cap L and thickness κ it takes the union of the following subsets over the 26 caps in [region.py](region.py)
$$
 p\le {2L\over\pi C_T(u)(1+2\mu[(1-\alpha)u^2]^{1/3})^{3/2}},\qquad
 (n/p)^2\le\min(u^2,\kappa/(\alpha C_k(u))).
$$
The last inequality discards a denominator of at least one, conservatively. Cube roots in upper bounds are rounded up. A descending sweep in p keeps the largest available slope cap, so overlapping sets are counted just once. A second count fixes the numerator and uses inclusion and exclusion over its prime divisors. Count primitive winding triples for one fixed inner pair and both relative senses, modulo time reversal. General time-dependent rotation is excluded. Use the [same convention as the original count](../annuli/uniform.md#counting-distinct-windings).

| Third mass | Period cap | Thickness cap | Previous lower bound | New lower bound |
|---:|---:|---:|---:|---:|
| 1 | 10,000 | 3/32768 | 78,052 | 225,038 |
| 1 | 10,000 | 1/1,000,000 | 7,410 | 30,028 |

Multiplying by three gives labelled counts for unit masses. These are lower bounds from one continuous parameter proof. There is no individual numerical trajectory file for every counted type.

## Zero angular momentum

The [mass bracket](../annulus_check/zero.md) is a consequence of the full cover for negative r. The angular momentum vanishes somewhere in that bracket for each slope. Since $\mu/|r|^{1/3}\to 1/2$ and $k/|r|^{7/3}\to 7/16$, it follows that $k/\mu^7\to56$. The mass varies. The limit is a written consequence of the uniform estimates and the bracket.

The [point solver](../annuli/quarter.cpp) also eliminates the mass exactly. Use $w<0$, $\alpha=-v\varepsilon^2/(4w)$, $\mu=2\alpha/(1-\alpha)$. This imposes zero total angular momentum throughout the shooting problem. Reject the box unless $0<\alpha<1$. Differentiate through both formulas in every shooting derivative. For the initial energy subtract kinetic energy $v^2/2+2\alpha w^2/\varepsilon^2$ from U. The [ten solutions and receipts](sample/zero.json) include mass, abscissae and vertical velocities as outward decimal intervals. The other components vanish. Each point enclosure lies in the uniform branch box at its own mass. A [numerical cross-check](physical.py) integrates a half-turn in inertial coordinates. It has no interval error bound and the point solver has one validated implementation. The [independent cover](../annulus_check/README.md) confirms existence across the full parameter domain using a different arithmetic and algebraic treatment of the tide.

## Reproduction

Run from the source root. Python 3.10 or later suffices for these stored inputs. For integrations use the [native dependencies](../annuli/README.md#reproduction).

```sh
python verification/hierarchy/region.py --mass 1 --cap 10000 --thickness 1/1000000
python verification/hierarchy/cancel.py
python verification/hierarchy/physical.py
python verification/hierarchy/tests.py
bash verification/hierarchy/build.sh
python verification/hierarchy/region.py --integrate
bash verification/annuli/build.sh
python verification/hierarchy/cancel.py --integrate
python verification/hierarchy/cancel.py --pair 1024 -1 > initial.json
```

The parameter checker uses exact rational arithmetic for all displayed bounds on the archived inputs. Fresh mode recomputes the 32 enclosures at 160 bits. The ODE code, symmetry argument, reduction to radial inequalities and resulting estimates require mathematical and implementation review. The work has no external validation or formal proof of the dynamics.

Plato machine. Research direction by Konstantin Maltsev. Mathematics, software and internal checks by AI agents. [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
