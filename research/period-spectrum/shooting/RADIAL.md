# Radial estimates for the quarter-turn construction

Plato machine · Supplement to the period census

### Result

Use unit masses in the plane, $G=1$, centre of mass at rest, energy $-1$. Fix the inner pair, coprime integers $p>0$, $0<|n|\le p/256$, and put
$$
 r=n/p,\qquad x=|r|,\qquad d=(2x^2/3)^{1/3}.
$$
Under the interval inputs stated below, there is a collision-free orbit with pair windings $(p,n,n)$ over its least labelled inertial period $T$. Its thickness $k=\max|2/U_{\rm normalized}-1|$ satisfies
$$
 \boxed{\left|(1+2d)\frac{k}{r^2}-\frac7{12}-\frac{19}{18}r\right| < 4d^2},\qquad
 k<\left(\frac7{12}-.48d\right)r^2 ,
$$
$$
 1+2.95d < \frac{2T}{\pi p}<1+3.07d .
$$
Consequently the constructed counter-rotating orbit is strictly thinner than the co-rotating one **throughout** this interval. Indeed $4d^2<(19/18)x$. This compares the two specified branches, not the infima over all competitors. There is no simultaneous stop and no assertion on the sign of a fifth-order *period* difference from these inequalities.

## 1. Exact scope of the input

In initial-length units put $X=q_2-q_1$, $Y=e(q_3-(q_1+q_2)/2)$ and $s=\sqrt2\,t_{\rm phys}$. Here $e=dm$ is a **distance ratio** and $m$ is a shooting coordinate, not a mass. Set $F(z)=z/|z|^3$, $F_\pm=F(Y\pm e X/2)$. On the physical parameter curve the equations are
$$
 X''=-F(X)+f,\quad f=e^2(F_- -F_+)/2,\qquad
 Y''=-x^2m^3 (F_-+F_+)/2 .
$$
These follow by subtracting accelerations and using $e^3=(2/3)x^2m^3$. At zero both vectors equal $(1,0)$, with perpendicular velocities $(0,v),(0,rW)$. Use $\phi=\pi r/(2(1-r))$, $h=\pi/(2(1-r))+\tau$. The centre for $(v,W,m,\tau)$ is $(1,1,1,0)$ with radii $(2^{-13},2^{-5},2^{-5},2^{-11})$.

Assume the interval inclusions from [the parameter solver](solver/family.cpp) and [its stored output](endpoints/family.txt). The parameter rectangle allows independent $|r|\le1/256$ and $|d|\le23/1024$. Use the regular variables $Y=(a_0,r b_0),Y'=(r^2a_1,r b_1)$ so the outer velocity equations are $a_1'=-m^3(F_-+F_+)_x/2$, $b_1'=-r m^3(F_-+F_+)_y/2$. The residuals, with $c=\cos\phi$, $s_0=\sin\phi$, $l=\sin\phi/r$ continued at zero, are
$$
 cX_x+s_0X_y,\quad cX'_y-s_0X'_x,\quad cb_0-la_0,\quad ca_1+lb_1 .
$$
The last two are the transverse position and longitudinal velocity projected relative to the final axis, divided by $r$ and $r^2$ respectively. No interval containing zero is divided by $r$.

Let $C$ be the stored preconditioner, $J$ the Jacobian enclosure, $f_0$ the residual enclosure at the centre and $R_i$ the shooting radii. Independent rational evaluation of
$$
 \frac{|(C f_0)_i|+\sum_j|(I-CJ)_{ij}| R_j}{R_i}
$$
gives upper bounds $.4737471,.3317348,.7621553,.1882593$ [replay.py](replay.py). Hence the preconditioned fixed-point map is a strict contraction and a self-map in the weighted norm. The matrix $CJ$ at the actual derivative is invertible and so is $C$. The zero is unique within this shooting box. The positive final orientation tests and the continuous bounds on lifted angles fix $\arg X(h)=\pi/2+\phi,\ \arg Y(h)=\phi$, with both radial derivatives zero. On the entire flight use
$$
 a=.979 < |X|,\ |Y+\lambda eX| < b=1.021\quad (|\lambda|\le1/2),
 \qquad (\arg X)'>0 .
$$
Here the two-sided bounds apply to both quantities. These are bounds on whole tubes, not on sampled endpoints.

Reflection in the first axis reverses time at zero. At $h$, reflection in the final axis combined with exchange of the two inner bodies reverses time. Composition advances by $2h$ with angle increments $\pi+2\phi,2\phi$. Repeating $2(p-n)$ times gives lifted angles $2\pi p,2\pi n$ and restores both velocities. The vectors $Y\pm eX/2$ are homotopic through nonzero vectors to $Y$. If this traversal repeated a shorter labelled orbit $j>1$ times, $j$ would divide all three windings, contrary to coprimality. The resulting period is thus least. Radial profiles and $U$ over a whole cycle consist of reflected copies of the segment $[0,h]$. The nonzero inner angular velocity excludes a simultaneous stop.

Write $B$ for the positive binding energy in the initial units. The initial kinetic energy is $v^2/2+dW^2/m^2<1$, whereas $U(0)>1$. Virial averaging gives
$$
 2B=\langle U\rangle,\quad U=1/|X|+e\left(1/|Y-eX/2|+1/|Y+eX/2|\right),
$$
where the mean is on $[0,h]$ in $s$. Scaling lengths by $B$ and times by $B^{3/2}$ makes the energy $-1$; thus
$$
 k=\max|\langle U\rangle/U-1|,\qquad 2T/(\pi p)=(2B)^{3/2}/\bar\omega_X,\quad
 \bar\omega_X=(\pi/2+\phi)/h.
$$

## 2. First radial bounds

Let $R=|X|,\ \rho=|Y|,\ L=X\wedge X',\ J_o=Y\wedge Y'$, and $\omega_X,\omega_Y$ their angular velocities. Let $\theta=\arg X-\arg Y$, $\Omega=\pi/(2h)=(1-r)\bar\omega_X$. Then $\bar\omega_Y=r\bar\omega_X$. All averages below are quarter averages. The constants are deliberately rounded outwards. [radial.py](radial.py) checks the arithmetic with fractions. In bounding dimensionless errors we use $d<.0217$, $e\le(23/1024)(33/32)$, $x/e<.19$, $x^2/e^3<1.66$, $h<H=1.58$, $|h-\pi/2|<\eta=.01$.

For Neumann data at $0,h$, the inverse of $D_s^2+1$ has kernel
$$
 \cos(\min(s,t))\cos(h-\max(s,t))/\sin h .
$$
It has derivative jump one and signed row integral one. On each side of the diagonal the possible negative part has length at most $\eta$ and magnitude at most $\eta/\sin h$. The operator norm is bounded by $K=1+4\eta^2/(1-\eta^2/2)$.

Put $g=(2/3)(33/32)^3$, $A_0=gb/a^3$, $D=b A_0$, $L_*=1+2^{-13}+HD/256^2$. Since $\|DF\|\le2/a^3$ along the entire segment, $|f|\le A_0x^2$, $|L'|\le D x^2$, $|L|\le L_*$. For the midrange $c_0$ of $L^2$ we have $|L^2-c_0|\le L_*HD x^2$. Since $R''=(L^2-R)/R^3+\hat X\cdot f$,
$$
 (R-c_0)''+(R-c_0)=(1-R^{-3})(R-c_0)+(L^2-c_0)/R^3+\hat X\cdot f .
$$
With $\alpha=\max(a^{-3}-1,1-b^{-3})$, $K\alpha<1$ and $\|R-c_0\|_\infty \le Z x^2$, $Z=K(A_0+L_*HD/a^3)/(1-K\alpha)<2.32$. The outer centrifugal term is nonnegative, giving $\rho''\ge-3gx^2/(2a^2)$. Integrating from both endpoints with zero radial derivative gives $\operatorname{osc}\rho\le3g H^2 x^2/(4a^2)$. Using $R(0)=\rho(0)=1$, $L>.999$, we obtain
$$
 |R-1|,\operatorname{osc}R\le 5x^2,\quad
 |\rho-1|,\operatorname{osc}\rho\le1.5x^2,\quad
 |L-1|\le2x^2,\quad\operatorname{osc}L\le1.3x^2,\quad |R-L^2|\le4x^2 .
$$
Therefore $|\omega_X-1|\le13x^2$ and $\operatorname{osc}\omega_X\le12x^2$ from $L/R^2$.

## 3. Field expansions and the outer scale

For $|u|=|v|=1$ the coefficients of $|u+zv|^{-1}$ are signed Legendre polynomials $P_j(u\cdot v)$. Differentiating with respect to the base vector $u$, including its length, gives a vector expansion of $F(u+zv)$ whose order $j$ coefficient has squared norm
$$
 (j+1)^2P_j(c)^2+(1-c^2)P'_j(c)^2,\quad c=u\cdot v .
$$
For $j\ge1$, $P_j^2+(1-c^2)(P'_j)^2/(j(j+1))\le1$, since its derivative by the Legendre equation is $2c(P'_j)^2/(j(j+1))$ and both endpoint values are one. Thus vector coefficients have norm at most $j+1$ (also true at zero order). With $z=eR/(2\rho)\le .501e<.012$, summing odd or even tails gives
$$
 \left|f-\frac{e^3}{2\rho^3}\left(3(\hat Y\cdot X)\hat Y-X\right)\right|\le .51 e^5,
\quad
 |(F_-+F_+)/2-F(Y)|\le .76e^2 ,
$$
$$
 \left|U-\frac1R-\frac{2e}{\rho}-\frac{e^3 R^2}{8\rho^3}(1+3\cos 2\theta)\right|\le .127e^5.
$$
For example the cubic vector tail after factoring out $z^3$ is bounded by $4/(1-z^2)+2z^2/(1-z^2)^2$.

Since $J_o'=Y\wedge Y''$, the second bound gives $\operatorname{osc} J_o\le1.4x^2e^2$, so $|J_o|\le1.04x$. Hence
$$
 \operatorname{osc}\omega_Y\le1.5x^2e^2+3.2x^3<.02x^2,\qquad
 |\omega_Y/r-1|\le.61e^2 .
$$
The latter uses the exact mean identity above. Write $D_Y=\hat Y\cdot(F_-+F_+)/2$. The outer radial equation reads
$$
 \rho''/x^2=\rho(\omega_Y/r)^2-m^3D_Y .
$$
The two factors $\rho(\omega_Y/r)^2,D_Y$ differ from one by at most $1.29e^2,.89e^2$. Their averages have ratio $m^3$ since both endpoint radial velocities vanish. Thus $|m^3-1|\le2.2e^2$ and $|\rho''|\le4.5x^2e^2$. Integrating the derivative bound $4.5x^2 e^2\min(s,h-s)$ gives $|\rho-1|\le3x^2 e^2$.

Finally $|\Omega-1|\le.2e$ and $|2\theta-2\Omega s|\le.344e^2$. The phase estimate uses the elementary bound $\left|\int_0^s(f-\bar f)\right|\le s(h-s)\operatorname{osc}(f)/h$ with $f=\omega_X-\omega_Y$.

## 4. One harmonic, twice estimated

Put $z_0=2\Omega s$ and $A(\Omega)=3/8+(3/4)(1+\Omega^{-1})/(4\Omega^2-1)$. The preceding field estimates imply
$$
 \hat X\cdot f/e^3 = (R/\rho^3)(1+3\cos2\theta)/4+\epsilon_f,\qquad
 (L^2)'/e^3 = -(3/2)(L R^2/\rho^3)\sin2\theta+\epsilon_L,
$$
where $|\epsilon_f|\le.51e^2$, $|\epsilon_L|\le1.02 |L|R e^2$. The sign in the torque follows from $X\wedge\hat Y=-R\sin\theta$. We tabulate upper error constants. Each entry multiplies $e^2$ after the indicated normalization. The second column of numbers is derived after the first pass, not assumed in that pass.

| Quantity | First | Second |
|---|---:|---:|
| $2\theta-z_0$ | .344 | .081 |
| $R/\rho^3-1$ | .347 | .025 |
| $LR^2/\rho^3-1$ | .60 | .068 |
| $R^2/\rho^3-1$ | .53 | .049 |
| $\hat X\cdot f/e^3-(1+3\cos z_0)/4$ | 1.13 | .596 |
| $(L^2)'/e^3+(3/2)\sin z_0$ | 2.45 | 1.25 |
| $(1-R^{-3})(R-L^2)/e^3$ | 3.61 | .187 |

The first four rows use the phase estimate and the bounds on $R,L,\rho$. The next two use the Lipschitz constant one for sine and cosine. For the last row the first estimate is $3(5)(4)x^4/((1-5x^2)^4 e^5)$, since $x^4/e^5\le.19^2(1.66)$.

Integrate the penultimate row, subtracting the midrange of the residual. For some constant $C_L$,
$$
 L^2=C_L+\frac{3e^3}{4\Omega}\cos z_0+E_L,\qquad
 |E_L|\le (H/2) C_6 e^5 ,
$$
where $C_i$ denotes row $i$ of the table. The exact equation
$$
 R''+R=L^2+\hat X\cdot f+(1-R^{-3})(R-L^2)
$$
has Neumann data at both ends, as does $\cos z_0$. Thus
$$
 R=C_L+e^3/4-(A(\Omega)-3/8)e^3\cos z_0+E_R,\quad
 |E_R|\le K(C_5+HC_6/2+C_7)e^5 .
$$
The coefficient on the right is below $6.7$ in the first pass and $1.78$ in the second. Replacing $1/R$ by $2-R$ costs exactly $(R-1)^2/R$, and replacing $2e/\rho$ by $2e$ costs at most $.22 e^5$. Thus for some constant $C_U$,
$$
 U=C_U+e^3 A(\Omega)\cos z_0+E_U,
 \qquad |E_U|\le C e^5,\qquad C=9\ \text{or}\ 2.21 .
$$
Here the inverse-radius cost in units $e^5$ is at most $1.51$ or $.026$, respectively, and the remaining costs are $.127+C_4/2+3 C_1/8$. The mean of the cosine is exactly zero. In particular
$$
 \left|\frac{\|U-\langle U\rangle\|_\infty}{e^3}-A(\Omega)\right|\le 2C e^2 .
$$

**Justification of the second pass.** On $|\Omega-1|\le.2e$, $A(1)=7/8$, $|A'|\le1.75$, $A-3/8\le.51$. Comparing the first approximation for $R$ with $R(0)=1$ gives $|R-1|,\operatorname{osc} R\le1.04 e^3$. Its average differs from one by at most $(.51+2\cdot6.7e^2)e^3$. Taking averages in the equation for $R$ and using the first approximation for $L^2$ now yields
$$
 |L^2-1|/e^3\le .51+2(6.7)e^2+.25+(1.13+3.61)e^2+
 .75/\Omega+H(2.45)e^2<1.54 .
$$
Thus $|L-1|\le.78e^3$, $|\omega_X-1|\le3e^3$, $\operatorname{osc}\omega_X\le4.3e^3$. In the oscillation estimate keep $\operatorname{osc} L\le1.3 x^2$. The previous mean and phase arguments give $|\omega_Y/r-1|\le.2e^2$ and the first entry in the second-pass table. The outer radial equation now bounds the two factors by $.401e^2$ and $.761e^2$ from one, giving $|m^3-1|\le1.17e^2$. The other entries follow as before using the improved radii and $|R-L^2|\le2.58e^3$.

## 5. Effective bounds

Already the first pass gives $|U-1-2e|<.01e$, by the expansion in §3, and $|m-1|<.0005$ with $m<1.0004$. Hence
$$
 1+1.989d<U<1+2.011d,\qquad |\bar\omega_X-1|\le 13 x^2 .
$$
Apply $1+3t/2\le(1+t)^{3/2}\le1+3t/2+3t^2/8$ for $t\ge0$ to obtain the period bounds. For thickness the first-pass estimate gives
$$
 \frac{k}{x^2}\le\frac23
 \frac{(1+2.2e^2)(7/8+.35e+18e^2)}{1+1.99e}
 <\frac7{12}-.50e<\frac7{12}-.48d .
$$
The second pass gives $|U-1-2d|\le2.5 e^3$ and $|\Omega-1+r|\le3(1+x)e^3$. Since $A'(1)=-19/12$ and $|A''|\le14$ on the same interval,
$$
 |A(\Omega)-7/8-(19/12)r|\le.4 e^2 .
$$
For every time, $|(1+2d)/U-1|\le2.5e^3$. Apply this uniform bound **before** taking the maximum. Using $e^3/x^2=2m^3/3$ yields
$$
 \left|(1+2d) k/x^2-7/12-(19/18)r\right|
 \le \tfrac23 e^2\left\{.4+4.42+
 (7/8+.35e+4.42e^2)\big[1.17+(1+1.17e^2)2.5e\big]\right\}<4d^2 .
$$
This proves the asserted inequality with a strict margin. In particular $k<7/786432$ throughout the family.


The estimates above also give, for every certified slope,
$$
 \left|\frac{2T}{\pi p}-(1+2d)^{3/2}\right|<8d^3.
$$
Indeed $|\langle U\rangle-(1+2d)|\le2.5e^3$ and $|\bar\omega_X-1|\le3e^3$. The mean-value theorem bounds the left side by
$$
 \frac{(1.5\cdot1.03\cdot2.5+3\cdot1.07)e^3}{1-3e^3}<8d^3 .
$$
Here $\sqrt{1+2.011d}<1.03$, $(1+2d)^{3/2}<1.07$, and $e/d<1.0004$.
