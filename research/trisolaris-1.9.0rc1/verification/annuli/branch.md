# Two senses of outer revolution

## A branch calculation

This note concerns a particular family of near-circular hierarchical solutions. It is a proposed analytic argument, separate from the [finite interval computations](README.md). It does not minimize over all motions of the same winding class. We use the thickness defined by [Montgomery, §1.2](https://arxiv.org/abs/2603.18434) and the [Jacobi convention](design.md). The question of interest is which labelled periodic motions fit a given energy and thickness cap.

**Claim.** Fix three unit masses, $G=1$, $E=-1$. Let $p>0,n>0$ be coprime, $r=n/p$ and $d=(2/3)^{1/3}r^{2/3}$. For sufficiently small $r>0$ there are two periodic motions on the branch below with pair windings $(p,n,n)$ and $(p,-n,-n)$. Denote their thicknesses and least labelled periods by $k_\pm,T_\pm$. Then
$$
 k_\pm=\frac7{12}r^2-\frac76 d r^2 \ \pm\frac{19}{18}r^3+O(r^{10/3}),
$$
$$
 T_- - T_+=\frac{97\pi}{288}\,p r^5\big(1+d+O(d^2)\big).
$$

Thus for this branch the counter-rotating member is thinner and has a longer period. This statement does not provide a numerical threshold for “sufficiently small”. A separate [uniform contraction](uniform.md) identifies a continuation of this germ containing 22 individual certificates. The threshold for that continuation does not bound the asymptotic error.

## A uniform coordinate system

In the remainder let $r$ be **signed**, $a=1-r$ and $d^3=2r^2/3$. Use $s=\sqrt 2\,t$ and choose length units so that the average angular speed of the binary is 1 in s. This length convention differs from fixing the initial binary length in the shooting code. Represent vectors by complex numbers. Set
$$
 q_2-q_1=e^{is}x(\theta),\qquad d\big(q_3-(q_1+q_2)/2\big)=e^{irs}y(\theta),\qquad
 \theta=as .
$$
Use $\pi$-periodic functions with $x(-\theta)=\overline{x(\theta)}$ and the same condition for y. Denote the average by angle brackets. Put $x=1+u$, $y=m+v$ with m real and $\langle v\rangle=0$. Let $F(z)=z/|z|^3$ and $F_\pm=F(y\pm d e^{i\theta}x/2)$. The equations become
$$
 (a\partial_\theta+i)^2x+F(x)=\tfrac12d^2 e^{-i\theta}(F_--F_+),\qquad
 (a\partial_\theta+ir)^2y=-\tfrac34d^3(F_-+F_+).
$$
They follow by subtraction of the individual accelerations. The forces on the right lie in the indicated symmetry spaces. At $d=r=0$ the outer constant equation is singular. Write $\Pi$ for subtraction of the mean. Take the inner equation, the outer equation projected by $\Pi$, and the scalar equation
$$
 -m+\tfrac12\langle F_-+F_+\rangle=0.
$$
On the physical curve with nonzero r these are equivalent to the original system, since the mean is real. In the **modified** system d and r can now be varied independently in a neighbourhood of zero.

Work in the real Hölder spaces $C^{2,\alpha}\to C^{0,\alpha}$ with $0<\alpha<1$. The equations are real analytic near $(u,v,m)=(0,0,1)$. At the limiting parameters their linearization in these unknowns is block diagonal. The outer operators are $\partial_\theta^2$ on zero-mean functions and multiplication by $-3$ on constants. The inner operator is
$$
 L u=u''+2iu'-3\operatorname{Re}u .
$$
Its constant real mode has eigenvalue $-3$. On $(A\cos j\theta,B\sin j\theta)$ for positive even j, the diagonal entries are $-j^2-3,-j^2$, the off-diagonal entries $-2j$ and the determinant $j^2(j^2-1)$. No zero occurs. The periodic second-order boundary problem has a bounded inverse on this symmetry space by the Fredholm alternative and the Hölder estimate (or compact perturbation of $\partial_\theta^2-1$). The analytic implicit function theorem gives a unique local branch with constants uniform in the two parameters. There are no sums over a growing number of periods in this argument.

The same proof gives the orders
$$
 u=O(d^3),\qquad m=1+O(d^2),\qquad v=O(d^5)
$$
in $C^{2,\alpha}$ for the functions. Indeed the inner right side is $O(d^3)$. The average force differs from $F(m)$ by $O(d^2+\|v\|^2)$ since the linear mean in v vanishes. The projected outer equation first gives $\|v\|\le C d^3(\|v\|+d^2)$ by cancellation between opposite offsets and uniform invertibility on zero-mean functions. Absorb the first term. All remainders written below as $O(d^j)$ in the modified problem are analytic multiples of $d^j$, by the corresponding vanishing of Taylor coefficients at d = 0 for all small r.

For rational signed $r=n/p$ the motion closes at $s=2\pi p$. Both x and y stay near 1 and the outer pair directions are homotopic to the outer Jacobi direction. The three windings are therefore $(p,n,n)$, and coprimality gives the least labelled period. The reflection symmetries at $\theta=0,\pi/2$ give exactly the two alignment conditions of the [quarter flight](design.md) after normalizing its initial lengths. This obtains a local branch with those symmetries.
To compare the two charts, put $x_0=x(0)$ and $y_0=y(0)$, both positive. Rescale lengths by $1/x_0$ and times by $x_0^{-3/2}$. The shooting variables are
$$
 M=x_0/y_0,\quad W=x_0^{3/2}(1+a\operatorname{Im} v'(0)/(r y_0)),\quad
 V=x_0^{3/2}(1+a\operatorname{Im}u'(0)/x_0),\quad
 \tau=(\pi/2+\phi)(x_0^{-3/2}-1).
$$
Here V denotes the initial inner velocity called v in the shooting code. Because $v'=O(d^5)$, these parameters approach the centre of the validated box on either physical arc. Hence they select its unique root near the origin. That root continues over the signed physical arcs in [the parameter proof](uniform.md). The 22 point enclosures linked by strict containment belong to this continuation. No identification is asserted for the remaining eight.


## The radial response and thickness

Write $u=d^3(A+iB_1)+O(d^5)$. The absence of a fourth-order term follows from the odd Taylor difference of the two outer forces, $m-1=O(d^2)$, and invertibility of the inner equation. Differentiating $F$ at $(1,0)$ gives the system
$$
 a^2 A''-2a B_1'-3A=(1+3\cos2\theta)/4,\qquad
 a^2 B_1''+2a A'= -3\sin2\theta/4.
$$
Solving these three scalar Fourier coefficients yields
$$
 A=-1/12+C\cos2\theta,\quad B_1=D\sin2\theta,\quad
 C=\frac{3(1+1/a)}{4(1-4a^2)},\qquad D=\frac{3}{16a^2}-\frac{C}{a}.
$$
In particular, at $r=0$ the values are $C=-1/2$, $D=11/16$, and the derivatives with respect to signed r are $-19/12$ and $59/24$.

The positive potential is $U=1/|x|+d/|y-d e^{i\theta}x/2|+d/|y+d e^{i\theta}x/2|$. The outer pair sum contributes $2d/m+d^3(1+3\cos 2\theta)/8+O(d^5)$ by even Taylor expansion. Hence
$$
 U=1+2d/m+d^3\left(1/12+1/8+(3/8-C)\cos2\theta\right)+O(d^5).
$$
The change in the constant term compared with an initial-length normalization has no effect on the leading oscillation. For physical parameters denote the positive binding energy by b. The virial identity gives $2b=\langle U\rangle$ since the motion is periodic. At energy −1 the thickness is $\max|2b/U-1|$. The uniform sup norm of a cosine plus an error differs from the absolute amplitude by at most the sup norm of the error. Therefore
$$
 k=\frac{d^3(3/8-C)}{1+2d}+O(d^5).
$$
Using $d^3=2r^2/3$ and $C=-1/2-19r/12+O(r^2)$ proves the thickness formula. In particular the **difference** at opposite signs, divided by $|r|^3$, tends to $19/9$.

## An odd contribution to the period

At fixed frequencies the physical mean Lagrangian is
$$
 \mathcal L=\left\langle\frac12|ix+a x'|^2+
 \frac{2}{3d^2}|iry+a y'|^2+U\right\rangle.
$$
On the physical curve, $2b=2\mathcal L/3$. In expanding the functional, eliminate the apparent singularity of the outer constant term by replacing $2r^2m^2/(3d^2)$ by $dm^2$. The linear cross terms in v average to zero. The remaining outer kinetic term is an analytic multiple of $d^8$ because $v=O(d^5)$. The contribution in U linear in v at monopole order has zero average. Coupling to the quadrupole is also $O(d^8)$.

Let $\mathcal L_0(d,m)$ denote the expression with $x=1,y=m$ after that replacement. It is independent of signed r, with
$$
 \mathcal L_0=3/2+d(m^2+2/m)+O(d^3),\qquad
 \partial_m^2\mathcal L_0=6d+O(d^3)
$$
near $m=1+O(d^2)$. Dividing the constant-mode stationarity equation by d gives a unique critical $m_0(d)=1+O(d^2)$. The actual scalar equation differs from this divided equation by $O(d^5)$: the linear term in v has zero mean at monopole order, and u enters the averaged outer force only through terms of order $d^2u$. Thus $m-m_0=O(d^5)$, and replacing the constant-mode value by its critical value costs $O(d^{11})$. These estimates hold for the modified equations with independent d and r.

The inner central term has zero first variation at $x=1$ after averaging. The linear variation of the tidal potential and the inner quadratic terms now give
$$
 \mathcal L=\mathcal L_0(d,m_0(d))+d^6\Phi(r)+d^8 R(d,r),
$$
where R is analytic near zero and
$$
 \Phi=\left\langle
 \frac{a^2}{2}(A'^2+B_1'^2)+2a A B_1'+\frac32 A^2
 +\frac{1+3\cos2\theta}{4}A-\frac34 B_1\sin2\theta
 \right\rangle .
$$
The Euler equations of this quadratic functional are the radial response equations above. At its stationary point its value is half the linear part, hence
$$
 \Phi=-1/96+3(C-D)/16,\qquad \Phi'(0)=-97/128 .
$$
Equivalently differentiate just the explicit dependence on a at the stationary point. This gives $-2(C^2+D^2+CD)=-97/128$ at zero.

The difference of the two analytic remainders $R(d,-r)-R(d,r)$ is $O(r)$, with d held fixed. On taking r positive and then restricting to the physical curve,
$$
 \mathcal L(-r)-\mathcal L(r)=
 \frac{97}{64}d^6r+O(d^6r^3+d^8r)
 =\frac{97}{144}r^5(1+O(d^2)).
$$
The least physical period after energy normalization is
$$
 T=\frac{\pi p}{2}\left(\frac{2\mathcal L}{3}\right)^{3/2}.
$$
The derivative of the power with respect to $\mathcal L$ is $1+d+O(d^2)$ since $\mathcal L=3/2+3d+O(d^3)$. This proves the stated period difference. Rescaling both orbits with one common binding energy instead of their individual energies would invalidate this last comparison.

## Limits

The integer tests in [the recorded comparison](sample/splitting.json) are independent of the asymptotic derivation. They concern locally unique solutions in specified boxes. They cannot prove the expansion, classify all periodic motions in a virial annulus or certify a minimizing orbit. The identification by continuation supplies no explicit cutoff for the sign of either asymptotic difference. The construction fixes the two internal masses equal. Its even expansion of the external pair potential is essential.

Plato machine. Research direction by Konstantin Maltsev. Mathematics, implementation and internal checks by AI agents.
