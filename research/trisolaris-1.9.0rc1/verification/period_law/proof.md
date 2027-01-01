# The local reversal theorem

Use the [statement and symbols](README.md). This gives a derivation of the two-variable sign law and a reduction of its next two corrections to finite rational identities. The numerical comparisons in the accompanying study are separate.

## 1. The fixed-domain equations

Identify the physical plane with the complex line. Rescale time by $\sqrt M$ and call the resulting variable s. Use length units such that the inner mean angular speed in s is one. Put
$$
 r=\lambda^3,\quad \epsilon=f\lambda^2,\quad
 \theta=(1-r)s,\quad A=1-r,\quad q=ab/M^2=(1-d^2)/4 .
$$
Represent the two Jacobi vectors by
$$
 q_2-q_1=e^{is}x(\theta),\qquad
 q_3-(a q_1+b q_2)/M=\epsilon^{-1}e^{irs}y(\theta).
$$
Both factors are $2\pi$-periodic in θ and satisfy $x(-\theta)=\overline{x(\theta)}$ and likewise for y. Use the average real Euclidean inner product denoted by brackets. Set $Y_+=y+(b/M)\epsilon e^{i\theta}x$, $Y_-=y-(a/M)\epsilon e^{i\theta}x$. The Newtonian mean Lagrangian divided by ab is
$$
 L=\left\langle
 \tfrac12|ix+A x'|^2+
 \frac{\beta}{2q\epsilon^2}|iry+A y'|^2+
 \frac1{|x|}+\frac{c\epsilon}{ab}
 \left(\frac a{|Y_+|}+\frac b{|Y_-|}\right)
 \right\rangle .
$$
Here a prime means differentiation in θ. For $\mathcal D=-i\partial_\theta$ and $F(z)=z/|z|^3$, the equations are
$$
 E_x=(1+A\mathcal D)^2x-F(x)+\frac cM\epsilon^2 e^{-i\theta}[F(Y_-)-F(Y_+)]=0,
$$
$$
 E_y=(r+A\mathcal D)^2y-r^2 W=0,\qquad W=(aF(Y_+)+bF(Y_-))/M .
$$
They follow by variation or by subtracting the three accelerations. The y gradient of L is $\beta E_y/(q\epsilon^2)$. Reflection preserves the system. The gradients at reflected arguments belong to the reflection subspace, so testing there suffices.

Write $y=m+w$ with real m and zero-mean w. Use $m=\langle W\rangle$ and the zero-mean projection of $E_y=0$. These are equivalent to the original equations when $\lambda\ne0$. At $(\lambda,x,m,w)=(0,1,1,0)$ the blocks for $\langle W\rangle-m$ and projected $E_y$ are $-3$ and $\mathcal D^2$. They are invertible on constants and the zero-mean reflection space, respectively. On real Hölder spaces $C^{2,\nu}\to C^{0,\nu}$, $0<\nu<1$, all pointwise functions are analytic near the separated vectors. The analytic implicit function theorem gives a unique local y for x near one. Opposite linear offsets in W cancel by mass weighting, so $m-1=O(\epsilon^2)$ and $w=O(r^2\epsilon^2)$, by the bounded projected inverse and absorption of $O(r^2\|w\|)$. The apparent kinetic singularity in L is removable. The constant kinetic term is $c\epsilon m^2/(2Mq)$, its cross terms vanish and the w term is $O(\lambda^{16})$.

## 2. Lifting the eccentricity mode

Denote the central inner Hessian by $K(r)=K_0+rK_1+r^2 K_2$. The constant real mode has value 3. On $(a_j\cos j\theta,b_j\sin j\theta)$, $j\ge1$, its matrix is
$$
 \begin{pmatrix}j^2 A^2+3&2j A\\2j A&j^2 A^2\end{pmatrix}.
$$
At zero the determinant is $j^2(j^2-1)$. Only $\ell=\cos\theta-2i\sin\theta$ lies in the kernel up to scalars, and $\langle\ell,K_1\ell\rangle=-1$. The inverse of $K_0$ on the orthogonal complement is bounded by the periodic second-order estimate and the Fredholm alternative, equivalently by compact perturbation of $1+\mathcal D^2$.

For a complex vector X let $P_j(X)$ denote the homogeneous Legendre polynomial evaluated at $e^{i\theta}X$ along the real axis. Equivalently its generating function is $|1-h e^{i\theta}X|^{-1}=\sum_j h^j P_j(X)$ near $h=0$. Write $g_j=\nabla P_j(1)$. For $y=m$ the external potential beyond its monopole is
$$
 \frac{c}{M}\sum_{j\ge2}\epsilon^{j+1}m^{-j-1} B_j P_j(x),\qquad
 B_j=(a/M)^{j-1}+(-1)^j(b/M)^{j-1}.
$$
In particular $B_2=1$, $B_3=d$, $B_4=1-3q$, $B_5=d(1-2q)$. We have $g_2=((1+3\cos2\theta)/2,-3\sin2\theta/2)$ and $\langle g_3,\ell\rangle=15/16$. The latter follows from $P_3(1)=(3\cos\theta+5\cos3\theta)/8$ with gradient $(3P_3(1),P_3'(1))$, where the second component is the θ derivative.

Substitute $x=1+\lambda^5 C\ell+\lambda^6 V$ with $V\perp\ell$. Divide the complementary projection of $E_x$ by $\lambda^6$ and the scalar projection against $\ell$ by $\lambda^8$. The quotients are analytic. Indeed $K_0\ell=0$, the quadrupole has no kernel projection and central nonlinearities start at order ten. At zero the equations become
$$
 K_0V+\beta g_2=0,\qquad -C+(15/16)\beta f d=0 .
$$
The invertible blocks prove existence and local uniqueness in these scaled variables. At $d=0$ the half-shift in θ forces C to vanish. More generally exchanging a and b sends $(x,y)$ to $(x(\theta+\pi),y(\theta+\pi))$ in the stationary equations. Uniqueness gives evenness of L in d.

At rational $|r|=n/p$ the motion closes at $s=2\pi p$. The factors x,y stay near one and each far pair is homotopic through nonzero vectors to the outer Jacobi vector. Thus the windings are $(p,\pm n,\pm n)$. A shorter fundamental period would give a common divisor. The periodic virial identity gives binding energy $abL/3$, so Newtonian scaling gives $T_\pm=(2\pi p/\sqrt M)(ab L_\pm/3)^{3/2}$. In particular comparing signs of L differences is exact. No multiplication by a truncated energy conversion is justified when looking for a change of sign.

## 3. The sign change is unique in a full neighbourhood

Let $m_0$ solve the mean equation with $x=1$, $w=0$. It is even in λ and d and has expansion $m_0=1+q\epsilon^2/4+O(\epsilon^4)$ by averaging the quadrupole. Since the mean force is independent of x through degree one in ε, $m-m_0=O(\epsilon^2\|x-1\|+\|w\|)=O(\lambda^9)$. Replacing m by $m_0$ at fixed x,w in the stationary action costs $O(\lambda^{20})$ by the $O(\lambda^2)$ mean Hessian. Removing w costs $O(\lambda^{16})$.

Below order 13 there is no odd part of L. The potentially lower orders from the kernel vanish by $K_0\ell=0$ and $\langle g_2,\ell\rangle=0$. The even complement contribution at order 12 is stationary in V, so varying V with λ gives no term at order 13. The odd coefficient at 13 in $L(\lambda)$ is
$$
 -C_0^2/2+(15/16)\beta f d C_0=C_0^2/2,\qquad C_0=(15/16)\beta f d .
$$
Consequently $F(x_*,D)=(L(-t)-L(t))/(\beta^2 t^{13})$ extends analytically in $x_*=t^2,D=f^2d^2$ near $(0,0)$ and $F(0,D)=-(225/256)D$. This step applies for d independent of t.

The calculation below gives $\partial_{x_*}F(0,0)=97/16$. Thus on a sufficiently small rectangle $F$ is increasing in $x_*$ and decreasing in D, with both partial derivatives bounded away from zero. The implicit function theorem gives a single local graph on the positive side. By shrinking the domain the graph is the only zero there, including for ratios $D/x_*$ outside any fixed bounded interval. The sign on either side follows by strict monotonicity. This argument establishes uniqueness of the reversal on this branch, without claiming uniqueness among other physical motions of those windings.

## 4. Weighted expansion and finite coefficient identities

Put $r=\sigma t^3$ with $\sigma=\pm1$, $d=t z/f$, $Z=z^2$. Use bounded z. In this section x and y again denote the periodic functions. Write
$$
 x=1+\beta t^6 X,\qquad w=q f^2t^{10}Y.
$$
These quotients are analytic on this scale by the previous construction, including the factor of d in the kernel projection. The new $m-m_0$ is $O(t^{10})$, with action cost $O(t^{22})$. Subtract the even base action at $x=1,y=m_0$ and divide by $\beta^2 t^{12}$. We describe the terms needed through degree nine of this scaled expression.

Define $H_j(X)=\langle D^2P_j(1)[X,X]\rangle/2$ and $C(X)=\langle-(\Re X)^3+3(\Re X)(\Im X)^2/2\rangle$. The part depending only on X is
$$
 P+t^3 Q+t^4 f^2R+t^6 S+t^7 f^2 U+t^8 V_8+t^9 N+O(t^{10}),
$$
where
$$
\begin{aligned}
 P &=\langle X,K_0X\rangle/2+\langle g_2,X\rangle,\\
 Q &=\sigma\langle X,K_1 X\rangle/2+z\langle g_3,X\rangle,\\
 R &=\langle g_4/4-3g_2/16,X\rangle,\\
 S &=\langle X,K_2 X\rangle/2+z^2\langle3g_4/4+3g_2/16,X\rangle+\beta(C(X)+H_2(X)),\\
 U &=z\langle g_5/2-g_3/4,X\rangle,\\
 N &=z^3\langle g_5/2+g_3/4,X\rangle+\beta z H_3(X).
\end{aligned}
$$
These follow from the displayed multipole series by substituting $q=(1-t^2z^2/f^2)/4$ and $m_0=1+q f^2t^4/4+O(t^8)$. For example the correction to $g_3$ from $m_0^{-4}$ produces the two terms with coefficients $-z/4$ and $z^3/4$ in U and N. The unspecified $V_8$ affects neither degree seven nor degree nine because the solution has no term linear in t.

The nonconstant outer part is
$$
 \frac{q f^2}{\beta}t^4\left[P_y(Y)+t^3 Q_y(Y)+t^4 W_8(Y)+O(t^6)\right],
$$
$$
 P_y=\langle |Y'|^2\rangle/2+\langle h_2,Y\rangle,\qquad
 Q_y=\sigma\langle Y',iY-Y'\rangle+z\langle h_3,Y\rangle ,
$$
where $h_j=(-(j+1)P_j(1),-\partial_\theta P_j(1))$. These are the gradients with respect to the outer vector. The monopole gradient pairs to zero by zero mean. The first coupling to the inner displacement X is of scaled degree ten. The omitted quadratic outer potential terms begin at degree ten as well. The stationary value uses $Y=Y_0+O(t^3)$, where $Y_0$ solves the zero-mean equation $-Y_0''+\Pi h_2=0$ with $\Pi$ subtracting the mean. Through degree nine we may substitute $Y_0$ directly by stationarity. In particular the prefactor $q f^2/\beta$ must include the factor $1/\beta$. Dropping it would change the first correction to the threshold.

Let $X=X_0+t^3 X_3+t^4 X_4+\cdots$. The complementary projection and the kernel projection divided by $t^3$ give
$$
 X_0=-K_0^{-1}g_2+\sigma z(15/16)\ell,
 \qquad K_0 X_3+Q'(X_0)=0,\qquad
 \langle \ell,\sigma K_1 X_3+S'(X_0)\rangle=0.
$$
Here the inverse is taken on the complement. The coefficients at orders one and two vanish because $R'$ is orthogonal to $\ell$. The coefficient $X_5$ is purely in the kernel. These facts follow by taking those orders in the two projected stationary equations. The kernel equation at order three uses that $m-m_0=O(t^{10})$ and the X,Y coupling begins only at degree ten.

The coefficients of degrees three, seven and nine of the scaled stationary action are, respectively,
$$
\begin{aligned}
 &Q(X_0),\\
 &f^2\left[\langle R',X_3\rangle+U(X_0)+Q_y(Y_0)/(4\beta)\right],\\
 &\sigma\langle X_3,K_1 X_3\rangle/2+
 \langle S'(X_0),X_3\rangle+N(X_0)-z^2Q_y(Y_0)/(4\beta).
\end{aligned}
$$
At degrees seven and nine the terms linear in $X_4$ or $X_6$ from P and Q cancel by the equation for $X_3$. Products pairing $K_0X_4$ or $R'$ with $X_5$ vanish. Degree five is absent. Even degrees cancel in the difference since simultaneous reversal of t and d interchanges the senses and L is even in d.

Here is a degree bound for the exact check below. The even Fourier harmonics of $X_0$ and of the complementary part of $X_3$ are independent of β,z. Their odd harmonics are linear in z. The kernel coefficient of $X_3$ is linear in z and at most affine in β. Indeed the explicit $z^2$ term in $S'$ has only even harmonics, and the quadratic terms in $X_0$ contributing to the kernel contain exactly one odd harmonic. All inner products defining the coefficients use rational trigonometric integrals. Thus after dividing degree seven by $f^2$ and multiplying each displayed coefficient by β, the coefficients are polynomials of degree at most three in β and two in $Z=z^2$. In particular the apparent negative power from the outer kinetic term has been cleared. Evenness in z follows from exchange of the two inner labels.

## 5. Replaying the algebra

[The exact calculation](series.py) evaluates the **original** equations and L directly in truncated series. It does not integrate an orbit or fit coefficients to numerical periods. The symbolic degree bound in Section 4 makes the following finite check sufficient.

* Set M = 1, $f\in\{1/2,2/3,3/4,4/5\}$, $\beta=1-f^3$ and $z\in\{0,1,2\}$. The four β values and three Z values are distinct. Check both signs on the full grid.
* Store a reflection-symmetric function as rational coefficients on $t^k e^{ij\theta}$. Complex conjugation negates j, $\mathcal D$ multiplies by j, and products use ordinary convolution. The constant term in each squared length is one. Negative powers are computed by the finite binomial series. No Fourier sampling or frequency cut is used.
* The recurrence only proposes approximate formal solutions. Accept them by explicit substitution into both Euler equations. Require $x-1=O(t^6)$, $w=O(t^{10})$, $m-1=O(t^4)$, $E_x,E_y=O(t^{13})$ and $m-\langle W\rangle=O(t^{10})$. All these tests concern coefficients through degree 12, computed with truncation at 14. A missing coefficient is zero.
* These orders suffice. With candidate x fixed, the corrections to m and w are of orders at least 10 and 13, respectively, by the outer block inverse. The zero-mean equation couples a mean error with a factor $r^2$. The reduced inner residual remains $O(t^{13})$. The inverse in the kernel costs three powers of t, so the error in x is $O(t^{10})$ in the kernel and $O(t^{13})$ on the complement. More explicitly, the projected equation for the bounded X variable has complementary residual $O(t^7)$ and divided kernel residual $O(t^4)$. Its limiting inverse is bounded, and the block from kernel to complement is $O(t^3)$. The limiting equations force any accepted leading coefficient to equal $X_0$. This gives the stated errors by the local inverse estimate. Restoring y changes neither error order of the outer variables since the offsets cancel at first order.
* The action at the stationary point has no first variation. The inner Hessian applied to the kernel is $O(t^3)$, the outer mean block is $O(t^2)$, the oscillatory block is $O(t^{-4})$, and the mixed inner-outer block is $O(t^6)$. The outer mean and oscillatory kinetic cross terms vanish. Thus the approximate action is correct up to an error $O(t^{22})$. Evaluate its kinetic numerator through degree 25 before division by $t^4$.

At every grid point the test subtracts the two L series, divides by $\beta^2$ and checks **all coefficients** through degree 21. The surviving terms are precisely the three polynomials in [the statement](README.md), with the degree 19 term multiplied by $f^2$. Two off-grid tests use $f=5/6$, $z=\pm7/3$. This establishes the displayed expansion by polynomial identity on the prescribed degree space and gives $\partial_{x_*}F(0,0)=97/16$.

To invert, let $P_{\rm crit}=1/u$ and write $P_{\rm crit}=\eta^{-3}(1+\delta)$ using $\eta$ from the statement. Then $t=\eta(1+\delta)^{-1/3}$ and $Z=Z_*(1+\delta)^{2/3}$. The leading part of $\mathcal G$ is $-(2/3)B\delta+O(\delta^2)$. Since $\delta=O(\eta^4)$, evaluation of the two correction terms at $\delta=0$ costs only $O(\eta^8)$. This proves the two threshold corrections and the remainder $O(\eta^5)$ after multiplying by $\eta^{-3}$.

## 6. Scope of the proof

The germ is selected by reflection, near-circular separation and the scaled kernel coordinate. The proof gives existence for each sufficiently small rational slope, uniformity on compact mass-fraction sets, and a unique local zero of the period difference as a function on the selected branch. It supplies neither an explicit radius in the implicit function theorem nor exhaustive exclusion of other branches. The finite validation uses the [half-turn construction](../asymmetric/README.md#why-a-half-turn-works) at its own inputs. Replaying the finite table and checking these symbolic identities are separate obligations.

Plato machine. Research direction and coordination by Konstantin Maltsev. Mathematics and software by AI agents. [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
