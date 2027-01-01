# A competing period term for unequal inner masses

This is a proposed analytic derivation for a local branch. The finite interval tests in [the data report](README.md) stand separately. They do not identify a finite box with the germ by continuation, prove an asymptotic expansion or minimize over solutions.

For masses $a,b,c>0$ write $M=a+b$, $H=M+c$, $\mu=ab/M$, $d=(a-b)/M$, $f=(M/H)^{1/3}$. Let $p>0$ and $n>0$ be coprime, $u=n/p$, and compare the physical periods $T_\pm$ at energy $-1$ with inertial windings $(p,\pm n,\pm n)$. Define
$$
 T_0=2\pi p(ab/2)^{3/2}/\sqrt M,\qquad
 A=\frac{225}{256}d^2 f^2,\qquad D=cf/\mu.
$$
The calculation below gives
$$
 \frac{T_--T_+}{T_0(c/H)^2 u^{13/3}}=
 \big[-A+\tfrac{97}{16}u^{2/3}+O(u^{4/3})\big]
 \big[1+\tfrac12 D u^{2/3}+O(u^{4/3})\big].
$$
In particular, at fixed nonzero d the sign for sufficiently small u is opposite to the equal-inner-mass case. The second factor is positive for small u. For n = 1 the two explicit terms of the **first** factor cancel at
$$
 p_*=\left(\frac{1552}{225}\right)^{3/2}\frac{H}{M}|d|^{-3}.
$$
The asymptotic error does not ensure an exact sign at either adjacent integer. The estimate supplies test targets. The finite results distinguish the change between two integers from uniqueness or monotonicity of a transition.

## Local parameter and the first harmonic

Use auxiliary time $s=\sqrt M\,t_{\rm phys}$ and the signed variable $\lambda$ with $r=\lambda^3=\pm u$, $\epsilon=f\lambda^2$, $\alpha=1-r$, $\theta=\alpha s$. Fix the inner mean angular rate to one in s. Using complex notation set
$$
 q_2-q_1=e^{is}x(\theta),\qquad
 \epsilon\left(q_3-\frac{a q_1+b q_2}{M}\right)=e^{irs}y(\theta).
$$
Take $2\pi$-periodic x and y near one with $x(-\theta)=\overline{x(\theta)}$ and likewise for y. The mean Lagrangian divided by ab is
$$
 L=\left\langle\tfrac12|ix+\alpha x'|^2+
 \frac{cM^2}{2Hab\epsilon^2}|iry+\alpha y'|^2+
 |x|^{-1}+
 \frac{c\epsilon}{ab}
 \left(\frac a{|Y_+|}+\frac b{|Y_-|}\right)\right\rangle ,
\quad Y_+=y+\frac bM\epsilon e^{i\theta}x,\quad
 Y_-=y-\frac aM\epsilon e^{i\theta}x .
$$
For nonzero $\lambda$ the stationary equations are the transformed Jacobi equations. Put $F(z)=z/|z|^3$, $m=\langle y\rangle$. The outer mean equation after division by the common factor is
$$
 -m+\langle a F(Y_+)+b F(Y_-)\rangle/M=0 .
$$
Its derivative in m at the limit is $-3$. On zero-mean functions the outer differential equation is the projection of
$$
 (\alpha\partial_\theta+ir)^2y= -r^2(a F(Y_+)+b F(Y_-))/M.
$$
The limiting linear part is $\partial_\theta^2$. On the real reflection spaces $C^{2,\beta}\to C^{0,\beta}$, $0<\beta<1$, the implicit function theorem eliminates y analytically. Since the order-$\epsilon$ offsets cancel, $m=1+O(\lambda^4)$ and $y-m=O(\lambda^{10})$. For the second estimate apply the bounded projected inverse and absorb the term $O(r^2\|y-m\|)$. At the stationary y the derivative of the reduced L in x is the partial derivative with y held fixed.

For the remaining Euler equation use the sign of the Hessian of L. The Hessian of the inner central terms at $x=1$ on $(A_j\cos j\theta,B_j\sin j\theta)$ is represented, with the mean real scalar product, by
$$
 K_j(r)=\begin{pmatrix}j^2\alpha^2+3&2j\alpha\\2j\alpha&j^2\alpha^2\end{pmatrix}.
$$
The constant real eigenvalue is 3. At $r=0$ only $j=1$ has a kernel, spanned by $\ell=\cos\theta-2i\sin\theta$. The inverse on its orthogonal complement is bounded by the periodic second-order estimate and the Fredholm alternative. In particular $\langle\ell,K'_1(0)\ell\rangle=-1$, with derivative in r and mean scalar product including the factors $1/2$.

The external potential beyond its monopole has quadrupole and octupole terms at $y=m$
$$
 \frac cM\frac{\epsilon^3}{m^3}P_2(x)+
 \frac{cd}{M}\frac{\epsilon^4}{m^4}P_3(x).
$$
Here $P_j(x)$ denotes the homogeneous Legendre polynomial of degree j evaluated at $e^{i\theta}x$, with polar axis the positive real axis. At $x=1$ the gradients in real and imaginary coordinates are
$$
 g_2=((1+3\cos2\theta)/2,-3\sin2\theta/2),\qquad
 g_3=(3P_3(1),\partial_\theta P_3(1)),
 \quad P_3(1)=(3\cos\theta+5\cos3\theta)/8.
$$
In particular $\langle g_3,\ell\rangle=15/16$.

Write $x=1+\lambda^5 C\ell+\lambda^6 v$ with $v\perp\ell$. Project the Euler equation onto the complement and divide by $\lambda^6$. Its limit is $K(0)v+(c/H)g_2=0$. For the scalar projection against $\ell$, divide by $\lambda^8$. The limit is
$$
 -C+\tfrac{15}{16}(cd/M) f^4=0 .
$$
Indeed the linear eccentricity term begins at $\lambda^8$, the complement contributes to this row at order at least 9, the quadrupole gradient is orthogonal to the kernel and central nonlinearities are $O(\lambda^{10})$. All quotients are analytic. The limiting diagonal blocks are invertible. This constructs the local solution by the analytic implicit function theorem without small divisors from a growing periodic domain.

Both factors x and y stay near 1, so the lifts and outer pair homotopies give the stated windings at rational r. Reflection at phases zero and $\pi$ yields the two alignment conditions of the half-turn solver after length normalization. Coprimality gives the least labelled period. The analytic construction makes no assertion that the finite runs are within this neighbourhood.

## Mean action through the two odd powers

The action on this branch extends analytically in $\lambda$. The kinetic mean of the outer constant is $c\epsilon m^2/(2\mu)$ and the linear cross terms average to zero. The remaining outer kinetic contribution is $O(\lambda^{16})$. The potential linear in $y-m$ averages to zero at monopole order and the next contribution is also $O(\lambda^{16})$.

For $x=1$, $y=m$ denote the resulting constant-mode expression by $L_0(m,\lambda)$. It depends on $\lambda$ only through $\epsilon$. Let $m_0$ be its critical point near one after dividing its derivative by $\epsilon$. The difference between the full mean equation and this one is $O(\epsilon^2\|x-1\|+\|y-m\|)=O(\lambda^9)$, so $m-m_0=O(\lambda^9)$. The cost in $L_0$ is $O(\lambda^{20})$. In particular the unperturbed value is even in $\lambda$ and equals $3/2+3D\lambda^2/2+O(\lambda^6)$.

In evaluating the remaining action through degree 15, substitute
$$
 x=1+\lambda^5 C_0\ell +\lambda^6(c/H)V,\quad
 C_0=\tfrac{15}{16}(cd/M)f^4,\quad V=-K(0)^{-1}g_2\quad(V\perp\ell).
$$
The complement equation has no linear term in $\lambda$ besides any variation of v, so $v=(c/H)V+O(\lambda^2)$. The only possible linear term in the divided scalar equation beyond the variation of C is the projection of $K'(0)V$ on $\ell$, zero by frequency. Thus $C=C_0+O(\lambda^2)$. The complementary error in x has order 8 and the kernel error has order 7. By stationarity and Taylor expansion both cost at most $O(\lambda^{16})$ in L, since applying the full inner Hessian to $\ell$ gives $O(\lambda^3)$ and the cubic error has order at least 21. This argument first holds at the true y.

There is no central cubic contribution at degree 15 because the cube of a first harmonic has zero mean. The quadratic effects of the external potential start at degree 16. The order-10 fourth multipole has zero linear pairing with $\ell$ by parity, and the same is true of the correction to the quadrupole from m. Terms pairing $g_3$ with V or $g_2$ with $\ell$ vanish. The remaining odd terms in L are therefore
$$
 \lambda^{13}(-C_0^2/2+C_0^2)
 +\lambda^{15}(c/H)^2\tfrac12\langle V,K'(0)V\rangle .
$$
The second harmonic of V has coefficients $(-1,11/8)$ and the constant has zero Hessian derivative. Direct substitution gives $\langle V,K'(0)V\rangle/2=-97/32$. Subtracting the two senses cancels all even powers including degree 16, leaving
$$
 L(-\lambda)-L(\lambda)=(c/H)^2\left[-A\lambda^{13}+
 \tfrac{97}{16}\lambda^{15}+O(\lambda^{17})\right],\quad \lambda>0.
$$

The virial identity at rational r gives binding energy $abL/3$. The period after normalization is $T=T_0(2L/3)^{3/2}$. The mean derivative of this power between the two L values is $1+D\lambda^2/2+O(\lambda^4)$. It is strictly positive, so it affects magnitudes and leaves the sign unchanged. This gives the displayed expansion. The equal-mass specialization agrees with the [shorter symmetric derivation](../annuli/branch.md).

## A finite warning about truncation

Expanding both factors and dropping all terms beyond order $u^{2/3}$ in the normalized difference yields $-A+(97/16-AD/2)u^{2/3}$. This gives the **wrong sign** for the three smaller integers in the adjacent tests. Keeping the positive factor separate and comparing the action terms alone gave the correct signs for all six. These facts concern the chosen truncations at finite parameters. Neither expansion has a certified error constant at those values.

Plato machine. Research direction by Konstantin Maltsev. Mathematics and software by AI agents. [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
