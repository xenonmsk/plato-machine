# Geometry of the release rectangle

This note derives the regularized evolution used by the [finite verifier](proof.cpp). The symbols here follow the derivation independently of the endpoint notation in the [paper](../Escape.pdf). In particular $b$ here is the semiperimeter and $-h=-1$ is the energy. The numerical chart variable $V$ here is the scaled radial velocity of the whole configuration. In the paper the escape speed variable $V$ is the derivative of the distance to the inner mass centre.

## The regularized sphere

The regularized sphere is classical. See [Moeckel and Montgomery, §§6.3.3–6.4 and Figure 4](https://arxiv.org/pdf/1202.0972#page=40) for the spherical variables and the octahedral cover originating with Lemaître. We use its equal-mass, zero-angular-momentum specialization. The following derivation fixes our clock and the signs of the three coordinates. The present enclosure follows a single family of regular trajectories.

Use unit masses and $G=1$. Put $d_i=|q_j-q_k|$ for the opposite side. In the centre-of-mass frame put
$$
 r=(q_2-q_1)/\sqrt2,\qquad R=(2q_3-q_1-q_2)/\sqrt6,
 \qquad \rho^2=|r|^2+|R|^2=\sum d_i^2/3.
$$
A release has zero angular momentum. With the planar vectors written as complex numbers, define
$$
 X=\rho^{-2}(|r|^2-|R|^2,2\operatorname{Re}(\overline r R),2\operatorname{Im}(\overline r R)).
$$
Then $|X|=1$ and the kinetic energy is $\dot\rho^2/2+\rho^2|\dot X|^2/8$. The identity follows by differentiation after setting $\operatorname{Im}(\bar r\dot r+\bar R\dot R)=0$. Equivalently one can reduce the cyclic rotation coordinate at momentum zero. To see why its elimination gives the correct equations, write the unreduced kinetic energy as this expression plus $\rho^2(\dot\phi+\alpha(X)\dot X)^2/2$ in any local rotation chart. The extra term and every first variation of it vanish along a horizontal solution.

Write $b=(d_1+d_2+d_3)/2$, and start with positive components $u_i=\sqrt{1-d_i/b}$. Continue each with a sign change at its ordinary zero. This is a unit sphere. Set
$$
 a_i=u_i^2,\quad P=\sum_{i<j}a_i a_j,\quad Q=a_1a_2a_3,
 \quad T=2(1-P),\quad D=P-Q,\quad S=1+P,\quad J=D/T^2 .
$$
Since $\prod(1-a_i)=D$, the only degeneracies $D=0$ are binary vertices. The sides and the signed area $\Delta$ satisfy
$$
 d_i=b(1-a_i),\qquad \rho=b\sqrt{T/3},\qquad
 \Delta=b^2 u_1u_2u_3 .
$$
The last equation is Heron's formula with orientation continued from a positive start. At a regular syzygy the zero component is exactly the middle label. The other two components are nonzero. Dividing the signed area identity by their product gives a smooth continuation of the vanishing component.

All collision-free collinearities of a noncollinear brake motion are transverse. Otherwise the three transverse velocities at collinearity would be affine in the longitudinal positions, by differentiating the area. Zero total momentum and angular momentum make both affine coefficients vanish. Uniqueness would force an identically collinear motion back to release.

The sphere pullback metric is $48J\,du^2$. One direct verification uses $w_i=3(1-a_i)^2/T$, the normalized squared sides. The first two components of $X$ are the planar vector whose three projections onto the equiangular unit vectors at angles $-2\pi/3,2\pi/3,0$ are $w_i-1$. The third component is $4\sqrt3 u_1u_2u_3/T$. Differentiate on $\sum u_i\,du_i=0$ and substitute $dT=4\sum u_i^3\,du_i$ to obtain
$$
 |dX|^2=\frac{2}{3}\sum dw_i^2+
 48\left[d(u_1u_2u_3/T)\right]^2
 =\frac{48D}{T^2}\sum du_i^2 .
$$
The shape potential, with physical potential energy $-U/\rho$, is $U=\sqrt{T/3}\,S/D$.

## Vector field and clock

Introduce the variables and clocks
$$
 v=\sqrt\rho\,\dot\rho,\quad -h=\text{conserved energy},\quad a=h\rho,
 \quad E=a+v^2/2,\quad dt=\rho^{3/2}\,d\tau,\quad d\tau=2J\,ds.
$$
Write a prime for differentiation in $s$, set $p=u'$ and form
$$
 G=J(U-E)=\frac{\sqrt{T/3}S-E D}{T^2}.
$$
Then
$$
 \begin{aligned}
 p'&=-|p|^2u-vJp+\tfrac13\nabla_{\mathbb S^2}G,\\
 v'&=3|p|^2-2aJ,\qquad E'=3v|p|^2,\qquad a'=2Jva,\\
 |p|^2&=\tfrac23G.
 \end{aligned}
$$
The gradient holds $E$ fixed. Indeed the shape speed satisfies $48J|u_\tau|^2/8=U-E$. The radial equation gives $v_\tau=U-E-a$, and the shape equation in the metric $48J\,du^2$ is $D_\tau u_\tau=4\operatorname{grad}U-vu_\tau/2$. The conformal connection contributes $(|p|^2/2)\nabla\log J$ when changed to round metric and clock $s$. Its tangential reparametrization term cancels the derivative of the clock factor. Together with $(J/3)\nabla U$ this gives the stated gradient. The factor $2/3$ in the energy constraint belongs to this clock.

Here and below the checking field is evaluated without dividing by $D$. An actual collision-free compact physical prefix has a finite, strictly increasing $s$ clock. Our proof only compares the true solution with the checking field up to the last event under consideration. Existence of an extension of the checking equations through a binary or along the zero-size face makes no claim about physical continuation.

## The two input coordinates

Use the squared ratios
$$
 A=u_1(0)^2/u_3(0)^2,\qquad B=u_2(0)^2/u_3(0)^2,\qquad 0<A<B<1 .
$$
Put $k=(\sqrt A,\sqrt B,1)$, $H=1+A+B$, $\beta=(A+B)/H$,
$$
 U_i=u_i/k_i,\quad \sigma=s/\sqrt\beta,\quad V=\sqrt\beta\,v,
 \quad F=\beta E,\quad P_i^*=dU_i/d\sigma .
$$
Here $U_i$ denotes a coordinate and $U$ without subscript the potential. Initially all $U_i=H^{-1/2}$ and $P_i^*=V=0$. The finite initial value
$$
 F=\sqrt{T/3}\,S\,H^2/[(1+A)(1+B)]
$$
uses $D=(A+B)(1+A)(1+B)/H^3$. Scaling the clock and energy by $\beta$ removes the apparent pole at $A=B=0$. The rectangle in the paper lies strictly in the interior of this chart.

For clarity the field implemented in the verifier can be read directly as follows. Use $a_i=k_i^2U_i^2$, $\delta_i=a_i-\sum_j a_j/3$, $N=\sum\delta_i^2$, $q=\prod \delta_i$. On the invariant sphere,
$$
 T=4/3+N,\qquad S=4/3-N/2,\qquad D=8/27-N/3-q.
$$
Compute
$$
 P_g=\frac{2}{3T^2}\left[\beta\sqrt{T/3}(1+3S/T)-F(1+4D/T)\right],\quad
 Q_g=\frac{2F}{3T^2},\quad g=P_g+Q_g/3 .
$$
These are $(2\beta/3)G_P,(2\beta/3)G_Q$ and their indicated combination. With $p_*^2=\sum k_i^2(P_i^*)^2$ the equations in $\sigma$ are
$$
 \begin{aligned}
 (P_i^*)'&=U_i\left[NP_g-3qQ_g-p_*^2+\delta_i(\delta_i Q_g-g)-c_0\right]-JV P_i^*,\\
 V'&=3p_*^2-(2F-V^2)J,\qquad F'=3Vp_*^2,\\
 c_0&=(\sum a_i-1)/2+\sum k_i^2 U_i P_i^* .
 \end{aligned}
$$
For example, differentiating $P,Q$ tangentially gives factors $a_j+a_k-2P=N-\delta_i$ and $a_j a_k-3Q=\delta_i^2-\delta_i/3-3q$. The correction $c_0$ vanishes along every true solution. Its only use is control of the ambient extension of the field.

The eight components in [chart.hpp](chart.hpp) are the three entries of $U_i$, then the three $P_i^*$, then $V,F$. The constant weights are $A,B,\beta$. At the tested time the code recovers $u_i=k_iU_i$, $p_i=k_i P_i^*/\sqrt\beta$, $v=V/\sqrt\beta$ and $\rho=(F-V^2/2)/\beta$. The code tests strict positivity of this last quantity. The angle and physical endpoint formulas are in the paper. A simultaneous zero of two coordinates is excluded step by step. The strictly positive initial size solves a scalar linear equation along the resulting compact arc. Consequently $2J\rho^{3/2}$ is bounded above and away from zero, so integrating it gives a finite strictly increasing physical clock. A locally recovered physical arc extends to the whole interval by continuation since all distances stay positive, velocities are bounded by energy, and the chart is regular on this compact set.
