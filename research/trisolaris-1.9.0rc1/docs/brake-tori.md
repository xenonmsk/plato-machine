# How invariant tori can meet the brake plane

The [cubic section calculation](../verification/normal_form/README.md) concerns a four-dimensional return map. A positive-volume subset of that section can miss the two-dimensional plane of releases from rest entirely. The extra information needed here is **how the tori are embedded**. A degree argument gives actual intersections, and regularity across the family transfers area.

This note separates a geometric lemma, an application of an external KAM theorem, and the interpretation of the [S2 interval inputs](../verification/normal_form/roots/S2.json). The argument is a mathematical deduction subject to the stated hypotheses. The programs verify finite inequalities. They do not construct the Cantor set, give a numerical lower bound on its area or formally check the KAM argument.

## Which section?

Fix one positive mass triple, one negative energy, zero angular momentum and the centre-of-mass frame. Quotient planar rotations. Near a collision-free brake impose zero dilatation $D=\sum_i q_i\cdot p_i=0$. At rest $\dot D=2K-U=-U<0$, where $K$ is kinetic energy and $U$ the positive Newtonian potential. Transversality gives analytic local arrival times. A marked return to a neighbourhood of the original brake suffices even if there are other zeros of $D$ in between.

The local section coordinates are the shape $(x,y)$ and its conjugate momenta $(p_x,p_y)$. The first edge, after rotation and scaling, joins $(-1/2,0)$ to $(1/2,0)$, and the third vertex is $(x,y)$. Before fixing rotation and energy the other momentum coordinates are angular momentum and dilatation, conjugate to rotation and log scale. With both zero, $p_x=p_y=0$ is equivalent to full rest. At fixed energy $E<0$ the physical edge length at such a point is the unit-edge potential divided by $|E|$. This identifies the brake plane with an open shape chart. Time reversal acts exactly as

$$
 R(\delta x,\delta y,p_x,p_y)=(\delta x,\delta y,-p_x,-p_y)
$$

in coordinates centred at the first brake.

For a return $F$ made by composing a half flight $H$ and its reversed inverse, $F=R H^{-1}R H$. It is symplectic on this reduced section. Indeed, fixed-time flow preserves the symplectic form and the extra terms from differentiating the flight time pair the flow direction with vectors tangent to the energy level, giving zero. The local map is exact on a small ball since the difference of the pulled-back and original primitives is closed there.

Suppose the four multipliers are simple nonreal unit numbers in conjugate pairs. For each upper-half-plane multiplier take an eigenvector $v_j$ with $R v_j=\bar v_j$. This phase choice follows from $R\,DF\,R=(DF)^{-1}$ and simplicity. The real linear change of variables

$$
 X=\frac{1}{256}\sum_{j=1}^2 (v_j\zeta_j+\bar v_j\bar\zeta_j)
$$

uses the scale of the cubic calculation. Under $R$, the **linear** modes $\zeta_j$ are conjugated. Consequently the brake plane is exactly $\operatorname{Im}\zeta_1=\operatorname{Im}\zeta_2=0$. This assertion does not require a nonlinear normalizing transformation to commute with $R$.

## A conditional intersection lemma

Let $\mathcal A\subset\mathbb R^2$ be compact of positive area and $\mathbb T^2=(\mathbb R/2\pi\mathbb Z)^2$. Suppose $Z:\mathcal A\times\mathbb T^2\to\mathbb C^2$ is a continuous injection, locally bi-Lipschitz on its domain, expressed in the linear modes above. Assume each slice $Z(p,\cdot)$ conjugates the marked return to an irrational translation with dense orbits. Suppose for some $\rho>0$ and positive radii $r_j(p)$ that

$$
 \big|\rho^{-1}Z_j(p,\varphi)-r_j(p)e^{i\varphi_j}\big|<r_j(p)
 \quad(j=1,2)
$$

at every parameter and angle.

**Conclusion.** The family meets the brake plane in a set of positive two-dimensional area. Every such point has an aperiodic return orbit.

**Proof.** Fix $p$. Neither mode vanishes. The map
$$
 \varphi\longmapsto (Z_1/|Z_1|,Z_2/|Z_2|)
$$
has degree one. Interpolate each complex coordinate linearly to $\rho r_j(p)e^{i\varphi_j}$ and normalize. The strict inequality keeps this homotopy away from zero. A degree-one map of tori is onto, so some angle pair maps to $(1,1)$. Both modes are then real.

Let $B$ be the compact preimage of the brake plane. Projection of $B$ to the action parameters covers $\mathcal A$. This Lipschitz projection implies $\mathcal H^2(B)>0$. On a countable cover of the domain the inverse of $Z$ on its image is Lipschitz. Thus $\mathcal H^2(Z(B))>0$, since otherwise each piece of $B$ would have zero measure. The fixed linear identification with the brake plane converts this to positive area in $(x,y)$. No differentiable choice of an intersection angle as a function of the action is needed. Irrational translation on each embedded torus excludes periodic points. ∎

## Sufficient KAM input in two modes

Here is the external theorem used in this implication. Z.-J. Shang, *A Note on KAM Theorem for Symplectic Mappings*, MPI 96-116 (1996), Theorem 1.1, in particular (1.7), (1.10) and the separate estimates (3.5)–(3.6). The journal article is *Journal of Dynamics and Differential Equations* **12** (2000), 357–383, DOI `10.1023/A:1009068425415`. [Chen, Chen, Liang and Yuille, Appendix S3.2–S3.3](https://arxiv.org/html/2612.37210v1) give a convenient presentation of the scaled estimates. Their Lemma 1 is stated for three modes. We apply the dimension-dependent result of Shang with **two** modes. For a planar three-body application of the cubic torsion criterion see also [Kapela and Simó, §5.2](https://arxiv.org/pdf/1105.3235).

The following inputs are sufficient.

1. The marked return is a real analytic symplectic germ as above. Its four multipliers are simple and elliptic.
2. With angles $\omega_j$ in radians, $k\cdot\omega\notin 2\pi\mathbb Z$ whenever $0<|k|_1\le4$.
3. The real symmetric matrix $T$ giving the first change of the angles with the signed actions in Birkhoff normal form is nonsingular.

To see the required estimates, take symplectic normal coordinates $w$ tangent to the linear modes, so $\zeta=w+O(|w|^2)$. With $\Omega=dx\wedge dp_x+dy\wedge dp_y$ in the physical section, use signed actions $I_j=\kappa_j|w_j|^2$ and angles $\varphi_j=\arg w_j$ such that $\Omega=\sum_j dI_j\wedge d\varphi_j$. In the displayed linear normalization,
$\kappa_j=-2\Omega(\operatorname{Re}v_j,\operatorname{Im}v_j)/256^2$.
The sign of the matrix depends on the order of the symplectic form and the action convention. Its nonsingularity is invariant under consistent changes of convention.

Finite symplectic Birkhoff normalization under condition 2 gives
$$
 w_j'=w_j\exp\bigl(i(\omega_j+(T I)_j)\bigr)+O(|w|^4).
$$
Take $I=\rho^2 p$ on the signed rectangle $1<\operatorname{sign}(\kappa_j)p_j<2$. For all sufficiently small $\rho>0$, on a fixed slightly larger rectangle the map becomes
$$
 p'=p+O(\rho^3),\qquad
 \varphi'=\varphi+\omega+\rho^2 T p+O(\rho^3).
$$
The estimates hold in any fixed finite differentiability norm by analyticity and the separation of $w_j/\rho$ from zero. Exactness holds on this rectangle times the torus because the polar primitive $\sum I_j\,d\varphi_j$ extends smoothly to the ball. The near-identity action equation can be solved for $p$ in terms of $p',\varphi$. If $dV=p'\cdot d\varphi'-p\cdot d\varphi$, the single-valued generating function $p'\cdot(\varphi'-\varphi)-V$ uses the lift near $\omega$. It equals
$$
 H_0(p')+h(p',\varphi),\qquad
 H_0(p')=\omega\cdot p'+\tfrac12\rho^2 (p')^\top T p',
 \qquad \|h\|_{C^k}=O(\rho^3)
$$
after a constant adjustment. This follows by differentiating the generating function and using the two scaled equations.

For specificity take dimension $n=2$, Diophantine exponent $\nu=5>n+1$, smoothness parameter $\lambda=7>\nu+1$ and exponents $\alpha=\sqrt 2,\ \beta=\sqrt 3$ in Shang's theorem. Both exponents are outside the exceptional set $\{i/\lambda+j:i,j\in\mathbb Z_{\ge0}\}$. Analyticity supplies the required derivatives through orders $\alpha\lambda+\lambda+\nu$ and $\beta\lambda+\lambda+\nu$ in the respective estimates. On a fixed complex neighbourhood of radius $r>0$ the affine frequency map has lower and upper Lipschitz bounds
$$
 b=\rho^2/\|T^{-1}\|,\qquad B_0=\rho^2\|T\|.
$$
Choose $\gamma=c\rho^2$ with $c>0$ fixed sufficiently small that $\gamma\le\min(1,r B_0/2)$ for small $\rho$. The action stretching factor $\gamma/B_0$ is fixed. The perturbation in the stretched norm is $O(\rho^3)$, below the threshold $\delta_0\gamma^2 b B_0^{-2}$ of order $\rho^2$. The estimate for the embedding minus the identity in stretched variables is $O(\gamma^{-2}B_0\rho^3)=O(\rho)$ in particular in Whitney $C^1$. These estimates require the uniform constants of the small-twist theorem. A qualitative persistence statement with unspecified dependence on $b,B_0$ would not give this step.

For completeness, the frequency image contains a ball of radius $d\rho^2$ with fixed $d>0$. Use the concentric ball of half that radius, at least $2\gamma$ from the boundary for small $c$. For each nonzero $k\in\mathbb Z^2$ the deleted condition $|e^{ik\cdot v}-1|<\gamma |k|_1^{-\nu}$ lies in slabs of width $O(\gamma |k|_1^{-\nu-1})$. At most $O(1+\rho^2|k|_1)$ such slabs meet the smaller ball. Their total relative area is bounded by
$$
 O\left(c\sum_{k\ne0} |k|_1^{-\nu-1}(1+\rho^2|k|_1)\right)=O(c).
$$
This leaves a positive-area set of Diophantine frequencies. The image of the theorem's locally Lipschitz frequency map from the surviving actions contains this set, so the surviving actions have positive area. Restrict to a compact positive-area subset $\mathcal A$. Each translation obtained in the theorem is minimal, since the Diophantine inequalities exclude all integer relations modulo $2\pi$.

The Whitney $C^1$ estimate makes the embedding locally bi-Lipschitz there, by local extension and the inverse function theorem. Rescaling, passing to Cartesian modes and undoing the normalizing transformation preserve this property for each fixed $\rho>0$. In the **original linear modes** the embeddings satisfy
$$
 \rho^{-1} Z_j(p,\varphi)=\sqrt{p_j/\kappa_j}\,e^{i\varphi_j}+O(\rho)
$$
uniformly. The leading radii have a common positive lower bound for the fixed germ. This verifies the intersection lemma for all sufficiently small $\rho$.

## Physical consequences and limits

For the [S2 verification](../verification/normal_form/README.md), take for example the **fixed** ordered masses $(1,0.7886,0.4065)$ and the energy of the enclosed S2 orbit in unit-edge coordinates. The starting values come from [Guéorgui Maissouradze's data](../verification/arb_mass/examples/README.md#source-adaptation-and-credit). The conditions above must refer to the same physical root, energy and local return, including the correction to the event time. With the certified root, simple ellipticity, nonresonance and nonzero twist determinant as inputs, the external theorem and the lemma imply positive-area sets of bounded aperiodic brake releases arbitrarily close to that shape.

Here is the passage from the discrete return to Newtonian motion. The reference circuit is compact and collision-free. In a small section neighbourhood, continuity gives common positive lower bounds for separation and marked return time, and finite upper bounds on the return time, distances and speeds along the complete intervening flights. The orbit of each point found above remains there at every marked return. Rotations used to reconstruct the physical state preserve these bounds. Thus the motion is defined and bounded for all future time, and reversal at the brake gives the same result in the past.

A periodic physical motion would have only finitely many transverse zeros of dilatation per period. Dilatation is analytic and has a nonzero derivative at the initial brake. Consequently infinitely many distinct marked section points rule out physical periodicity. A second simultaneous rest would imply periodicity by two time reflections, so the resulting orbit has a single brake instant. This argument does not require a quasiperiodic conjugacy for the unreduced flow.

Changing to a unit first edge at each release rescales physical time by Newtonian similarity at the same masses. The shape coordinates $(x,y)$ stay the same. Near S2 the first edge is uniquely longest and the third vertex is strictly inside the positive chart of the Anosova plane. Thus the area conclusion applies directly there. It is not obtained by projecting a family with varying mass ratios.

In the terminology of [Hristov et al., questions 3–5](https://arxiv.org/html/2612.31057v1#S4), this implication supplies bounded aperiodic starts and prevents hyperbolic escape from having full area for these masses. It gives no positive-area conclusion for the **closure of periodic starts**. It does not address the equal-mass case, Lyapunov stability of the central orbit, all nearby trajectories, spatial perturbations or a quantitative island size.

Plato machine (by Konstantin Maltsev) · [AI assistance](references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
