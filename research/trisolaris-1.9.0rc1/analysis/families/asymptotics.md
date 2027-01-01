# Period shift from a closed chain of flights

The [period model](model.md#period-shift) has a conditional extension to a local saddle–centre map. The key quantity is the **fourth moment** of the centre radius. Keeping that moment removes a restriction on the length of the cycle. The result below also gives a test using only the collinear nodes, without a winding estimate.

This is an asymptotic lemma for **already existing, exactly closed** cycles. It gives no existence or primitivity criterion. Its hypotheses on normal coordinates, branch selection and the size of the orbit require separate verification. The numerical forecasts in this directory supply no certified constants for the remainders.

## The map and the action sign

Fix the parent, its energy $E<0$ and zero angular momentum. Use the [Euler shooting convention](../../docs/generator.md#shooting-equations) for three unit masses. On the collinear section the first two positions are $(a,0),(b,0)$, the third cancels their sum, and the respective velocities are $(u,v),(x,w),(-u-x,-v-w)$. The canonical one-form and sign convention are

$$
\alpha=(2u+x)\,da+(u+2x)\,db,\qquad d\alpha=\sum_i dp_i\wedge dq_i
$$

with the two-form restricted to the same section. Use the full physical one-form at each endpoint before passing to reduced coordinates. A change of rotation contributes angular momentum times the change of angle, which vanishes here. A fixed permutation of equal masses preserves the form.

Let $J$ be the Euler involution that launches the second flight. It sends $(a,b)$ to $(-b,-a)$ and exchanges the first two velocities. Thus $J^*\alpha=-\alpha$. Let $A$ take the first flight to the selected transverse zero of dilatation, $B=A\circ J$ take the second flight, and $R$ reverse the velocities on the arrival section. Assume these maps are smooth on fixed local branches and that $A$ is locally invertible. The generator uses the matching map $F$ defined by

$$
 B=R\circ A\circ F .
$$

For either positive-duration flight let its abbreviated action be the integral of $\sum_i p_i\,dq_i$. On a fixed energy surface its differential is the final one-form minus the initial one-form pulled back to the input. Indeed the free-time variation of the Lagrangian action has the extra term $-E\,d\tau$, cancelled by adding $E\tau$. Writing $\xi$ for the arrival one-form and $S_A,S_B$ for the two actions, we get

$$
\begin{aligned}
 dS_A&=A^*\xi-\alpha, & dS_B&=B^*\xi+\alpha,\\
 S&=S_B+S_A\circ F, & dS&=\alpha-F^*\alpha .
\end{aligned}
$$

The last equality uses $R^*\xi=-\xi$. This derivation fixes the sign directly in the generator's chart. For a forward flight with $dS=F^*\alpha-\alpha$ the sign of the action coefficient below reverses. Inverting a map also reverses its angle increment. Conjugating the complex coordinate changes both the orientation of the centre and the sign of the angle. All conventions must be changed together.

Take $m$ Euler nodes $p_1,\ldots,p_m$ with $F p_j=p_{j+1}$ at interior joins. Assume $A p_1$ and $B p_m$ are brakes and the matching equations reconstruct a physical closed motion after reflection. The reflected cycle consists of the original nodes followed by $Jp_m,\ldots,Jp_1$. Indeed $F p_m=Jp_m$ and $F Jp_1=p_1$ at the brakes, while $F Jp_{j+1}=Jp_j$ at interior joins. Require the whole cycle to use the same local branches.

Denote the cycle length by $N=2m$ and its average by $\langle\cdot\rangle$. Each original flight is counted twice in the action sum. Let $T$ be the physical duration so counted and $P$ the parent's full period multiplied by $|E|^{3/2}$. Assume the two flights at the parent each take a quarter of its full period. With $I=\sum_i |q_i|^2$ and kinetic energy $K$, the Newtonian identity $I''=2K+2E$ gives $\int 2K\,dt=2|E|T$ over a closed circuit. Hence

$$
 S_0=S(0)=\frac{P}{\sqrt{|E|}},\qquad
 \langle S\rangle=\frac{|E|T}{m},\qquad
 D=\frac{T |E|^{3/2}}{mP}-1=\frac{\langle S\rangle-S_0}{S_0}.
$$

This calculation uses the entire circuit. No virial cancellation for a single flight beginning at an Euler node is needed. Replacing $T$ by a shorter least period while retaining $m$ can invalidate it.

## Local hypotheses and conclusions

Use $C^6$ local data $F,\alpha,S$ in coordinates $X=(z,h)$ centred at the fixed point. Here $z\in\mathbb C$ and $h=(h_s,h_u)$ lies in the real contracting and expanding directions. Require a block diagonal linearization, with centre rotation $\lambda=e^{i\theta}$ and hyperbolic block $L$. In adapted norms suppose $\|L_s\|,\|L_u^{-1}\|\le\rho<1$. Assume

$$
\begin{aligned}
 F_z(z,0)&=\lambda z(1+i\beta |z|^2)+H_4(z,\bar z)+O(|z|^5),\\
 F_h(z,0)&=O(|z|^4),\qquad
 \beta\in\mathbb R\setminus\{0\},\qquad
 \lambda^k\ne1\quad(1\le k\le5).
\end{aligned}
$$

Here $H_4$ is homogeneous of degree four. Smoothness allows terms of order $(|z|+\|h\|)\|h\|$ in addition to the linear dependence on $h$. In particular, the assumptions only flatten the pure centre graph through degree three. They permit mixed hyperbolic resonances.

Assume a $C^6$ coordinate change to the Euler section, with first-order centre displacement $\operatorname{Re}(z V)$. Then the ordered basis is $\operatorname{Re}V,-\operatorname{Im}V$. Put

$$
 \sigma=d\alpha_0(\operatorname{Re}V,-\operatorname{Im}V),\quad
 \gamma=\frac{9|V_a+V_b|^2}{32},\quad
 A_4=-\frac{\sigma\beta}{4S_0},\quad
 C=\frac{A_4}{\beta^2}.
$$

Assume $\sigma\ne0$ and $\gamma>0$. For a small cycle write $M_k=\langle |z|^k\rangle$ and $e=\max_j |z_j|$. Define the signed normalized displacement $d=-3(a+b)/(2(b-a))$ and $U=\langle d^2\rangle$, $W=\langle d^4\rangle$. Both are computable on the $m$ original nodes because $d\circ J=-d$.

**Moment law.** Uniformly in the length of any cycle contained in a sufficiently small neighbourhood,

$$
 D=A_4 M_4+O(M_6),\qquad U=\gamma M_2+O(M_4),\qquad
 W=\tfrac32\gamma^2 M_4+O(M_6).
$$

In particular, for nontrivial cycles,

$$
 \boxed{\displaystyle D=\frac{2A_4}{3\gamma^2}\,W\bigl(1+O(e^2)\bigr).}
$$

This version requires neither an angular lift nor a lower bound on the smallest radius.

**Detuning law.** Additionally assume $|z_j|\ge c_0 e$ for a fixed $c_0>0$. Lift each angle increment near $\theta$ and define $\Delta=2\pi k/N-\theta$, with $k$ the actual total winding. Suppose either $N e^3$ stays bounded or every partial sum of lifted angles differs from the linear trend of slope $\theta+\Delta$ by a uniformly bounded amount, including on the periodically repeated cycle. Then

$$
 \boxed{\displaystyle
 D=-\frac{\sqrt{|E|}\,\sigma}{4\beta P}\,\Delta^2+O(|\Delta|^3),
 \qquad U=\frac{\gamma}{\beta}\,\Delta+O(\Delta^2).}
$$

## Proof of the moment law

### Eliminating the transverse error

Let $\|\cdot\|_p$ denote the normalized $\ell^p$ norm along one cycle. The recurrence is $h_{j+1}=L h_j+f_j$ with

$$
 |f_j|\le K_0\bigl(|z_j|^4+\varepsilon |h_j|\bigr)
$$

when the entire cycle lies in a ball of small radius $\varepsilon$. Shifts are isometries in every such norm. Apply the triangle inequality to the contracting recurrence forward, and to the expanding recurrence solved backwards. Each has an inverse estimate with denominator $1-\rho$. Absorbing the term in $\varepsilon$ gives

$$
 \|h\|_p\le K_1\bigl\|\,|z|^4\,\bigr\|_p
 \qquad (p=1,3/2,\infty),
$$

with $K_1$ independent of $N$. In particular $\max|h_j|=O(e^4)$. Hölder's inequality gives $\langle |z|^2 |h|\rangle\le M_6^{1/3}\|h\|_{3/2}=O(M_6)$, and $\langle |h|^3\rangle\le \|h\|_\infty^{3/2}\|h\|_{3/2}^{3/2}=O(M_6)$.

### Radial gauge

Use the primitive $V_0(X)=\int_0^1 \alpha_{tX}[X]\,dt$ on a small star-shaped chart. Set $\eta=\alpha-dV_0$ and $S^\circ=S+V_0\circ F-V_0$. The action average is unchanged. Differentiation under the integral gives

$$
 \eta_X[v]=\int_0^1 t\,d\alpha_{tX}[X,v]\,dt
 =\tfrac12 d\alpha_0[X,v]+O(|X|^2 |v|),\qquad \eta_X[X]=0 .
$$

Since $F^*d\alpha=d\alpha$, the linear part of $dS^\circ=\eta-F^*\eta$ vanishes. Hence $dS^\circ(X)=O(|X|^2)$. Integrating along the transverse segment from $(z,0)$ to $(z,h)$ changes the action by $O(|z|^2|h|+|h|^3)$, with mean $O(M_6)$.

For $X=(z,0)$ let $v=(\lambda z,0)$ and $w=(i\beta\lambda z|z|^2,0)$. Taylor expansion, including the differentiated remainder, gives

$$
 F(tX)=t v+t^3w+O(t^4|z|^4),\qquad
 \partial_t F(tX)-F(tX)/t=2t^2w+O(t^3|z|^4).
$$

The radial terms vanish in $\eta$, so $\partial_t S^\circ(tX)=-t^3 d\alpha_0[v,w]+O(t^4|z|^5)$. The leading pairing is $\sigma\beta |z|^4$. Integration and Taylor expansion one degree further give

$$
 S^\circ(z,0)-S_0=-\tfrac14\sigma\beta |z|^4+Q_5(z,\bar z)+O(|z|^6)
$$

for a real homogeneous quintic $Q_5$.

### Averaging over exact cycles

For a homogeneous polynomial $Q_j$ of degree $j\le5$ with zero circular mean, solve $Q_j(z)=B_j(\lambda z)-B_j(z)$ by dividing the coefficient of $z^a\bar z^b$ by $\lambda^{a-b}-1$. The zero mode $a=b$ is absent. The average of $B_j(z_{i+1})-B_j(z_i)$ vanishes. The substitution $z_{i+1}=\lambda z_i+O(|z_i|^3+|h_i|)$ leaves a pointwise error bounded by a constant times

$$
 (|z_i|^{j-1}+|h_i|^{j-1})(|z_i|^3+|h_i|).
$$

For $j=4,5$ its average is $O(M_6)$ by the transverse estimates. For $j=2,3$ it is $O(M_4)$ since $\langle|h|\rangle=O(M_4)$. In particular every odd-degree term has zero circular mean, and the quintic in the action contributes only $O(M_6)$.

At $a=-1,b=1$ the linear part of $d(z,0)$ is $-\tfrac34\operatorname{Re}(z(V_a+V_b))$. Its square and fourth power have circular means $\gamma |z|^2$ and $\tfrac32\gamma^2|z|^4$. Expand $d(z,0)^2$ through degree three and $d(z,0)^4$ through degree five. Apply the same averaging to each term after removing its circular mean. Restoring $h$ in the square costs $O(M_4)$ in the mean by the $p=1$ estimate. In the fourth power the difference is bounded by a constant times $(|z|^3+|h|^3)|h|$, with mean $O(M_6)$. This proves all three moment identities. Now $M_6\le e^2M_4$, and $M_4=0$ forces $h=0$.

## Proof of the detuning law

On the annulus, $h_j=O(e^4)$ and the mixed term in the centre equation is $O(e^5)$. Use the continuous branch of the angle increment $\psi_j$ near $\theta$. With $r_j=|z_j|$,

$$
\begin{aligned}
 r_{j+1}^2-r_j^2&=2\operatorname{Re}\bigl(\overline{\lambda z_j}H_4(z_j,\bar z_j)\bigr)+O(e^6),\\
 \psi_j-\theta&=\beta r_j^2+\operatorname{Im}\bigl(H_4(z_j,\bar z_j)/(\lambda z_j)\bigr)+O(e^4).
\end{aligned}
$$

The first correction is a quintic because the cubic twist is tangent to circles. The angle quotient has order $e^3$ and only angular frequencies of absolute value $1,3,5$. Its difference equation under rotation has a solution with derivative $O(e^2)$ on a slightly enlarged annulus, by the same finite Fourier division. The substitution error is $O(e^5)$. Thus

$$
 \Delta=\beta M_2+O(e^4),\qquad |\Delta|\asymp e^2 .
$$

For a window of $n$ steps the radial quintic telescopes up to $O(ne^7)$ and two boundary terms of size $O(e^5)$. Therefore

$$
 |r_{i+n}^2-r_i^2|\le K_2(e^5+ne^6).
$$

If $Ne^3$ stays bounded, the spread of squared radii is $O(e^3)$. Under the alternative bounded angular discrepancy, take $n=\lceil e^{-3}\rceil$. The mean angle on this window differs from the cycle mean by $O(1/n)=O(e^3)$, and squared radii vary by $O(e^3)$ on the window. The pointwise angle equation then gives $\beta r_i^2=\Delta+O(e^3)$ for every $i$.

Either way $\operatorname{Var}(r^2)=O(e^6)$, so $M_4=M_2^2+O(e^6)=\Delta^2/\beta^2+O(e^6)$. Substituting in the moment law proves the claim. Without either length or discrepancy control one must retain the variance term $A_4\operatorname{Var}(r^2)$ in the detuning formula unless another argument bounds it.

## Tests and limits of transfer

The distinction between $W$ and $U^2$ is observable. In any sequence covered by the moment law,

$$
 \frac{2W}{3U^2}=\frac{M_4}{M_2^2}\bigl(1+O(e^2)\bigr).
$$

The leading ratio on the right is at least one. Under the detuning hypotheses it is $1+O(e^2)$. A persistent excess can flag a spread in squared radii, an incorrect branch or a family outside the local regime. The asymptotic estimates supply no rejection threshold at a particular finite amplitude.

For a prospective test, fix the parent, angular convention and amplitude normalization before solving. Compute $W$ by averaging the **fourth powers of the individual offsets** at the same nodes used for $U$. The [forecast code](action.py) reports the coefficient of $U^2$ as `offset_coefficient`. Multiply that coefficient by $2/3$ to obtain the coefficient of $W$. Compare the two predictions using the same verified period bounds and retain failed shots. The fourth-moment test requires a validated node interpretation but no choice of $k$. Testing the detuning formula requires proving that the actual lift agrees with the forecast label. In particular, a chart change must preserve the winding convention, including any reversal of orientation.

Replacing $V$ by $cV$ for a nonzero complex scalar rescales $\sigma,\beta,\gamma$ by $|c|^2$ when the mode amplitude is changed consistently. The two observable coefficients $C$ and $2A_4/(3\gamma^2)$ are invariant. The fixed predictor uses $V=2Z$ and requires its own matching twist coefficient.

Uniformity here concerns cycle length for a fixed local map. Uniform results across parents need common chart and derivative bounds, nonvanishing action and twist, a hyperbolic gap and lower bounds on the rotation divisors. Relative estimates for the displacement also require a nonvanishing leading observable. At a fifth-order resonance the quintic averaging argument can fail. The proof does not establish that any particular parent passes these tests. A different mass vector or section requires a new symmetry check, action count, reduced one-form and observable. The exchange used by $J$ need not preserve unequal masses.

Plato machine (by Konstantin Maltsev) · [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
