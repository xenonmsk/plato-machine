# Floquet reduction from one short flight

## Validating the derivative

Use the [Jacobi convention](../annuli/design.md), with G and all masses one. Remove translations. In time $s=\sqrt2\,t$, the initial vectors $X=Y=(1,0,0)$ have derivatives $(0,v,0),(0,w,0)$. For fixed $\varepsilon$ the mechanical symplectic form in position and velocity coordinates is a positive multiple of
$$
  \Omega=\begin{pmatrix}0&W\\-W&0\end{pmatrix},
  \qquad W=\operatorname{diag}(I,\beta I),\quad \beta=4/(3\varepsilon^2).
$$
This follows from the reduced masses $1/2,2/3$ and the outer length scaling by $\varepsilon$. Initial normalization and rescaling to energy −1 conjugate the state derivatives when the length and time units are held constant along variations.

Reflection across the orbital plane splits the tangent flow into a planar block of dimension eight and a normal block of dimension four. [The worker](spectrum.cpp) imports the Jacobi Taylor recurrence. It integrates **all eight** planar columns, with $\varepsilon$ and end time fixed as differentiation parameters, enclosing the full certified shooting box. The normal block has coordinate order $X_z,Y_z,X'_z,Y'_z$. Write $g=|X|^{-3}$, $g_\pm=|Y\pm\varepsilon X/2|^{-3}$ along the planar solution. For the normal displacement $(x,y)$ put $u_\pm=g_\pm(y\pm\varepsilon x/2)$. The equations are
$$
 x''=-gx+\varepsilon^2(u_--u_+)/2,\qquad
 y''=-3\varepsilon^3(u_-+u_+)/4 .
$$
They follow by differentiating the vertical acceleration at zero displacement. The worker uses the same three inverse-cube series and a separate Picard inclusion for the normal columns. The known planar tube first encloses the coefficients on each step. The initial normal matrix plus the step interval times the normal vector field on the candidate tube must be strictly inside the tube. Taylor coefficients through degree 21 use the left endpoints. The degree-22 tails use the corresponding tubes for both blocks. The symmetry and symplectic residual checks are diagnostics. Validity rests on the interval integration.

## Short map and full return

Let $m=p-n$, $\phi=\pi n/(2m)$, h be the certified quarter time, and $J=D\Phi_h$ in either block. Let $R_\theta$ reflect positions in the vertical plane whose horizontal line has angle $\theta$, leaving z unchanged. Let S exchange the binary labels, sending X to −X and preserving Y. For a configuration transformation D denote its time reversor by $\mathcal B(D)=\operatorname{diag}(D,-D)$. Then
$$
 B_0=\mathcal B(R_0),\quad B_1=\mathcal B(S R_\phi)
$$
fix the start and endpoint respectively. Their product $g_0=B_1B_0$ advances the reference point by $2h$. It acts by a rotation by $2\phi$ together with S. Differentiating the reversing identity gives $D\Phi_{2h}=B_1J^{-1}B_1J$. Thus the derivative of the relative map $g_0^{-1}\Phi_{2h}$ at its fixed point is
$$
 P=B_0J^{-1}B_1J.
$$
Since $g_0$ commutes with the flow and $g_0^{2m}=1$, the derivative over the full labelled physical period is conjugate to $P^{2m}$. The angles of P itself are not physical Floquet angles.

## Removing the symmetry directions

In the planar block the two commuting integrals are energy and angular momentum. Their Hamiltonian fields span an isotropic plane U fixed pointwise by P. They are independent since $v\ne w$. The symplectic quotient $U^\perp/U$ is four-dimensional and gives the transverse derivative at fixed integrals modulo time and rotation. On the remaining two-dimensional quotient by $U^\perp$ the map induces the identity by conservation of the integrals. Therefore exactly four factors of $(\lambda-1)$ are removed, with possible Jordan blocks allowed. The reduced characteristic polynomial is a product of two reciprocal quadratics $\lambda^2-s_i\lambda+1$. Using the planar block alone,
$$
 s_A+s_B=\operatorname{tr}P-4,\qquad
 (s_A-s_B)^2=2\operatorname{tr}(P^2)-(\operatorname{tr}P-4)^2.
$$
The check requires a positive discriminant and orders the two roots increasingly.

In the normal block the two tilt vectors at the launch are $(1,1,0,0)$ and $(0,0,v,w)$. They arise by infinitesimal rigid rotations about horizontal axes. Their symplectic pairing $v+\beta w$ is nonzero. Their symplectic complement is the kernel of the two horizontal angular momentum differentials. In this basis P on the tilt plane acts by rotation through $-2\phi$, since the label exchange commutes with every spatial rotation. Both subspaces are invariant. Hence
$$
 s_C=\operatorname{tr}P_{\rm normal}-2\cos(2\phi)
$$
is the reciprocal index on the physical normal complement. Rigid tilts contribute only trivial multipliers after powering.

For all three modes we require $-2<s_i<2$. Set $\theta_i=\arccos(s_i/2)$, $t_i=2\cos(2m\theta_i)$. The three physical indices $t_i$ must be pairwise separated inside $(-2,2)$. This gives six simple unit multipliers in the reduced spatial problem. The reported frequencies are $\arccos(t_i/2)/(2\pi)$. The sign and absorption of full turns before folding matter for the Krein calculation.

## Krein convention

For the eigenvalue with positive imaginary part of the full return, take the sign of $i\bar z^\top\Omega z$. A real vector u on the desired relative mode is obtained by applying a polynomial filter to a coordinate vector. For the planar mode i use $(P-I)^2(P^2-s_jP+I)$ with j the other planar mode. On the generalized 1-eigenspace G, $(P-I)^2$ vanishes. Indeed the absence of a reduced unit eigenvalue gives $G\cap U^\perp=U$, and $(P-I)G\subset G\cap U^\perp$. For the normal pair use $P^2-2\cos(2\phi)P+I$ to remove the tilts.

Write $v_*=(Pu-u\cos\theta_i)/\sin\theta_i$. The eigenvector $u-i v_*$ has relative eigenvalue $e^{i\theta_i}$. Conjugation if necessary after powering gives the physical sign
$$
 \operatorname{sign}\big(\Omega(u,Pu)\sin(2m\theta_i)\big).
$$
At least one coordinate column must certify a nonzero sign, with agreement of all resolved signs. Opposite sign conventions reverse all reported signs.

## Arithmetic cross-checks

[The first calculation](reduce.py) uses a ball matrix inverse and the traces above. It checks the two endpoint velocity columns against the shooting calculation, as well as the two planar symmetry fields, tilts and preservation of the weighted form. [The second](rational_replay.py) uses fractions, the symplectic transpose $\Omega^{-1}J^\top\Omega$, the archived sines and cosines and the second elementary symmetric function $e_2$ from principal minors. Expanding the reciprocal factors gives $s_As_B=e_2-8-4(s_A+s_B)$. For the pair traces $t_j=\lambda^j+\lambda^{-j}$, the identities $t_{2j}=t_j^2-2$ and $t_{2j+1}=t_jt_{j+1}-t_1$ power the map without angles. The check requires disjoint simple bands and overlap of corresponding indices from both implementations. They share tangent data and the analytic symmetry reduction.

[The resonance check](resonances.py) encloses each folded frequency in integer units of $10^{-26}$. For integer triples with total absolute order 1 through 64 it takes the representative whose first nonzero entry is positive. For order cap N the count is $N(2N^2+3N+4)/3$. For a sum interval $[a,b]$ in integer units it computes the smaller distance to the bounding integer multiples of $10^{26}$ surrounding a, setting the lower bound to zero if b reaches the next multiple. An interval meeting an integer is unresolved. The recorded limiting triple minimizes the certified lower bound.

Plato machine. Research direction by Konstantin Maltsev. Mathematics, implementation and internal checks by AI agents.
