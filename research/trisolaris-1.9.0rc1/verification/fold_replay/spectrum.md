# Spectral splitting throughout the fold

Use the [Jacobi variables and notation](README.md) at the unscaled energy $-e$. The variational equation is taken with m fixed at each orbit. Newtonian scaling conjugates the fixed-time monodromies at the corresponding periods, so their eigenvalues agree after normalization. All reductions below are planar.

## Linear quotient

At either endpoint the state has $b=a'=0$. Write $z=b'$ and $r=|a|$. The energy and angular momentum functions are
$$
 H=|a'|^2+\alpha |b'|^2-\frac1{2|a|}-m\left(\frac1{|b-a|}+\frac1{|b+a|}\right),\qquad
 J=2(a\wedge a'+\alpha b\wedge b').
$$
Thus the symplectic metric pairing positions with velocities is $2\operatorname{diag}(1,1,\alpha,\alpha)$. The time and rotation generators span an isotropic plane and are independent, since rotation preserves collinearity and the time flow crosses it transversely. On the common kernel of $dH,dJ$ factor out this plane to get a four-dimensional symplectic space. The reversing involution R preserves the kernel and acts by +1 on rotation and −1 on time. Its two eigenspaces in the quotient each have dimension two.

Let U be the fixed-duration derivative of the half flight in all eight variables. The full return matrix is $P=R U^{-1}R U$ by reversal. The two generators are fixed by P, and its induced action on the two-dimensional quotient of the ambient space by the kernel is also identity by conservation. Hence the characteristic polynomial has a factor $(t-1)^4$. On the four-dimensional quotient write the reciprocal factors as $t^2-s_i t+1$. Then
$$
 s_1+s_2=\operatorname{tr}P-4,\qquad
 s_1s_2=e_2(P)-8-4(s_1+s_2),
$$
where $e_2$ is the sum of the principal two-row minors. [The checker](verify.py) bounds the inverse by symplectic adjunction and verifies consistency with $U^{-1}U=1$. It uses the two symmetric functions to enclose the larger and smaller indices. Throughout the graph the broad linear flight gives $1.9913<s_1<2.0087$ and $-0.603<s_2<-0.584$. The first enclosure alone cannot distinguish the two branches.

## Two endpoint frames

Let $a^\perp=(-a_y,a_x)$ and likewise for z. Since $z_y\ne0$ at the two endpoints, the following coordinates are regular. In the positive eigenspace factor out rotation by setting the variation of a parallel to a. Use $p=\delta z$ in this gauge. The constraint $dH=0$ gives
$$
 \delta a=-\frac{2\alpha r}{U_0}(z\cdot p)\,a,\qquad U_0=1/2+2m.
$$
In the negative eigenspace remove the time direction by setting $\delta b_y=0$. Use first coordinate $\delta b_x$, and second coordinate $\delta a'_x$ at launch or $\delta a'_y$ at return. At launch $a_x=1$, at return $a_y\ne0$. In either chart the other velocity component is determined by $dJ=0$.

Write $\Gamma_i$ for the matrix of the symplectic pairing between positive and negative coordinates, at launch $i=0$ or return $i=1$. For the second negative basis vector $\delta b=0$, $\delta a'=a/a_k$ with $k=x$ or y in the respective chart. Thus the second column is $-4\alpha r^3 z/(U_0 a_k)$. The first column is $-2\alpha(1,0)$ plus a multiple of z. In particular
$$
 \det\Gamma_i=\frac{8\alpha^2r^3 z_y}{U_0 a_k}.
$$
Write the derivative induced by U on the quotient in these two frames as
$$
 W=\begin{pmatrix} A&B\\ C&D\end{pmatrix}.
$$
Preservation of symplectic volume with the indicated orientations gives
$$
 \det W=\det\Gamma_0/\det\Gamma_1=
 \frac{z_{0y}a_{1y}}{r_1^3 z_{1y}} .
$$
The reversal R is diagonal with signs $(+,+,-,-)$ on both frames. Consequently
$$
 (2-s_1)(2-s_2)=\det(I-RW^{-1}RW)
   =16\,\det B\,\det C/\det W .
$$
Indeed $RW-WR$ has off-diagonal blocks $2B,-2C$ and zero diagonal blocks.

## The two off-diagonal blocks

For B use the two negative basis vectors at launch, in order
$$
 e_{b_x}-3\alpha y e_{a'_y},\quad e_{a'_x}.
$$
After applying U, remove the rotation component of each variation by replacing $\delta z$ by
$$
 \delta z-\frac{a\wedge\delta a}{r^2} z^\perp .
$$
Taking these two columns gives $-0.05480<\det B<-0.05476$ on the whole box.

For C start with the two shooting derivatives in $(x,y)$ and keep m fixed. They can be represented at a common energy by scaling lengths by $e(x,y)/e_{\rm base}$, where $e_{\rm base}$ denotes the binding energy of the reference launch in this differentiation. The velocity scaling is the inverse square root. At the reference point the determinant of the map from launch parameters to positive coordinates is
$$
 \det\left(3\left[I-\frac{(x,y)^t\nabla e}{2e}\right]\right)=9U_0/e .
$$
At the final endpoint all components of $G=(b_x,b_y,a'_y)$ vanish. Differentiating these components receives no direct contribution from the length or velocity scaling, and the variation of the elapsed time contributes a multiple of the flow field. Removing this multiple uses precisely the time column $G_h$ and the second row, whose entry is $z_{1y}$. Expansion along this pivot gives the minus sign in
$$
 \det C=-\frac{e}{9U_0 z_{1y}}\det(G_x,G_y,G_h).
$$
Along the shooting graph $G_x=-G_y y'-G_m m'-G_h h'$ with primes here denoting derivatives in the first launch coordinate x. Thus $\det(G_x,G_y,G_h)=m'\det(G_y,G_m,G_h)$. The last determinant is between 11.0639 and 11.0640 by the graph enclosure.

## Effective index law

Combining the identities gives
$$
 s_1-2=K m',\qquad
 K=\frac{16\,\det B\,\det(G_y,G_m,G_h)\,e\,r_1^3}{9U_0 a_{1y}z_{0y}(2-s_2)}>0 .
$$
For $d=m_c-m>0$, the slope satisfies $L\sqrt{2d/H_*}\le |m'|\le H_*\sqrt{2d/L}$ where $L,H_*$ are the lower and upper bounds for $-m''$. The [calculated enclosure](result.json) yields
$$
 0.87857<\frac{|s_1-2|}{\sqrt d}<0.88508.
$$
The slope is positive on the left and negative on the right. The index on the left gives a real expanding multiplier and its reciprocal. Both right indices are distinct in $(-2,2)$ and give simple elliptic pairs. At the critical point $s_1=2$. These conclusions concern the reduced linear system. No assertion about nonlinear stability or spatial perturbations follows.

The approaching multipliers $\lambda$ on **both** branches therefore satisfy a quarter-power bound
$$
 0.937 < \frac{|\lambda-1|}{d^{1/4}} < 0.941 .
$$
For the unit pair $|\lambda-1|^2=2-s_1$. For the real pair put $\delta=s_1-2$ and use $|\lambda-1|=\sqrt{\delta+\delta^2/4}\pm\delta/2$. Divide by $d^{1/4}$, use $d^{1/4}\le10^{-7}$ and square positive quantities to check the constants.

The individual fixed-mass records include a separate direct comparison of both indices with this uniform law at the closest mass. The graph argument does not use the signs of those individual calculations.

Plato machine. Research direction by Konstantin Maltsev. Mathematics and checks by AI agents.
