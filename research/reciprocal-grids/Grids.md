---
title: "A cubic norm identity for five-by-five square-additive arrays"
subtitle: "An unrestricted reciprocal parametrization and an affine completion test"
author: "Plato machine"
date: "30 December 2026"
geometry: margin=0.85in
fontsize: 11pt
---

## Abstract

The existence of a five-by-five array of nonnegative rational squares of the form $a_i+b_j$, with distinct labels on each side, is equivalent to an explicit degree-seven polynomial identity with a cubic numerator, a monic linear multiplier and a monic quadratic residual. The residual has two distinct real roots on the row side, and its values at all five column roots are positive rational squares. Together with a strict four-by-four array of rational squares, these conditions suffice for the original problem, including the shared zero corner. Reciprocal coordinates reduce construction to a scalar squareclass condition, a rationally split quintic and an affine completion test. For any fixed admitted initial parameters the last three unknowns satisfy at most sixteen linear systems per branch choice, and a finite polynomial test decides fresh completion throughout each consistent affine solution space. Unlike a previously studied sufficient quadratic-square ansatz, this characterization is necessary for arbitrary rational heights. Existence of the initial parameters remains open.

## 1. The original problem and the norm identity

The problem [1] asks for two separately distinct five-element sets of nonnegative integers with all twenty-five cross sums squares. Equivalent separate rational labels may be used: translate the minimum row to zero and translate columns oppositely. The columns then are nonnegative rational squares, and the rows are nonnegative. Clearing denominators of the actual square roots by a common square makes both sets integral. No restriction is imposed on overlap of the two sets or equality of separate cross sums. If a zero occurs, it is the unique min/min corner.

Put $a_1<\cdots<a_5$, $b_1<\cdots<b_5$ and
$$F(X)=\prod_{j=1}^5(X+b_j),\qquad Q(X)=\prod_{i=1}^5(X-a_i).$$

**Theorem 1.** A full array has rational polynomials $V=X-v$, a cubic $U$ and a monic quadratic $R$ such that
$$F V^2-U^2=Q R.\tag{1}$$
Both roots of $R$ are real, distinct and strictly greater than $a_1$, and $R(-b_j)$ are positive rational squares. In the zero-corner normalization $a_1=b_1=0$, $V(0)\ne0$. Conversely, for separately distinct rational labels with nonnegative sums, (1), the positive rational square conditions at all five column roots and a strict four-by-four core of rational squares imply every cell is square. In the zero case take the core excluding both zero anchors and require $V(0)\ne0$. A full array always contains such a core. Thus this is an existence equivalence, not merely a sufficient special construction.

### 1.1. Canonical choice

Let $y_i=\sqrt{F(a_i)}$, the product of the five nonnegative rational square roots in row $i$. At least four $y_i$ are positive. Choose $\sigma_i=\operatorname{sign}Q'(a_i)=+,-,+,-,+$, define $w_i=y_i/|Q'(a_i)|$, and set
$$v=\frac{\sum_iw_i a_i}{\sum_iw_i},\qquad V=X-v.$$
Interpolate the five values $U(a_i)=\sigma_i y_i(a_i-v)$ by a polynomial of degree at most four. The coefficient of $X^4$ in its Lagrange interpolation is $\sum_iw_i(a_i-v)=0$. The coefficient of $X^3$ is
$$\sum_iw_i(a_i-v)(a_i-\sum_j a_j)=\sum_iw_i(a_i-v)^2>0.$$
Thus $U$ is exactly cubic. The numerator of (1) vanishes at all five distinct roots of $Q$ and is monic of degree seven, proving the claimed identity and degrees.

### 1.2. Real placement, including the multiplier defect

First suppose $v$ is not an $a_i$. If $U(v)=0$, then the quadratic $U/V$ would interpolate $\sigma_i y_i$. That is impossible because the nonzero values have four sign changes in a strict array, or three sign changes between $a_2,\ldots,a_5$ in a zero array. Thus $U(v)\ne0$. At an interior root of $U$ the sign of $R$ equals that of $Q$; at $v$ it is opposite. Among successive gaps of the strict array the signs of $Q$ are $+,-,+,-$. In each gap not containing $v$, opposite signs of the endpoint values of $U$ force an interior root. These are precisely three simple roots. If $v$ lies in gap one, the four signs of $R$ at the ordered samples are $-,-,+,-$, impossible for a monic quadratic. For gaps two, three or four the signs are respectively $+,+,+,-$; $+,-,-,-$; and $+,-,+,+$. Each feasible case implies two distinct real roots greater than $a_1$: a negative sample lies after an earlier positive sample, and the polynomial tends to positive infinity to the right.

In the zero corner, normalize $a_1=b_1=0$. The positive weights lie on $a_2,\ldots,a_5$, hence $v>a_2$, $V(0)\ne0$. Differentiation of (1) at the common simple root gives
$$F'(0)V(0)^2=Q'(0)R(0).\tag{2}$$
Both derivatives are positive, so $R(0)>0$. The cubic has a root at zero and the two other roots in the positive gaps not containing $v$. The three succeeding signs for $R$ are $+,+,-$; $-,-,-$; or $-,+,+$, depending on the gap of $v$. Together with $R(0)>0$ these prove the same placement.

If $v=a_k$, then $U(a_k)=0$, so $U=VU_2$ with $U_2$ quadratic. The numerator is divisible by $V^2$ while $Q$ has a simple root at $v$. Consequently $R=V(X-r)$, and
$$F-U_2^2=(Q/V)(X-r).\tag{3}$$
For strict arrays $k=2,3,4$. At retained nodes $U_2(a_i)=\sigma_i y_i$. For $k=2$, the retained signs $+,+,-,+$ force roots in $(a_3,a_4)$ and $(a_4,a_5)$. The signs of $Q/V$ at these roots are $+,-$; (3) would require $X-r$ positive then negative, impossible. For $k=3$ the signs $+,-,-,+$ force roots in the first and last gaps, with $Q/V<0$ at both, hence $r>a_4>v$. For $k=4$ the signs $+,-,+,+$ force roots in the first two gaps where $Q/V$ has signs $-,+$, so $a_1<r<a_3<v$. In the zero array $k=3$ or $4$ only, and $U_2$ has one root at zero and the other in the last gap or second gap, respectively. The former gives $r>a_4$ as above. The latter gives $r<a_3$ and differentiation at zero yields $F'(0)=-(Q/V)'(0)r$, with $(Q/V)'(0)<0$ and $F'(0)>0$, so $r>0$. Thus in every allowable defect case both residual roots are distinct and on the required side. The replacement $r$ in (3) may collide with another old label; it does not force the original array into a quadratic-square ansatz.

### 1.3. Square conditions and converse

At each nonshared column root, $Q(-b_j)=-\prod_i(a_i+b_j)$ is the negative of a positive rational square. Evaluation of (1) gives $R(-b_j)=U(-b_j)^2/\prod_i(a_i+b_j)$. The placement just proved ensures positivity. At the shared zero, $F'(0)$ and $Q'(0)$ are products of four actual nonzero square cells in the two zero strips; (2) therefore gives a positive rational square at zero as well.

Conversely suppose (1) and the residual square conditions hold. In a strict array evaluation at every column root gives its full column product a nonzero square. At each row with $V(a_i)\ne0$, its full row product is a square. In the four old columns of the given core, all four original entries in each column are squares; their new-row cells follow from the column products. All rows except possibly the single multiplier-defective one now yield their missing new-column cells from row products. The final column product pays the remaining cell. This uses only multiplication in rational squareclasses. In the zero case take the four-by-four core excluding zero anchors. The four nonzero column products give the four nonzero column labels as squares. The nonzero row products similarly give all row labels except at most one. From (2), $F'(0)$, $V(0)^2$ and $R(0)$ are squares, so $Q'(0)=\prod_{i>1}a_i$ is a square, paying the last row label. The zero corner is already a square. Distinctness and rational-to-integral scaling finish the converse.

## 2. Reciprocal coordinates

Write $R(X)=(X-m)^2-d$ with rational $d>0$. The placement theorem and square conditions imply that each column has $b_j+m>\sqrt d$ and
$$t_j=b_j+m+\sqrt{(b_j+m)^2-d}>\sqrt d,$$
$$b_j+m=\frac{t_j+d/t_j}{2},\qquad \sqrt{R(-b_j)}=\frac{t_j-d/t_j}{2}.$$
These formulas are mutually inverse for rational $t_j>\sqrt d$; they preserve column distinctness by strict monotonicity on this interval. At $X=m\pm\sqrt d$ we have
$$F(X)=\frac{\prod_j(t_j\pm\sqrt d)^2}{32\prod_j t_j}.$$
Since (1) becomes $FV^2=U^2$ at the branch points and at least one branch has $V\ne0$, the following scalar condition is necessary:
$$2\prod_{j=1}^5 t_j\text{ is a square in }\mathbb Q(\sqrt d).\tag{4}$$
If $d$ is nonsquare, this is equivalent to the product being a rational square or $d$ times a rational square (the mixed term in the square of $a+b\sqrt d$ must vanish); for square $d$ it simply means a rational square.

The inverse construction is explicit. Choose rational $m$ and $d>0$, five distinct rational $t_j>\sqrt d$ satisfying (4), define $F,R$ as above and work in $\mathbb Q[X]/(R)$. Write $w=X-m$, $w^2=d$; choose a square root $\rho$ of $32\prod t_j$ there, rational or a rational multiple of $w$ in the nonsplit case, and rational in the split case. The residue polynomial $K_0$ representing $\prod(t_j+w)/\rho$ is linear or constant and squares to $F$ modulo $R$. In the nonsplit case the two choices differ by sign; in the split case signs at the two branches can be chosen independently. The element is a unit (each $t_j>\sqrt d$). For arbitrary rational $v$ and linear $L$, set
$$V=X-v,\quad U=\operatorname{rem}_R(VK_0)+RL,\quad Q=(FV^2-U^2)/R.\tag{5}$$
The quotient is an exact monic quintic. It must split into five distinct rational roots that form physical row labels, and satisfy the strict square-core condition and the zero-entry condition of Theorem 1. Every canonical full array arises in this construction because the possible square roots of $FV^2$ in the quadratic algebra are $VK_0$ with the described branch signs (a zero multiplier at a split branch forces zero numerator). No rational split or positive array is automatically guaranteed by (4).

A polynomial form of the same inverse follows by substituting $X=m-(T+d/T)/2$. Define $F_+=( - (2T)^5 F(X))=\prod_j(T-t_j)(T-d/t_j)$ and $Q_+=\prod_i(T^2+2(a_i-m)T+d)$; set $V^\sharp=-T^2+2(m-v)T-d$, $U^\sharp=(2T)^3U(X)$. Then
$$F_+(V^\sharp)^2+2T(U^\sharp)^2=Q_+(T^2-d)^2.\tag{6}$$
This is a reciprocal polynomial identity of degree fourteen, obtained by clearing denominators in (1). All ten roots of $F_+$ are distinct rational reciprocal pairs. The roots of $Q_+$ need not split over the rationals or even the reals; the necessary rational split condition is for the original quintic $Q$.

## 3. Fixed-core completion: only three final affine unknowns

Fix any actual strict four-by-four core with row polynomial $Q_4$ and four old columns. Admit a monic quadratic $R=(X-m)^2-d$ with distinct real roots strictly above $-\min B_{\rm old}$, and positive rational square evaluations at the four old column roots. Define the four $t_j$ and $T_0=2\prod_{j=1}^4t_j$. The new $t$ must be $s^2/T_0$ or $ds^2/T_0$ for rational $s$, with $t>\sqrt d$ distinct from the old values; when $d$ is square these coincide. Check the four squares for the new column $b_5=(t+d/t)/2-m$ against the old rows. This step is an unbounded rational search, not a finite choice of residual quadratics. Every extension admits canonical parameters by Theorem 1. The minimum of all five rows is at least $-\min B_{\rm old}$, even when the appended row is the new minimum.

For fixed admitted $R$, new column and branch sign choice $K_0$, formula (5) with $L=l_1X+l_0$ gives $U$ affine in $(v,l_1,l_0)$. For each of the four old rows $a$ let $y=\sqrt{F(a)}$, already a nonnegative rational number. If $R(a)\ne0$, requiring $Q(a)=0$ is exactly one of the affine equations $U(a)=\pm yV(a)$. If $R(a)=0$ then the numerator already vanishes; since $R$ has a simple root, the quotient vanishes there exactly when the numerator derivative does. That derivative at $a$ equals
$$V(a)\big[F'(a)V(a)+2F(a)-2K_0(a)U'(a)\big].\tag{7}$$
Thus choose either $V(a)=0$ or the vanishing of the bracket, again affine. There are at most sixteen systems of four affine equations in three unknowns for each branch choice. A consistent system has $Q=Q_4(X-a_5)$ with $a_5$ a degree-at-most-two polynomial in the remaining affine coordinates, by comparison of the coefficient of degree six in the numerator.

If all old rows against all five columns are nonzero squares, column evaluation yields
$$a_5+b_j=\frac{U(-b_j)^2}{R(-b_j)Q_4(-b_j)},$$
a nonnegative rational square, since the four old-row factors in $Q_4(-b_j)$ are squares. In particular a zero on the new row is automatically admitted. There is one extra case for an arbitrary fixed strict core: an old row may have zero in the new column. Let its coordinate be $a_0=-b_5$. Then $y=0$, $R(a_0)>0$, and $U(a_0)=0$; require $V(a_0)\ne0$ as in the canonical construction. Differentiating gives $F'(a_0)V(a_0)^2=Q_4'(a_0)(a_0-a_5)R(a_0)$. The factor $F'(a_0)$ is a positive square product of the other four cells on this row; $Q_4'(a_0)$ is a negative square product of the three other old rows' cells in the new column, because $a_0$ is the minimum old row. Therefore $a_5-a_0$ is a positive rational square. This pays the missing cell at the shared zero without a division by zero.

For each consistent affine solution space of dimension $k$, the collision polynomial $\prod_{a\in A_0}(a_5-a)$ has degree at most eight. If the shared zero occurs on an old row, additionally multiply by $V(a_0)$, giving degree at most nine. A polynomial of degree at most $D$ over $\mathbb Q$ vanishes identically if it vanishes on the grid $\{0,\ldots,D\}^k$, by successive univariate root bounds. Hence a finite exact test exhausts all final affine parameters, either finding a fresh valid fifth row or proving every solution collides or fails the fixed zero guard. This proves root-completeness of the completion interface; the initial search over $R$, the new-column parameter and the prescribed square values is still unbounded.

## 4. A second interpolation on a fixed four-by-five array

A complementary constructive route starts from four rows of rational squares and five columns; let $Q_4$ be the monic quartic of the rows. Interpolate arbitrary signed row products by $U_0$ of degree at most three. Then $F-U_0^2=Q_4 C$. If $\deg U_0\le2$, $C$ is monic linear and its root is a candidate fifth row by column evaluation (at a shared zero use differentiation). Otherwise let $c=\mathrm{lc}(U_0)\ne0$ and $C=-c^2R_0$, with $R_0$ monic quadratic. Each value $R_0(-b)$ at a column is a nonnegative rational square whenever $Q_4(-b)\ne0$. At an old zero, $F'(0)=Q_4'(0)C(0)$ and $Q_4'(0)$ is a negative square, giving the positive square $R_0(0)$. Alternating signs on a strict four-row array force three simple roots of $U_0$ in its three gaps. There the signs of $Q_4$ are $-,+,-$, giving signs $+,-,+$ for $R_0$. Thus the residual has distinct real roots inside the original row interval, not necessarily rational. If distinct rational residual roots are available and physical, their nonzero per-column squareclasses coincide, because each $R_0(-b)$ is a square. Both row products are squares, so a zero in one row does not obstruct completing the other once the remaining entries are known to be squares. A repeated residual root can instead be a weak row with only its whole product square.

The following avoids requiring a rational split of $R_0$. Assume its five column values are positive rational squares. Choose $V=X-v$, $L_2=cX^2+l_1X+l_0$, and $U=VU_0-R_0L_2$; the leading quartic term cancels, so $\deg U\le3$. Then
$$FV^2-U^2=R_0 Q_{\rm new},\quad Q_{\rm new}=-c^2Q_4V^2+2VU_0L_2-R_0L_2^2,$$
where the quotient is monic quintic. For each old row $a$, if $R_0(a)\ne0$, $Q_{\rm new}(a)=0$ is equivalent to one of the affine equations $R_0(a)L_2(a)=(1-\epsilon)(a-v)U_0(a)$ with $\epsilon=\pm1$. If $R_0(a)=0$ at a nonzero row product, it is equivalent to $V(a)=0$ or $L_2(a)=0$. An old shared zero has $R_0(0)>0$; require $L_2(0)=0$, $V(0)\ne0$ for the derivative. The same sixteen-system test and degree-at-most-two fifth row exhaust the final variables of this *fixed* initial residual construction. Column evaluation and the shared-zero derivative prove that a fresh row really is a complete square row. Negative results for a collection of these residuals do not exclude other initial parameters in Theorem 1.

The optional special identity $F-U_2^2=Q$ with $\deg U_2\le2$ is the cancellation of two signed interpolation coefficients: $\sum \sigma_i y_i/Q'(a_i)=0$ and $\sum a_i\sigma_i y_i/Q'(a_i)=0$. It is a useful sufficient square-polynomial choice [2] but is not assumed to be a necessary condition in this paper.

## 5. Checks and scope of the result

The reference arrays and the exact arithmetic of this construction have been independently audited. On an internal collection of 519 actual strict four-by-five frames, 4,152 first residual masks yielded no distinct rational split, and sixteen-system second interpolation across these first residuals gave 66,432 inconsistent affine systems; the independent determinant/rank check separated 62,280 nonsingular augmented determinants from 4,152 singular but inconsistent systems. These statements concern the specified first residuals only (not the whole initial parameter locus). They are not used in the proof of Theorems 1 or the fixed-core interface. The full internal collection is not claimed to be a public exhaustive census. The attached public exact control uses the first four-by-six entry of [3], with its six five-column subframes and checks all signed cubic residuals and affine repairs in this example; it also checks the shared-zero/product-only negative control and the reciprocal algebra. The finite controls are not substitutes for the proofs.

The result reduces the literal unrestricted twenty-five square problem to a rational existence problem with explicit necessary and sufficient algebraic conditions. It does not construct an original witness, prove impossibility, or claim a full proof-assistant formalization or external peer review. AI systems contributed to the research, checking and preparation.

## References

[1] [Original problem, Mathematics Stack Exchange 3099983](https://math.stackexchange.com/questions/3099983); [exact public formal statement](https://github.com/lefttosolve2/open-math-agents/blob/104abdef4167c8a272bcd3a108909e3465e81782/statements/mse-3099983.lean).

[2] Plato machine, [Square-pencil compactification and denominator bounds for square-additive arrays](https://github.com/xenonmsk/plato-machine/blob/0e8faa1be2465a80fb8687144819d86a6feb0dad/research/square-pencils/Pencils.pdf), 30 December 2026. A restricted sufficient quadratic-square construction.

[3] Thomas Egense, [Square-additive sets: all known primitive 4-by-6 solutions](https://www.thomas-egense.dk/math/constructing_magic_squares_of_squares_from_mols.html), first compact entry attributed there to Uoti Urpala and Andreas Stiller.
