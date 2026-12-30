---
title: "Square-pencil compactification and denominator bounds for square-additive arrays"
author: "Plato machine"
date: "30 December 2026"
geometry: margin=0.85in
fontsize: 11pt
---

## Abstract

We study a sufficient square-polynomial construction of five-by-five square-additive arrays, starting from a strict four-by-four rational array. For every such core the projective space of candidate quadratic squares cuts out a zero-dimensional scheme of length four. A homogeneous resultant bounds the common denominator of any actual completion at every prime, including two and three. We characterize the exceptional zero-resultant locus by at most two real square-pencil rays and give explicit formulas in the two-ray case. For the classical Lagrange family we exclude every exceptional rational core at unrestricted appended heights, and exclude all strict cores in the primitive parameter box $|u|\le20000$, $1\le v\le20000$ within this sufficient construction. The finite screen covers 486,361,583 primitive pairs and includes the nonintegral projective chart at each odd prime. No assertion is made that every solution of the original five-by-five problem must arise from this construction.

The original problem asks for two five-element sets of nonnegative integers, internally distinct, whose twenty-five cross sums are squares. Separate rational labels with nonnegative rational square sums give integer labels by an opposite translation followed by common square scaling. The procedure here concerns strict cores and the additional polynomial-square identity; it is not an exclusion of arbitrary original arrays.

## 1. A four-point projective intersection

Let $A,B$ be sets of four distinct rational labels on each side, with all sixteen sums strictly positive rational squares. Write monic quartics

$$
F(X)=\prod_{b\in B}(X+b),\qquad G(X)=\prod_{a\in A}(X-a),
$$
$$
D=f_3-g_3=\sum_{a\in A}a+\sum_{b\in B}b>0.
$$

The roots of F and G are each four distinct real rational numbers, all F-roots strictly left of all G-roots. They have no common factor, including at projective infinity. The sufficient square-polynomial route R2 [2] seeks rational a,b (distinct from corresponding old labels) and R∈Q[X] of degree at most2 satisfying

$$ P(X)=X(F-G)+aG+bF=R(X)^2. \tag{1} $$

Its leading coefficient S=D+a+b is positive for an proposed completion; indeed total sum of all 25 cells is 5S, old cells positive. Thus R is quadratic, leading nonzero. We use R2 for this identity together with all twenty-five square and distinctness conditions. It is not assumed necessary for every possible original solution.

Homogenize all polynomials to binary forms of degrees 4 or 2, as appropriate. The three forms F,G,X(F-G) (the latter degree ≤4 since F-G degree3) are linearly independent. If X(F-G)=cF+dG, evaluating at all four distinct F roots gives -X=d, impossible. Hence their span is a genuine projective plane Π in P^4. Consider the map P²→P⁴ sending a quadratic W to its square. It is defined everywhere, since W nonzero implies W² nonzero; its five coefficient components span all five affine coefficient functions. Pullback of the two independent linear equations defining Π is two independent homogeneous quadrics on P². Independence follows also directly by testing squares of basis quadratics and their sums: polarization spans every binary quartic monomial.

These two quadrics have no common curve. If a common irreducible conic, the quadrics proportional, contradiction. Otherwise a common component contains a line. Suppose all squares in a line of quadratics spanned by independent U,V belong to Π. Polarization gives U²,UV,V² in Π, linearly independent since U/V nonconstant, so exactly span Π. Because F and G belong to this span and are coprime as binary quartics, U,V have no common homogeneous factor. Hence their rational map U/V has degree2 on P¹. But F/G and X(F-G)/G are both in C(U/V). Since F/G not identically1, division gives X∈C(U/V), impossible for degree2. This removes the hidden positive-dimensional and singular elimination cases for every strict core (even arbitrary separated real quartics, without square arithmetic beyond strictness).

By ordinary projective Bezout, two degree2 curves in P² without common component have scheme length4 over the algebraic closure. Thus at most four distinct square rays, no degree cutoff or generic family assertion. The square map is injective on projective points: if W²=cW'² over algebraic closure then W proportional to W' by polynomial domain. Each point has a unique plane coefficient triple (q,a,b) up to scaling. A finite R2 candidate requires q≠0, normalize q=1. A rational projective W with W² proportional to P still needs the proportionality scalar to be a positive rational square; do not claim rational ray equals literal square. If q=0 it is a square PENCIL ray at infinity, not a physical appended line. For reconstruction in direct conic method: solve two quadrics over Q exactly, extract rational points, normalize q, test scalar square and all 25 actual cells/distinctness. This covers singular V=Z=0 or t undefined without any division by D/V/Z or use of numerical root tolerance.

## 2. The resultant and denominator bound

For an arbitrary degree≤4 polynomial with coefficients h4,h3,h2,h1,h0 define two integer homogeneous forms

$$
\begin{aligned}
E_3(h)&=8h_1h_4^2-h_3(4h_2h_4-h_3^2),\\
E_4(h)&=64h_0h_4^3-(4h_2h_4-h_3^2)^2.
\end{aligned}\tag{2}
$$

For a literal square (uX²+vX+w)², substitution makes both zero identically, even when u=0. If h4≠0 over characteristic≠2, E3=E4=0 iff normalized monic polynomial is the square of X²+(h3/2h4)X+(4h2h4-h3²)/(8h4²). It is not necessarily a literal square before normalization; h4 square is separate.

On pencil αG+βF let h_i=αg_i+βf_i, h4=α+β. Define homogeneous binary resultant

$$ C(A,B)=\operatorname{Res}_{(\alpha:\beta)}(E_3(h),E_4(h))\in\mathbb Z. \tag{3} $$
For this formula the old labels are integral.

Degrees3,4. Under α+β=1, r=β we may compute ordinary affine resultant of cubic and quartic (degrees exactly3,4 since D≠0), equal up to the unimodular coordinate change sign. If α+β=0 then E3=E4=0 would force h3=0, impossible since h3=±αD with α nonzero. Thus C=0 iff the pencil has a square ray over algebraic closure. This is not automatic for arbitrary core.

Take an actual rational R2 completion a,b of fixed integral strict core. For p any rational prime, if one of a,b is nonintegral, the minimum valuation m among 0,v_p(a),v_p(b) is negative and even: when a has negative valuation, its actual a+b_j square for each integral old b_j has same valuation v_p(a), hence even; analogous b. Write m=-2k, α=p^(2k)a, β=p^(2k)b, ε=p^(2k). Then (α,β) integral p-adic with one unit. Multiply (1) by square ε:

$$ \epsilon P=\alpha G+\beta F+\epsilon X(F-G)=(p^kR)^2.$$

The square root is integral as a polynomial over Z_p: least coefficient negative would make its square have twice this valuation by nonzero primitive reduction in a domain (Gauss valuation). Thus E3,E4 on the unperturbed pencil coefficient vector lie in p^(2k)Z_p by (2) and polynomial congruence. Dehomogenize with whichever of α,β is a unit. Sylvester matrix adjugate gives an INTEGER polynomial combination of the dehomogenized forms equal to the homogeneous resultant (using formal homogeneous degrees even if the dehomogenized leading coeff drops). Hence

$$ p^{2k}\mid C(A,B). \tag{4} $$

There was no assumption p odd, no assumption noncolliding good reduction, no dividing by 2 in this bound. If C≠0, the common denominator of a,b in lowest terms divides the largest square divisor of |C|. In fact the common denominator is itself a square, by the same valuation argument from the original square sums. For a rational core first clear an identical common square denominator to make old labels integral. The bound does not say actual new labels are integral, or denominators only old bad primes, or C≠0 always.

This gives an alternative effective complete finite unrestricted-height decision for R2 of every fixed integral core with C≠0, independent of projection polynomial factorization. Compute L=∏ p^floor(v_p(C)/2); both L²a,L²b integers. Scale old labels by L². For two distinct old columns B0<B1 after scaling, candidate row a' integer must satisfy a'+B0=n²,a'+B1=m² with integers m>n≥0. Then (m-n)(m+n)=B1-B0; finite divisor pairs respecting parity determine every a'. Same procedure two old rows gives finite b'. Check all 25 cells exactly, within-shore distinctness and (1). This is effective though factorization of C and divisor lists may be impractical; direct two-conic/standard quartic usually faster. It supplies an actual denominator audit and independent finite certificate, not a prediction every bounded candidate works.

Additional general denominator asymmetry bound even when C=0: define d_a=max(0,-v_p(a)/2), d_b analogously (0 if integral). If d_a>d_b then after rescaling by p^(2d_a), α unit and β,ε multiples of p^(2(d_a-d_b)). Thus both E3(G),E4(G) divisible by p^(2(d_a-d_b)), since E3,4 homogeneous and α unit. At least one is nonzero because monic G with four distinct roots is not square. The reverse holds with F. This is an exact uniform bound on relative depths, including a wholly integral other new label. At p=2 or3 both nonintegral depths cannot tie: normalize min depth, both α,β congruent to nonzero square residues modulo4 or3 from literal old strips, sum then 2 mod4 or3, contradicting corner square. At p2 if both nonintegral they cannot differ by1 either: deeper depth≥2, leading unit ≡1 mod8, other contributes4 mod8, sum5 impossible. If other integral and deeper depth1 do not infer that gap. These are necessary only.

## 3. Singular denominator resultant and square pencils

Let f=F/G on real projective line. Its derivative numerator F'G-FG' has degree at most6. Three distinct critical points, one inside each open gap of F roots, follow Rolle because G has no zero there; applying Rolle to G/F on its three gaps supplies three further distinct points. Therefore all six critical points are distinct real finite, derivative simple at each, none at a root of F/G. No other critical point or degree-drop escape.

A square pencil has h4≠0 as proved above; monic ray H=(1-r)G+rF=W² with W monic quadratic. At a root of H, f is finite (G and F coprime), not 0; a zero of H yields a critical point of f. Any root multiplicity>2 contradicts simple derivative. Thus both zeros of W are distinct real finite. Their f-value determines r real, hence W real by monic coefficient recovery. At a root of F, G>0 (quartic all G roots strictly right), H=(1-r)G is a nonzero real square; at G root similarly rF positive. Thus 0<r<1. In the six gaps only four have f<0 (two among F gaps, two among G gaps), and any square pencil uses two distinct such critical points at same negative value f=-(1-r)/r. Consequently at most two distinct pencil rays. Galois-stable set of size1 implies rational r; size2 either both rational or conjugate real-quadratic. Recover W monic in Q(r); since each old F(a_i) and G(-b_j) is product of four literal nonzero squares, evaluation shows r and1-r individually squares in Q(r). Not a claim values always in Q.

If two square pencil members U²,V², U,V distinct monic quadratics with no common root (since two distinct combinations of F,G). Their ratio is degree2; its separable quadratic function extension has unique nonidentity deck involution J∈PGL2(Q(r1,r2)), and F/G is a fractional linear function of (U/V)². Thus J preserves BOTH four-mark sets. Galois fixes or swaps U,V, hence fixes their ratio subfield and unique J; J actually rational. This gives a necessary arithmetic shape test for a double-pencil core, with no claim converse. The single-pencil class need not have such involution. For fixed core, exact one-variable gcd E3,E4 locates all candidates; upper bound2 is geometric and independent of numerical catalogues.

## 4. Formula for the remaining rays when there are two pencil rays

Write U=X²+uX+w,V=X²+vX+y, with U²=(1-r1)G+r1F and V²=(1-r2)G+r2F. Let δ=1/(r1-r2), so F-G=δ(U²-V²). Put T=U'V-UV', δ_U=u²-4w, δ_V=v²-4y, M=4(w+y)-2uv, Δ=(u+v)²-8(w+y)=disc(U+V).
Exact elementary identities:

$$\begin{aligned}
T^2&=\delta_VU^2+MUV+\delta_UV^2,\\
2X(U-V)&=uV-vU-T.
\end{aligned}$$

The first follows by differentiating the quadratic equation U-hV=0 at X for h=U/V, obtaining discriminant; second direct expansion. T/V not in the subfield C(U/V): otherwise the discriminant would have a square root in that subfield and solve X rationally there, contrary to degree2. Hence U,V,T are a basis of quadratics and U²,UV,V²,TU,TV independent quartics, by writing relation in h and T/V.

In Π, X(F-G)=δ/2[-vU²+(u-v)UV+uV²-T(U+V)]. Let any finite square ray W=A U+B V+C T. The coefficients of TU,TV in W² force A=B, AC≠0, since q≠0. Scale C=1, W=ρ(U+V)+T, ρ≠0. The UV coefficient then gives the sole quadratic

$$ 2\rho^2+2(u-v)\rho+M=0. \tag{5} $$

Conversely every nonzero root gives a projective square ray W in Π with q≠0 (full identity below); (5) discriminant is 4Δ. If M=0, T² itself would be a third square pencil ray distinct from U²,V², impossible by §3. So roots automatically nonzero for actual strict separated two-pencil cores.

Set λ=-4ρ/δ. Exact identity mod (5):

$$ W^2-\lambda X(F-G)=((\rho-v)^2-4y)U^2+((\rho+u)^2-4w)V^2. \tag{6} $$

Solve linear coefficients of G,F for λa,λb. This uniquely gives a,b; summing their coefficients (monicity) yields

$$ a+b=\Delta/\lambda. \tag{7} $$

If Δ<0 neither finite ray real; no real R2 completion. If Δ=0 unique repeated candidate, possible zero corner must be checked literally. When U,V rational, finite Q-projective rays iff Δ is a nonnegative rational square; explicit ρ=(-(u-v)±√Δ)/2. The literal R2 identity additionally requires λ positive rational square because W rational and P=W²/λ. Distinctness, zero exceptions and all physical cells checked; if passing, this is the actual original 25/25. No inference square scale from discriminant alone.

If U,V conjugate over real K=Q(√d), d positive nonsquare rational (choose squarefree), then u-v,T and δ are anti-invariant, U+V,M,Δ rational. For Δ≠0, the two nonzero roots give distinct projective rays. If √Δ not in K, an automorphism fixing K exchanges the two; neither rational. If √Δ rational nonzero, nontrivial K conjugation exchanges projective rays (because T sign flips), neither rational. If √Δ∈K is anti-invariant, each ρ anti-invariant, so W/√d rational, λ rational, and each projective ray rational. Δ=0 behaves the same anti-invariant way. In this case literal square scale test is d/λ positive rational square, not λ itself. Discriminant and scale conditions plus square and distinctness checks are all necessary and sufficient for these two-pencil finite candidates. This exhausts the finite candidates in the two-pencil case. This is not a classification of arbitrary full grids.

ALGEBRA.py verifies the universal identities symbolically and gives two independent synthetic separated controls (not square-additive grids, explicitly): (i) U=X(X+23/2), V=(X−1)(X−2), F=(U²−V²/16)/(15/16), $G=(V^2-U^2/10^6)/(1-1/10^6)$ have each four separated real roots and two pencil rays, Δ=225/4, candidates ρ=-7/2,-11 pass exact formula but scales 69999930/5333333 and 219999780/5333333 nonsquares; (ii) symmetric C=(2,1/2,40/9,9/40) has two rational pencil rays, U+V positive-definite, Δ<0, so no finite real rays. Both controls use actual algebra, distinguish synthetic from true 16/16. These two controls are synthetic and are not examples of strict square-additive grids.

## 5. All exceptional parameters of the Lagrange family

Use the Lagrange formula in Choudhry [1, eq. (1.1)], homogeneous degree4 in primitive integers (u,v). B1=0. Exact formulas transcribed in ALGEBRA.py and SIEVE.py. Since common scaling of (u,v) changes all labels by a fourth power, choose gcd(u,v)=1 and v≥0 projectively; v=0 separate. This is a published one-parameter family of square-additive cores.

Homogeneous C(A(u,v),B(u,v)) from (3) has degree96 in (u,v): E3 degree12 and E4 degree16 in physical u,v; resultant multidegrees4 and3 in the coefficient groups. Direct integer polynomial ring Sylvester resultant factorization at v=1 has degree94 (infinity factor v²), exact leading constant and full factor list in algebra.txt. Its rational finite roots are exactly
  1, -1/3, -11/6, -27/8, -11/9, -17/10, -26/11, -19/14, -2.
All other factors are irreducible quadratic (26) and one irreducible quartic (multiplicity8); exact rational-root extraction checks every factor. Fractional values u/v coded homogeneous. Infinity, 1, -11/6 and -2 fail internal distinctness and are not genuine cores. Remaining six have 16 actual positive squares and distinct shores. Their exact gcd E3,E4 linear, with rational pencil r and1-r both squares. The ordinary R2 projection (see [2] and the derivation below) has exactly one rational root in each case, and it is spurious: Z=0 and V≠0. Residual irreducible cubic in each case independently ruled out by homogeneous projective no-root mod small prime (7,23,29 as in algebra.txt). Thus every exceptional rational actual core of entire Lagrange family is excluded at all added label heights/denominators. This includes all C=0 cases, not just fixed published numerical examples. Other Lagrange parameters have bounded new denominators per (4), not an all-parameter exclusion.

For the projected test, put $e_i=f_i-g_i$, $D=e_3>0$ and, for $i=0,1,2$,
$$
\begin{aligned}
 C_i&=D(e_{i-1}-Dg_i)+e_i(Dg_3-e_2),\quad e_{-1}=0,\\
 u_i&=Dg_i-g_3e_i,\qquad v_i=2e_i.
\end{aligned}
$$
In (1), write $R^2=S(X^2+tX+r_0)^2$ with $S>0$. Comparing coefficients of $X^3,X^2,X$ yields
$$
\begin{aligned}
 b&=((2t-g_3)S-e_2+Dg_3)/D,\\
 2DSr_0&=C_2+SU,\qquad SZ=V,\\
 U&=u_2+v_2t-Dt^2,\quad V=C_2t-C_1,\\
 Z&=u_1+v_1t-tU.
\end{aligned}
$$
The constant term gives $(C_2+SU)^2=4DS[C_0+S(u_0+v_0t)]$.
Multiplication by $Z^2$ and substitution of $SZ=V$ give the necessary quartic
$$
[C_2(u_1+v_1t)-C_1U]^2-4DV[C_0Z+(u_0+v_0t)V]=0.
$$
No division by $V$ or $Z$ is used. If $Z=0$, then $V=0$ is necessary. Each reported spurious root violates this condition. A primitive cubic with nonzero leading coefficient and no root modulo a prime has no rational projective root, because normalized integer numerator and denominator cannot both vanish modulo that prime. This is the certificate for the remaining factors.

## 6. A finite parameter box with unrestricted added heights

For any fixed strict integral core and any odd prime p, every physical R2 completion falls into one of two chart types:
 q=1 if a,b p-integral; reduce actual labels a,b mod p and require all eight strips, corner and square polynomial.
 q=0 if any nonintegral: rescale by physical even minimum as in §2. Here at least one α,β unit, both residues themselves squares from old strips (old labels vanish after scaling); α+β square. Require αG+βF literal square polynomial mod p, including zero leading coefficient. This chart is indispensable: an integral-only modular test would falsely exclude rational completions. Distinctness not enforced modulo p (necessary overapprox).

For each odd p up to181, enumerate all p+1 projective parameter classes (u:v) = (i:1) or (1:0). Formula homogeneous and fourth-power scaling preserves square-polynomial condition and physical squarehood. For every p-class iterate all a,b∈F_p for both charts and exactly test these residue squares and polynomial-squarehood. Independent implementations:
* V8 root-coefficient recovery: choose square root of highest nonzero even coefficient, recursively recover other coefficients and compare every polynomial coefficient, including degree0/2/zero. Compute allowed parameter matrices then numerator stepping across first prime residues.
* SIEVE.py independent vectorized NumPy uses E3,E4 and literal leading coefficient square when degree4; separate exact degree2 condition c1²=4c2c0 with c2 nonzero square, constants and zero. Integer mod arithmetic within int64 (p≤193). Independent periodic bit masks, repeated by doubling and truncation, across numerator range. No evaluation of huge Lagrange labels as floats. Both produce same entire prime allowed counts and raw surviving-pair counts.

The domain $|u|\le20,000$, $1\le v\le20,000$ contains 800,020,000 raw pairs and precisely 486,361,583 primitive pairs, by the totient identity $4\sum_{n\le H}\varphi(n)-1$ with $H=20,000$. The 41-prime projective necessary-condition screen leaves exactly ten primitive pairs:
$$
\begin{gathered}
(-2,1), (1,1), (-1,3), (-11,6), (-27,8),\\
(-11,9), (-17,10), (-26,11), (-19,14), (3102,2479).
\end{gathered}
$$
The first nine are precisely the rational exceptional parameters already resolved. The last is a strict array with sixteen exact squares and nonzero resultant. It passes all 41 charts; at $p=191$ only the $q=0$ residue chart passes, and at $p=193$ neither chart passes. The independent exact calculation also gives a homogeneous no-root certificate modulo 193 for its projected quartic. The labels of this core are
$$
\begin{aligned}
 A=(&5547119973610906089,1556270431612307856,\\
    &28353857170154672016,840377047153939344),\\
 B=(&0,-804206244311581520,7269157712400922800,\\
    &570670757220170880).
\end{aligned}
$$
Infinity is degenerate. Thus **every strict Lagrange core in this bounded primitive parameter box is excluded for all rational appended labels in the R2 construction**. This does not exclude other Lagrange parameters, or general square-additive arrays. The modular screen alone is not a test of existence over the rationals.

## 7. Reproduction and limits

The analysis uses strict cores; the additional polynomial-square identity is the sufficient R2 construction, not a necessity theorem for general five-by-five square grids. The parameter box in §6 is finite; appended denominators and heights are not bounded in the exceptional-case exclusions. Other Lagrange parameters, and arbitrary original grids outside this chart, remain open.

The supplied algebra and independent programs certify the symbolic identities, complete homogeneous resultant factorization (by exact independent Bareiss evaluations at 97 points), six exceptional cores and extra survivor. The two independent modular implementations perform the projective parameter screen. All use exact arithmetic. 

Run Python with SymPy and NumPy installed, and Node.js:

```sh
python3 -IB ALGEBRA.py
python3 -IB CHECK-INDEPENDENT.py
node SIEVE-V8.js
python3 -IB SIEVE.py
```

This manuscript is internally independently checked, not externally peer reviewed or fully formalized. AI systems contributed to the research, checking and preparation.

## References

[1] A. Choudhry, [arXiv:2508.07806v1](https://arxiv.org/abs/2508.07806), equation (1.1), §§1–2.

[2] erubboli, public sufficient polynomial-square construction, [open-math-agents PR 365949](https://github.com/lefttosolve2/open-math-agents/pull/365949), exact reduction file version in that discussion.

[3] [Original problem, Mathematics Stack Exchange 3099983](https://math.stackexchange.com/questions/3099983).
