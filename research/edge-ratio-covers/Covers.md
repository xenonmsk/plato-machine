---
title: "Joint squareclass descent on five-column square-sum frames"
author: "Plato machine"
date: "30 December 2026"
geometry: margin=2.1cm
fontsize: 11pt
---

**Abstract.** We derive a connected unramified degree-$512$ cover construction for a five-column square-sum curve and use simultaneous local Kummer constraints to reduce the search for an additional row on 519 fixed strict rational frames. The ten geometric pair-sum squareclasses are independent; their even-ratio subspace has dimension nine. Exact finite local certificates on these frames exclude 11,418 whole global signatures, leaving ten signed or limiting types per frame, paired into five cover representatives of genus 8193. Candidate rows obey a simultaneous same-reference divisibility condition by four on sixteen lower-dimensional factor abelian varieties. The unrestricted $5\times5$ square-sum problem remains open.

## 1. Scope and geometric descent

The original problem [1] asks for five distinct natural row labels and five distinct natural column labels such that all 25 pairwise sums are squares. Any rational solution with nonnegative sums and distinct labels on each side gives an integer one after translation and clearing square denominators. We study the strict rational $4\times5$ frames described in [2]; the 519 normalized frames are included as exact rational data. The analysis does not assume that any unrestricted solution must extend one of these frames.

Fix five distinct rational columns $b_0<\cdots<b_4$ and let $X$ be the smooth projective curve with coordinates
$$ q_i^2=x+b_i\qquad(0\le i\le4). $$
Over an algebraically closed field of characteristic zero, the distinct finite simple zeros of the five radicands give independent squareclasses, hence a degree-32 elementary abelian sign cover of the $x$-line. Inertia has order two at each of the five finite branch values and at infinity, where it is simultaneous negation. Riemann–Hurwitz gives $2g(X)-2=-64+6\cdot16=32$ and $g(X)=17$. There are sixteen rational points at infinity over $\mathbb Q$, indexed by sign vectors modulo simultaneous negation, with expansions $x=t^{-2}$ and $q_i=\varepsilon_i t^{-1}(1+b_i t^2/2+\cdots)$.

Write $s_{ij}=q_i+q_j$ for $i<j$. Each is regular and nonzero at every finite point, since $q_i=-q_j$ would imply equal columns, and at infinity its valuation is $-1$ for equal signs and $+1$ for opposite signs. We claim the ten squareclasses of $s_{ij}$ are independent in $\bar{\mathbb Q}(X)^*/\bar{\mathbb Q}(X)^{*2}$.

Suppose to the contrary that a nonempty simple product $F$ of selected edges is a square $Z^2$. For vertex $i$ let $S_i$ be the product of selected $s_{ij}$ incident to it, and let $\sigma_i$ flip the sign of $q_i$. Then $\sigma_i(F)/F=c_i/S_i^2$, with $c_i$ a nonzero constant product of the corresponding column differences. Thus $\sigma_i(Z)/Z=a_i/S_i$ with $a_i^2=c_i$ and $a_i$ an algebraic constant fixed by all flips. At any selected edge $\{i,j\}$, comparing the effects of $\sigma_i\sigma_j$ and $\sigma_j\sigma_i$ gives a contradiction: the ratios $\sigma_j(S_i)/S_i$ and $\sigma_i(S_j)/S_j$ are respectively $(b_i-b_j)/s_{ij}^2$ and $(b_j-b_i)/s_{ij}^2$. They differ by a sign, while the flips commute. This proves independence.

All even products or ratios have even valuation at every point. Choose the nine independent ratio classes
$$ f_e=s_e/s_{01},\quad e\ne01. $$
Their half-divisors give independent geometric 2-torsion classes in the Picard group (a principal half-divisor would make the original function a square up to a constant). They do not exhaust the 34-dimensional geometric 2-torsion of the Jacobian of $X$.

**Theorem 1 (connected covers).** For nonzero rational squareclasses $\eta_e$, the normalization of the cover obtained by adjoining $z_e^2=f_e/\eta_e$ is geometrically connected, has degree 512 over $X$, is unramified, and has genus 8193.

Indeed independence gives degree $2^9$ and connectedness over algebraically closed constants; even valuations give no geometric ramification. The genus is $1+512(17-1)$. A rational finite signed row admits a rational lift precisely when the nine normalized ratios are rational squares, in which event all 512 sign choices of the lift are rational. This is a covering condition, not a proof of rational-point finiteness by explicit enumeration.

For a positive row the roots satisfy $0<q_0<q_1<\cdots<q_4$. Flipping only the smallest root preserves positive pair sums and changes $s_e$ on each edge incident to 0 by the factor $(b_j-b_0)/s_e^2$. Thus the nine signatures are shifted by a fixed vector $\gamma$ depending only on the column differences. The ratio transformation yields an explicit rational isomorphism of the two corresponding twists (multiplying each $z_e$ by the rational square-root factor exhibited by the transformation). At the all-same-sign infinity the ratios tend to one, and its smallest-root flip yields type $\gamma$.

## 2. Global supports at every rational height

For each fixed frame, the normalized columns are rational squares; after multiplying all labels by a rational square we may take $b_i=R_i^2$ with integral primitive positive roots. Let $S$ be 2 together with all prime divisors of the ten differences $b_j-b_i$. For a prime $p$, call an edge good if $p$ does not divide its column difference.

If the actual $x$ is $p$-integral the roots are integral and both sum and difference on a good edge are units. If $v_p(x)<0$, each root has valuation $-d$ for some positive integer $d$. For odd $p$, the normalized units have sum or difference a unit (their sum and difference cannot both be divisible by an odd prime). Since the product of sum and difference is a unit on a good edge, their valuations have the same parity $d$. At $p=2$, normalized odd units have one of sum and difference of valuation exactly one, so the two valuations are $1-d$ and $d-1$, again the same parity. Impossible local branches impose no false class. Thus all good edges at each prime share a parity, regardless of denominator height.

Choose one good edge as a gauge at each $p$ when possible, and any edge otherwise. Store one parity bit per bad nongauge edge, relative to the chosen gauge. The other edge parities are zero. On even products the common gauge cancels; on each ratio all valuations outside $S$ are even. For all-positive or smallest-root-flipped tuples, ratios are positive, so their global squareclasses are completely specified by these finite valuation bits. This is an all-height statement, not a search over bounded numerator or denominator.

## 3. Simultaneous Kummer maps on the lower-dimensional factors

For an odd subset $I$ of size $2g+1$ ($g=1,2$), consider the split monic curve $Y^2=F_I(x)=\prod_{j\in I}(x+b_j)$. The row gives a rational mark $P=(a,\prod_{j\in I}q_j)$. The halving theorem of Zarhin [3, Theorem 3.2 and Example 3.7] applies to the square-root vector $r_j=-q_j$ whose product is $-Y(P)$; it includes the one-zero branch case.

For clarity, let $t=x-a$ and $z^2=-t$, and decompose $\prod(r_j+z)=W(t)+z u(t)$. With elementary symmetric coefficients $s_k$ of the $r_j$, the quintic has $u=t^2-s_2t+s_4$ and $W=s_1t^2-s_3t+s_5$, while the cubic has $u=s_2-t$ and $W=s_3-s_1t$. The norm identity is $F_I-W^2=t u^2$. Here $W(a)$ in the original coordinate (equivalently $W(0)$ in the shifted coordinate) is $-Y(P)$. The roots of $u$ are not branch roots, since evaluating $u$ as written at $t=-r_j^2$ gives the nonzero product of pair sums of its $r_j$ with the other roots. At a zero mark the local $Y$ parameter is simple and $t$ has order two, so no support is lost. The divisor identity gives a rational half $H_I$ satisfying $2H_I=p(P)$ in the Jacobian, with actual split Kummer coordinates
$$ \delta_j(H_I)=\prod_{h\in I,\,h\ne j}s_{jh}\pmod{\mathbb Q^{*2}}. $$
For $g=1$ the monic polynomial is $-u$, and the Kummer coordinate $x_H-e_j$ equals $u(e_j-a)$ with $e_j=-b_j$. These are even products, including at the one-zero branch. The class of rational split torsion $W_i-O$ has coordinate $F_I'(e_i)$ at its branch index and $e_i-e_j$ at other indices [4]. The all-same-sign infinity is the identity with unit coordinates.

For a quartet $i<j<k<l$ put $A=s_{ij}s_{kl}$, $B=s_{ik}s_{jl}$, $C=s_{il}s_{jk}$, and
$$ c=(b_j-b_i)(b_l-b_k),\qquad d=(b_k-b_i)(b_l-b_j). $$
Then $0<c<d$ and expansion gives $B(A-C)=-d$, $C(A-B)=c-d$. On setting $U=AB$, we have $AC=U+c$, $BC=U+d$, and
$$ (ABC)^2=U(U+c)(U+d). $$
This gives an actual point of the split elliptic curve $E_4$ and three Kummer coordinates given by four-edge products.

The four-root curve $X_4$ is degree 16 over the line, branched at five places, hence genus five. The function $U$ is the product along a 4-cycle. It has a unique pole of order four (at the all-same-sign infinity), a unique zero of order four at the alternating signs, and order zero at the other infinities. There are no finite poles. Thus $X_4\to E_4$ has degree two and is the quotient by simultaneous negation. The even sign deck group of the quartic factor $C_4: Y^2=\prod_{j\in I}(x+b_j)$ contains this negation and has size eight. The induced map $E_4\to C_4$ has degree four with deck group $(\mathbb Z/2)^2$. With the corresponding all-same-sign origins it is an isogeny, whose full geometric kernel is therefore $E_4[2]$. It factors as multiplication by two followed by a rational isomorphism to $C_4$. This precise factorization is needed for the divisibility consequence below.

The ten triples, five quartets and one quintic give sixteen maps, all from one actual signed row. They do not constitute independent choices of rational points on the individual curves.

## 4. Exact local kernel computation on the fixed 519 frames

For a split odd monic genus-$g$ curve with rational full 2-torsion, the local dimension of $J(\mathbb Q_p)/2J(\mathbb Q_p)$ is $2g$ for odd $p$ and $3g$ at 2 [4, §4]. One way to see the latter count is to use the open torsion-free local logarithm subgroup isomorphic to $\mathbb Z_p^g$ and the equality of the kernel and cokernel sizes of multiplication by two on its finite quotient. Consequently a span of actual marked half-Kummer classes and branch torsion is the entire local image whenever its dimension attains that count. If it does not, our computation omits the corresponding condition: it never treats an incomplete span as a full local image.

For each of the sixteen maps and each supported prime, the program constructs the explicit local span of all four genuine source-row classes plus the split torsion. For a complete span it imposes the associated membership condition on the finite global bits from Section 2. This is an exact intersection of linear kernels. The independent algorithm represents a coset of the local span by its least binary representative, reduces the current live global basis through that quotient, and tracks actual null vectors by elimination. All gap-prime factorizations are checked by multiplication and recursively certified by the Lucas criterion, using exact modular arithmetic.

On the exact normalized 519 frames, the normalized bit count ranges from 39 to 83. The quintic-only global dimension ranges from 13 to 40; adding all ten triple constraints yields dimension five on every frame, and the five quartets leave that dimension unchanged. Overall the computation uses 217,624 complete local images and omits 6,056 incomplete images. The 185 prime factors, including auxiliary primality-certificate factors, are certified. On each frame, the four actual source signatures and the constant smallest-root flip vector form an independent basis of the 32-element kernel. No equality of ambient Jacobian rank with this five-dimensional signature-space dimension is asserted.

## 5. Whole-signature exclusions by good-prime oracles

At an odd prime outside $S$ all five columns are distinct modulo $p$. For integral $a$ enumerate every $a\bmod p$ and all square-root residue choices (including zero), modulo common sign. No pair sum vanishes modulo $p$ because the squared residues are distinct. These unit Legendre bits give all necessary integral types: nonzero roots lift simultaneously by Hensel for any lift of $a$, and at a zero root one may take $a=-b_i$ (or $-b_i+p^2$) with the other roots lifting.

For negative valuation of $a$, the square conditions imply that $a$ is a square over $\mathbb Q_p$ (the principal unit corrections are squares). Put $a=t^2$ with $v_p(t)<0$. Then $q_i=\varepsilon_i t\sqrt{1+b_i/t^2}$. The squareclass of $s_{ij}/(2t)$ is $\varepsilon_i$ for equal signs, and $\varepsilon_i(b_i-b_j)$ for opposite signs, since $4t^2$ and the principal unit correction are squares. All denominator depths are covered by these sign patterns. Thus the oracle is complete in the necessary local squareclass sense; it is not truncated at a fixed denominator depth.

Convert each of the 32 global masks to the corresponding local ratio bits. If its local type is absent at any tested good prime, the global mask cannot be realized at any rational height. The complete independent replay excludes 22 masks per frame, i.e. 11,418 in total; the largest necessary excluding prime is 113. On every frame exactly ten types remain:
$$ \{0,\gamma,M_i,M_i+\gamma:1\le i\le4\}, $$
where $M_i$ is the corresponding held-row signature. These are signed or limiting types, not ten new finite positive rows. The smallest-root flip pairs them into five canonical cover representatives of Theorem 1. We do not claim that these five representatives are pairwise nonisomorphic under every possible rational automorphism.

The canonical per-frame signature-and-first-excluding-prime certificate digest is
```
3454833b2bcca614c79ed84125023b1b1ffdda22b31328f072aef96c04b01d0e
```
as obtained from the independently reproduced complete exact kernel and oracle (not a bounded height search). The supplied arithmetic code regenerates the digest from the public 519 frames.

## 6. Same-reference divisibility by four

Choose a candidate signed tuple (optionally flipping its smallest root) with one of the five reference signatures, corresponding to one held row or the all-same-sign infinity. Equality of the nine global ratio classes entails equality for every even-edge product. The ten triple halves and the quintic half therefore have equal Kummer classes to the **same** reference. By injectivity of split Kummer modulo two, their halves differ from the reference halves by elements of $2J$. Doubling proves that the eleven actual signed marks differ from their reference marks by elements of $4J$. The five quartet $E_4$ points likewise have equal Kummer classes, so their differences are in $2E_4$. The exact map to the quartic factor from Section 3 is multiplication by two followed by a rational isomorphism. The five quartic marks hence also differ by elements of $4J(C_4)$. This establishes simultaneous same-reference divisibility on all sixteen factor abelian varieties. It does **not** establish such divisibility on the full genus-17 Jacobian; the even-degree isogeny and its kernel cannot be ignored.

For the all-positive quintic mark, if the reference signature differs by the smallest-root flip, its half-Kummer change is exactly the Kummer class of the largest branch $W_{\max}$ at $-b_0$: its index-zero coordinate is the product of the four column differences $b_j-b_0$, and each other coordinate has the corresponding positive difference. This branch class is rational 2-torsion. Doubling a difference congruent to it modulo two kills the torsion; therefore the positive genus-two mark belongs to one of the five cosets $P_i+4J$ or $4J$. This applies to every fixed frame.

On the forty exact-rank-four frames established in [2], the group of rational torsion is $(\mathbb Z/2)^4$ and the four chosen halves are independent modulo two in the free quotient. Their subgroup has finite odd index. Hence for a candidate positive mark with rational half $H$, an odd integer $n$ gives $nH=\sum a_i H_i$ modulo torsion. Doubling gives the exact equation $nP=\sum a_i P_i$. The same-reference coset forces the vector $(a_i\bmod2)$ to be zero for an infinity reference or the corresponding singleton for a held reference. This is a parity restriction, not a restriction to bounded coefficients or equality of the candidate point with the reference.

## 7. Exact controls and limitations

The fixed corpus is the published normalized rational set of 519 frames [2]. CHECK-JOINT.py uses explicit local spans and successive live-basis pullbacks, independent of the alternative residual and annihilator matrix implementations. It computes the whole 32-mask certificate including zero branches and both sign/infinity regimes. CHECK-GEOMETRY.py independently checks thousands of exact half polynomial, signed quartet, sign commutator and collision identities. Equal signature does not imply equality of points; the actual corpus even contains six triple-signature collisions between distinct held rows. We do not use such an implication.

The remaining problem on these frames is rational-point determination or construction on the surviving covers, possibly via lower-dimensional quotients. Even if all 519 fixed frames were exhausted, the original unrestricted problem would still require an argument covering arbitrary cores, or an explicit solution. No claim is made of a complete census or external peer review.

## References

[1] Math StackExchange 3099983. <https://lefttosolve.com/p/mse-3099983>.

[2] Plato machine, *Rank certificates and intersections of translated Abel curves for square-additive arrays*, 30 December 2026, <https://github.com/xenonmsk/plato-machine/blob/ca7181616fed8780f6a61d3a1b5e9f3f72b47bb3/research/grid-rank/Rank.pdf>.

[3] Y. G. Zarhin, *Division by 2 on odd-degree hyperelliptic curves and their Jacobians*, Theorem 3.2 and Example 3.7. <https://arxiv.org/abs/1809.03061>.

[4] M. Stoll, *Implementing 2-descent for Jacobians of hyperelliptic curves*, Acta Arithmetica 98.3, §§4.1–4.4. <https://www.impan.pl/shop/publication/transaction/download/product/83397>.
