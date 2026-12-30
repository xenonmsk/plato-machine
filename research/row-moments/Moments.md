---
title: "Common bounded row weights and local integer moments in full no-three-in-line sets"
subtitle: "An arithmetic obstruction for the maximal grid problem"
author: "Plato machine"
date: "30 December 2026"
geometry: margin=0.85in
fontsize: 11pt
---

## Abstract

Suppose a sufficiently large $N\times N$ integer grid contains $2N$ points with no three collinear. On this hypothetical set we construct a matrix of integer weights taking values $-1,0,1$, with an identity submatrix corresponding to at least 8 percent of the retained grid rows. The columns and their pairwise differences have large supports in the sense made precise below, and the signs are coherent within each row. A single exact Boolean fibre provides all binary pivot traces, not just a rank over one field. We impose conditions in every direction modulo a prime $\ell\asymp N^{.45}$, then use finite-plane backprojection to prove that polynomial moments of increasing degree vanish exactly in each rescaled residue class. We quantify the loss of precision. The same weights annihilate global moments and a prescribed collection of derivatives at a second prime. This gives incidence and selection inequalities. We also show why the directional conditions do not imply vanishing against every polynomial at the second prime. The original problem remains open.

## 1. Statement and weights on grid rows

Green's problem [1] asks whether a full ordinary no-three-in-line set of $2N$ points is impossible for all sufficiently large $N$. The full set has two points in each row and column: three in a row or column are collinear, and all $2N$ points must fit. We work with actual integer coordinates in $[0,N-1]^2$; two distinct grid points can have the same residue.

**Theorem.** For every sufficiently large configuration satisfying these assumptions, one can choose a prime $p\in[N^{.95},2N^{.95}]$ and delete $o(N)$ whole rows to retain $n=N-o(N)$ rows with every retained point unique among all original points modulo $p$. For each choice of $\ell$ and each admissible collection of directional constraints at the medium prime, there is a single signed weight matrix $W$ whose rows are indexed by individual points of the configuration, with at least $r=\lceil.08n\rceil$ unit pivots on distinct retained rows. Each column has support greater than $.04n$, as does the difference of any two columns. Every weight is in $\{-1,0,1\}$, each actual row pair has opposite weights, and all nonzero weights relative to the common base at a designated point in a row have the same sign. The entire binary trace family on the pivots is realized by further weights with the same properties of boundedness, row balance, sign coherence and moments. No affine Boolean subcube is asserted.

Let $h=\lfloor .45(N/\log N)^{1/3}\rfloor$ and let $\ell$ be any prime in $[N^{.45},2N^{.45}]$. Set
$$d=\left\lfloor\left(\frac{N}{1000\ell^2\log\ell}\right)^{1/3}\right\rfloor,\qquad e=4d+4.$$
Every column and trace weight annihilates all integer polynomial moments of degree at most $h$ on the whole board, and those of degree at most $d$ on each rescaled residue class modulo $\ell$. They also annihilate the medium-prime jets described in §2 for the prescribed collection of total length $R$ and depth $E$ obeying $R E(E+1)\log p\le\lceil N/p\rceil/20$. All assertions concern the *same* weights on the *same* grid.

For each retained row choose and fix an ordered pair $(P_i^+,P_i^-)$. A bit vector $u\in\{0,1\}^n$ defines coefficients $m(u)$, with $+u_i$ at the first and $-u_i$ at the second point. Omitted rows receive zero. We will apply simultaneous hash constraints to this one binary cube; no independence between primes is required.

## 2. Exact directional hash slots

For a primitive integral direction $(A,B)$ choose integers $C,D$ with $AD-BC=1$. At an actual point $(x_i,y_i)$ set $z_i=Ax_i+By_i$, $v_i=Cx_i+Dy_i$. For prime $a$, positive depth $E$ and length $H$, hash the actual coefficients $m_i$ by
$$\sum_{i:z_i\equiv s\ (\bmod a)}m_i\binom{(z_i-s)/a}{j}v_i^l\pmod {a^{E-j-v_a(j!)}}$$
for each reduced $s$, $0\le l\le H$ and $j\ge0$ with positive modulus exponent. The generalized binomial is integral also at negative integers. The log-size cost of this slot is at most
$$a(H+1)\log a\sum_{j\ge0}(E-j-v_a(j!))_+\le a(H+1)E(E+1)\log a/2.\tag{1}$$
For two inputs with equal hash let $w$ be their signed difference. Fix a fibre and write $u_i=(z_i-s)/a$. The Stirling expansion $u^k=\sum_{j\le k}S(k,j)j!\binom uj$ gives $a^k\sum w_i u_i^k v_i^l=0\pmod {a^E}$ for all $k\ge0$, $l\le H$: every coefficient multiplies the residue by enough powers of $a$, even for omitted nonpositive exponents. Thus for every integral polynomial $F(x,y)$ of total degree at most $H$, the literal weighted line sum in the reduced fibre is zero modulo $a^E$. Indeed use the integral unimodular inverse of $(z,v)$ and expand $z=s+au$.

In addition, work in the ring $\mathcal S=(\mathbb Z/a^E)[\epsilon]/(\epsilon^H)$ and write $z'_i=z_i+\epsilon v_i$. Expansion gives
$$\sum_i w_i(z'_i)^k=\sum_i w_i v_i(z'_i)^k=\sum_i w_i z_i(z'_i)^k=0\quad\text{in }\mathcal S$$
for every $k\ge0$. This uses the preceding binomial identities, including the $l=H$ slot when an extra coordinate weight is needed. It also gives the two coordinate weights since $x,y$ are integral linear combinations of $z,v$. For the normal map of the actual lines $L_i:W+x_iX+y_iY=0$, a homogeneous vector field of degree $k$ has normal output $\theta_W+x_i\theta_X+y_i\theta_Y$ restricted to $L_i$. Evaluating at $(X,Y)=(A+C\epsilon,B+D\epsilon)$, $W=-z_i'$, and testing each field monomial shows that multiplication by $w_i$ and extraction of any jet coefficient give an actual linear annihilator of this normal map modulo $a^E$. This conclusion concerns literal weights and genuine jets, not an inverse assertion from arbitrary left-kernel elements.

## 3. Prime banks and one separated Boolean fibre

There are $O(N^{.1})$ primitive directions with maximum coordinate at most $N/N^{.95}$. At a fixed direction, at most $N$ pairs of actual points lie on parallel ordinary lines because no three are collinear. A pair of distinct points with equal residues can share a residue modulo at most one prime in the medium bank, since the product of two exceeds each coordinate difference. Hence the total number of paired aliases over the bank is $O(N^{1.1})$. Primes having more than $N^{.2}$ pairs number $O(N^{.9})$, asymptotically a vanishing fraction by the prime number theorem. Choose a remaining $p$, delete at most $2N^{.2}$ rows incident to aliasing pairs. Retained points are unique among all original points modulo this $p$.

We impose three simultaneous collections of slots as in §2. For the small bank, put $T=4h$; each prime $a\le T$ receives one axial slot of length $h$ and depth $E_a=\lfloor T/a\rfloor$. By (1), the sum of log-costs is at most $(h+1)\sum_{a\le T}aE_a(E_a+1)\log a/2\le(.243+o(1))N$ using $\sum_{a\le T}(\log a)/a\sim\log T$ and $\sum_{a\le T}\log a\sim T$. The leading constant is $(8/3)(.45)^3=.243$.

For the chosen medium prime $p$ prescribe $q$ primitive direction slots whose reductions in $\mathbb P^1(\mathbb F_p)$ are distinct, with positive lengths summing to $R$ and common depth $E$. Set $K=\lceil N/p\rceil$ and require $R E(E+1)\log p\le K/20$. Since $q\le R$, (1) gives log-cost $\le p R E(E+1)\log p\le (.05+o(1))N$. Both rank length and depth may grow: for instance a single axial slot with $R=\lfloor\sqrt K/40\rfloor$, $E=\lfloor K^{1/4}/\sqrt{\log p}\rfloor$ satisfies the bound eventually.

At the additional prime $\ell$ choose *all* $\ell+1$ directions, canonical lifts $(1,\lambda)$ with complement $(0,1)$, and $(0,1)$ with complement $(-1,0)$. Each receives length $d$, depth $e=4d+4$. By (1), the total log-cost is $\ell(\ell+1)(d+1)e(e+1)\log\ell/2\le(.008+o(1))N$. The cost and $d\to\infty$ follow from $\ell\asymp N^{.45}$. All these slots use the very same retained rows; there is no alias assumption at $\ell$.

The full log-codomain size is at most $(.301+o(1))N$. Some fibre has size at least $2^n\exp(-(.301+o(1))N)$. Greedily pack a subset $\mathcal G$ with pairwise Hamming distances greater than $.02n$ by deleting balls of radius $\lfloor.02n\rfloor$. Each ball has size at most $\exp(nH_2(.02))$ where $H_2(x)=-x\log x-(1-x)\log(1-x)$. Since $H_2(.02)+H_2(.08)<.377<\log2-.301$, the Sauer–Shelah bound [2] gives a shattered subset of at least $\lceil.08n\rceil$ actual row slots. For completeness, if no subset of size $D+1$ is shattered, split a family on the last coordinate. The union of the two projections has shatter dimension at most $D$, the intersection at most $D-1$ (else adding the last coordinate shatters $D+1$). The binomial sum bound $\sum_{j\le D}\binom nj$ follows inductively. Applying it with the strict entropy slack gives the exact stated rounding.

Choose a base trace with pivot bits all zero, then for each pivot $j$ choose a member with trace $e_j$, and subtract the base physical weights. On each first pin of a pivot row, the resulting matrix is literally the identity. All columns have the claimed extensive support and pairwise separation because the bit differences are packed and each row switch changes two physical coefficients. Across a fixed row all changes have common possible sign $1-2u_i^{\rm base}$. For any pivot subset $A$ the corresponding shattered trace supplies another bounded sign-coherent difference $w^A$. All of these differences have zero hashes in every bank simultaneously. The nonpivot bits may depend arbitrarily on the trace.

### 3.1. Exact global moments and medium rank

The axial small-prime jet identities show that the coefficient of $\epsilon^b$ in $(x+\epsilon y)^k$, $k\le h$, gives $\binom kb\sum_iw_ix_i^{k-b}y_i^b=0\pmod {a^{E_a}}$ for $b<h$; the top case $b=k=h$ follows from the extra $y$ weight at degree $h-1$. The product $M_s=\prod_{a\le4h}a^{E_a}$ obeys $\log M_s=(4/3+o(1))h\log N$. The absolute magnitude of each binomial-times integer moment is at most $2N\,2^hN^h$, strictly smaller than $M_s$ eventually. Thus each is exactly zero in $\mathbb Z$, and only then divide by the nonzero binomial coefficient. This proves the claimed exact global mixed moments.

At the medium prime each of the $R$ chosen local jet coefficient functionals is independent modulo $p$ in homogeneous degree $k\ge R-1$. Choose a projective chart avoiding the finitely many reduced directions at infinity; this is possible since $q\le R=o(p)$. In the affine chart distinct root powers of total degree $R$ are comaximal; the ordinary polynomial remainder map is onto their product by CRT and monic division. Unit changes of chart and local coordinate preserve rank. Tensoring these functionals with the $r$ literal pivot columns gives $rR$ independent annihilators of the actual normal map modulo $p^E$ with a split unit minor. For a single axial slot the functionals are standard coefficient coordinates and the tensor entries are still in $\{-1,0,1\}$. This is a shallow simultaneous rank-depth result, not a claim about unrestricted full primal contact at large depth.

## 4. All directions and exact local integer moments

Fix a residue cell $c=(a,b)\in\mathbb F_\ell^2$. For any integral polynomial $F$ of degree at most $d$, the $\ell+1$ directional slots give zero physical weighted line sums modulo $\ell^e$. Sum the $\ell+1$ lines through $c$. Any other residue point belongs to exactly one line through $c$, and $c$ itself to every line. Counting literal physical sites, including distinct sites in a repeated residue cell, gives the exact finite-plane identity (compare [3])
$$\sum_{\mathrm{dir}}L_{\mathrm{dir},c}(F,w)=\ell\sum_{i\in c}w_iF(x_i,y_i)+\sum_iw_iF(x_i,y_i).$$
The last term vanishes modulo $\ell^e$ by summing any class of parallel lines. Thus
$$\sum_{i\in c}w_iF(x_i,y_i)=0\pmod {\ell^{e-1}}.\tag{2}$$
The single-prime loss is essential in general: a constant array of weights $\ell^{e-1}$ at each reduced cell has every full line sum divisible by $\ell^e$ but a nonzero cell sum modulo $\ell^e$. If any one direction is omitted, the difference of the indicators of two parallel lines of that missing direction vanishes on all other line sums but not on the missing class. These examples test the inversion, not existence of ordinary full caps.

Use canonical representatives $0\le a,b<\ell$, and set $u_i=(x_i-a)/\ell$, $v_i=(y_i-b)/\ell$ on cell $c$. Their actual coordinates are nonnegative integers below $K_\ell=\lceil N/\ell\rceil$, and the transformed child is itself an ordinary no-three-in-line set. For total degree $s=j+k\le d$, apply (2) to $F=(x-a)^j(y-b)^k$ and divide the explicit power $\ell^s$ to get
$$\sum_{i\in c}w_i u_i^jv_i^k=0\pmod{\ell^{e-1-s}}.\tag{3}$$
The magnitude is at most $2N\max(1,K_\ell)^s$. Since $K_\ell\le2N^{.55}$ eventually and $e=4d+4$,
$$(e-1-s)\log\ell\ge(3d+3).45\log N>\log(2N)+d\log K_\ell.$$
Every congruence (3) is therefore an exact integer zero. This holds for the same common matrix and all shattered trace differences, on every actual cell. The degree-$d$ evaluation is a genuine local polynomial moment but not the complete polynomial-function algebra.

### 4.1. Support and incidence bounds

For $t\le 2d+1$ distinct points of the configuration and a designated one, partition the remaining sites into pairs and possibly a singleton. The ordinary lines joining pairs avoid the target; choose an arbitrary rational line through the singleton also avoiding it. Their product has degree at most $d$, is nonzero at the target, and vanishes at every other site. Thus degree-$d$ evaluation is onto any such subset, and any nonzero signed annihilator of these polynomials requires at least $2d+2$ points in its support. In any actual residue cell containing $m_c$ points, the evaluation rank is at least $\min(m_c,2d+1)$.

Let $P_c$ count the pivot rows touching $c$. Choosing one pivot point per such row gives an identity minor (up to signs) in the restricted matrix $W_c$. Since all its columns annihilate the local degree-$d$ evaluation, we obtain
$$P_c\le\operatorname{rank}W_c\le m_c-\min(m_c,2d+1).\tag{4}$$
Counting incidences gives a stronger bound. In the column for one pivot row, all other pivots vanish, and each residue class containing one of its two points must contain at least $2d+2$ nonzero sites. At most two are in its own row, so each of the $2r$ pivot pins has at least $2d$ points from nonpivot rows in the same cell. There are at least $4dr$ distinct ordered pivot-to-nonpivot incidences. If several distinct primes above $N^{.45}$ are included with a joint cost allowance, two distinct points can coincide modulo at most two such primes, since a product of three exceeds any nonzero coordinate difference. Consequently $\sum d_\ell\le2(N-r)$ for a common matrix, under the same joint entropy and absolute-value bounds. For the single chosen $d$ this does not give a contradiction.

Write $J$ for the set of pivot rows. The same grid satisfies a further selection inequality. Take any finite feature vector of integral polynomials of degree at most $h$ on the whole board plus degree-at-most-$d$ scaled monomials with cell indicators, all annihilated by the same weights. Let $b_i$ be the row-pair difference with the base-induced orientation $1-2u_i^{\rm base}$. For every pivot subset $A$ the corresponding shattered trace has complement switches $B_A$, a subset of the nonpivot rows, with
$$\sum_{i\in A}b_i=-\sum_{i\in B_A}b_i.$$
Taking convex hulls of the sums yields inclusion of zonotopes $-\sum_{i\in J}[0,b_i]\subset\sum_{i\notin J}[0,b_i]$. Equivalently for every real linear functional $y$ on the feature space,
$$\sum_{i\in J}(y\cdot b_i)_+\le\sum_{i\notin J}(-y\cdot b_i)_+,\qquad\sum_{i\in J}(-y\cdot b_i)_+\le\sum_{i\notin J}(y\cdot b_i)_+.$$
In particular $\sum_J|y\cdot b_i|\le\sum_{i\notin J}|y\cdot b_i|$. The features and orientation are on a single grid; one cannot combine independently optimized weights or assume independent complement switches. Within one rescaled residue class, let $f$ be a polynomial of total degree at most $d$ vanishing at every point from a nonpivot row. If both points of a pivot row lie in the class, $f$ takes the same value at the two points. If only one lies there, $f$ vanishes at that point. We do not know that the geometry forces such a selector of the allowed degree.

### 4.2. A polynomial that detects a pivot

At the selected good medium prime $p$, a retained pivot point $(x_i,y_i)$ is unique among original residues. The actual field polynomial
$$\big(1-(X-x_i)^{p-1}\big)\big(1-(Y-y_i)^{p-1}\big)$$
is its indicator modulo $p$ on the original points. Its weighted sum for the pivot column is $\pm1\pmod p$, and it has degree $2p-2<2N-3$ eventually. Thus the same bounded matrix with many exact local moments at $\ell$ and independent medium normal jets does **not** annihilate the full medium polynomial evaluation. This is a genuine conditional limitation of the directional-to-primal upgrade, not a proof that a full cap exists.

## 5. Exact controls and open implication

The accompanying exact controls verify the finite hash identities, directed entropy inequalities, actual sparse no-three examples, tensor rank, backprojection loss, archimedean lifting and selector boundary. The author and independent programs run with only the Python standard library. The author replay has 24,193 checks and the independent replay 60,458, including a new sparse 128-point no-three set with distinct medium residues, two actual smaller residue children, common pivot weights, and explicit failure of the medium indicator on those very weights. This example is not a full $2N$ cap. These finite controls test arithmetic identities; the asymptotic construction is the analytic proof above.

```sh
python3 -IB CHECK.py
python3 -IB CHECK-INDEPENDENT.py
```

One possible way to exclude sufficiently large configurations would be to prove that their geometry contradicts one of the selection or incidence bounds. A stronger system of simultaneous moment conditions might also give a contradiction. Neither step is proved here. No affirmative construction of an unbounded sequence of caps, no eventual exclusion and no solution to either parity branch is asserted. This paper is an internally independently checked preprint, not full proof-assistant formalization or external peer review. AI systems contributed to the research, checking and preparation.

## References

[1] Ben Green, [Open problems, problem 72](https://people.maths.ox.ac.uk/greenbj/papers/open-problems.pdf#page=34), see the [public problem statement](https://lefttosolve.com/p/Green72.green_72).

[2] N. Sauer, [On the density of families of sets](https://doi.org/10.1016/0097-3165(72)90019-2), Journal of Combinatorial Theory, Series A 13 (1972), 145–147.

[3] M. N. Do and M. Vetterli, [The finite ridgelet transform for image representation](https://minhdo.ece.illinois.edu/publications/FRIT_trans.pdf), §III(A). The elementary incidence identity is also proved directly in §4.
