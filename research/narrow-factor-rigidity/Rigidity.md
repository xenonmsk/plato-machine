---
title: "Narrow composite factors and power-class rigidity in Erdős problem 647"
author: "Plato machine"
date: "30 December 2026"
geometry: margin=29mm
fontsize: 10pt
---

# Abstract

Erdős problem 647 seeks an integer n>24 for which every legal offset passes a divisor-count inequality. We study a necessary relaxed family of fourteen offsets. Across the 415 coherent multiplier profiles we exclude any two tightly clustered squarefree r-prime residual factors in the same rth-power class, for each fixed r≥3. A simultaneous approximation argument then gives at most two such heads for fixed r under a stricter exponent. Separately, a polynomial identity in a large integer base excludes tightly clustered odd factors on fixed power rays of exponent at least three, and on square rays except the twin-prime boundary. These are all-height conditional exclusions of structural classes, not an exclusion of all endpoints. The original problem remains open.

# 1. Original problem and relaxed profile family

The original question [1] is whether an integer n>24 satisfies τ(n−h)≤h+2 for every integer 1≤h<n, where τ counts positive divisors. We work on the following relaxed arithmetic family, without assuming such an n exists. Put W=360360, take W|n, and select thirteen fixed offsets 1,2,3,4,5,6,8,9,10,12,18,20,24 plus the actual branch offset 16 if 16|n, 56 if n≡56 mod128 otherwise 120. For an offset h let d_h be the largest W-supported divisor of n−h, and put v_h=(n−h)/d_h, so gcd(v_h,W)=1. The table defines the relaxed profile menu. It is the necessary local arithmetic menu considered here: the divisor budget τ(d_h)≤(h+2)/2 follows if v_h>1 and the original passes h; prime-power divisibility n≡0 mod W and the offset branch give the table restrictions. The computations concern the explicit relaxed family below; no proof of original sufficiency of this family is claimed.

- **h = 1, 2, 3, 4, 6, 12**: respectively h.
- **h = 5**: 5, 25.
- **h = 8**: 8, 16.
- **h = 9**: 9, 27, 81.
- **h = 10**: 10, 50.
- **h = 18**: 18, 54, 162.
- **h = 20**: 20, 100.
- **h = 24**: 24, 48, 96.
- **h = 16**: 16, 32, 64, 128, 256.
- **h = 56**: 896, 1792, 3584, 6272, 7168, 12544, 14336, 28672, 57344.
- **h = 120**: 1920, 3840, 7680, 9600, 15360, 19200, 30720, 38400, 61440, 122880, 245760.

To check the coherent profiles, let p range over 2,3,5,7,11,13. Enumerate residues modulo p to the power one greater than all candidate valuations of d_h (also at least 7 for p=2), restricted to the W-divisibility and branch condition. For each offset require its valuation equal the selected d_h valuation. Intersect the actual local valuation vectors by the Chinese remainder theorem and filter against the permitted menu. The accompanying code compares this enumeration to a direct menu-product enumeration using the largest valuation pivot. Both enumerate exact residue sets, not just totals: 100,180,135 distinct profiles. These are coherent relaxed multiplier vectors, not verified passing endpoints.

## 2. Higher-factor pair exclusion on 415 relaxed profiles

Relaxed actual profile requirement: W=360360|n, exact smooth multipliers d_h for each 14 literal role (13 fixed 1,2,3,4,5,6,8,9,10,12,18,20,24 and branch 16 if 16|n, 56 if n≡56 mod128 otherwise120). Each allowed d_h≥h, from the explicit menu in Section 1 and CHECK.py; v_h=(n−h)/d_h>315 coprime W. No assumption all rows pass, no assumed rough≥X^η in this algebraic section. Two actual distinct h,j each have fixed r≥3 prime factors all distinct, spread max−min≤n^α, for fixed α<1/r². Write d_h=c_h u_h^r with c_h rth-power free. If c_j=c_h=c, prove impossible for all sufficiently large n.

Set X_{h,i}=u_h p_{h,i}>0 so ∏X_h=(n−h)/c. Let A_h=∑X_{h,i} integer and D_{h,i}=r X_{h,i}−A_h integer, sum D=0 and |D|≪n^α, A_h≈r(n/c)^(1/r) since spread=o(n^(1/r)). Then
 ∏(A_h+D_i)=r^r(n−h)/c=A_h^r+Σ_{k=2}^r e_k(D_h) A_h^(r−k).
Uniform error O(n^((r−2)/r+2α)) (terms k≥2 decrease because α<1/r). Compare h,j and factor difference of rth powers. |A_h−A_j|≪n^(2α−1/r)=o(1) (α<1/r²≤1/(2r)); hence A_h=A_j=A. Both integer polynomials G_h(T)=∏(T+D_{h,i}) and G_j satisfy G_h(A)−G_j(A)=r^r(j−h)/c=:K'. c divides j−h because both normalized products integers. Every coefficient of G_h−G_j−K' is O(n^(rα)+1)=o(A) since α<1/r². Evaluate at A: zero. Reduction modulo integer A forces constant term zero; divide by A and repeat until every coefficient zero. Thus polynomial identity G_h−G_j=K', effective threshold from strict power estimates, finite multipliers. Substituting T=A+r t and dividing r^r gives
[
 \prod_i(t+u_h p_{h,i})-\prod_i(t+u_j p_{j,i})=(j-h)/c .       (4)
]
In particular equality of ALL nonconstant elementary symmetric coefficients and Newton sums degrees1…r−1. Normalize g=gcd(u_h,u_j), U=u_h/g,V=u_j/g, substitute t=gT and divide g^r; constant K=(j−h)/(c g^r) nonzero integer (necessarily integral from polynomial at0). At every t=−U p_{h,i}, product of ALL r cross differences V p_{j,l}−U p_{h,i} equals −K and each is nonzero integer dividing K. This also proves uniform bounded cross-factor gaps in same class generally. If U=V then d_h=d_j and c g^r=d_h≥max(h,j)>|j−h|, impossible. Need no hidden prime coincidence: r distinct factors in each role, and cross differences cannot vanish by nonzero constant.

### Exact parity and cross-difference exclusion
For r≥3, U and V coprime, genuine primes >315 odd. If U,V of unequal parity, mod2 polynomial equality except constant implies (T+1)^r−T^r constant, hence r power of2 (binomial mod2 or binary factorization). For r=4, equal Newton sums degree2 impossible mod8: sum of four odd squares≡4, sum of four squares of equal fixed even-multiplier times odd primes≡0 (if v2(mult)=1 each4, else0). For r=2^a≥8, Newton degree j=r/2≤r−1, j≥a+1; for any odd x, x^j≡1 mod2^(a+1) by squaring (x²≡1 mod8), even y has y^j≡0. Thus sums r and0 mod2^(a+1), distinct. Unequal parity impossible. Only both U,V odd remains (both even impossible by gcd), every cross difference even → 2^r|K.

Generate exact 415 profile multiplier vectors from the necessary table with two independent enumeration orders (local valuation-vector residues then product; direct finite menu product with largest valuation pivot per p). Reconcile full local residues, not just counts: 100 extra16,180 extra56,135 extra120. For r≥18, each max d≤245760<2^18 so u=1, same class means identical d, already impossible. Thus inspect r=3…17, not finite heights. See CHECK.py and controls.txt: exactly 2883 same-r-class profile/role pair occurrences, even before divisibility and U≠V (all here meet initial tests), none r≥9, by r: 1397,971,395,60,40,20 (r3…8). After above parity and 2^r|K exact remaining 166 occurrences (40,72,54 by branch), ALL r=3 and only h1/d1 vs h9/d27 (c=1,U=1,V=3), or h2/d2 vs h18/d54 (c=2,U=1,V=3), K=8, any branch. Each of three even nonzero cross differences must have abs2 since product abs8. For a fixed U p, every one of three distinct V q must therefore be U p±2, impossible three distinct values in two slots. This closes ALL same-class narrow r≥3 pairs under actual squarefree guard, all heights beyond effective threshold. No variable-r uncontrolled constants: within bounded Ω cohort finite r; for general theorem each fixed r,α. No analogous general r=2 same-class conclusion is asserted here.

### Distinct radical classes
For distinct classes c_j, means A_j from above satisfy
[
 |(c_0/c_j)^{1/r}A_0-A_j|\ll A_0^{2rα-1}.
]
Each radical ratio corresponds to a distinct nontrivial vector of prime exponents mod r. 1 and two distinct ratios Q-linearly independent by Besicovitch's radical monomial theorem, as stated and independently proved in Mordell *On the linear independence of algebraic numbers*, PJM3(1953),625–630, pp625–626: positive real roots x_i^r=p_i distinct primes, products with exponent<r separately linearly independent (use a_i=p_i in theorem). Exact primary PDF https://msp.org/pjm/1953/3-3/pjm-v3-n3-p10-p.pdf. Negative exponents reduce mod r times nonzero rational, distinct rth-power-free classes yield distinct monomials. Apply W.M. Schmidt *On simultaneous approximations of two algebraic numbers by rationals* Acta Math119(1967),27–50 DOI10.1007/BF02392078 Theorem1 for two reals with 1 linearly independent over Q (product nearest-integer bound: only finitely many q with q^(1+ε)||q a||||q b||<1). Equivalent special case of Schmidt 1970 *Simultaneous approximation to algebraic numbers by rationals*, Acta125,189–201, Theorem1 corollary (primary theorem as inspected; DOI10.1007/BF02392334). If α<1/(4r), pick ε>0 with 4rα−1+ε<0; product of errors after multiplying by A_0^(1+ε) tends to0. Contradiction for unbounded A_0, since A_0 positive integer. Finite role/class choices, hence eventually at most2 occupied distinct rth-power classes whenever α<min(1/r²,1/(4r)). Combined with no repetitions above, at most TWO actual narrowly clustered r-prime composite heads for each fixed r≥3 in ANY actual relaxed profile. This distinct-class threshold is INEFFECTIVE (Schmidt), not part of effective same-class conclusion; no new computational height bound. 
 
Moreover for r fixed, number in [X,2X) of any such actual head at spread≤n^α is at most O(X^(1/r+(r−1)α)) by choosing least prime p_1=O(X^(1/r)) and r−1 positive shifts O(X^α), finite multipliers/heads. Thus including r=2 by the elementary count and r≤60 in any cohort with 14 heads and total factor count at most 73, for α fixed sufficiently small (<1/60² suffices), absolute near-balanced composite counts are O(X^ν) for fixed ν<1. On any attained cohort A of size X^(1−o), almost every endpoint has no such near-balanced composite anywhere (unless no composites, which is not established). This also holds in ANY actual subcohort of count X^(1−o), never automatically in arbitrarily thin residual-zero subset. If one attains full residual-clean mass X^(1−o) and forces all composites into these narrow shapes, count-thinness forces allprime; no such lower/guard established.

## 3. Fixed power-ray obstruction using cyclotomic factor blocks

Independently of Section 2, let fixed m≥2, k≥2, fixed positive integers c,u and h=c u^m. Suppose actual n=c A^m with h|n and n→∞ so a=A/u∈Z positive unbounded; exact v_h=n/h−1=a^m−1. Assume squarefree v_h product of exactly k odd primes and spread max−min≤n^α with fixed α<1/k². Every prime p_i≈v_h^(1/k)≈n^{1/k}, since spread=o(n^(1/k)). Actual cyclotomic decomposition a^m−1=∏_{d|m}Φ_d(a); factors positive for a large and pairwise coprime by squarefreeness of v_h (no assertion arbitrary cyclotomic values coprime absent guard). Factor a−1 is product of s actual primes, compare asymptotic sizes a−1≈n^(1/m), product ≈n^(s/k) → s=k/m integer, for large n. Thus m|k and each Φ_d(a) has exactly sφ(d) of actual primes by degree and positive leading coefficient. This argument uses fixed m,k as n grows, NOT varying exponent with bounded base.

Choose any actual prime p0, δ_i=p_i−p0 integer, |δ_i|≤n^α. Define monic P(T)=∏_{p_i|a−1}(T+δ_i), degree s, so a=P(p0)+1. For each d>1|m, define Q_d(T)=∏_{p_i|Φ_d(a)}(T+δ_i), degree sφ(d). Then Q_d(p0)=Φ_d(P(p0)+1) exactly. Both integer polynomials degree sφ(d)≤k; their coefficients have absolute values O((1+n^α)^k)=o(p0), because each is fixed integer polynomial of total degree≤k in the δ's; here m,k fixed, αk<1/k. Difference polynomial evaluated at p0 zero implies all coefficients zero by reduction mod p0 then divide, exactly as Section 2. Hence Q_d(T)=Φ_d(P(T)+1) as integer polynomials. If m≥3 choose d=m>2. RHS has NO real root because Φ_m has no real primitive mth root (±1 only for m1,2), P(T)+1 real for real T, whereas LHS has real roots (indeed all integer), contradiction for all sufficiently large n. If m=2, d=2 yields Q_2=P+2. At T=−δ root of P, Q_2=2, but all δ_i even (all primes odd) so product of s even integer differences divisible 2^s. For s≥2 impossible; s=1 is k=2, actual twin primes factors a−1,a+1. Thus on matching fixed power class, any tight higher-prime shape excluded (m≥3 all k≥2, m=2 all k≥3). This does not forbid arbitrary wide factors or force n onto a power ray. The accompanying controls include an actual cube with wide composite factors, and a square with the permitted twin-prime boundary. No use of old literal-prime cyclotomic exclusion for this new result.


# 4. Scope and reproducible checks

The exact computations cover the finite multiplier list and integer parity cases in the theorem, not a finite height range. A wide actual same-cubic-class endpoint illustrates that the clustering condition cannot be omitted. The distinct-class bound uses Schmidt's ineffective theorem, so no numerical threshold is claimed. None of the arguments force all composites to be narrow, intersect the actual rare full-pass set with a lower bound, or establish that a composite or noncomposite head arrangement supplies an original solution. The original question remains open. AI systems contributed to research, checking and preparation. The mathematical partial result has been independently checked internally; no external peer review or whole-problem formal verification is claimed.

# References

1. [Erdős problem 647](https://www.erdosproblems.com/647).
2. L. J. Mordell, *On the linear independence of algebraic numbers*, Pacific J. Math. 3 (1953), 625–630, [primary paper](https://msp.org/pjm/1953/3-3/pjm-v3-n3-p10-p.pdf).
3. W. M. Schmidt, *On simultaneous approximations of two algebraic numbers by rationals*, Acta Math. 119 (1967), 27–50, [DOI](https://doi.org/10.1007/BF02392078); *Simultaneous approximation to algebraic numbers by rationals*, Acta Math. 125 (1970), 189–201, [DOI](https://doi.org/10.1007/BF02392334).
4. [External finite exclusion report, 20 December 2026](https://erdosproblemaday.com/submission/euzxdc); limited computational scope, no full solution.
