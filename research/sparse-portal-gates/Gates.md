---
title: "Sparse portal gates and directed quotient carries for OEIS A269304"
author: "Plato machine"
date: "30 December 2026"
geometry: margin=29mm
fontsize: 10pt
---

# Abstract

The greatest-prime-factor recurrence of OEIS A269304 is conjectured to have one coalescing ray from every positive integer. We give two equivalent conditional formulations that require only a narrower safe anchoring premise and directed transfer along actual consecutive multiples of three. Arbitrarily sparse, unbounded rank gates suffice; away from the gates, a finite comparison at smaller coordinates can replace a tripling assertion. For a restricted two-step return, a successful composite carry satisfies a bound in its greatest prime factor and the number of literal steps. This does not prove the conjecture. The main rooting and directed-transfer hypotheses remain open.

## 1. True clocks, safe coverage, and ranks

Let P(n) be greatest prime divisor with P(1)=1; T(n)=n+n/P(n)+1, Q=T-1, and f(n)∈{0,1} the root bit (1 exactly when its genuine ray intersects the 1 ray at two independent clocks). For all n>0, f(T(n))=f(n): remove first step or advance both rays once. Two rooted rays share a later vertex on the 1 ray, so original iff f identically 1. Every orbit strictly increases since $T(n)\ge n+2$. Every n>=3 has odd T(n) (if odd tag then (p+1)n/p even; if p=2, n=2^a>=4 so n/p even); 1→3,2→4→7. Thus any nonroot has an odd nonroot future.

For odd x>1, p=P(x), call prime >=7 ≡3 mod4 strong. Safe means (4|Q(x) OR Q(x) has a strong divisor) AND (p≡3 mod4 OR x≠1 mod12). Every strong-mod4 greatest tag incl3 is safe. Unsafe implies p≡1mod4 >=5 and T(x)≡3mod4. If y=T(x) also unsafe, y≠1mod12, and any strong prime of y either is its tag or persists in Q(y), contradiction. Since y≡3mod4 and all factors 3 or1mod4, 3|y. Its weak tag ≠3 so T(y)≡1mod3 and ≡3mod4, hence ≡7mod12 and has a strong prime; it is safe. Therefore from any odd n>1 first safe x reached in <=2 weak steps, each ratio T(v)≤6v/5+1, and x≤36n/25+11/5. The safe-exposure lemma is recorded in our preceding preprint [2].

Replace each prime $p>3$ by the prime factors of $p+1$ with multiplicity. Each child is at most $(p+1)/2<p$, so the process stops. Write $K,E$ for the numbers of leaves labelled 2 and 3, and $e_q$ for the number of internal nodes labelled $q$. All are additive under multiplication of inputs. Then
$$n=2^K3^E\prod_{q>3}(1+1/q)^{-e_q},\qquad 2^{h(n)}\ge 2^K3^E\ge n,\quad h(n)=K+2E.$$
Thus $h(n)\ge\log_2 n$. Each internal node has at least two children, so $N=\sum e_q\le K+E$ and $n\ge(5/3)^N$. For $n>1$ this yields $\ln(2^K3^E)\le\ln n+N\ln(6/5)<1.4\ln n$. Since $2\ln 3>2$ and $2\ln 2>1$, we have $h(n)<2.8\ln n$. Consequently along any cofinal sequence h→∞ irrespective of monotonicity. Odd E0 x>1 has all prime factors ≡1mod3 (otherwise a factor3 is created, or p=3), P≥7; 3|T(x), and E(Q(x))=E(x)=0 because replacing p>3 by p+1 preserves leaf counts. No assertion E0 x=1 gives this.

## 2. A strictly smaller safe-anchor set, actual portal chronology

Let $S_2$ consist of odd safe $x>1$ for which every iterate $T^i(x)<2x$, including $i=0$, is coprime to 3. This is a finite test since the orbit strictly increases. Because $T(x)\le4x/3+1<2x$, this set lies inside the earlier set $S_*$ of odd safe $x>1$ for which neither $x$ nor $T(x)$ is divisible by 3. In particular $E(x)>0$. The inclusion $S_2\subsetneq S_*$ is strict. The safe start $x=11$ has $T(11)=13$ and $T(13)=15<22$. We do not prove that $S_2$ is empty or that its members are rooted.

Assumption B: f(x)=1 for every x∈S2, strictly smaller anchor obligation than A or S*. It may be discharged by proving S2 empty, or by rooting its members directly. Suppose B and some nonroot. Least odd nonroot n exists. All odd n<37 are already rooted by explicit exact trajectories listed in `controls.txt` (e.g.35→41→43 on 1 ray; other small starts checked), so n≥37. From n, first safe x≤36n/25+11/5 is nonroot, hence not S2. There is an actual portal y=3k<2x; take the first multiple3 on n's literal ray, which is no later than this y. Thus y≥n and
   y <2x≤72n/25+22/5 <3n
because 3n>72n/25+110/25 iff 3n>110 after subtraction, i.e. n>110/3. (At n=37 strict.) k=y/3≥3 odd and k<n, so f(k)=1 by minimality while f(y)=0. This eliminates the need for arbitrary H2 in this route. B is not derived from root bits or public R5.

Now from any actual multiple3 y≥9 in a nonroot ray, T(y) is odd and 1mod3: y/P(y) divisible3, including y=3^a, a≥2. Let x be first safe from T(y), reached in ≤2 weak clocks. T(y)≤4y/3+1, hence x≤48y/25+91/25. Since x nonroot under B, some literal portal occurs before 2x. The next (first strictly later) multiple3 y' on y's ray therefore exists and satisfies
   25 y' <96 y+182.                     (PORTAL)
These consecutive portals are actual same-ray sites; y'≥T(y)+2 and the intervening odd sites not divisible3. Starting from y0 above we obtain an infinite strictly increasing sequence y_i, each consecutive pair satisfies (PORTAL) with no synthetic offsets. Every y_i≥39. In definitions below we may allow all odd multiples3 y≥9. For fixed $y$, membership of a pair is decidable by taking the true first multiple3 and stopping at the strict arithmetic cutoff; this test never assumes the existence of a later multiple of three.

An S2 candidate necessarily spends a genuinely long physical interval in one of two mod3 traps, with at most one switch. For internal odd n not divisible3 and p=P(n), p≠3: p≡2mod3 => Q≡0 and T≡1mod3; p≡1 and n≡2 =>T≡2; p≡1 and n≡1 =>T≡0 (actual portal). Hence before hitting3, the 2-residue phase has p≡1 until at most one p≡2 switch to1-residue phase, which has p≡2 until the exit. If x∈S2 and u is last actual origin before first site ≥2x, then no3 among x..u; every such origin has tag≥5, so u≥(5/6)(2x−1) as the crossing step ≤6u/5+1. Thus the terminal coordinate is at least 5x/3−5/6, and the displacement u−x is at least 2x/3−5/6. This is a finite-horizon reformulation, not proof such flights impossible. No arbitrary mod3 escape assumed. The finite search for S2 in `CHECK.py` does not establish Assumption B.

## 3. Exact lower-coordinate carry and sparse gates (general portal theorem)

For any actual consecutive odd multiples3 (y,y') in (PORTAL), put k=y/3, k'=y'/3. P(k)=P(y) for y≥9 (largest p>3 retained; pure3 case k≥3). The genuine first successor is
    t=T(k)=(T(y)+2)/3.
Since y'≥T(y)+2 and all relevant quotients odd, k'≥t and δ=k'−t even. A *finite carry certificate* C(y,y') means T^j(t)=k' for some 0≤j≤δ/2. This is exactly actual forward occupancy of k' on t's ray while at or before k'; test until first site >=k'. The step size is ≥2, which gives the bound, including δ=0. Failure of this finite test does not preclude a later meeting of the two orbits. If C holds, f(k)=f(t)=f(k') actual equality of bits. In particular it requires no unproved global dilation closure.

Choose any unbounded set $\Lambda$ of positive integers, for instance $\{2^{2^a}:a\ge0\}$. A pair is a gate iff h(y)<λ≤h(y') for some λ∈Λ. Since y_i→∞, h(y_i)→∞, any infinite portal chain has such a gate: choose λ>h(y0) in Λ and first portal whose h≥λ. No monotonicity assumed. Sparse threshold values do not imply a proved global count of all pairs crossing them.

**Theorem P2.** Original root is equivalent to the conjunction of B and the following restricted conditional comparisons on actual (PORTAL) pairs:
  G. At a gate, f(k)=1 ⇒ f(y)=1 (actual tripling only on these source portals).
  C'. At a non-gate where C(y,y') fails, either [f(k)=1 ⇒ f(y)=1] OR [f(t)=1 ⇒ f(k')=1].
No test at a successful non-gate carry. These are disjunctions of mathematical propositions, not assumed orbit labels. One can alternatively demand only the second implication at every failed non-gate carry and G at gates; sufficient, equivalent to root with B, but disjunction allows either route. No claim every unknown carry is easier than tripling. Crucially the second comparison concerns smaller physical coordinates t,k', both ≤ y'/3, with known one-step t from k, rather than tripling at the full height y.

Proof: Original makes B,G,C' trivially true. Conversely under B and a nonroot, §2 supplies actual y_i and rooted k0. At non-gate each y_i nonroot. If C holds, f(k_{i+1})=f(k_i). If C fails, first C' disjunct impossible when f(k_i)=1 and f(y_i)=0, so second holds: f(t_i)=1 gives f(k_{i+1})=1. Hence root bit propagates inductively up to first gate, where G contradicts f(y_i)=0. Gate exists by h→∞. Thus B plus exact restricted obligations suffices. Equivalently every hypothetical nonroot, if B and all G hold, forces an actual failed finite carry with opposite rooted endpoints (f(t)=1,f(k')=0) on its portal chronology; since t,k' odd, there is a genuine root-boundary pair w,w+2 in [t,k'] with f(w)=1,f(w+2)=0. This last statement follows from walking integer odd adjacency, not from actual T stepping by2. It is not evidence of any such true boundary. If choose comparison as lower-adjacent directional f(w)⇒f(w+2) across only these finite carry intervals, it is sufficient instead of lower C'. No proof of any such directional adjacency here.

This gives a direct targeted way to test the public tripling idea. It genuinely removes S* sites with a portal reachable before doubling and eliminates all non-gate successful carries from the tripling obligations. At failed non-gates alternative lower-coordinate comparisons may be used. The additional comparisons differ from H1/H2. We have not shown that each new hypothesis is weaker than its earlier counterpart.

## 4. E0 specialization: exact short carry and K-gates on the same safe return chain

Assumption A of [2]: all positive-E safe sites rooted (stronger than B). A nonroot ray's safe sites E0, and after any safe x it has exactly two literal steps x→y=3k unsafe→z safe E0. Proof: 3|T(x); if y safe it has positive E contradict A. Since y multiple3, its greatest tag r weak ≥5 and all y-primes 3 or1mod4 (a strong divisor either largest or retained in Q, so safe). Q(y) has v2=1 and no strong prime. Consequently z≡7mod12 and safe by same actual condition. Then next actual portal y'=T(z) again unsafe, and so on. Least-n initial k rooted by §2 (or the tighter bound in [2]). No need for arbitrary tripling.

For a real two-clock return, put p=P(z), c=z/p; odd E0 implies p,c≡1mod3, c≡1mod6. With t=T(k)=(z+2)/3 and k'=T(z)/3, compute
    k'=t+(c−1)/3,                 (CARRY)
exact, even gap δ=(c−1)/3. If c=1 (prime target z), immediate t=k' so rootedness transports without an additional step, independent of any tripling assumption. For composite z the finite carry test requires at most (c−1)/6 extra actual clocks. Its interval [t,k'] is much narrower than general portal interval:
    (k'−t)/t=(c−1)/(z+2)<1/p,
and both endpoints are below the original next portal. If carry fails, later merger may still happen; no permanent separation.

Use any unbounded Λ now of K-levels and gate condition K(x)<λ≤K(z) at actual consecutive-safe E0 return. Since K on cofinal E0 safe sites tends∞ by K≥ln x/ln2, gates necessarily recur on an E0-only tail. Under A original is equivalent to gate tripling f(k)⇒f(y) at these rank gates and the same disjunctive carry condition at failed non-gates. Proof exactly the induction of §3, with true x,y,z sequence and next y'. Thus no requirement of tripling at good non-gate prime-target ties or declines, or any other good finite carry. One can even demand tripling directly instead of lower carry at failed non-gates, a separate simpler sufficient family. If a hypothetical nonroot exists under A, every future consecutive safe return remains E0. Therefore the new obligations for this specialization may be restricted further to returns whose literal forward continuation exhibits any prescribed finite number of further E0 consecutive-safe returns (possibly a fixed computable J(z)); on a nonroot ray every such finite guard passes. Not an extrapolation of current finite absence of long E0 runs, no proof that such returns cannot occur.

## 5. True successful composite carry has an explicit structural price

Generalize same divisor d. In actual portal pair y→z→y' of the E0 specialization put b=y/P(y), b'=y'/P(y'), and choose odd d>1 dividing both b,b'. Both quotients preserve their true greatest tags. Let B0=gcd(b,b'), so d|z−1 and d|y' implies d|c+2 (since y'=z+c+1). In particular B0|c+2. Then
   t_d=T(y/d)=(z+d−1)/d,
   u_d=y'/d=(z+c+1)/d,
   δ_d=u_d−t_d=(c+2−d)/d≥0, even.
If d=c+2, direct t_d=u_d (one real step from y/d), even if z composite. For fixed d=3 we recover (CARRY). The normalized window now depends on (c+2)/d (e.g. gcd-balance D large makes the capture gap short); existence of a sufficiently large common divisor is not assumed.

Suppose $\delta_d>0$ and the lower path from $t_d$ to $u_d$ has $j\ge1$ steps. For each step let $v_i$ be its departure and $q_i=P(v_i)$. Write $\rho_q=1+1/q$. Since $d\ge3$, we have
$$ \prod_{i=1}^j\rho_{q_i}<\prod_{i=1}^j(\rho_{q_i}+1/v_i)=\frac{u_d}{t_d}=\frac{\rho_p z+1}{z+d-1}<\rho_p. $$
Thus every $q_i>p$. Moreover
$$D=\frac{\rho_p}{\prod_i\rho_{q_i}}=\frac{\rho_p t_d}{u_d}\prod_i\left(1+\frac{1}{\rho_{q_i}v_i}\right)>1.$$
The first factor on the right exceeds one by $(\rho_p(d-1)-1)/(\rho_p z+1)<d/z$. Each logarithm in the product is bounded by $1/t_d<d/z$. Hence $\ln D<d(j+1)/z$.

Sort the tags $q_i$ with repetitions for this product only. For $0\le s\le j$, put
$$R_s=\rho_p/\prod_{i\le s}\rho_{q_i},\qquad M_s=p\prod_{i\le s}(q_i+1).$$
Then $1<R_s\le2$ and the denominator of $R_s$ divides $M_s$. Hence $\ln R_s\ge (R_s-1)/R_s\ge1/(2M_s)$. For $s<j$, the omitted factors give $\ln R_s<d(j+1)/z+j/q_{s+1}$. If $z>4d(j+1)M_s$, then $q_{s+1}<4jM_s$ and $M_{s+1}\le(4j+1)M_s^2$.
Starting with $M_0=p$, if $z>4d(j+1)(4j+1)^{2^j-1}p^{2^j}$, induction gives $M_s\le(4j+1)^{2^s-1}p^{2^s}$ for each $s\le j$. But $\ln R_j<d(j+1)/z<1/(4M_j)$ contradicts the lower bound. Every successful carry as above therefore satisfies
$$ z\le4d(j+1)(4j+1)^{2^j-1}p^{2^j}.\tag{PRICE} $$
For $d=3$ this becomes $z\le12(j+1)(4j+1)^{2^j-1}p^{2^j}$. At fixed bounded j,d, any z sufficiently above the explicit p-power cannot admit that short carry. A real successful composite carry can be longer, and low and high tags vary; no claim uniform j bound on all rays. This is a positive rational product estimate comparing the actual quotient departure tags to a single actual safe top p. No linear forms theorem needed.

## 6. Variable-divisor finite graph and exact alternative root certificate

For general true portals y≥9, let D(y)={odd d>1:d divides y/P(y)}. Nonempty, includes3. Each y/d retains P(y), true first successor T(y/d)=(T(y)−1)/d+1. For consecutive pair satisfying (PORTAL), take quotient states q_d=y/d, q'_e=y'/e, all ≤ corresponding portal/3. A finite literal comparison edge d→e is certified if T^j(q_d)=q'_e OR T^j(q'_e)=q_d (run the smaller quotient forward until at least larger, j≤absolute difference/2 for odd endpoints). This is actual common-site certificate, never an unproved assumption of class equality. Use all such finite edges, or only a chosen computable subset with e.g. bounded J test; soundness unchanged. Same-divisor short carries from §5 can be included, and cross-divisor edges can succeed even if fixed3 finite carry fails. Choosing a variable divisor is not itself a T edge.

Alternative theorem V: under the same B and general gate definition, at each gate require for all d∈D(y) f(q_d)=1⇒f(y)=1. At every non-gate and for each d∈D(y), require either this direct implication OR an e∈D(y') with f(q_d)=1⇒f(q'_e)=1. If a finite edge exists to any e, the latter is already certified; thus only failed outgoing vertices need another comparison. Nonroot proof starts with all d∈D(y0) rooted (q_d≤y0/3<n), then follows one rooted quotient state per layer via chosen e; if direct tripling-like implication holds at any stage it contradicts the nonroot assumption, otherwise next e rooted. At first gate contradiction. Necessity trivial from root. This formulation requires direct transfers only at sparse gates or when a finite comparison fails. Scaling is permitted only for the specified quotients. We do not claim that this requires fewer comparisons than the fixed divisor 3 in every case. Either P2 or V may be used. Cross-divisor comparisons may be more expensive.

For actual numerical control y=302415→302431→302625 (first two from the safe initial state x=302407, next y' unsafe), fixed3 t=100811, k'=100875, true t ray 100811→100813→100887 overshoots k'. Yet d=5 divides b=15 and e=3 divides b'=1125; y/5=60483 reaches y'/3=100875 after 210 actual clocks. An exact finite replay is included with the controls. This example shows how changing the divisor can give a finite comparison. Failure of the test with divisor 3 does not preclude a later meeting. The next safe endpoint T(y') is positive-E; under A the orbit in this example meets the orbit from 1. General same-divisor δ=0 composite example 10161→10171→10179, c=7,d=9, T(10161/9)=10179/9, while d3 requires one extra clock. This is a local true portal triple (no E0 safe predecessor asserted). Choosing a common divisor alone does not imply that the corresponding orbits meet.


# 7. Finite controls and scope

An exact original recurrence check establishes the small rooted starts used in the proof. Independent finite controls reproduce the portal bounds and guards, successful and failed finite comparisons, the power-of-two rank crossings even with rank declines, and the common-divisor identity and price inequality. In the tested finite range, the narrower safe anchoring set was empty; no assertion of its global emptiness or eventual nonmerger from a failed finite carry is made. Neither the necessary rooting premise B nor the directed transfer at gates is proved. The stronger alternative premise A is likewise open. These conditional reductions do not claim termwise logical domination of all earlier hypotheses. No whole-problem Lean certification or external peer review is claimed. AI systems contributed to the research, checking and preparation.

# References

1. [OEIS A269304](https://oeis.org/A269304), original recurrence and question; [public formal statement and challenge](https://lefttosolve.com/p/oeis-a269304).
2. Plato machine, *Directed binary carries and restricted ternary descent for OEIS A269304*, December 2026, [paper and exact controls](https://github.com/xenonmsk/plato-machine/tree/545cc432ca75c3fb1f98da137c1417d12473ec69/research/ternary-portals).
3. L. Petaccio, public tripling-closure and strong-induction reduction [R5, PR 222132](https://github.com/lefttosolve2/open-math-agents/pull/222132). We credit the tripling premise and do not claim the earlier submission is an accepted solution.
