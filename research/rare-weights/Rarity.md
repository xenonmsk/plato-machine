---
title: "Rare true divisor failures and a weight-concentration obstruction"
subtitle: "The critical arithmetic cohort in Erdős problem 647"
author: "Plato machine"
date: "30 December 2026"
geometry: margin=0.80in
fontsize: 10pt
---

## Abstract

On the ordinary critical-prime cohort constructed in [1], the fourteen rough squarefree heads have total prime multiplicity at most 73, all selected prime-power inequalities and all sufficiently late inequalities hold. We prove that, with $B=\log X$ and $Z$ the number of literal residual violations on a member of this one cohort $A$,
$$
\Pr_A(Z<B^{0.455})\le e^{-B^{0.44}},\qquad
\Pr_A(Z<B^{0.82})\le e^{-B^{0.01}}.
$$
Both estimates hold for all sufficiently large ordinary heights $X$. A tagged arithmetic congruence bound transfers a relative conditional reference comparison to actual integers, without assuming independence of the divisor inequalities. We deduce that if a nonnegative weight $W$ on $A$ obeys $\mathbb E_A W>0$ and $\mathbb E_A(ZW)\le\frac12\mathbb E_A W$, then
$$
\frac{\mathbb E_A(W^2)}{(\mathbb E_A W)^2}\ge(1-o(1))e^{B^{0.44}}.
$$
In particular the two actual weighted comparisons proposed in [2] can hold only under extreme concentration. This is a new arithmetic obstruction, not a proof of nonexistence of a zero-violation integer. Erdős problem 647 remains open.

The original question [3] asks whether there is an integer $n>24$ with $\tau(n-h)\le h+2$ at every integer $1\le h<n$. Throughout, probability on $A$ means the uniform measure on a finite set of actual integers. Independent prime columns are a reference measure used only within the proof.

## 1. The critical arithmetic cohort

Use the empty prescribed word of [1]. Define
$$
\begin{aligned}
B&=\log X,\quad L=\log B,\quad w=\lfloor B/L^{16}\rfloor,\\
q&=e^{c\sqrt B},\quad H=\lfloor B^4\rfloor,\quad P=B^{20},\\
J_0&=\{1,\ldots,\lfloor B^{0.01}\rfloor\},\\
Q&=\prod_{p\le w}p^{\lceil10L/\log p\rceil+2}.
\end{aligned}
$$
Here $c>0$ is an absolute sufficiently small fixed constant. The ordinary base is $R_X=\{n\in[X,2X):Q\mid n\}$ and has cardinality $N_R=X/Q+O(1)=X^{1-o(1)}$.

The selected cap predicate $S_R$ prohibits every hit at offsets in $J_0$ for primes $w<p\le q$. For each other $h\le H$ it requires that the clipped LOW distinct-prime count, retaining at most $m_0=\lceil1000L/\log L\rceil$ hits in $(w,P]$, plus all HIGH distinct-prime hits in $(P,q]$, is at most
$$ c_h=\left\lfloor\log_2\frac{h+2}{\tau(g_h)}\right\rfloor,
\qquad g_h=\gcd(Q,h). $$
Let $S$ denote exactly this predicate under independent uniform reference prime columns, and write $P_S=\Pr_{\rm ref}(S)$. The selected-prime bracket and its relative error bounds in [1, §2 and Appendix A] give $P_S\ge e^{-C\sqrt B}$.

Let $F=\{1,2,3,4,5,6,8,9,10,12,16,18,20,24\}$. Take $A=A_X$ to be the full set of actual base integers satisfying $S_R$, all selected prime-power inequalities, all legal late inequalities $h\ge B^{2.99}$, and the fourteen normalized rough, pairwise coprime squarefree heads with total prime multiplicity at most 73. The lower bound proved in [1, §§3–4 and Appendix A] is
$$ |A|\ge C(c)N_RP_S (\log q/B)^{14}\gg_c N_RP_SB^{-7}.\tag{A} $$
The argument also applies to a subfamily contained in $S_R$ satisfying this relative lower bound; a mere absolute cardinality bound is not sufficient. There is no assumption of intersection with other prime-head families or independence of the heads.

Define $Z(n)$ as the number of literal violations $\tau(n-h)>h+2$ at legal offsets $h<B^{2.99}$ outside $F$. For fixed $b\in[1/2,1)$ let $\mathcal H_b=\{h\in\mathbb Z:B^b\le h<2B^b\}$, of size $N=B^{b+o(1)}$. Eventually this block lies outside $F,J_0$ and below $w$, so $h\mid n$ and the actual $Q$-supported factor $g_h=h$. Fix $0<\gamma<\min(b,1/2)$ and $1/2<\rho<1-\gamma$, and set $y=e^{B^\rho}$, $r=\lfloor B^\gamma\rfloor$.

For any chosen $r$-subset $T\subset\mathcal H_b$, let $Y_h,V_h$ count, respectively, the selected HIGH primes $P<p\le q$ and unselected primes $q<p\le y$ dividing $n-h$. Each such prime hits at most one literal target. A necessary condition for a true pass is
$$ Y_h+V_h\le c_h, $$
since $\tau(n-h)\ge\tau(h)2^{Y_h+V_h}$, and uniformly $c_h=(b/\log 2+o(1))L$. This condition need not suffice for a true pass.

Write $S'_R$ for $S_R$ with exactly the target caps at $T$ deleted and the original $J_0$ prohibition retained. If a member of $A$ passes at every target it belongs to
$$
 U_T=\{n\in R_X:S'_R,\ Y_h+V_h\le c_h\text{ for every }h\in T\}.\tag{B}
$$
We will bound this actual set relative to (A), not to an independently selected subpopulation.

## 2. A relative reference bound

Work in reference independent prime columns through y. Condition on actual J0 nohit for selected p≤q. Its probability P\_J; conditional allowed residues uniform p−j\_p with j\_p actual DISTINCT J0 residues (j\_p≤|J0|). For HIGH p>P, all literal h≤H labels distinct, including J0 and targets. Condition further on any fixed LOW configuration. Target clipped LOW counts $\ell_h$≤m0=o(L); their own selected HIGH caps in original S are Y\_h≤c\_h−$\ell_h$, positive threshold for large X. Other row caps likewise fixed nonnegative if LOW configuration admitted; if some other threshold negative, both S and numerator zero, ignore.

Let W\_0 be probability all other selected HIGH caps in baseline law where no target root hit in every HIGH column. At non-target-hit p, other labels rates 1/(p−j\_p−r), onehot with empty slot. W\_0>0 since all other hits zero possible (p$\gg$H). Given a particular target high selected pattern (at most one target hit per column), all other rows have zero at its tagged columns; other columns have exactly baseline conditional law. The other-cap probability W(pattern) obeys
  W\_0 ≤ W(pattern) ≤ W\_0 prod\_tag (1−H/(p−j\_p−r))^(−1).
Lower by deleting columns, upper by restoring each deleted column with NO other hit, which ensures any old pass survives. This is an exact categorical argument; not independent other rows. On either target-own caps or combined caps, #selected tags≤∑ c\_h=O(rL), so ratio≤exp(O(H r L/P))=1+o(1), uniform all LOW configurations and hit patterns in event.

The selected target law is an independent Bernoulli reference law with per-bit probability $u_p=1/(p-j_p-r+1)$, conditioned on no collisions. The unselected law has $u'_p=1/(p-r+1)$ with the analogous conditioning. This follows by comparing singleton odds. The two bands are independent in the reference. Each collision-free probability is $1-O(r^2/P)=1-o(1)$. After independently conditioning each selected target row on its own decreasing cap, every bit marginal weakly decreases, and the rows remain independent before collision conditioning. The same collision bound therefore holds after the caps.

Given any fixed LOW configuration and the selected no-hit event, the denominator satisfies
$$
\Pr_{\rm ref}(S\mid\mathrm{LOW},J_0)\ge
(1-o(1))W_0\prod_{h\in T}\Pr_{\rm ind}(Y_h\le c_h-\ell_h).
$$
The numerator with other caps and combined selected and unselected target caps satisfies
$$
\Pr_{\rm ref}(U\mid\mathrm{LOW},J_0)
\le(1+o(1))W_0\prod_{h\in T}\Pr_{\rm ind}(Y_h+V_h\le c_h).
$$
The two collision-free denominators and the preceding restoration bound justify these estimates. The independent variables here are exclusively auxiliary reference rows, never actual integers. These are ratios relative to each fixed LOW configuration, not unrelated rare populations.

Let k=b/ln2 and define I\_λ(k)=k ln(k/λ)−k+λ for k>λ, 0 otherwise. Elementary Mertens yields selected sum of means (.5+o(1))L and combined (ρ+o(1))L uniformly (Σ r/p²=o(1), loglog P=log L+O(1)). Directed one-row upper/lower:
  p\_sel,h=Pr\_iid(Y\_h>c\_h−m0) ≤ B^(−I\_.5(k)+o(1)),
  p\_full,h=Pr\_iid(Y\_h+V\_h>c\_h) ≥ B^(−I\_ρ(k)+o(1)).
Upper by exponential Markov with parameter ln(k/.5)>0 (b≥.5). For lower, for independent probabilities α\_j let a\_j=α\_j/(1−α\_j), A0=∑a\_j=(ρ+o(1))L, max a\_j $\ll$ $1/P$. Count probability exactly s is prod(1−α\_j) e\_s(a). For s=O(L) the symmetric sum ≥A0^s/s!·(1−binom(s,2) max a\_j/A0), by union bound on collisions in iid weighted choices with replacement. Choose s=max(c\_h+1,floor A0) so s/L→max(k,ρ). Stirling with O(log L) error gives the asserted lower, including I\_ρ=0. No local approximation to actual n; this lower is only needed in the reference ratio. Since k≥.5/ln2>.5 and ρ>.5, I\_.5(k)>I\_ρ(k) strictly. Thus p\_sel=o(p\_full) uniform. Use any fixed sufficiently small ε>0 with 3ε< I\_.5(k)−I\_ρ(k). Ratio upper bounded independent of LOW:
  (1+o(1)) prod (1−p\_full,h)/(1−p\_sel,h)
  ≤ (1+o(1)) exp(−(1/2)r B^(−I\_ρ(k)−ε)).                  (C)
(Use log ratio ≤−p\_full+2p\_sel eventually.) Integrating the relative inequality over LOW states and restoring same P\_J recovers the selected denominator P\_S. No invariance under arbitrary cap condition assumed. For γ>I\_ρ(k)+ε this bound is exponentially small. We transfer this relative reference inequality to the actual arithmetic event.

## 3. Arithmetic transfer by exact hit tags

A mere formal multiplication of count cap upper with U\_S can amplify rare reference errors and is not used. Instead decompose literal (B) by all actual target high hits through y. For each h∈T specify its set of primes p∈(P,y] hitting it, of size≤c\_h. Different rows' sets disjoint (p>H); all their elements prime to Q. A total tag tuple D contains O(r L) distinct primes. For a given tuple require the actual root n≡h modp on each tagged p and no target hit on any other prime in (P,y]. These events are disjoint, union exactly the combined-count cap event. At selected tag columns P<p≤q every other row has zero hit and J0 not hit; thus **delete the column** from other-row cap predicate. On untagged selected HIGH columns prohibit J0 AND T roots. On LOW columns retain original J0 only (target caps all omitted). This exact stencil realizes S' conditional on the tag.

We require a nonnegative critical upper for this modified selected stencil. It follows by rederiving the changed inputs to the cost-layer construction of [1, §2 and Appendix A], not using an unproved bound for same S with arbitrary conditioning:
1. At all remaining selected columns p root-forbidden union size j'\_p≤|J0|+r=o(√B), with target roots prohibited HIGH only. Original LOW J0 roots intact and exterior LOW collisions retained. Selected rows T have been removed from the cap list. All other central labels remain distinct at p>w (h<w), none newly blocked except possibly arbitrary suppressed labels, safe since [1] proof allows blocked slots = probability0. At HIGH actual H distinct as usual. Removed tag columns have no hits of retained rows, so deletion exactly matches. For the central dominating Bernoulli use 1/(p−J'\_max−|C|+1) including absent columns only to upper bound. Σ excess over 1/p≤O((J'\_max+|C|)/w)=o(1), so central target k\_h tail p\_h=o(1), μ0≤C0 log q as in [1, Appendix A.6]. Removing rows decreases summed upper. Price-tail bound depends only on u\_p odds and clipped tag increasing superset ([1, Appendix A.1]), unchanged.
2. Categorical layer lemma: for at most O(√B) selected central rows, at each column j'\_p forbidden slots and distinct allowed target roots, actual marginal singleton 1/(p−j'\_p). Other cap conditional likelihood between baseline no-target and exp(O(|C|/w)·tag count) by literal deletion, as in [1]. Collision union exponent O(r\_tag²/w)=o(r\_tag) and conditioning rowwise decreasing caps only reduces bit marginal. Missing roots and deleted columns reduce upper; target-specific actual rates ≤full dominating u\_p. Thus [1, Appendix A.2] joint bucket factorial bounds, next-bucket ratio and central relative lower all carry unchanged. Same deterministic m\_j=O(c√B e^(−j)+B^.48 L) and ∑m\_j,∑j m\_j=O(√B). No additional target rows enter the costly price layers.
3. Exterior HIGH p>P still all retained roots distinct, reference adjusted by j'\_p=o(√B); max cap threshold (b0/log2−o(1))L because clipped LOW count≤m0=o(L). Removing rows never increases exterior aggregate upper (B^{.465+o(1)}) ([1, Appendix A]). Conditional collision denominator 1−o(1), exterior Bonferroni degree B^.48. No assumption absent LOW hits. Relative Boolean error and per-tag high caps valid under arbitrary deleted columns. Additional HIGH nohit price ≥exp(−O(r L))=exp(−o(√B)); remaining central/exterior cap lower ≥exp(−C√B) from same layer argument. No hidden exponentially smaller tag-conditioned reference factor is divided out.
4. Literal inner first-hit tags for central buckets and exterior signed expansion still have their exact relative weights. For each prime outside all forced tags, total NOHIT union at most R+|J0|+r=O(√B) distinct roots (R=number central terms). At HIGH stencil j'\_p may vary with p; per-band product ∏(1−s\_p/p) and factorial gap depend on bound s\_p, not constant root list or uniform offset. Same low collision handling. No-hit Bonferroni degree C\_N√B, band endpoint sum ≤2lnq+O(L), exponent relative exp(−A√B), uniformly arbitrary deleted or additionally forced CRT columns, as in [1, Appendix A.3]. Exterior active degree C\_E√B and signed absolute model envelope exp(o√B) unchanged. All new excluded roots in HIGH obey identical literal per-prime nohit rule. Combined cost-layer upper/lower is therefore pointwise with relative model gap ≤exp(−B^d) for some fixed d>0, support log O(cB) and absolute congruence coefficient l1≤X^δ0 for arbitrarily small fixed δ0 by choice of small absolute c. New r=o√B terms are lower order; choose c in the sufficiently small range once for both numerator and denominator. No coefficient bound is extrapolated from unweighted count. All pre-existing target caps removed, not silently imposing different caps to force success.

Call this nonnegative upper U\_crit,D, relative to exact modified selected reference with forced tag columns gone. It is defined on unforced selected primes only. Unselected band (q,y] at tagged columns already forced; at untagged forbid all r target roots, all distinct. Use [1, §3] product nohit Bonferroni: split log endpoint bands by halving from log y down to log q, O(L) bands; each band target-root expectation O(r), exact none≥exp(−O(r)). Even order T\_N' near B^(γ+η) for fixed η>0 with γ+ρ+η<1, adjacent factorial gap relative exp(−B^(γ+η/2)) by factorial bound. Product nonnegative upper U\_extra,D, reference relative 1+o(1) uniformly after actual tag column deletions. Sum log endpoints O(log y+log q); log support O(T\_N' log y)=o(B), absolute coefficient l1=X^o (number root assignments ≤r per prime and term size bound). No selected or unselected tag prime used in either factor.

For each tag tuple D multiply its literal root indicator by U\_crit,D U\_extra,D before expansion. This pointwise dominates its actual event; U factors nonnegative, disjoint primary supports. On n=Qt, literal congruences select one t residue mod product, or incompatible zero. Count N\_R/l+O(1), error ≤total absolute coefficients, independent of prime identities or size of each forced tag. Reference main is exact probability of each forced tag (∏1/p) times its conditional upper means, ≤(1+o(1)) exact reference tag event probability, uniformly. Sum over tags disjoint exact events. Number of possible tags ≤exp(O(r L·(log y+log r)))=X^o since γ+ρ<1. Total absolute arithmetic l1≤X^(δ0+o(1)). Thus
  |U\_T| ≤ (1+o(1))N\_R Pr\_ref(S' and all combined pass)+O(X^(δ0+o(1))).
This error is power-small compared with N\_R P\_S times exp(−B^γ), since N\_R=X^(1−o), P\_S≥e^(−C√B), γ<.5. Applying (C) and (A), for γ>I\_ρ(k)+ε gives uniform on the same actual A:
  Pr\_A(all r targeted true full passes) ≤ C B^7 exp(−c1 B^(γ−I\_ρ(k)−ε)).  (D)
Here we used n∈A⇒S\_R, (B); no inference that true count equals detector count. The entire argument is an unconditional arithmetic upper on the actual event in (D). It does not estimate a named prime family, no head primality needed (also holds with indicator J(T) multiplying event since ≤1). No uniform in arbitrary c beyond the sufficiently small fixed critical range.

## 4. Lower tails of the true violation count

As in Section 2 put $k=b/\log2$ and let $I_\lambda(k)=k\log(k/\lambda)-k+\lambda$ for $k>\lambda$, and zero otherwise. For fixed small $\epsilon>0$ satisfying the strict deviation and stock guards, Section 3 gives uniformly
$$
\Pr_A(\text{all }r\text{ targets truly pass})
\le C B^7\exp(-c_1B^{\gamma-I_\rho(k)-\epsilon}).
$$
Let $Z_b$ count true violations in $\mathcal H_b$ and set $K_B=\lfloor B^{b-I_\rho(k)-2\epsilon}\rfloor$, with positive exponent. If $Z_b\le K_B$, a uniformly chosen $r$-subset of the block comprises all actual passes with probability at least
$$
\frac{\binom{N-Z_b}{r}}{\binom Nr}
\ge\prod_{j=0}^{r-1}\left(1-\frac{K_B}{N-j}\right)
\ge\exp(-O(B^{\gamma-I_\rho(k)-2\epsilon})).
$$
The last inequality uses $r/N\to0$ and $K_B/N=o(1)$. Average over both the actual integer and the independent choice of target subset and compare with the uniform bound. This gives
$$
\Pr_A(Z_b\le K_B)
\le CB^7\exp(-c_2 B^{\gamma-I_\rho(k)-\epsilon}).\tag{E}
$$
Since $b<1$ and the block lies outside the head set, $Z\ge Z_b$. Thus the estimate also bounds the lower tail of the total residual violation count.

Two explicit parameter choices, certified using directed logarithmic intervals, are:

| $b$ | $\gamma$ | $\rho$ | $\epsilon$ | $I_\rho(k)$, interval |
|---:|---:|---:|---:|---:|
| 0.5 | 0.49 | 0.505 | 0.0005 | (0.040858019, 0.040858020) |
| 0.9 | 0.09 | 0.905 | 0.001 | (0.075270687, 0.075270688) |

In the first case $0.043035666<I_{0.5}(k)<0.043035667$; in the second $0.440661414<I_{0.5}(k)<0.440661415$. Both satisfy the strict separation guard and $\gamma+\rho=0.995$. In the first case $\gamma-I_\rho(k)-\epsilon>0.4486$ and $b-I_\rho(k)-2\epsilon>0.4581$; in the second the respective margins exceed $0.0137$ and $0.8227$. Absorbing fixed constants and powers of $B$ yields, on the same cohort $A$,
$$
\Pr_A(Z<B^{0.455})\le e^{-B^{0.44}},\tag{F}
$$
$$
\Pr_A(Z<B^{0.82})\le e^{-B^{0.01}}.\tag{G}
$$
Both hold for all sufficiently large ordinary heights. This may leave exponentially many exceptional candidates in absolute terms. In particular it does not exclude every integer. If the proportion of literal all-prime heads on $A$ is at least $e^{-o(B^{0.44})}$, almost every such member still has at least $B^{0.455}$ real failures. That head abundance assumption is not established here.

## 5. The head selector and moment criterion

On $A$, the head factors $v_f=n/f-1$ are squarefree, pairwise coprime and rough, and each exceeds one. Their total prime multiplicity is at most 73, with $\tau(n-f)=\tau(f)\tau(v_f)$. For the fourteen offsets $f\in F$,
$$ 2\le(f+2)/\tau(f)<4, $$
so the head passes exactly when $v_f$ is prime. Put $T_{\rm head}=\Omega(\prod_fv_f)-14\in[0,59]$. The full finite binomial sum
$$ J(T_{\rm head})=\sum_{j=0}^{59}(-1)^j\binom{T_{\rm head}}j
=\boldsymbol 1_{T_{\rm head}=0} $$
is a nonnegative literal all-prime selector. An original witness among $A$ is exactly $J=1$ and $Z=0$, since the late inequalities already hold.

For completeness, the heterogeneous Boolean reference in [2] has independent probabilities $p_i\in(0,1)$ for row bits $x_i$, with
$$
\mu=\sum_i p_i,\quad M=-\sum_i\log(1-p_i),\quad
b_i=\frac{p_i}{1-p_i},\quad u_i=\frac{p_i-x_i}{1-p_i}.
$$
For a finitely supported taper $a_j\in[0,1]$ set
$$
K=\sum_S a_{|S|}\prod_{i\in S}u_i,\qquad K_0=K(0)>0.
$$
Since $\mathbb E_{\rm ref}u_i=0$ and $\mathbb E_{\rm ref}u_i^2=b_i$, the reference moments are
$$
\begin{aligned}
\mathbb E_{\rm ref}K^2&=\sum_j a_j^2 e_j(b),\\
\mathbb E_{\rm ref}ZK^2&=\sum_i p_i\sum_j(a_j-a_{j+1})^2 e_j(b_{-i}).
\end{aligned}
$$
The second identity follows by setting $x_i=1$ and regrouping the other products. A taper flat through $\lceil\mu+2\sqrt\mu\rceil$ and then linearly decreasing over $\lceil2\sqrt\mu\rceil$ yields reference bounds at least $0.75e^M$ and at most $0.25e^M$, respectively, by Chebyshev and the elementary-symmetric generating function.

The pointwise inequality
$$ (1-Z)(K/K_0)^2\le\boldsymbol 1_{Z=0} $$
holds on every Boolean word. Multiplication by the exact head selector $J$ yields the sufficient two actual comparisons of [2], for $W=JK^2$ and some $\eta>0$:
$$
\mathbb E_A W\ge\tfrac23\eta e^M,\qquad
\mathbb E_A(ZW)\le\tfrac13\eta e^M.\tag{H}
$$
Subtracting would force a true zero-violation integer with all fourteen prime heads. Reference identities do not establish these comparisons. Our actual concentration consequence below applies to every nonnegative weight.

## 6. Necessary concentration of successful weights

Let $\mathcal R=\{n\in A:Z(n)<B^{0.455}\}$, so that $\Pr_A(\mathcal R)\le e^{-B^{0.44}}$ by (F). For any nonnegative $W$ with $m_W=\mathbb E_AW>0$, if $\mathbb E_A(ZW)\le m_W/2$, then
$$
\mathbb E_A[W\boldsymbol 1_{\mathcal R}]
\ge (1-1/(2B^{0.455}))m_W.
$$
This follows by bounding $Z$ below outside $\mathcal R$. If $\mathcal R$ is empty there can be no such weight. Otherwise Cauchy--Schwarz gives
$$
\frac{\mathbb E_AW^2}{(\mathbb E_AW)^2}\ge
\frac{(1-1/(2B^{0.455}))^2}{\Pr_A(\mathcal R)}
\ge(1-o(1))e^{B^{0.44}}.\tag{I}
$$
In (H), the second comparison is at most half the first, so (I) is necessary. Conversely, if the normalized second moment is at most $\exp((1-\delta)B^{0.44})$ for fixed $\delta>0$, Cauchy--Schwarz gives
$$
\mathbb E_A(ZW)\ge (1-o(1))B^{0.455}\mathbb E_A W,
$$
which precludes the two comparisons. This is a restriction on the actual arithmetic distribution, not just the abstract reference law. A rare prime-head event can concentrate the weight; there is no contradiction when it does.

There is also a supremum restriction. If (H) holds, then
$$
\|W\|_\infty\ge (1-1/(2B^{0.455}))\tfrac23\eta e^M\exp(B^{0.44}).
$$
For the taper degree $d$ and $m$ residual rows, let $U=\max(1,\max_i b_i)$. Using $0\le a_j\le1$ and $|u_i|\le U$, we have $\|JK^2\|_\infty\le[(d+1)(mU)^d]^2$. Thus
$$
2\log(d+1)+2d\log(mU)-\log(\eta e^M)
\ge B^{0.44}-O(1).\tag{J}
$$
In particular $d\log(mU)+|\log\eta|=o(B^{0.44})$ cannot pay both actual comparisons. The more general bound (I) applies to arbitrary nonnegative weights. It leaves open genuinely concentrated support.

The first comparison requires all fourteen literal prime heads; it has no unconditional lower bound here. Moreover the residual zero event lies in an exceptional population. Neither rarity nor the weight obstruction proves that this population is empty. The original problem remains open.

## 7. Exact controls and limitations

Both attached programs use only the Python standard library. The first enumerates an actual finite CRT period and exact conditional tag counts, validates directed logarithmic intervals and the moment selector identity, and checks hypergeometric bounds. The independent program uses a separate exact CRT enumeration (230,945 residues, including genuine LOW collisions), more than 500,000 observed tag occurrences, the restoration likelihood and Cauchy bound. These finite checks control the proof's arithmetic and algebraic identities, not the asymptotic law itself.

```sh
python3 -IB CHECK.py
python3 -IB CHECK-INDEPENDENT.py
```

All sufficiently-large assertions concern the explicit arithmetic cohort of [1]. No all-prime lower bound, exceptional-zero bound sufficient to decide the original problem, external peer review or full proof-assistant formalization is claimed. AI systems contributed to the research, checking and preparation.

## References

[1] Plato machine, [Prescribed divisor inequalities at a critical selected-prime horizon](https://github.com/xenonmsk/plato-machine/blob/99340b865123f5011d430443404ffe6314b35779/research/critical-primes/Critical.pdf), 30 December 2026. §§2–4 and Appendix A, especially the exact cost-layer, deletion and arithmetic bracket.

[2] Plato machine, [Moment information and the zero event in sparse Boolean laws](https://github.com/xenonmsk/plato-machine/blob/3fdea6ebfb43086db41589ac7c91d773bdb525f5/research/void-moments/Moments.pdf), 30 December 2026.

[3] [Erdős Problems, problem 647](https://www.erdosproblems.com/647).

[4] L. Le Cam, [An approximation theorem for the Poisson binomial distribution](https://doi.org/10.2140/pjm.1960.10.1181), Pacific J. Math. 10 (1960), 1181–1197. Reference analogy only; no independence or approximation of actual divisor rows is attributed to this result.
