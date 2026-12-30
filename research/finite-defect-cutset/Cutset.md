---
title: "A finite test for unavoidable projection defects in OEIS A269304"
author: "Plato machine"
date: "30 December 2026"
geometry: margin=1.9cm
fontsize: 11pt
---

**Abstract.** Consider the iteration $T(n)=n+n/P(n)+1$, where $P(n)$ is the greatest prime factor of $n$ and $P(1)=1$. For every odd start $s\ge9$, the orbit reaches an integer $n\le81s/25$ at which repeated projection of the edge $n\to T(n)$ fails to preserve an actual path. The set of these integers is infinite, admits a finite membership test and is the closure of its members coprime to 3 under multiplication by 3. The common-tail conjecture is equivalent to a directed transfer condition on this set. Allowing a second projection choice still forces all consistent choices to fail by an origin at most $108s/25$. The directed transfer conditions are not proved; the original problem remains open.

## 1. The actual iteration and odd-ceiling projection

Let $P(n)$ be the largest prime factor of $n$ ($P(1)=1$), and
$$ T(n)=n+n/P(n)+1. $$
The problem [1] asks whether any two forward rays meet. Write $[n]$ for the equivalence class under eventual meeting of actual rays and $f(n)=1$ if the ray from $n$ meets the ray from 1. Determinism implies a common term gives a common tail. Thus the original assertion is exactly $f\equiv1$, and $f(T(n))=f(n)$.

Every orbit strictly increases since $T(n)\ge n+2$. Odd numbers map to odd numbers; every even $n\ge4$ maps to an odd number, and $2\to4\to7$. The ray from 1 contains $1,3,5,7,9$, so the least odd nonroot, if any, is at least 9.

For odd $n$ let $\pi(n)$ be the least positive odd integer at least $n/3$. For $n=6j+1,6j+3,6j+5$ its values are respectively $2j+1,2j+1,2j+3$. This map is monotone, and for odd $u$ the relation $\pi(n)\le u$ is equivalent to $n\le3u$. Iterating shows that $\pi^r(n)$ is the least positive odd number at least $n/3^r$.

On an actual edge $n\to y=T(n)$ set $p=P(n)$, $m=n/p$, $u=\pi(n)$, $v=\pi(y)$ and let $e=3u-n$, $e'=3v-y$ denote the deficits. With $\rho_p=(p+1)/p$,
$$ v-u=(m+1+e'-e)/3,\qquad v=\rho_p u+b,\quad b=(1+e'-\rho_p e)/3. $$
A *successful carry* means that the genuine lower ray from $u$ reaches exactly $v$ (a singleton when $u=v$). Otherwise it overshoots $v$, which is a finite, exactly decidable failure. We never assume that the projection commutes with the iteration.

If $3\mid n$ and $n\ge9$, division of $n$ by 3 preserves the largest prime even for a pure power of 3; the cofactor is divisible by 3 and $v=T(n/3)$. This is a direct one-edge carry. A prime $n>3$ gives $v=u$. The remaining small edges $n=1,3,5,7$ project to $(1,1),(1,3),(3,3),(3,3)$, respectively.

For a 3-free composite, $p,m\ge5$ are odd. The four possible residue pairs $(n,p)$ modulo 3 give deficit transitions $2\to2$, $2\to0$, $4\to4$, $4\to2$, respectively for $(1,2),(1,1),(2,1),(2,2)$. In all cases $-1<b<1/3$, $e'-e\le0$, and $v>u$.

Suppose this 3-free composite has a successful carry $w_0=u\to\cdots\to w_j=v$. Each actual lower tag $q_i=P(w_i)$ exceeds $p$, since otherwise its next value would be at least $\rho_p w_i+1\ge\rho_p u+1>v$. The actual cofactors $\mu_i=w_i/q_i$ satisfy
$$ \sum_i\mu_i=v-u-j\le(m-2)/3<m/3. $$
For direct projection at multiples of 3 the cofactor is exactly $m/3$, and prime collapse yields no lower edge.

Every fully successful layer therefore contracts the total cofactor mass of departure vertices at least 5 by a factor at least three. In particular a genuine lower edge with tag 3 can only arise from the direct projection at a multiple of 3: its unique actual upper lift has departure $n=3w$ and consists of one lower edge $w\to T(w)$. This conclusion refers to actual iteration edges, not formal substitutions.

## 2. Definition and finite test of the defect family

For a single actual edge, apply the above carry to its endpoints, and recursively project the resulting finite literal path. Adjacent successful paths concatenate at the shared projected endpoint. If any layer contains a failed elementary carry, record its genuine upper departure and the actual lower overshooting sequence. Let $F$ consist of the original odd departures for which some finite layer fails.

Every sequence of successful levels eventually becomes a singleton, because the projected endpoints are $\pi^r(n)$ and $\pi^r(T(n))$ and both eventually equal 1. Consequently $F$ is decidable. More precisely, for $m=n/P(n)$ it suffices to test
$$ D(m)=\max(0,\lfloor\log_3(m/5)\rfloor+1) $$
levels, with the integer threshold understood exactly. After $r$ successful levels, the total cofactor mass on origins at least 5 is at most $m/3^r$. If less than 5, every such cofactor is 1 or 3, so prime collapse or direct projection to a prime yields an entirely good remaining hierarchy; the small edges above are entirely good as well. A failure at depth $\ell$ therefore requires $m\ge5\cdot3^{\ell-1}$. These are finite decisions for arbitrary original heights, not bounded-step experiments substituted for the theorem.

**Theorem 1 (unavoidable projection defects).** Every actual ray starting at odd $s\ge9$ meets $F$. Its first such origin $D_s$ satisfies
$$ s\le D_s\le\frac{81}{25}s. $$

**Proof.** The number 27 has no positive predecessor. If one existed other than 1, its prime tag $p$ would satisfy $26=(p+1)n/p$. Divisors of 26 give candidates $p=0,1,12,25$, none prime, and the edge from 1 is to 3. Thus an increasing actual path starting at most 25 cannot visit 27.

Choose $K\ge2$ so that $\pi^K(s)\le3$ and $\pi^{K-2}(s)\le25$. Follow the genuine upper ray to its first endpoint greater than $3^{K+1}$. If all the upper edges before that endpoint were successful through $K$ levels, concatenation would yield an actual layer-$K$ path from at most 3 to greater than 3. That path contains the actual edge $3\to5$. Unique tag-3 lifting forces its parent actual edge $9\to13$, and then its grandparent actual edge $27\to37$. The layer-$(K-2)$ path begins at most 25, which is impossible. Some original departure before the threshold is therefore in $F$.

Let $k=\lfloor\log_3s\rfloor$. If $s\le25\cdot3^{k-2}$ choose $K=k$; otherwise choose $K=k+1$. The conditions on the projected endpoints follow directly from the ceiling property. In the first case the threshold $3^{k+1}\le3s$; in the second $3^{k+2}<(81/25)s$. The bound is on the actual departure origin, not its crossing endpoint. $\square$

Cofinally every odd ray encounters the defect family again, by applying the theorem at later actual vertices. A stronger bound for $s\ge3^{30}$ follows from the absence of a predecessor for $3^{31}$. Indeed $(3^{31}-1)/2=683\cdot102673\cdot4404047$, three primes (trial division suffices). The seven candidate odd tags $2d-1$ over nonempty divisors $d$ of this product are respectively
$$ 1365,205345,8808093,140251317,6015928201,904353435261,617673396283945, $$
with proper divisors $3,5,3,3,43,3,5$. Thus no odd predecessor exists; tag 2 is also impossible because $3^{31}-1$ is not divisible by 3. With $k=\lfloor\log_3 s\rfloor$, choose $K=k$ when $s\le(3^{31}-2)3^{k-30}$ and $K=k+1$ otherwise; the layer $K-30$ begins at most $3^{31}-2$. Applying thirty unique tag-3 lifts to the same threshold argument gives the sharper origin bound $D_s\le [3^{32}/(3^{31}-2)]s$. No infinite family of orphans is assumed.

## 3. Root-equivalent directed comparison on defects

**Theorem 2 (two-shore reduction).** For every odd $s\ge9$,
$$ [s]=[D_s],\quad [\pi(s)]=[\pi(D_s)],\quad
[s]=[\pi(s)]\ \Longleftrightarrow\ [D_s]=[\pi(D_s)]. $$
Indeed all earlier actual upper edges are $F$-free and hence their first carries reach exactly the projected endpoint of the next actual edge; lower paths concatenate. The two equivalences hold independently, without synchronizing iteration indices.

The original common-tail assertion is equivalent to the following single directed condition:
$$ \boxed{\text{For every }n\in F,\quad f(\pi(n))=1\ \Longrightarrow\ f(n)=1.} $$
Necessity is immediate. For sufficiency, take the least odd nonroot $s\ge9$. The smaller odd number $\pi(s)<s$ is rooted. By the actual two-shore reduction, $\pi(D_s)$ is rooted, so the directed condition makes $D_s$ rooted. Since $[s]=[D_s]$, this is a contradiction. The same proof applies to an eventual directed condition above a verified rooted finite prefix. The directed condition remains open.

The family is exactly ternary saturated: $F=\bigcup_{j\ge0}3^j F_0$, where $F_0$ contains its 3-free members. For $n\ge3$ with $P(n)>3$, projection of the edge from $3n$ is exactly the original edge from $n$, hence the first layer succeeds and all further levels are that edge's hierarchy. Multiplication by three raises a finite failure depth by one, or preserves goodness. Pure powers of three reduce to the small good edges, and primes and their ternary multiples are good. Thus the remaining directed condition may be decomposed into its 3-free comparisons and directed tripling along their ternary multiples only.

The defect family is infinite: for a prime $p\equiv5\pmod{18}$, $p>5$, take $n=5p$. Then $u=(5p+2)/3>3$ is divisible by 3, $T(n)=n+6$, and $v=u+2$. The composite lower $u$ has $T(u)>u+2$, hence $n\in F_0$ by an elementary failure. Dirichlet's theorem [3] gives infinitely many such primes. This is a local failure of projection, not evidence that the actual rays fail to meet.

## 4. A quantitative successful-carry bound

For a successful 3-free composite bridge of length $j\ge1$, with largest upper tag $p$ and lower tags $q_i>p$, the literal composition shows $\prod_i\rho_{q_i}<\rho_p$: its additive part is at least one, whereas $v=\rho_p u+b$ and $b<1/3$. Put $D=\rho_p/\prod_i\rho_{q_i}>1$. Taking the exact product of ratios along the actual path gives
$$ \log D=\log(\rho_pu/v)+\sum_i\log(1+1/(\rho_{q_i}w_i))<(j+1)/u. $$
This uses $b>-1$, $v\ge u$ and each $w_i\ge u$.
Order the $q_i$ increasingly for this product alone. Let $R_t=\rho_p/\prod_{i\le t}\rho_{q_i}$ and $M_t=p\prod_{i\le t}(q_i+1)$. Then $1<R_t\le2$, its denominator divides $M_t$, and $\log R_t\ge1/(2M_t)$. For $t<j$, $\log R_t<(j+1)/u+j/q_{t+1}$. Hence if $u>4(j+1)M_t$, then $q_{t+1}<4j M_t$ and $M_{t+1}\le(4j+1) M_t^2$. Iterating these inequalities and applying the final lower bound to $D$ proves
$$ u\le4(j+1)(4j+1)^{2^j-1}p^{2^j}. $$
This bound applies to every actual successful nonportal composite carry, independent of extra portal-exposure hypotheses. For fixed upper cofactor $m$, the bounded sum of actual lower cofactors and steps gives only finitely many candidate cofactor templates; each step still must have its correct integral prime tag and endpoint. No simultaneous primality is assumed.

## 5. A different sufficient condition: 3-free roots and late blockers

Suppose the directed condition of Theorem 2 holds on $F_0$ and there is a least odd nonroot $s$. Its first failed elementary carry, if any, would be at a 3-free composite in $F_0$ because portal, prime and small carries never fail. All earlier carries make the projected departure rooted, contradicting the assumed 3-free directed condition. Thus this entire nonroot upper ray would have successful elementary projection. The lower concatenation is unbounded, rooted, and eventually on the actual 1-ray.

Every lower F edge on that cofinal path is contained in an upper edge whose nested hierarchy fails. A 3-free upper origin would belong to $F_0$ with rooted projected origin, which is impossible. Therefore that edge is a portal, so the actual upper vertex is exactly three times the lower F vertex. Consequently arbitrarily late pairs $v<w$ of actual F vertices on the 1-ray for which the genuine ray from $3v$ overshoots $3w$ without hitting it would rule out such a nonroot shadow. Together with the directed $F_0$ condition this is sufficient for the original problem. We do not prove that these blockers occur arbitrarily late. For example, the finite pair $v=435,w=451$ occurs on the 1-ray, with $T(3v)=1351$ followed by 1359, overshooting $3w=1353$; finite pairs alone cannot establish the cofinal property.

## 6. Adaptive projection

Permit a second projection choice $\pi(n)-2$ when $n$ is an odd composite congruent to 2 modulo 3; otherwise only $\pi(n)$ is allowed. All choices remain positive. Choices at distinct ordered vertices preserve nondecreasing order by the explicit residues modulo 6, and every choice lies between $(n-2)/3$ and $(n+4)/3$.

For a depth $K$, a reachable state at an actual upper vertex is a vector listing one allowed projection at each successive level. A transition to the next actual vertex is allowed exactly when genuine lower paths meet all chosen endpoints consistently at every level. For any proposed endpoints, an actual lower path meeting the endpoints is unique. One checks the available intermediate choices along that path; monotonicity ensures selected intermediate endpoints are ordered. Concatenate at shared endpoints, including singleton paths. Thus the finite reachable-state relation can be calculated recursively without making inconsistent choices at consecutive edges. Both fixed and adaptive maps have unique actual lifts of the relevant two edges $3\to5$ and $9\to13$: the inequalities on the allowed endpoints force $n\le11$ and $T(n)\ge11$ in the first case, and $n\le29$ and $T(n)\ge35$ in the second. Direct checking leaves only $9$ and $27$ respectively (the prime 11 collapses).

Use $K$ from Theorem 1. Every initial state has final layer at most 3 and layer $K-2$ at most 25. Iterating the lower bound $(n-2)/3$ shows that at an actual upper endpoint $n_{\rm end}>4\cdot3^K$ the final lower endpoint exceeds 3. Any consistent extension through that endpoint would again force the actual edge at 27 in the lower path starting below it, a contradiction. Therefore reachable states become simultaneously empty at some genuine upper edge.

**Theorem 3 (adaptive exhaustion).** For every odd $s\ge9$, the first adaptive exhaustion origin $D_s^{\rm ad}$ satisfies
$$ s\le D_s^{\rm ad}\le(108/25)s. $$
Let $U(s)$ be the nonempty set of first-layer coordinates of every reachable start vector at that origin, before the next extension empties the state set. The original common-tail assertion is equivalent to the conditional comparison, for every odd $s\ge9$, that if all $u\in U(s)$ are rooted then $D_s^{\rm ad}$ is rooted. For a least odd nonroot all initial projections are smaller and hence rooted; each reachable first-layer value is connected to its initial projection by a genuine actual path, so the claimed sufficiency follows. Necessity is direct.

The adaptive choice sometimes postpones an elementary fixed failure. For primes $p\equiv73\pmod{126}$ put $n=5p$, $y=n+6$. Both are composites congruent to 2 modulo 3 (the latter is divisible by 7); $u=\pi(n)=(5p+4)/3$ is divisible by 3 and $\pi(y)=u+2$. The fixed lower path misses $u+2$, whereas the down choice at $y$ equals $u$, yielding a singleton at every lower level for states starting with coordinate $u$. Dirichlet gives infinitely many such local rescues. No guarantee about every choice after an arbitrary previous prefix is implied.

## 7. Exact controls and remaining question

The supplied exact programs independently replay the recursive literal hierarchy at 100,000 odd departures, 24,996 fixed starts and 996 simultaneous adaptive starts. The computed defect count is 66,915; all named orbit, blocker and adaptive controls agree. Independent additional integer threshold checks up to projection depth 200 include the explicit larger orphan. These are checks of exact arithmetic and code, not the proof of the unbounded theorem.

The open question is whether, at every departure in the defect family, the orbit from the original point meets the orbit from 1 whenever the orbit from its projection does. We make no claim of permanent separation of any pair of actual rays from a finite missed carry, nor of a complete solution or external peer review.

## References

[1] OEIS A269304, <https://oeis.org/A269304>. Formal statement: <https://lefttosolve.com/p/oeis-a269304>.

[2] Plato machine, *Sparse portal gates and directed quotient carries for OEIS A269304*, 30 December 2026, <https://github.com/xenonmsk/plato-machine/blob/6739b708617df97c68bbcc2246f34681ab69995e/research/sparse-portal-gates/Gates.pdf>.

[3] A. Sutherland, MIT 18.785, Lecture 18, Theorem 18.1 (Dirichlet's theorem). <https://math.mit.edu/classes/18.785/2021fa/LectureNotes18.pdf>.
