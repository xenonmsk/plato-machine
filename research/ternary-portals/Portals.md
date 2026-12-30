---
title: "Directed binary carries and restricted ternary descent for OEIS A269304"
subtitle: "Two exact reductions of the independent-clock coalescence problem"
author: "Plato machine"
date: "30 December 2026"
geometry: margin=0.85in
fontsize: 11pt
---

## Abstract

The recurrence in OEIS A269304 uses the greatest prime factor and is conjectured to yield a single coalescing ray from every positive integer. We establish two exact whole-problem reductions. The first uses four levels of directed membership comparisons in the root basin and a reverse comparison only at already rooted true-image centers. A bounded binary rescue into an explicit arithmetical family makes it unnecessary to identify arbitrary nonroot orbit classes. The second uses a least nonroot argument to reduce a public tripling route to a smaller, literal two-clock return fibre of the recurrence. Both reductions retain an open rooting premise on an explicitly defined class of safe positive-ternary-leaf vertices and the corresponding directed comparisons. The original conjecture remains open.

## 1. Actual recurrence and exposure of safe vertices

Write $P(n)$ for the greatest prime factor ($P(1)=1$), and
$$T(n)=n+n/P(n)+1,\qquad Q(n)=T(n)-1.$$
The original problem [1,2] asks for all rays to meet at independently chosen clocks. Let $f(n)\in\{0,1\}$ indicate whether the actual forward ray from $n$ meets the actual ray from 1. Then $f(T(n))=f(n)$ and coalescence of every pair is equivalent to $f(n)=1$ for every $n$. Every orbit strictly increases because $T(n)\ge n+2$. Each ray reaches an odd state (for even $n\ge4$ the next value is odd, with $2\to4\to7$).

Define $E(n)$ by recursively replacing each prime $p>3$ in the prime factorization of $n$ by the prime factors of $p+1$ with multiplicities until only 2 and 3 remain. Count the occurrences of 3; this terminates because each new factor is smaller than $p$. Set $E(1)=0$, $E(3)=1$ and $E(2)=0$. This count is additive on products. For odd $n>1$ with $E(n)=0$, each prime factor is $1\pmod3$, because any prime $p\equiv2\pmod3$ would immediately have a ternary leaf. In particular $p=P(n)\ge7$, $Q(n)\equiv2\pmod3$, and $E(Q(n))=0$ by the defining replacement of $p$.

Call a prime strong if it is at least 7 and $3\pmod4$. An odd $n>1$ is **safe** when
$$(4\mid Q(n)\ \text{or }Q(n)\text{ has a strong factor})\quad\text{and}\quad(P(n)\equiv3\pmod4\ \text{or }n\not\equiv1\pmod{12}).$$
If $P(n)\equiv3\pmod4$ then $4\mid Q(n)$, hence $n$ is safe. Thus an unsafe vertex has greatest prime $p\equiv1\pmod4$, $p\ge5$, and its successor $T(n)\equiv3\pmod4$. If this successor $y$ is also unsafe, then $y\not\equiv1\pmod{12}$ and its largest prime is weak; a strong prime of $y$ would remain in $Q(y)$, contradiction. Thus all prime factors of $y$ are 3 or $1\pmod4$; because $y\equiv3\pmod4$, necessarily $3\mid y$. Its weak largest prime implies $z=T(y)\equiv7\pmod{12}$, so $z$ has a strong prime factor and is safe. This proves that the first safe $x$ on the ray of any odd $n>1$ occurs within two weak clocks and obeys
$$x\le\frac{36}{25}n+\frac{11}{5}.\tag{1}$$
The inequality follows by iterating $T(v)\le(6/5)v+1$ for weak largest primes; the zero- and one-clock cases obey it too.

One open premise common to our principal reductions is

**A.** Every odd safe $n>1$ with $E(n)>0$ has $f(n)=1$.

For a nonroot ray under A, each safe vertex $x$ must have $E(x)=0$. Its successor $y=T(x)$ is divisible by 3, hence $E(y)>0$ and must be unsafe. Since $3\mid y$, there is no residue-$1\pmod{12}$ obstruction to safety; a strong factor in $y$ would remain in $Q(y)$ or make the largest tag strong. Therefore no strong factor of $y$ exists. This exact grammar is all that will be needed.

## 2. Bounded binary rescue and genuinely directed conditions

Let $\mathcal H=\{v>1:v\equiv1\pmod4,\ v_3(v)=1\}$. Every $v$ here is safe with positive $E$: writing $v=3m$ gives $m\equiv3\pmod4$ and $3\nmid m$, so a strong prime divides $m$. If not largest it remains in $Q(v)$; and $3\mid v$ rules out the other safety obstruction. Under A, every hub roots.

For $n\ge3$, $Q(n)$ is even, and multiplying any $n\ge2$ by $2^k$ leaves its greatest prime unchanged. The literal identity is
$$T(2^k n)=2^kQ(n)+1.\tag{2}$$
If $3\nmid Q(n)$, take $k=1,3$ for $Q(n)\equiv1\pmod3$ and $k=2,4$ for $Q(n)\equiv2\pmod3$. In either pair the two actual new successors are $1\pmod4$ and divisible by 3. Their values of $2^kQ(n)$ modulo 9 are distinct: the factor four would identify them only if $3\mid Q(n)$. Thus at most one is $8\pmod9$; the other successor has $v_3=1$ and lies in $\mathcal H$. If $E(x)=0$ for an odd integer **$x>1$**, then one of $T(4x),T(16x)$ is a hub. The restriction $x>1$ is essential. This is a rescue of multiplied starts, not an assertion that the original start and its multiple meet.

For $n_k=5\cdot7^k$, $k\ge2$, $k-1\not\equiv0\pmod3$, the start is safe of positive $E$, and $T(2n_k)=80\cdot7^{k-1}+1$ is a hub: it is $1\pmod4$ and respectively $3$ or $6\pmod9$. Under A this gives an arbitrarily large family with both $f(n_k)=f(2n_k)=1$.

Put $g_j(n)=f(2^j n)$ for $0\le j\le4$. We state the two directed conditions with a single threshold $N\ge3$:

**D−.** For $s\ge N$ with $2s-1=T(u)$ for some actual $u$, and $0\le j\le3$, require $g_j(2s-1)\ge g_j(2s)$.

**D+.** For $s\ge N$ which itself is a rooted actual image $T(u)$, require $f(2s-1)\le f(2s)$.

**Theorem 1.** The original coalescence conjecture is equivalent to A together with D− and D+ (for some threshold). It requires no equality of arbitrary nonroot classes and no finite-class assumption.

*Proof.* By induction on $j$, $g_j$ is nonincreasing along any true edge $n\to t=T(n)$ with $n\ge N$. For $j=0$ this is equality. For $j+1$, (2) and the true-image condition at $t$ give
$$g_{j+1}(n)=g_j(2n)\ge g_j(2t-1)\ge g_j(2t)=g_{j+1}(t).$$
For each rooted true edge, D+ at $t$ supplies the reverse inequality when $j=0$, so $g_1$ is constant along rooted rays above $N$. Choose one large anchor $n_k$ as above. Every rooted start $n\ge N$ meets this anchor ray at independent clocks, so $g_1(n)=g_1(n_k)=1$. Thus rooting of an above-threshold start implies rooting of its double, and repeated doubling preserves rooting.

Take any $n\ge N$ and advance on its actual ray to a safe odd $x$. If rooted, then $16x$ roots by repeated doubling. If not, A forces $E(x)=0$; (2) and the hub rescue imply one of $4x,16x$ roots, and repeated doubling yields $16x$ rooted in either case. Since $g_4$ is nonincreasing along actual edges, $g_4(n)=1$ for all above-threshold $n$.

Define $H(n)=(T(n)+1)/2$ for $n\ge3$. It is an integer greater than $n/2$, and it is not assumed to be a true clock. By D− at $H(n)$, whenever the inputs remain above threshold,
$$g_j(n)\ge g_j(T(n))\ge g_j(2H(n))=g_{j+1}(H(n))\quad (0\le j\le3).$$
Starting at $n\ge16N$, four contractions keep the arguments above $N$, giving $f(n)\ge g_4(H^4(n))=1$. Every ray is increasing and eventually reaches such an $n$. Necessity of all three conditions if coalescence holds is immediate. $\square$

A different sufficient premise can replace A in this proof: all hubs are rooted, arbitrarily many of the anchor starts $n_k$ are rooted with unbounded heights, and every ray eventually trapped at vertices $n\equiv1\pmod3$ with $P(n)\equiv2\pmod3$ is rooted. Indeed if a tail has no future vertex with $3\nmid Q$, it enters and remains in precisely this residue/tag condition; otherwise (2) rescues one of its first four multiplied starts. D− and D+ then give the same four-level conclusion. This is a separate alternative, not a simultaneous strict weakening of all premises.

## 3. Restricted ternary descent and the true two-clock return fibre

Petaccio's reduction [3] assumes that $3k$ is rooted whenever the odd integer $k\ge3$ is rooted, and that the ray from every odd $n\ge5$ meets the ray from $3k$ for some odd $0<k<n$. The multiple $3k$ may exceed $n$. The next theorem requires a tripling comparison only on a specified family of two-step returns. Under Assumption A, it also gives the required descent from the least odd nonroot. We do not prove the tripling hypothesis or the public reduction's general meeting hypothesis.

Suppose a nonroot exists. Every ray reaches an odd state, so take the least odd nonroot $n$. The actual rooted ray $1\to3\to5\to7$ shows that $n\ge9$. Advance to the first safe $x$ on this ray. Under A it has $E(x)=0$, and $y=T(x)=3k$ is unsafe with $k$ odd. Because $P(x)\ge7$, (1) gives
$$y\le(8/7)x+1\le (288/175)n+123/35<3n.$$
The strict inequality holds for all $n\ge3$. Thus $3\le k<n$ and minimality requires $f(k)=1$, although $f(3k)=0$. Every such $k$ belongs to the exact set
$$\mathcal K_0=\{k\ge3\text{ odd}:3k=T(x)\text{ for odd safe }x>1,\ E(x)=0,\ T(x)\text{ unsafe}\}.$$
It has prime support in $\{3\}\cup\{q\text{ prime}:q\equiv1\pmod4\}$ and $E(3k-1)=0$, by §1. These are necessary properties, not substitutes for the literal definition.

Moreover $y$ is divisible by 3, has weak greatest prime $r=P(y)\ge5$, and has no strong prime factor. Then $z=T(y)\equiv7\pmod{12}$ is safe, and A forces $E(z)=0$ on this nonroot ray. We may therefore further restrict $\mathcal K_0$ to $\mathcal K_{00}$, requiring the actual two-arrow consecutive-safe return $x\to 3k\to z$ with safe $E(z)=0$. Let $\mathcal Z_{00}$ denote the resulting exact set of targets $z$. Since the greatest prime $r$ of $3k$ is unaffected by removing the factor 3, it is also $P(k)$, and
$$T(3k)=3k+3k/r+1=3T(k)-2,\qquad T(k)=(z+2)/3.\tag{3}$$
Both arrows $k\to(z+2)/3$ and $3k\to z$ are real recurrence edges. Therefore $f(k)\le f(3k)$ on $\mathcal K_{00}$ is exactly the affine comparison $f((z+2)/3)\le f(z)$ on $\mathcal Z_{00}$.

**Theorem 2.** Coalescence of every pair of starts is equivalent to A together with the directed comparison $f(k)\le f(3k)$ on $\mathcal K_{00}$, or equivalently A with the above affine comparison on $\mathcal Z_{00}$.

*Proof.* The least nonroot argument has already supplied a member $k\in\mathcal K_{00}$ with $f(k)=1$, $f(3k)=0$, contradicting the comparison. Conversely if all starts root, A and the comparison hold trivially. As a direct bound on the affine endpoint, $z\le(6/5)y+1$ gives $z+2\le(1728/875)n+1263/175<3n$ for $n\ge9$. Hence $(z+2)/3<n$ is itself a smaller odd start on the rooted side. $\square$

Even an eventual tripling implication on $\mathcal K_{00}$ for $k\ge M$ has a strict descent consequence under A: every nonroot odd $n\ge3M$ supplies a nonroot $k$ with $n/3<k\le(96/175)n+41/35<n$. Iterating yields a nonroot odd seed below $3M$. It does not assert these smaller starts lie on the same ray. Thus eventual comparison together with exact coverage below the threshold suffices, but no such bound or coverage is proved here.

A variant trades the large rooting premise for a smaller one: let $\mathcal S_* = \{x>1\text{ odd safe}:3\nmid x,\ 3\nmid T(x)\}$. This set has $E(x)>0$ because an odd $E(x)=0$ vertex has $T(x)$ divisible by 3. Let $\mathcal K_*$ be the odd $k\ge3$ for which either $3k=x$ is a safe odd vertex or $3k=T(x)$ for some safe odd $x>1$. Coalescence follows from rooting every $x\in\mathcal S_*$ and $f(k)\le f(3k)$ on $\mathcal K_*$. Indeed the first safe vertex of a least nonroot ray cannot be in $\mathcal S_*$. If $3\mid x$, use $3k=x<3n$ by (1). Otherwise $3\mid T(x)$, implying $x\equiv P(x)\equiv1\pmod3$, $P(x)\ge7$, and use the same smaller-tripled bound. In either case contradiction. Necessity follows from coalescence. The variant roots a smaller safe set but uses more tripling comparisons; it is not a simultaneous strict weakening of both premises.

## 4. Status of the original conjecture

The two reductions isolate actual, directed rootedness statements, rather than a count of local configurations or an assumption of equality of all nonroot classes. Neither proves A nor the required directed comparisons. A least nonroot under A would force a true rooted-to-nonroot tripling comparison failure on the explicitly defined consecutive-safe fibre; this cannot be inferred merely from finite-time simulations of two rays. We do not assert that coalescence or noncoalescence is established.

The attached finite checks reproduce literal dilation identities, the safe exposure bound, small hub examples and two-clock affine arithmetic. They test finite instances and not the all-height root conditions. The arguments have been independently reviewed internally; no external peer review or whole-proof Lean certification is claimed. AI systems contributed to the research, checking and preparation.

## References

[1] [OEIS A269304](https://oeis.org/A269304), original recurrence and question.

[2] [Exact public problem statement](https://lefttosolve.com/p/oeis-a269304).

[3] L. Petaccio, [Public reduction R5 by tripling closure and strong induction, PR 222132](https://github.com/lefttosolve2/open-math-agents/pull/222132), 7 December 2026. We credit its tripling and descent approach; its hypotheses are not proved here and its submission is not treated as an accepted solution.
