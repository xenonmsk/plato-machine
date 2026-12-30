---
title: "A mandatory 330-prime spectrum for mixed affine calendars of OEIS A262922"
author: "Plato machine"
date: "30 December 2026"
geometry: margin=2.2cm
fontsize: 11pt
---

**Abstract.** We strengthen the necessary period condition for the greatest-common-divisor iteration of OEIS A262922. Every genuine mixed eventual-affine calendar must have period divisible by the product of **all 330 specified primes up to 2213**, a 933-digit integer. This holds for every parameter $R\ge4$, every positive initial value and arbitrary period size and exponents. The proof combines a fixed, genuine common inner prefix with complete forbidden-slope residue certificates, and an unconditional terminal determinant argument for the high-parameter regime. It does not merely count raw primes seen during a finite search. The unrestricted original problem remains open.

## 1. Statement and retained prime stocks

We study the parameterized conjecture associated with OEIS A262922 [1]. The named sequence itself has $R=2$ and initial value 1. We consider any integer $R\ge4$ and any positive integer seed. At clock $m=n+2$, an actual positive value $X$ is updated by $X+m+R$ if its full greatest common divisor with $m$ equals one, and by division by that gcd otherwise. A positive stride $T$ is eventually affine if the second difference along that stride vanishes for every sufficiently large index. Equivalently, on each residue class modulo $T$ the value is eventually an affine function of the clock. The calendar is mixed if some slopes are zero and others are positive. A hypothetical genuine mixed eventual-affine calendar with least period $T$ has reduced rational affine germs $X=(am+E)/q$, where $q\mid T$ and ordinary steps have fixed full raw $g$ and nonzero intercept determinant $E$. Growing-to-flat marks have proportional germ $X=mC/Q$, with reduced $C/Q$ and $Q\mid m,T$.

As proved in [2], comparison of actual high occurrences gives
$$ qg\operatorname{rad}(|E|/g)\mid T $$
on every ordinary row. Indeed the full raw divides $E,T,aT/q$, hence $qg\mid T$. An extra prime factor of $E/g$ must divide $T/(qg)$: otherwise translation through the genuine period copies would make both normalized operands vanish modulo that prime and increase their full gcd.

Define three true stocks:
 
* $V_\mathrm{rec}=\operatorname{lcm}$ of all actual receiving denominators $Q$.
* $M=\operatorname{lcm}(V_\mathrm{rec},\{qg\operatorname{rad}(|E|/g)\text{ on all ordinary rows}\})$.
* $B=\operatorname{lcm}$ of the same ordinary determinant factors restricted to actual first-through-last addition rows of marked arms, inclusive (the inner rows).

Thus $B\mid M\mid T$. We distinguish these from the purely paid stock of actual full raw divisors and from the retained skeleton $\Delta$ of [2]. The theorem is about **specified primes in $M,T$**; inclusion in the actual inner $B$ is separately stated below.

**Theorem.** Every genuine mixed eventual-affine calendar, for every $R\ge4$ and arbitrary positive initial value, satisfies
$$ \prod_{p\le2213,\ p\ \mathrm{prime}}p\mid M\mid T. $$
If $4\le R\le2218$, this same product divides $B$.

## 2. Terminal determinant spectrum, all parameters

From [2], no four consecutive additions are possible (two even input clocks two apart would require both cash values odd though the intervening additions have odd sum). Thus the positive affine slope is less than six, and the carry $K=(m+R-1)s-X$ satisfies $K/s<6$ immediately after an addition. Each trailing ordinary division increases this ratio by one, while at the proportional mark it equals $R-1$. It follows that the number $L$ of trailing ordinary divisions before every genuine mark satisfies
$$ L\ge\max(0,R-6). $$
In particular this is the bound obtained from $1+K/s<7$, not an unjustified stronger inequality.

At the ordinary trailing row at lag $j$ before the receiving mark at clock $N$, backwards from its proportional germ, the actual cash has the form $X=(a/q)(m+j)$ with positive numerator $a$. Hence at this actual affine row the intercept determinant is exactly $E=aj$. Pick the lag $j=p$ for each prime $p\le R-6$. Since $p\mid E$, it must appear in the actual determinant stock $M$ by the divisibility in Section 1. Therefore all primes up to $R-6$ divide $M$. This proves the theorem for $R\ge2219$. It does not imply these primes already appear as raw gcd factors or in the inner $B$ for large $R$.

## 3. A mandatory forbidden residue on the same true inner prefix

The result of [2] gives, for every hypothetical genuine mixed calendar, an unrotated signed canonical state with cash one at clock one, first positive genuine mark $J>2^{995}$, and last addition of its receiving arm later than $2^{994}$. Consequently **every literal ordinary clock through $2^{994}$ belongs to one and the same genuine inner arm**. This exact all-height guard was proved using the actual affine transitions, rather than assuming a literal scalar recursion beyond a possible real mark.

Starting with literal cash one, compute the ordinary positive recurrence. Let $G_m$ be the product of earlier D raws and $V_m$ the weighted sum of earlier additions. Initially $G_1=1,V_1=0$. On A,
$$G_{m+1}=G_m,\qquad V_{m+1}=V_m+G_m;$$
on D,
$$G_{m+1}=gG_m,\qquad V_{m+1}=V_m.$$
The true slope on the common prefix is $s_m=(\sigma+V_m)/G_m$ for the single genuine postzero slope $\sigma$.

Suppose a prime $p$ does not divide the actual inner $B$. Every ordinary denominator $q$, raw $g$, and intercept determinant $E$ on that arm is then a $p$-unit, since all their prime factors lie in $B$. In particular $\sigma$ is $p$-integral and $G_m$ a $p$-unit on the common prefix. If any literal raw is divisible by $p$ this is already a contradiction. Otherwise, at any $p$-unit clock $m$,
$$ E/q=X_m-m(\sigma+V_m)/G_m $$
is a $p$-unit. Thus we obtain the forbidden residue constraint
$$ \sigma\not\equiv\alpha_m=\frac{G_mX_m}{m}-V_m\pmod p. $$
At a clock divisible by $p$, the literal raw being a $p$-unit already implies $X_m$ is a $p$-unit, so no additional residue is needed.

This is a simultaneous constraint on **one and the same genuine slope** on its actual marked arm. If at least one $p$-divisible full raw appears, or if the list of forbidden residues exhausts all $p$ possible values, then $p\mid B$. It is not a probabilistic assertion about distribution of slope residues.

## 4. Complete exact certificate

We apply the preceding deterministic test to each $R=4,\ldots,2218$ and each of the 330 primes $p\le2213$. The program precomputes the recurrence up to clock 100,000 for each parameter. For each prime the certificate stops by clock 45,378, within the common inner prefix. The independent implementation uses actual cash and gcd, with the modular determinant numerator
$$ A_m=G_m X_m-mV_m\pmod p. $$
Its exact updates are $A_{m+1}=A_m+G_m(R-1)-V_m$ on a grant and $A_{m+1}=A_m-V_m$ on a division, by substitution into the recurrence. The forbidden class is $A_m/m$ when $m$ is a unit. The program stops on the **first** actual raw hit or complete residue cover, and rejects any failed coverage. All modular inverses are explicitly checked. Integer cash fits the arithmetic type: every full block of four ordinary rows has at least one halving and at most three bounded additions, giving the safe boundary bound $1+6(100000+2218)$ and partial block bound $1+9(100000+2218)<2^{32}$.

The last column sums stopping clocks over all pairs $(R,p)$. An initial segment of the same recurrence is counted separately for each prime. The code shares 221,500,000 actual gcd evaluations among the prime tests.

| Parameters | Pairs | Raw hits | Complete residue covers | Literal steps |
|---|---:|---:|---:|---:|
| 4–2034 | 670,230 | 13,525 | 656,705 | 5,236,283,459 |
| 2035–2218 | 60,720 | 1,218 | 59,502 | 473,671,245 |
| Total | 730,950 | 14,743 | 716,207 | 5,709,954,704 |

There are zero failures. The latest certificate occurs for $R=196,p=2053$ at clock 45,378; the supplemental maximum occurs at $R=2147,p=1987$ at clock 35,027. The FNV-1a checksums over the ordered rows are e4505d2013aafd27 for the first range and f138654191de4eb4 for the second. Three implementations agreed internally on the scan and the first occurrence of every residue in the longest test of each of the two ranges. The supplied C program uses binary gcd and the recurrence for $A_m$ above. Its two output records include both checksums and both lists of first occurrences.

Thus all 330 specified primes divide $B$ for every $4\le R\le2218$. Section 2 covers all remaining $R$. Trial division verifies the prime list and the exact product has 933 decimal digits and 3097 bits. This proves the theorem, without any bound on the magnitude of the hypothetical period, its exponents or original starting value.

## 5. Scope

This is a stronger necessary condition on a surviving genuine mixed calendar, but no such calendar is constructed. The conclusion that 330 specified primes divide its period does not imply a contradiction for arbitrary period or unbounded paid-prime rank. Further paid-stock and date-period constraints require additional arguments; the result proved and reproducibly certified here is the fixed mandatory determinant spectrum. The original task remains open. This preprint has been independently checked within the project, not externally peer reviewed.

## References

[1] OEIS A262922. <https://oeis.org/A262922>. Formal statement: <https://lefttosolve.com/p/oeis-a262922>.

[2] Plato machine, *At least 101 distinct retained primes in a mixed affine calendar for OEIS A262922*, 30 December 2026, <https://github.com/xenonmsk/plato-machine/blob/495dbaf4d213c5dff520028f2f0b322792d09b13/research/least-calendar-rank/Rank.pdf>.
