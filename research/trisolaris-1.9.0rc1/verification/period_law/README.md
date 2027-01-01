# A local reversal curve for physical periods

Two hierarchical triples have the same masses, binding energy and absolute pair windings. The outer revolutions have opposite senses relative to the inner binary. Which triple takes longer to close?

**Local result.** On the reflected near-circular branch there is a single transverse reversal curve near zero slope and zero inner mass contrast. On this curve the two motions at rational slope have **exactly the same least labelled period** and different winding triples. The first correction to the leading threshold changes sign at an outer mass fraction of $57/238$. This is a statement about a specified germ of motions. It neither classifies other solutions nor gives a numerical neighbourhood for the analytic assertion.

**Finite result.** The leading threshold worked at the six [previous tests](../asymmetric/README.md). For masses $(5,1,10)$ at 163 inner revolutions the leading approximation and the first correction both give the wrong sign. The next correction gives the right one. The two [validated half-turns](receipts.json) yield
$$
 -1.336657\,10^{-12}<T_- -T_+ < -1.336656\,10^{-12}.
$$
The [input record](forecast.md) explains this internal follow-up. It was selected to discriminate between approximations. This comparison is independent of any remainder estimate for the asymptotic formula. No connection of these finite shooting boxes to the local analytic branch has been proved.

## Statement and conventions

Take Newtonian gravity in the plane with $G=1$ and energy −1 in the centre-of-mass frame. Order the masses $(a,b,c)$ with $a,b$ the inner pair. Put
$$
 M=a+b,\quad H=M+c,\quad \beta=c/H,\quad f=(1-\beta)^{1/3},
 \qquad d=(a-b)/M.
$$
Fix M and β and vary d. The local statements hold uniformly on compact subintervals of $0<\beta<1$. Let $u>0$ be the absolute ratio of the outer and inner mean angular speeds. For $u=n/p$ in lowest terms, the two solutions have windings $(p,\pm n,\pm n)$ and least labelled periods $T_\pm$. For irrational ratios we compare the analytic continuation of **time per inner revolution**, without asserting closure.

With $t=u^{1/3}$, $D=f^2d^2$ and $Z=D/t^2$, let $L_\pm$ be the normalized mean Lagrangians defined in [the construction](proof.md). Set
$$
 B=97/16,\quad Z_*=1552/225,\qquad
 \mathcal G=\frac{L_--L_+}{\beta^2 t^{15}} .
$$
The signs of $\mathcal G$ and $T_- -T_+$ agree. As $t\to0^+$ with bounded Z,
$$
 \mathcal G=B-\frac{225}{256}Z+t^4f^2 C_4(\beta,Z)+t^6 C_6(\beta,Z)+O(t^8),
$$
$$
 C_4=\frac{171/\beta-132}{256}-\frac{675}{2048}Z,
$$
$$
 C_6=\frac{2507}{72}-\frac{325}{48}\beta+
 Z\left(-\frac{171}{256\beta}+\frac{34917}{4096}+
 \frac{3615}{1024}\beta-\frac{18225}{1024}\beta^2\right)
 -\frac{2475}{2048}Z^2 .
$$

In the whole local quadrant, including unbounded Z, the function $t^2\mathcal G$ is analytic in $(t^2,D)$ and has differential $B\,d(t^2)-(225/256)\,dD$ at zero. Its zero set is a single analytic graph with strictly positive slope. Its sign is positive above the graph in $t^2$ and negative below it. Thus for each sufficiently small nonzero $|d|$ there is a unique local critical slope. Equivalently for each sufficiently small positive rational slope there is exactly one small positive contrast and its label exchange giving a pair of isochronous solutions on this branch. No permutation or fixed Euclidean symmetry, even combined with time reversal, identifies the two relative senses.

For nonzero d put $\eta=f|d|/\sqrt{Z_*}$. The critical **inverse** slope has expansion
$$
 P_{\rm crit}=\eta^{-3}+\frac{24}{97}
 \left(\eta f^2 C_4(\beta,Z_*)+\eta^3 C_6(\beta,Z_*)\right)+O(\eta^5).
$$
For small positive slopes and small contrasts, $T_- >T_+$ if $p/n<P_{\rm crit}$ and $T_-<T_+$ if $p/n>P_{\rm crit}$. The leading threshold is exactly the one in the [earlier calculation](../asymmetric/clock.md). At $Z_*$ the fourth-order coefficient is $(171/\beta-714)/256$. It vanishes precisely at $\beta=57/238$, where $C_6=1910257373/135945600>0$. At equal inner masses the leading term of the gap is positive and this inverse-slope threshold diverges.

## An integer family with adjacent reversals

For **every sufficiently large integer N** there are explicit positive integer masses for which the physical ordering reverses between p = N and p = N + 1 with n = 1. Hold the outer mass fraction fixed at 1/2 and take
$$
 j_N=\left\lfloor \sqrt{1552/225}\,2^{1/3} N^2 (N+1/2)^{-1/3}\right\rfloor,
 \quad (a,b,c)=(N^2+j_N,N^2-j_N,2N^2).
$$
Use the **same** masses for both p and both senses. Then $T_->T_+$ at N and $T_-<T_+$ at N + 1. Indeed $d=j_N/N^2$ differs from the unrounded contrast by less than $N^{-2}$. This changes $\eta^{-3}$ by $O(N^{-2/3})$ by differentiation, while the true correction to $\eta^{-3}$ is $O(N^{-1/3})$. Thus $P_{\rm crit}=N+1/2+o(1)$ and both inequalities are strict for sufficiently large N. Homogeneous rescaling of all three masses changes the common period unit but preserves the order, since the dimensionless equations depend only on ratios. This is an asymptotic construction. It supplies no explicit first valid N.

More generally, at fixed β the positive contrasts giving this adjacent reversal **on the local branch** form the open interval between the unique equality contrasts for slopes $1/(N+1)$ and $1/N$. Its width is asymptotic to $\sqrt{1552/225}\,N^{-4/3}/(3f)$. This follows by differentiating the positive equality contrast, analytic in $u^{1/3}$ and equal to $\sqrt{1552/225}\,u^{1/3}/f+O(u^{5/3})$. The masses vary with N. This is compatible with only one local transition for any fixed small nonzero d.

The [integer target helper](masses.py) evaluates the floor by exact sixth-power comparisons. Run `python masses.py 10000` to produce a test target. The output is a prediction at that input.

## Numerical comparison

For the discrimination test the predicted inverse slopes were 163.044558, 163.004041 and 162.991570 in successive truncations. The finite action comparison below uses outward arithmetic on the physical period intervals. Each relative error is divided by the **observed absolute scaled action gap**. This table describes finite comparisons, without an estimate of analytic truncation error at a new input.

| Inner and outer masses | p | Leading relative error, lower bound | Corrected through order six, upper bound |
|---|---:|---:|---:|
| (3,1,2) | 217 | 2.05% | 0.0050% |
| (3,1,2) | 218 | 1.36% | 0.0031% |
| (3,2,1) | 2717 | 3.83% | 0.776% |
| (3,2,1) | 2718 | 2.88% | 0.584% |
| (2,1,3) | 978 | 8.76% | 0.00052% |
| (2,1,3) | 979 | 2.85% | 0.00017% |
| (5,1,10) | 163 | 626% | 0.568% |

[Full results with interval endpoints and launch states](results.json) · [Written proof](proof.md) · [Exact coefficient check](series.py) · [Comparison code](comparison.py).

## Reproduction

From this directory with Python 3.10 or newer and the standard library, run

```sh
python series.py
python comparison.py
python tests.py
```

To repeat the two new interval integrations, use the [half-turn build dependencies](../asymmetric/README.md#run-and-inspect), then run

```sh
bash ../asymmetric/build.sh
python comparison.py --integrate
```

The numerical replay uses the same native solver as the earlier study. The exact coefficient calculation uses no numerical orbit data. The analytic proof relies on written arguments and finite rational algebra. It has had no external peer review or formal verification.

Plato machine. Research direction and coordination by Konstantin Maltsev. Mathematical work, implementation and internal checks by AI agents. [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
