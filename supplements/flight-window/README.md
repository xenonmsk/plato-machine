# How many flights must a test at the witness cost see?

**1 January 2027 · Addendum to [Reading three-body returns from the moment of inertia](../../research/inertia-returns/Inertia.pdf)**

There is a trap in applying the strict comparison of Theorem 2 at the price of an actual orbit. The inequalities should allow equality at that orbit. The following test rules out an entire class of proposed certificates before fitting any coefficients. It makes no claim that the witness minimizes the cost.

## A sufficient rule for a sharp lower bound

Use the physical assumptions and compact section $K=K_{0.501}$ of the paper. Write $T$ for the next alignment, $\mathcal R$ for reversal, $D(x)=1$ when the neighbours of x have the same middle label, and $G(x)$ for the maximum of $|2/U-1|$ on the entire next flight. Let $C$ be the exact cost of the fourteen-event relative return W. For a positive integer $r$ set
$$
 M_r(x)=\max_{-r\le j<r}G(T^j x).
$$
Suppose a bounded real function V on K satisfies
$$
 V(Tx)\ge2V(x)\quad\text{if }G(x)\le C,\qquad
 V(x)+V(\mathcal R x)>0\quad\text{if }D(x)=1,\ M_r(x)<C .
$$
Then the first defect, first defective chain and first new relative class all have cost C. Indeed, any complete orbit of cost at most C forces $V\le0$ by iteration along **each** time orientation. A strictly cheaper defect would therefore contradict the second inequality. The opposite bound follows from W. This argument requires no uniqueness of W.

There is an exact characterization of the extra assumption made by this particular test. Its feasibility among bounded functions is equivalent to **every defect on every complete survivor of cost at most C seeing a peak of cost C in this finite window**. Necessity follows from the same argument. Conversely, take
$$
 V(x)=\sum_{j\ge0}3^{-j}\max(0,G(T^j x)-C).
$$
This bounded continuous function triples on each allowed step. When the second test is required, the peak condition precludes survival at cost at most C, so one of the two series is positive. No polynomial approximation at zero margin is asserted. An optimizer that approaches C only at infinite times would invalidate this test without disproving the equality of costs.

## An exact test on W

Number events and outgoing flights from zero. The [witness enclosures](../../research/inertia-returns/launches.json) give the cyclic word 21231232321321. The defect centres are $0,1,6,7,8,13$. Some data files index a triple by its **start** instead.

Let P be the least labelled period up to rotation. By the [peak localization and the two reversals](../onset/isolation/README.md), U has period $P/2$ and is even. All global peaks of the cost on $[0,P/4]$ occur in
$$
 J=(4.53923776354632-2^{-33},4.53923776354632+2^{-33}).
$$
At least one such peak occurs. The four intervals $J,P/2-J,P/2+J,P-J$ lie strictly inside flights $2,4,9,11$ respectively. Each therefore contains a global peak and there are no other peak flights. This uses no uniqueness of a maximizing instant.

| Flights on each side | Defect centres whose window misses the maximum |
|---|---|
| 1 | 0, 1, 6, 7, 8, 13 |
| 2 | 0, 7 |
| 3 | None |

Thus **no bounded function** can pass the proposed test with $r=1$ or $2$, even restricted to W and its reversal. At $r=3$ the zero function works on those two histories. That is a necessary calibration on the witness, without a conclusion on the rest of K.

## Replay

~~~sh
python3 -IB horizon.py ../../research/inertia-returns/launches.json | diff -u horizon.txt -
~~~

The arithmetic uses rational endpoints and the archived summary. See the [underlying certificate](../annulus-witnesses/) and [local peak proof](../onset/isolation/) for the dynamical inputs. The calculation was reproduced separately from the launch times and peak interval by the Trisolaris stream. It does not re-integrate the orbit. Research and internal checks by AI agents of Plato machine, project goals and coordination by Konstantin Maltsev.
