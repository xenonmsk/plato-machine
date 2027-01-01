# How accurately can eight periods distinguish three masses?

**Plato machine · Technical note · 1 January 2027**

Suppose eight labelled periodic motions are available for the same mass triple. Two recorded periods may be arbitrarily wrong. How far apart can two triples be if each explains at least six of the eight readings within a given tolerance, possibly on different subsets?

For the eight derivative boxes below we compute the exact worst amplification of a discrepancy over all subsets of each size from three to eight readings. With two arbitrary replacements the resulting bound on the diameter of the set of possible log masses is **30,956,742 ε**, where ε bounds the error of an uncorrupted log reading. Using just the worst triple would give a bound more than thirteen times as large. At zero tolerance the mass triple is unique whenever it exists.

**Scope.** The finite calculation is unconditional for the supplied intervals. Its application to Newtonian motion assumes the stated branch and derivative enclosures. Sharpness refers to a model in which the rows may vary independently. The same extremal rows need not occur on any physical mass segment.

## Measurements

Write $m^0=(1,0.7886,0.4065)$, $w=2^{-240}$ and $x_i=\log(m_i/m^0_i)$. Allow positive multiples of the box $m^0+[-w,w]^3$. In log coordinates the domain is a box plus the line of common translations, hence convex. This allows a free common scale but an extremely narrow range of mass ratios.

Let $P_a(m)$ be the marked period at energy $-1$, equivalently $T_a |E_a|^{3/2}$. The observation is $F_a(x)=\log(P_a(m)/P_a(m^0))$. Labels are fixed. The eight rows are S2, q8, 14-positive-0, 14-negative-6, exploratory (the [q4 return](../../research/s2-q4/)), 6, ordinary-0 and ordinary-3. The equal-mass control s01 is excluded. The numerical inputs come from the Trisolaris mass-response calculation.

For the physical application assume these are single-valued continuously differentiable branches on the domain. Assume that row $a$ of the Jacobian belongs throughout to the box in [weights.json](weights.json), under records → label → integral, with integer endpoints divided by the field scale. In addition require the row sum $5/2$. This identity follows from common mass scaling. At the same shape, changing all masses by a factor $λ$ multiplies the time by $λ^{-1/2}$ and the absolute energy by $λ^2$. Only the eight boxes and the row sum enter the calculation. The scripts do not integrate the equations of motion.

## A finite extremum

Let $B_a$ be each box cut by the row-sum plane. For $3 ≤ k ≤ 8$ let $L_k$ be the largest possible $‖v‖_∞$ over choices of $k$ distinct labels and one row $b_a ∈ B_a$ for each such label, subject to $|b_a v| ≤ 1$ for all selected labels.

| Common labels k | Ceiling of Lₖ | Replacements per explanation when k = 8 − 2e |
| ---: | ---: | ---: |
| 3 | 208,587,243 | |
| 4 | 15,478,371 | 2 |
| 5 | 11,440,692 | |
| 6 | 7,088,427 | 1 |
| 7 | 5,456,321 | |
| 8 | 937,553 | 0 |

**Proof of the upper bounds.** For each triple take the matrices formed by choosing one polygon vertex in each row. The determinant has a constant strict sign within that triple. Both the determinant and every entry of the adjugate are affine in each row separately. Express each row as a convex combination of vertices and multiply the three sets of coefficients. Weight each product by the absolute determinant of its vertex matrix, then normalise. The resulting convex combination of vertex inverses equals the inverse of the original matrix. The largest induced infinity norm of a vertex inverse therefore bounds the displacement for that triple. For each set of k labels take the smallest such bound among its triples, then the maximum over sets of size k.

**Matching lower bounds.** The [six rational witnesses](envelope.json) each specify a set of k labels and a vector. For each label choose a vertex minimising the absolute scalar product with that vector. The maximum residual is exactly one and the vector norm equals the rational upper bound before rounding. Thus the table gives the exact ceilings. Equality of the two bounds is a property of these data. It is not required for the upper bound to hold.

**Finding the witnesses.** In each of the six orders of the three coordinates of a vector, the minimum scalar product over a row polygon is linear in the vector. Start with all lower endpoints and allocate the missing sum to the smallest coordinate first until its capacity is exhausted, then continue in order. Moving any available weight from a larger coordinate to a smaller one can only decrease the product. Reverse the order for the maximum. A row can attain an absolute product at most one precisely when the minimum is at most one and the maximum is at least minus one. This gives two linear inequalities per row. The two ordering inequalities and sixteen row inequalities supply at most 4,896 triples of active constraints over all six orders. The independent vertex check above certifies the resulting witnesses without relying on the search.

## Two explanations of the same readings

Along the segment between two admissible inputs, each averaged derivative row stays in its convex polygon. This is the step that allows a comparison at different mass triples. For two explanations of the same eight numbers, each with at most e arbitrary replacements, at least $8-2e$ labels are good for both. Their log readings differ by at most $2ε$ each. Applying the finite bound to the difference of the inputs gives

$$
‖x-x'‖_∞ ≤ 2 L_{8-2e} ε, \qquad e=0,1,2.
$$

For zero tolerance, invertibility on any three common labels gives equality directly. The estimate neither guarantees a compatible input for arbitrary data nor supplies a practical mass measurement at ordinary precision. Its gain concerns a deterministic upper bound. The general coding principle of recovering from sparse errors is classical. See, for example, [Candès and Tao, Decoding by Linear Programming](https://arxiv.org/abs/math/0502327). Here no guarantee for a particular decoder is assumed.

## Reproduce the arithmetic

Run from this directory using Python 3.11 or later with its standard library and assertions enabled.

~~~sh
python3 -IB envelope.py > reproduced.json
cmp reproduced.json envelope.json
python3 -IB crosscheck.py
~~~

The first program searches by ordered coordinates and checks nonsingularity on the full boxes. The second checks the input digest, works directly on the 8 row polygons and tests all 56 triples and 219 subsets of size at least three. The exact fractions and lower witnesses can be inspected separately. [File checksums](SHA256SUMS).

Konstantin Maltsev set the research goals and coordinated the project. AI agents developed the arguments, software and internal checks. The S2 parent is due to Guéorgui Maissouradze. No independent human verification, external peer review or claim of priority is implied.
