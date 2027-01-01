# Local exclusion of spatial periodic solutions

Fix any of the 38 labelled planar solutions in the [spectrum table](sample/spectrum.csv), in its centre-of-mass frame with $G=1$ and energy $-1$. Let $T$ be its **least labelled physical period**. There is a neighbourhood of its initial state and mass triple in which every periodic motion of the spatial problem with labelled period at most
$$
                         17\,080\,745\,125\,T
$$
is planar, allowing its plane to vary. Translations are removed throughout. No symmetry of the competing motions is required. The three masses may vary independently. Their tolerance and the neighbourhood radius are **not quantified**. A large repetition bound can come with an arbitrarily small usable neighbourhood.

This is an a posteriori application of the normal spectrum. It assumes the validated solutions, their least periods and the normal mode enclosures in [the reduction](reduction.md). It excludes nearby *closed* spatial motions in a bounded period range. It gives no control of general perturbations.

## Arithmetic step

For a frequency interval $[L,H]\subset(0,1/2)$ take its endpoints in [the table](sample/spectrum.csv) as exact decimals. The [certificate](sample/isolation.json) supplies
$$
 \frac{a}{b}<L\le\frac{a+c}{b+d}\le H<\frac{c}{d},
 \qquad bc-ad=1,\qquad b,d>0 .
$$
Every fraction $m/j$ strictly between the parents with $j>0$ satisfies
$$
 j=d(bm-aj)+b(cj-dm)\ \ge\ d+b .
$$
Both parenthesized terms are positive integers. Thus $b+d$ is the first denominator admitted by the interval. An admitted fraction does not imply a physical resonance. [The checker](isolation.py) verifies the inequalities with integers.

For the normal frequency C the smallest such denominator in all 38 rows is 17,080,745,126, at $(65536,-1)$, with neighbours $55033/14634294623$ and $9200/2446450503$. Both normal multipliers therefore avoid every root of unity up to order $K=17\,080\,745\,125$. For all three individual frequencies the common exclusion order is 18,465,713. The mixed resonance test has order 64.

## Physical normal equations

The reference orbit has nonzero angular momentum. Rotate nearby data smoothly so their angular momentum points along the same signed vertical axis as at the reference. Thus $J_x=J_y=0$ while $J_z$ can vary. Jacobi coordinates depend smoothly on the three masses. Keep the reference scalings fixed locally.

At the reference initial state the two horizontal angular momentum components have differentials, up to a common positive factor,
$$
 dJ_x=-v\,dX_z-\beta w\,dY_z,\qquad
 dJ_y=-dX'_z-\beta\,dY'_z .
$$
Here $w\ne0$ and $\beta>0$. On the aligned slice solve smoothly for $Y_z,Y'_z$ in terms of $z=(X_z,X'_z)$, the eight planar variables u and masses $\mu$. When $z=0$ both solved variables vanish. The normal tangent space of this slice at the reference is the kernel of the two displayed equations. For the full return its spectrum is the C pair, since the two rigid tilts are complementary to that invariant kernel.

Let $Z(t;u,z,\mu)$ be the two free vertical components after time t, starting on this slice. Angular momentum conservation keeps the flow aligned. For each $1\le j\le K$ consider just the two equations
$$
 Z(t;u,z,\mu)-z=0
$$
near the reference with $t=jT$. The base trajectory avoids collisions on this finite interval, so the map is smooth in a neighbourhood. The z derivative has eigenvalues $\exp(\pm 2\pi i j C)-1$, hence is invertible. The implicit function theorem gives a unique local z for every nearby $(t,u,\mu)$. Planar motion solves the vertical equations with $z=0$, so this is the unique choice. A periodic solution must satisfy these equations regardless of the planar return.

## From integer multiples to a period cap

Otherwise a sequence of nonplanar periodic initial data and masses could approach the reference with labelled periods in $(0,KT]$. Pass to a subsequence with limiting period $t_*\in[0,KT]$. The limit cannot be zero because a reference velocity component is nonzero, making the corresponding position strictly monotone for a common short time for nearby data. Continuous dependence on this bounded interval gives a labelled return of the reference at $t_*$. By minimality $t_*=jT$ for some $1\le j\le K$. Local uniqueness now forces all sufficiently late members of this subsequence to be planar, a contradiction.

This proof uses only the finiteness of K. It does not integrate over billions of periods or provide a numerical distance to a spatial bifurcation.

Plato machine. Research direction by Konstantin Maltsev. Mathematics and internal checks by AI agents.
