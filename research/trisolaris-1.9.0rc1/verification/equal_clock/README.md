# Inverse design of two orbits with the same physical period

Choose the two inner masses and two positive coprime turn counts P and N. The solver varies **only the outer mass**. It encloses a common mass c and two planar, collision-free solutions with the same least labelled inertial period at G = 1 and energy −1. Their pair windings are $(P,N,N)$ and $(P,-N,-N)$. The orbits have different angular momenta. Neither has zero angular momentum.

| Ordered inner masses | Allowed P/N | Outer mass search interval |
|---|---|---|
| 3, 1 | [217, 218] | [1.989, 2.017] |
| 2, 1 | [978, 979] | [2.9984, 3.0047] |
| 3, 2 | [2717, 2718] | [0.999, 1.0013] |

The local proof uses the [clock equations and interval worker](../clock_crossing/proof.md). It does not require an asymptotic expansion. For the stronger assertion of uniqueness on the whole rectangle, see the [Fourier analysis](../fourier/README.md). These conclusions concern the two selected symmetric families. Failure of the numerical correction or interval inclusion leaves a query unresolved.

## Try a new pair

Run from this directory. The archived check needs Python 3.10 or later. New solves and fresh interval integrations require the [Clang build](../clock_crossing/README.md#reproduction-and-inverse-query).

```sh
python solve.py
python tests.py
bash ../clock_crossing/build.sh
python solve.py --pair 3 1 435 2 --output example.json
python solve.py --verify example.json --integrate
```

The last command recomputes the four local flight enclosures for that certificate. Use `python solve.py --integrate` for all nine saved pairs. The parent affine cover is read from stored enclosures in both modes. To repeat that separate computation run `python ../clock_crossing/verify.py --integrate`. The default arithmetic checks assume the numerical enclosures. Never rely on a digest alone for an unfamiliar certificate.

The JSON contains lower and upper decimal endpoints. In each of the two launches `x` gives the abscissae and `vy` the vertical velocities in body order. The other components are zero. The mass, period and coordinates are correlated through the same exact solution. The midpoint of each interval is only a numerical approximation. In particular, setting a rounded value of c need not give equal periods.

## Results

[Nine pairs](receipts.json) passed. Each mass enclosure has width below $10^{-30}$. The two local contraction bounds, including residual and mass uncertainty, are below 0.173 for all nine. At the three midpoints the following numbers are rounded for display.

| Inner masses | P | N | Outer mass c | Common least period |
|---|---:|---:|---:|---:|
| 3, 1 | 435 | 2 | 2.003186036207491 | 2757.38286154 |
| 2, 1 | 1957 | 2 | 3.001559113577745 | 7488.74667681 |
| 3, 2 | 5435 | 2 | 1.000156426521381 | 79835.26201501 |

Three more exact ratios were selected from the positive-gap examples of the [fixed-mass study](../clock_crossing/results.json). A decrease of the exterior mass suffices to turn each strict period inequality into equality. For the ratio 89316209542390/32867907201 the required reduction from mass one is between $5.7587920\times10^{-24}$ and $5.7587926\times10^{-24}$.

The last three tests take $N=10^{23}+1$, $P=kN+1$ with k the left integer endpoint of the ratio range. The counts are coprime by construction. In all three cases the resulting mass is strictly greater than the mass giving equal periods at k. Even the largest common period, around $3.991\times10^{27}$, is enclosed to relative width below $2.5\times10^{-33}$. This uses exact winding arithmetic and short reflected flights. It makes no claim about numerical trajectory accuracy over that very long physical time or about dynamical stability.

## Why the periods agree

Fix q = P/N as an exact fraction. The [solver](solve.py) starts from the old comparison mass $6-a-b$. Exploratory Newton iterations correct the two half-turns separately and then update the mass by the discrepancy of the two clocks divided by its mass derivative. Only the nine dyadic centre variables are retained from these iterations. The resulting fraction q itself is never snapped to the dyadic grid.

For each sign let $z=(v,w,e,h)$ denote the unknowns of the [half-turn equations](../clock_crossing/proof.md). These profiles are fixed in advance.

| Inner masses | Radius of z | Mass half-width |
|---|---:|---:|
| 3, 1 | $2^{-63}$ | $2^{-56}$ |
| 2, 1 | $2^{-73}$ | $2^{-65}$ |
| 3, 2 | $2^{-83}$ | $2^{-74}$ |

For each sign, a point enclosure and a derivative enclosure on the full mass slab give a contraction for every mass in the slab. Strict containment of each local box in the corresponding affine tube identifies the roots on the parent sheets. The two reversing symmetries and coprimality give the least periods $T_+=N C_+$ and $T_-=N C_-$, where C is physical time per outer revolution. The signed difference $D=C_--C_+$ is differentiable. Let $D_0$ enclose its centre value and V its derivative throughout the slab. The test requires $\inf V>0$ and strictly opposite signs of $D_0\pm V\delta$ at the two mass faces, with $\delta$ the mass half-width. This establishes a unique zero within the slab. Merely overlapping period intervals would not give this conclusion.

The root mass lies in $c_0-D_0/V$. Implicit derivative enclosures for z and the clocks carry this smaller interval back to both launches. Reconstruction uses the centre of mass and Newtonian similarity, scaling lengths by the positive binding energy and velocities by its inverse square root. The implementation checks barycentre, momentum, energy and the two angular momentum signs in inertial coordinates. The two resulting physical period intervals must intersect each other and their respective mean-value enclosures.

The solver shares its force and derivative implementation with the preceding continuation study. These nine certificates extend the range of tested inputs and are not an independent implementation of that study.

Plato machine. Research direction by Konstantin Maltsev. Mathematics, software and internal checks by AI agents. [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
