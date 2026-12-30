# A second computation by interval shooting

This supplement reconstructs the same set of signed windings by a physical-time calculation. It was the first route used in this project. The Fourier census in the paper was obtained subsequently and runs without these files.

## What is independent

The integration and the radial estimates give a separate decision at every candidate with $0<|n|/p\le1/256$. The exclusion of larger slopes uses Section 11 of the paper. The identification of the two branches on the overlap uses the uniqueness argument in Section 12. For the smallest time gaps, this reconstruction still uses the stationary comparison in Section 7. Thus the computations have different numerical inputs but share analytical steps.

From the root of the paper directory, run the following with Python 3.10 or later.

~~~sh
python3 -IB shooting/radial.py
python3 -IB shooting/replay.py
python3 -IB fourier/crosscheck.py --shooting
~~~

The first script checks the rational constants in [the derivation](RADIAL.md). The second verifies the interval inclusions described below and checks the signed list against [the published data](../data/periods.csv). The third uses a separate dyadic Fourier implementation. It checks that both thickness and period intervals intersect the corresponding shooting estimates at all 63 selected points.

## Interpreting the enclosures

The [parameter solver](solver/family.cpp) uses the regularized outer variables in the radial note. The [point solver](solver/quarter.cpp) uses ordinary scaled Jacobi positions and velocities. Its unknowns are initial inner and outer tangential speeds, the length ratio and the quarter time. In the notation of the paper these are $(v_g,rW_g,dM_g,h)$. The two solvers share the [Taylor recurrence](solver/jacobi.hpp) and [real ball operations](solver/balls.hpp).

Each coordinate carries its first derivatives in the three nontemporal parameters. The time column follows by evaluating the field at the endpoint with the final axis held fixed. For the inverse power $w=D^{-3/2}$ of a squared distance, comparison in $2Dw'=-3D'w$ gives the coefficient multiplying $D_iw_{j-i}$ as $-2j-i$ after division by $2jD_0$. The components evolve by the same recurrence, including the variational columns by the product rule. A strict Picard inclusion on the full augmented state encloses each step. The expansion uses coefficients through degree 21 at the initial state and the degree 22 coefficient on that tube as a Taylor remainder.

The parameter calculation uses 192 bits and 48 steps to $\pi/2$, followed by a tube covering the time displacement in both directions. The point calculations use 224 bits and 80 steps on the quarter. Each point box has radius $2^{-112}$. The solvers check orientation, clearance and monotonicity of the lifted angles. The point solver also encloses the sign of the potential derivative on every interior step, and the sign of the second derivative on the first and last steps. The potential derivative is exactly zero at the two symmetric endpoints of the root. These facts put its extrema at the endpoints. The terms in the time derivatives are evaluated on the closed step, with the highest derivative coefficient enclosed over the whole tube.

The [stored outputs](endpoints/) have one header and a final success line. Each named ball has four signed hexadecimal integers $a,b,c,d$ denoting midpoint $a2^b$ and radius $c2^d$. The [rational checker](boxes.py) recomputes the preconditioned contraction and image defects and checks every point box for strict inclusion in the uniform box after transformation. In particular it tests the length ratio by cubing positive quantities. The displayed enclosures are outputs of the numerical solver. Their arithmetic readback alone does not prove the differential equations have been integrated correctly.

## The two uses of the point calculations

1. [The envelope test](envelope.py) uses the two inequalities proved in the radial note. Cubing and squaring positive quantities with outward rational endpoints gives 31,134 certain inclusions and 31,158 possible ones. All 24 remaining signed cases are checked individually. Ten pass.
2. [Paired bounds](bands.py) use the upper estimate for the mean of the potential in the Fourier calculation and the prograde amplitude to test both signs together. For 15,548 unsigned pairs these bounds suffice for both signs. The other 48 signed representatives use 48 separate physical-time enclosures. Nine of these files were already used in the first step. Sorting the resulting 15,596 intervals in units $2T/\pi$ gives gaps greater than $10^{-11}$ between successive groups. The analytical comparison within a pair gives the smaller lower bound in the paper. The 15,592 blocks in the main Fourier calculation group all opposite signs, including four pairs that are separated by individual integrations here.

## Regenerating the numerical inputs

Use a clean working copy. The optional build requires a C++17 compiler, FLINT 3 with Arb, GMP and MPFR. The build script accepts FLINT_PREFIX or uses pkg-config. If these libraries are outside the loader's search path, configure the local loader for your installation. Run from the paper directory.

~~~sh
bash shooting/solver/build.sh
python3 -IB shooting/replay.py --regenerate regenerated
~~~

The output directory must not already exist. This recomputes one slab and 63 point enclosures using the supplied solver sources. The same rational checks then run on the new outputs. Different numerical libraries may give different outward endpoints. Compare the decisions, guards and intervals as well as the file hashes. Never substitute a numerically rounded midpoint for the certified root.
