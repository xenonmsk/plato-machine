# An isolated minimizer among complete and transient motions

## Local inequality

Use the [fourteen-event orbit](../../annulus-witnesses/verification/h1/witness/README.md) at energy −1 with zero angular momentum and equal unit masses. Write $T$ for its normalized fundamental arc, $4T$ for its least relative period, and $k_*$ for its exact thickness, in $(0.500190202320476068,0.500190202320476069)$. All times below are normalized. This calculation assumes the previously verified root and symmetry extension.

In the section coordinates below take the shorter gap on the left, the middle body labelled 2 and positive transverse coefficient. Use **both signs** of $\alpha,\beta$. Take the closed four-dimensional cube of radius $2^{-43}$ about
$$
 c=(0.279684204267553050682304,\ 1.401141134360257543433852,\ 0,\ 0).
$$
The true root $z_*$ belongs to the cube of radius $2^{-76}$ about $c$. Here and below a cube uses the infinity norm. The formula for the section is geometric. No assumption of the thin layer at 0.10 is made.

**Local bound.** Every point $z$ of the larger cube has a collision-free trajectory through the comparisons below, in both directions. At some time $|t|<15.46$ it satisfies
$$
 |2/U(t,z)-1|\ \ge\ k_*+\tfrac{121}{100}\|z-z_*\|_\infty .
$$
Thus the reference orbit is a strict, linearly isolated local minimizer on the reduced section, even against nonperiodic, nonsymmetric competitors. Among complete solutions with thickness at most $k_*$ the only one that can meet this chart cube is the reference orbit up to the allowed changes of frame, labels and time. This does not imply a global minimum or the existence of a periodic global minimizer.

## The section

Place the bodies on a horizontal axis in the order $1,2,3$ with the centre of mass at zero. Let $d$ be the span, $\lambda$ the left gap divided by $d$, and $U_0$ the potential at launch. Thus $d=(1+1/[\lambda(1-\lambda)])/U_0$. Write $X$ for the three horizontal coordinates, $R=|X|$ and $W=(X_2-X_3,X_3-X_1,X_1-X_2)$. With $e=X/R$ and $f=-W/(\sqrt3 R)$ the two velocity columns are

$$
 \alpha e+\beta f,\qquad
 \sqrt{2(U_0-1)-\alpha^2-\beta^2}\ f .
$$

Indeed $e,f$ are orthonormal in the zero-sum plane. These expressions impose energy and angular momentum exactly. The sign of $f$ agrees with [minimum.cpp](minimum.cpp), where the first component of the transverse relative velocity is proportional to $1-2\lambda$. We use the four coordinates $(\lambda,U_0,\alpha,\beta)$.

## Fixed physical times, exact peak

By the two reversers of the reference motion, U is even, has period $H=2T$, and is symmetric about T. Only the reference solution is assumed reversible. Choose a time $t_*$ attaining the global thickness on $[0,T]$. The [binding test](bind.py) verifies the centre, scale, period bounds and lower threshold from the witness data. The reference launch has low U. On the first flight the verifier proves $U>4/3$ and excludes any interior stationary value $U\ge4.001$ except for
$$
 |t_*-4.53923776354632|<2^{-33}.
$$
Indeed, the certified lower thickness forces an upper-potential peak above 4.001. The terminal region from 4.99 through 4.997 has no such value. On each other closed slab it suffices to exclude a high value, prove the derivative is nonzero, or include the entire slab in this short time interval. Ambiguous slabs are bisected with new Taylor enclosures and the parent tube for the remainder. No uniqueness of the peak is needed.

At the eight **fixed** physical times
$$
 \pm t_*,\quad\pm(H-t_*),\quad\pm(H+t_*),\quad\pm(2H-t_*)
$$
the reference potential is identical. These times depend on the exact reference solution alone. They never track a moving maximum of a perturbed orbit. For each positive time the verifier encloses all launch derivatives of U on the entire large cube. The half-period centre 9.993616085505193 and the peak centre give a total time uncertainty less than $2^{-32}$. The normalized initial map is differentiated in interval arithmetic. The Cartesian kernel encloses its full flow tangent. A final two-sided Picard tube encloses the time displacement. For field Lipschitz bound L and time radius h with $hL<1/2$, the extra tangent error is bounded by $2hL$ times the column norm. Negative-time rows follow from the identity $U(-t,\lambda,U_0,\alpha,\beta)=U(t,\lambda,U_0,-\alpha,-\beta)$ on a cube invariant under this involution.

## A finite certificate of strict separation

For the eight rows $g_i$ of gradients and each signed coordinate $(j,s)$, the nonnegative [integer weights](weights.inc) give a weighted average $v$ with
$$
 s v_j-\sum_{m\ne j}|v_m|>9.69.
$$
This interval check is uniform. Choose the signed coordinate of greatest displacement in $\delta=z-z_*$. Integrate the same weighted average of differentials along the straight segment. Some fixed-time potential then exceeds or equals the common reference peak plus $9.69\|\delta\|_\infty$. The program verifies all eight comparison potentials are below 4.002. On the increasing branch $1-2/U$ the derivative is at least $2/(4.002)^2$ there. The product with 9.69 strictly exceeds 1.21. This yields the claim, with strict inequality for a nonzero displacement.

**Short-window countercheck.** On $[-H,H]$ all active times of the reference lie in the first two positive windows or their negatives. The derivative in the direction $(2,-7,0,0)$ is strictly below −8 for the potential at every one of these times. Compactness and continuous dependence imply the maximum thickness on this interval strictly decreases for a sufficiently small positive move. To see this, take a neighbourhood of the compact active set on which the thickness derivative stays strictly negative. The compact complement starts with a strict gap and retains a gap for small moves. The longer window above forces an increase for the very same perturbation. Thus optimizing over **one full relative period centred on the syzygy** can give the wrong sign for the all-time problem.

For the transfer to all fourteen marked events and a general sufficient condition see [Transport](Transport.md).

## Replay

From this directory run bash check.sh with the FLINT configuration in the [bundle instructions](../README.md). This tests [the local bound](minimum.cpp), the [transport to other events](Transport.md) and the [two-sided exclusion](Cone.md). The [fixed-time enclosures](run43.txt) are compared byte for byte. The weights were proposed by a numerical linear program. The proof uses their integer values and strictly positive interval margins.
