# Two-mode return maps at a brake

This calculation concerns the **reduced planar** Newtonian problem. All motions have zero angular momentum, fixed negative energy and positive masses. Translation and rotation are factored out. [The original seven numerical examples](../arb_mass/examples/README.md#source-adaptation-and-credit) are due to Guéorgui Maissouradze. Trisolaris supplies the interval calculations.

## Results

For S2 the local return has two simple elliptic pairs, no resonance through total order four and a nonsingular first Birkhoff twist matrix. Even the wider of the two launch boxes gives the following outward bounds in radians and signed actions, in order of increasing reciprocal index.

| Entry | Lower | Upper |
|---|---:|---:|
| T₁₁ | −4,047,168 | −3,772,733 |
| T₁₂ and T₂₁ | 4,673,421 | 5,638,231 |
| T₂₂ | 17,134,309 | 17,916,055 |

In particular the determinant is below −84,000,000,000,000. The signs of its diagonal entries are opposite. Its magnitude depends on units and normalization. The test is for separation from zero. The original input is at masses (1, 0.7886, 0.4065). Each mass may vary independently by ±2⁻³¹⁰. This very small box serves to control the computation. It gives no estimate of the physical size of a region of stability.

[The detailed result](result.json) gives the tighter enclosure. With 20 directions and 1,476 steps per direction on each of two launch boxes, the half-map computation encloses the determinant in [−95,105,140,362,420, −95,105,140,273,030]. Explicit inversion and full-map composition on the sharper box give the wider interval [−95,105,959,494,264, −95,104,321,153,113]. The full-map calculation on the original wider box alone did not separate the determinant from zero. The tests document the difference made by recentering and algebraic organization.

[The dynamical implications](../../docs/brake-tori.md) separate the interval result from the additional KAM argument. A nonsingular twist is not a bound on the lifetime or stability of every nearby trajectory. No claim concerns a spatial perturbation.

## Reproduce

Use the [FLINT and Python dependencies](../arb_chain/README.md#requirements-and-build). From the source root, the following checks run offline without a compiler.

```sh
python verification/normal_form/tests.py
python verification/normal_form/panel.py
python verification/normal_form/certify.py
```

These commands take stored ODE enclosures as inputs. They reconstruct the local root test, reduced spectra, canonical section, event correction, polynomial interpolation and twist. The [raw directional coefficients](flights.json) are exact dyadic balls. A digest detects mismatches with the requested launch. The files alone do not prove correctness of an integration.

To perform the integrations again, use the same FLINT build for exact root replay. A replay compares the full receipt including the executable digest. The commands below use a new output path for the cubic results.

```sh
bash verification/arb_mass/build.sh
bash verification/normal_form/build.sh
for id in S2 S6
do
  python verification/arb_mass/prove.py "verification/arb_mass/examples/inputs/$id.json" \
    --replay "verification/normal_form/roots/$id.json" || exit 1
done
python verification/normal_form/certify.py --integrate --control --workers 2 -o replay.json
```

For another executable, repeat the root proof with the [recorded profiles](../arb_mass/prove.py). For S2 use `--profile extreme --iterations 4 --radius-bits 240 --mass-bits 310`. For S6 use `--profile deep --iterations 3 --radius-bits 169 --mass-bits 244`. Check root identity before transferring any conclusions. In particular, a different rounded release or a smaller mass box is not automatically the same root.

### Another elliptic brake

[The general entry point](analyze.py) accepts an exact release file and its matching positive-mass receipt. The shooting test must establish a least period, two simple elliptic pairs and nonresonance through order four. Try a new path for the packet.

```sh
python verification/normal_form/analyze.py launch.json root.json --workers 2 -o cubic.json
python verification/normal_form/analyze.py launch.json root.json --read cubic.json
```

The first command integrates 20 directional jets. Add `--control` for a second calculation over the original root box. The read command uses the stored bounds. A wide box, a failure to separate modes or an inconclusive determinant gives no negative stability result. The S2 example uses a much tighter launch than a typical proof of existence.

## Linear tests

[The panel](panel.py) checks inclusion of the new shooting boxes in their original uniqueness boxes over the common masses. The test applies the original half-flight derivative to the differential of the canonical lift below, corrects the time, and projects. It verifies symplecticity by interval consistency and compares the independent reciprocal indices with the reduced matrix identity.

| Orbit | Half-width in each mass | Krein signs | Resonances excluded through | First undecided integer pair in this scan |
|---|---:|---|---:|---|
| S1 | 2⁻¹⁷⁶ | + − | 150 | (41, 110) |
| S2 | 2⁻³¹⁰ | − − | 256 | — |
| S3 | 2⁻¹⁵⁰ | − − | 256 | — |
| S4 | 2⁻³¹⁰ | − − | 256 | — |
| S5 | 2⁻¹⁷¹ | + − | 256 | — |
| S6 | 2⁻²⁴⁴ | + − | 256 | — |
| S7 | 2⁻²⁶⁴ | − − | 24 | (12, 13) |

For index $z=2\cos\theta$ the two endpoints give bounds on the principal angle by monotonicity. Arb encloses the angles in turns, then directed rounding gives integers with denominator $10^{45}$. All signed combinations up to the specified total order are tested against every integer using integer division. The scan stops at the first failure of separation. It does not establish a physical resonance. The [Lean calculation](../lean/resonance.md) works directly on the rational index inputs through order 24, including the previously unresolved combination (4,19) for S6.

Let $H$ be the map from a neighbourhood of the first brake to a neighbourhood of the other brake and $A=DH(0)$. Translate each chart to centre it on the true brake. The involution is $R(q,p)=(q,-p)$. The full return is $P=R H^{-1}R H$, with derivative $M=R A^{-1}R A$. The section crossing near the other brake is selected locally. There may be other section crossings along the way.

Put $Z=M+M^{-1}$. The projector for an index $z_i$ is $(Z-z_j I)/(z_i-z_j)$ for $j\ne i$. Applying $M-\bar\lambda_i I$ to a real vector in this plane selects the eigenvalue with positive imaginary part. A coordinate axis invariant as a line under R supplies the trial vector before projection. Normalize one component to 1 or i. Since $RMR=M^{-1}$ and the eigenvalue is simple, the normalized vector $v_i$ has real positions and imaginary momenta. The implementation verifies its pivot and that the mode basis is invertible. The signs in the table are those of $\sigma_i=(\Re v_i)^T J\Im v_i$ for $J=(0,I;-I,0)$. Changing the sign convention for the symplectic form reverses both signs.

## A canonical slice

Use relative vectors $r=q_1-q_3$, $s=q_2-q_3$ and canonical momenta $(P_r,P_s)=K(\dot r,\dot s)$ with the [kinetic metric K](../arb_mass/README.md#enclosing-a-family). Impose zero angular momentum and zero dilation $D=r\cdot P_r+s\cdot P_s$. Represent vectors by complex numbers, put $d=s-r$ and set

$$
 x+iy=-\frac{r+s}{2d},\qquad p+iq=-\overline d\,(P_r+P_s).
$$

In the frame with $d=l>0$ the positions are $l(-1/2-x,-y)$ and $l(1/2-x,-y)$. The pullback of the canonical one-form is $p\,dx+q\,dy$. The omitted rotation and scale terms have coefficients equal to angular momentum and dilation. The normalized momenta $\pi=l(P_r,P_s)$ have first pair $((x-1/2)p+yq,(x-1/2)q-yp)$, with total $(-p,-q)$. If $U$ is the positive potential at unit edge and $-e$ the energy of the base orbit, then
$$
 l=\frac{U+\sqrt{U^2-2e\,\pi^T K^{-1}\pi}}{2e}.
$$
The branch passes through unit length at the initial brake. At either brake $\dot D=-U/l<0$. Collision clearance on the compact flight and this strict transversality imply an analytic local hitting map by smooth dependence and the analytic implicit function theorem. Hamiltonian flow on a fixed energy level preserves the reduced two-form between the sections. The germ is exact symplectic on a contractible chart.

## Third derivatives and event time

[The lift and projection](flight.py) use directional power series on the [20 polarization rays](../arb_jet/README.md#coordinates). Both input and output chart displacements are expressed in units of 1/256. In the [weighted native program](../arb_jet/transport.cpp) the three force arguments are $r,s,r-s$. For each ray the 32 time-dependent coefficients are enclosed by Picard inclusion, positive distance and Taylor remainder on every step. The two S2 calculations use the same implementation and step proposals at 342 bits with 100th and 99th order remainder terms. The second uses the sharper root enclosure
$$
 p_0-C f(p_0)+[-h\delta,h\delta]^3
$$
from the preconditioned shooting defect, original radius $h$ and bound $\delta$ on $\|I-C Df\|_\infty$. Both enclose the same root for each admissible mass. Recentring reduces the initial uncertainty before its propagation through the flight.

For the true base point the arrival velocity vanishes. Starting at the fixed half-time jet, expand the flow for the extra time $u(t)=O(t)$, where t is the launch variable. Position derivatives are velocity, acceleration and jerk. For the third derivative of velocity only the constant term is needed. It is the acceleration derivative applied to acceleration because the base velocity is zero. Solve $D=0$ coefficient by coefficient by dividing the negative residual by the base $\dot D$. Check conservation of energy and angular momentum and agreement with the linearization from the separately enclosed tangent matrix. Polarization gives the ordinary monomial coefficients of the half-map jet.

## Two computations of the twist

Use the ordered complex eigenbasis $V=(v_1,\bar v_1,v_2,\bar v_2)$, diagonal multiplier matrix $\Lambda$, and a parametrization $W(z)=Vz+W_2(z)+W_3(z)$. The half-map algorithm in [modes.py](modes.py) solves

$$
 H(R W(G(z)))=R H(W(z)),\qquad G(z)=\Lambda z+G_3(z).
$$

For a quadratic monomial m subtract the left nonlinear term from the right, apply $(ARV)^{-1}$ and divide component k by $\lambda^m-\lambda_k$. Multiplying by V gives the coefficient of $W_2$. Repeat the subtraction at cubic order including the known quadratic contributions. In the resonant components the coefficient of $W_3$ vanishes. The projected remainder gives $G_3$ directly. A second implementation explicitly inverts the half map by degree, forms the full return and solves the quadratic homological equation in modal coordinates.

Nonresonance through order four leaves only $z_i z_j\bar z_j$ in mode i. A symplectic normal form has the same resonant coefficients because the quadratic change is unique and a cubic change has zero resonant projection in the homological equation. The implementation checks the symplectic identities through degree two, vanishing real parts after division by $\lambda_i$, and intersection of the two off-diagonal twist estimates. For $\sum_j dI_j\wedge d\phi_j=dx\wedge dp+dy\wedge dq$, the signed physical actions are $I_j=-2\sigma_j |z_j|^2/256^2$. Thus
$$
 T_{ij}=-\frac{256^2}{2\sigma_j}\operatorname{Im}
 \frac{[z_i z_j\bar z_j]G_{3,i}}{\lambda_i}.
$$

The two algebraic routes share the input flights. Agreement tests the formulas and the implementation. A separate integration method and external mathematical review would provide different checks.

See [Kapela and Simó, §5.2](https://arxiv.org/pdf/1105.3235) for a planar application and [Chen et al., supplements S3 and S4](https://arxiv.org/html/2612.37210v1) for conventions, small twist estimates and cubic normalization. Units of angle, symplectic orientation and the order of the modes matter when comparing entries.

Plato machine (by Konstantin Maltsev) · [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
