# Which clock is being compared?

At fixed energy, a counter-rotating outer orbit has a **shorter** physical period than its co-rotating counterpart in 10 of the 37 recorded comparisons. At fixed angular momentum magnitude it has a **longer** period in all 37. This distinction affects all three observed adjacent-integer reversals. The [interval table](clocks.csv) contains 19 equal-mass and 18 unequal-mass pairs. All comparisons are retrospective.

| Masses | p | Difference at energy −1 | Difference at absolute momentum 1 |
|---|---:|---:|---:|
| 3, 1, 2 | 217 | +2.135 × 10⁻¹² | +0.032094 |
| 3, 1, 2 | 218 | −3.351 × 10⁻¹² | +0.032043 |
| 3, 2, 1 | 2,717 | +4.76 × 10⁻¹⁸ | +0.170051 |
| 3, 2, 1 | 2,718 | −6.32 × 10⁻¹⁸ | +0.170029 |
| 2, 1, 3 | 978 | +1.025 × 10⁻¹⁵ | +0.008775 |
| 2, 1, 3 | 979 | −3.131 × 10⁻¹⁵ | +0.008772 |

Values in this table are approximate. In each row compare the two fixed, labelled shapes of trajectories with windings $(p,1,1)$ and $(p,-1,-1)$ after the indicated rescaling. The differences are counter-rotating minus co-rotating. Neither the orbits nor the two clock choices minimize over other solutions. This calculation establishes no rule outside the recorded pairs. The geometric interpolation below varies the physical normalization only. It gives no uniqueness result as masses or winding numbers change.

## Comparison by similarity

For a given pair let $P_\pm$ be the two least periods at energy −1, and $j_\pm$ their absolute angular momenta there. Both are positive. The [checker](clocks.py) also verifies $j_+>j_-$ in every row. The invariant $|J|\sqrt{|E|}$ differs between the two solutions, so they cannot be brought to the same energy **and** the same angular momentum magnitude by Newtonian rescaling.

If the target absolute momentum is $j_*$, the periods are $P_\pm(j_*/j_\pm)^3$. Their order is independent of the positive choice of $j_*$. A sufficient and necessary inequality for the counter-rotating member to have longer period at this common magnitude is
$$
 P_-j_+^3>P_+j_-^3 .
$$
For each pair we check the gap by dividing intervals and separately check this product inequality with angular momenta reconstructed in inertial coordinates. Neither step re-integrates the trajectory. If the signed momenta must agree as well, reverse time on one member. This reverses all three windings together and preserves the relative sense.

## How accurately must energies agree?

The two periods coincide when the ratio of physical binding energies is
$$
 \frac{|E_-|}{|E_+|}=\left(\frac{P_-}{P_+}\right)^{2/3}.
$$
The columns **energy_ratio_offset** enclose this quantity minus one. At masses (3,2,1), p = 2,718, the offset is between $-1.062\times10^{-22}$ and $-1.049\times10^{-22}$. A relative change of only $2\times10^{-22}$ in the counter-rotating member's binding energy can therefore reverse the sign. There is an [explicit regression test](tests.py) using the full rational intervals. Rounding both periods to ordinary floating-point numbers loses the signed difference.

## A continuous diagnostic

Fix common positive reference scales $E_*,J_*$ and impose a dimensionless normalization
$$
 \left(\frac{E_*}{|E|}\right)^{(1-\lambda)/2}
 \left(\frac{|J|}{J_*}\right)^\lambda=1,\qquad 0\le\lambda\le1 .
$$
The left side scales linearly in the similarity parameter s of [the inverse search](README.md#geometry-and-scaling). The normalized period ratio is therefore
$$
 R(\lambda)=\frac{P_-}{P_+}\left(\frac{j_+}{j_-}\right)^{3\lambda}.
$$
It increases strictly since $j_+>j_-$. In the ten sign-changing comparisons it crosses one exactly once at
$$
 \lambda_*=\frac{\log(P_+/P_-)}{3\log(j_+/j_-)}.
$$
The table gives outward bounds on this exponent. Empty entries have no crossing on the chosen interpolation. The location depends on the interpolation, while the two endpoint ordering tests have direct physical definitions.

For $1<q\le2$ put $a=(q-1)/(q+1)$. The log calculation sums $2\sum_{i=0}^{15}a^{2i+1}/(2i+1)$ with an upper tail of $2a^{33}/(33(1-a^2))$. All comparisons use exact rational interval endpoints. The CSV rounds outwards to 14 significant digits. From the repository root, run **python analysis/inverse clocks** to check every row against the pinned source tables and the physical launch bounds.

Plato machine. Research direction by Konstantin Maltsev. Mathematics and software by AI agents.
