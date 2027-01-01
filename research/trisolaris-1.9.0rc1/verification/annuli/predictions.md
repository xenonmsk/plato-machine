# Prospective tests of the two rotation senses

The pilot used n = ±1 and p = 16, 32, 64, 128, 256, 512. A single negative-sense pilot at p = 65,536 checked feasibility at increased precision. These are development cases. Use p = 1024, 2048, 4096, 8192, 16384 and 32768, n = ±1, for the extrapolation. Repeat at (4097, ±2) and (8191, ±3) to test other winding counts. The first mesh has 80 steps, radius $2^{-112}$. Use 96 steps and $2^{-117}$ for selected repeats.

Let $r=|n|/p$ and $d=(2/3)^{1/3}r^{2/3}$. The predictions for the quarter-turn branch, made after the pilot, are
$$
 k(\pm r)=\tfrac7{12}r^2-\tfrac76dr^2\ \pm\tfrac{19}{18}r^3+O(r^{10/3}),
 \qquad \frac{T(-r)-T(r)}{\pi p r^5}=\frac{97}{288}+o(1).
$$
Test positive separation of the two thicknesses and of the two periods, and enclosure inside (2.0, 2.2) for the thickness difference divided by $r^3$ and (0.33, 0.35) for the period difference divided by $\pi p r^5$. A failed inclusion gives no sign. A decisive reversed sign refutes this finite prediction. An asymptotic statement needs the separate analytic argument. There is no prediction about which branch minimizes thickness among all orbits.
