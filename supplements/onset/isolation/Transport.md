# Transfer to every marked event

Use $r=q_1-q_3$, $s=q_2-q_3$ and the chart, normalization and full conditional inputs of the [local theorem](README.md). Rows in [charts.txt](charts.txt) describe Cartesian boxes in $(r_x,r_y,s_x,s_y,\dot r_x,\dot r_y,\dot s_x,\dot s_y)$. All coordinates of each centre are exact dyadics, with signed hexadecimal integer and signed hexadecimal exponent in the first two fields after the axis index. The last two fields vanish. The common coordinate radius in a block is two raised to the negative of its listed radius exponent.

| Representative | Middle body | Radius | Upper error on return to the base chart |
|---:|---:|---:|---:|
| 0 | 2 | $2^{-45}$ | $8.519\times10^{-14}$ |
| 1 | 1 | $2^{-50}$ | $6.441\times10^{-14}$ |
| 2 | 2 | $2^{-50}$ | $8.712\times10^{-14}$ |
| 3 | 3 | $2^{-51}$ | $6.362\times10^{-14}$ |

The physical subset requires zero centre and linear momentum, unit masses, $J=0$ and $E=-1$. The surrounding interval computation does not need these equalities for propagation. They are required to identify the resulting chart with physical initial data. No initial syzygy condition is needed for pulling a state back to the base section.

At representative $i$ let $t_i$ be the printed decimal stamp in [transport.cpp](transport.cpp). The true event lies inside $t_i\pm2^{-39}$ by the witness enclosures, unchanged by the initial horizontal reflection. Advancing the tiny reference box to $t_i$ gives an area interval $A$. On the signed Picard tube the derivative interval $V$ excludes zero. The displacement of the event belongs to $-A/V$ by the mean value theorem. Its magnitude is less than the chosen span. A first-order enclosure using the vector field on that smaller two-sided tube locates the true event strictly within the listed Cartesian box. At zero the launch itself is used.

For the converse, advance every member of that Cartesian box **backwards** by the same nominal time $t_i$ using velocity reversal. Restore the physical velocities. On a two-sided tube of radius $2^{-32}$ the area derivative is strictly positive and the quotient $-A/V$ lies in its interior. Each state must cross by the derivative lower bound, and crosses only once there. The same mean-value construction encloses the section state. On the collinear section with middle label 2, align $-r$ with the positive horizontal axis. Then
$$
 \lambda=1-r\cdot s/|r|^2,\quad
 \alpha=\dot I/(2\sqrt I),\quad
 \beta=\frac{((1-\lambda)\dot r-\dot s)\cdot(-r)}{\sqrt{3I}} .
$$
Together with U, these coordinates enter the original open cube since every error in the table is below $2^{-43}$. Consequently any complete solution of thickness at most $k_*$ passing through **any** of these boxes is equivalent to the reference. For other solutions the linear lower bound uses the distance at the pulled-back section, not the Cartesian distance along the orbit.

For event index $m$ modulo 14 write $m=7j+r_0$ with $-3\le r_0\le3$. Start with the box of representative $|r_0|$. For $r_0<0$ apply time reversal composed with horizontal reflection, fixing labels. For each shift by seven apply the half-period rotation and exchange bodies 1 and 3. Rotation can be absorbed in the common allowed frame transformation. For a label exchange reconstruct the three bodies first and form the two new differences only afterwards. Use **images of the boxes**, or test membership after the inverse transformation. An axis-aligned hull of an image need not have this guarantee. These symmetries transport exact event centres and preserve the conclusion, covering all fourteen marked events. Use the open saturation of the interior of the base section cube under rotations, reflections, time reversals, permutations and finite flow times. Transversality makes it open in the physical manifold. The strict pullback places the certified closed boxes inside it. The assertion is local to this saturation.
