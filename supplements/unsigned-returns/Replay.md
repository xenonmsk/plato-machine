# Physical and symbolic controls

Both certificates assume the relative Cartesian Taylor and variational enclosure kernel of [the generator witness](../annulus-witnesses/verification/h1/witness/), with SHA-256 digests

~~~
3d3023ef196a780764317f14a083cbed5e3d6412671e43f5948f01f52657ca38  verification/h1/witness/arc.cpp
5bdd2e5baa9fb100df4d1109b89ff8b3309fe91cc8d2878ec856f0dba15c4a89  verification/arb_euler/flow.hpp
~~~

From this directory set TRI to the included witness package and FLINT_PREFIX to a FLINT 3 development installation. Use matching dynamic libraries on the loader path.

~~~sh
set -eu
TRI=../annulus-witnesses
for f in seam sector
do
  c++ -O3 -std=c++17 -fno-fast-math -ffp-contract=off \
    -I"$TRI/verification/h1/witness" -I"$FLINT_PREFIX/include" "$f.cpp" \
    -o "$f" -L"$FLINT_PREFIX/lib" -lflint -lmpfr -lgmp
  "./$f" > "$f.log"
  cmp "$f.log" "$f.txt"
done
python3 -IB words.py
~~~

The time steps use enclosure of the full solution by Picard tubes and Taylor remainder bounds. Each monitored substep either excludes zero of the area throughout or requires the derivative strictly signed on the tube. A crossing is then characterized by endpoint signs, apart from the prescribed launch zero in seam. Crossing tubes require a strictly longest opposite side. Unresolved cells are subdivided using a fresh Taylor evaluation at the midpoint, enclosing its remainder using the original tube. Time arguments, initial data and exit witnesses are intervals. Intermediate unsupported contacts fail assertions. Diagnostics on the printed times alone do not prove these conclusions.

An exploratory floating point search suggested the two inputs. The first wide face test for seam gave no sign due to interval inflation. We centred the bracket using a point diagnostic, tightened it, and tightened the two face clocks. The diagnostic with the sign gate temporarily disabled was discarded. Only the final checked runs enter these certificates.

## Second test without imposing a reflection

[sector.cpp](sector.cpp) verifies a closed four-dimensional box at a local size minimum. Each of the four decimal values on its input lines stands for the entire interval of radius $2^{-90}$. Put $h=\sqrt{1-u^2}, l=\sqrt{1-c^2}, m=\sqrt{1-s^2}$ and use the Jacobi vectors $x=q_2-q_1$, $y=q_3-(q_1+q_2)/2$. The expressions are
$$
 x=\sqrt2 R u(c,l),\quad y=\sqrt{3/2} R h(1,0),\qquad
 \dot x=\sqrt2 h V(cs-lm,ls+cm),\quad
 \dot y=-\sqrt{3/2}u V(s,m)
$$
where $V=\sqrt{2(U-1)}$. Compute f from these positions at $R=1$, then set $R=f/U$. This yields $I=R^2,\dot I=0,\ddot I>0$ and exactly $E=-1,J=0$ by the Jacobi metric with coefficients $1/2,2/3$. The four parameters are recovered locally by the size-free length of x, its cosine with y, U, and the radial fraction of the inner velocity. Backward propagation changes both velocity signs before the step and restores the physical derivative sign in the output.

On the entire interval $[-20.1,20.1]$ all these histories have cost below $497/1000$ and the [26 consecutive events](sector.txt)
~~~
32323123131321323231231313
~~~
At each of the twelve possible pairs of events 14 steps apart the differences in $\dot I$ and U have magnitude above .09 and .0007 respectively. The same motions **all** exceed .53 in both time directions before absolute time 20.5. This is one exact segment per initial state, without replacing an end by its optimal continuation.

For W the seven-letter shift equals the transposition (13). After a common relabelling our segment agrees with 26 consecutive letters of the periodic repetition. Seven starting positions are enough to exhibit **every** phase of every block of at most 20 letters under the allowed relabellings. Either initial crossing sign is available by reflection. The [finite check](words.py) verifies the statement directly. Thus every such signed block is individually realizable with its entire intervening time at cost below .497. No list of forbidden blocks of that size justified solely by the impossibility of a finite physical realization in the layer can exclude the W code. A measured phase match or an all-time condition is stronger. See [the seam theorem](Seam.md) for what persists even with exact endpoint constraints.

## Sensitivity to the integration settings

The separate review ran [seam](control/seam.txt) with bits 288, degree 48, variational degree 32 and fraction .032, and [sector](control/sector.txt) with 304, 48, 32, .031. Only these four settings were changed. The face signs, words, bounds and strict exits passed again, including padding through 15. The two integrations use the same underlying enclosure kernel. This is a grid and precision check, not an independent second integrator.

At the central join the observation $Y=I\dot U+\dot I U/2$ of the [inertia analysis](../../research/inertia-returns/Inertia.tex) separates these endpoints by more than .1002001. As pointed out in the editorial check, $\dot I=0$, $IU^2\ge25/2$ at collinearity and $U<4000/1001$, so $|\Delta Y|>(25/2)(1001/4000)^2\cdot .128$. Also $\|\nabla U\|\le\sqrt2 U^2$ by the triangle inequality on the three pairs, hence after aligning the labelled positions the barycentric velocity jump has Euclidean norm above $.128/(16\sqrt2)$.
