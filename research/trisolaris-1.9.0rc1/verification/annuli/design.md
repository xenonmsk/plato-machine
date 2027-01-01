# A quarter-turn construction in Jacobi coordinates

## Design fixed before comparison

This test concerns three equal masses with G = 1. It has no rest requirement. The target is the thickness of specific periodic trajectories with winding triple $(p,n,n)$, not a lower bound on all motions of a given topological type. The proposed comparison value is $7/12$ for $k/(n/p)^2$. No fitted coefficient enters the shooting equations.

Set $X=q_2-q_1$ with initial length 1 and $Y=\varepsilon(q_3-(q_1+q_2)/2)$ with initial length 1. Put $s=\sqrt{2}t$. For $F(z)=z/|z|^3$ and $A_\pm=Y\pm\varepsilon X/2$, subtraction of the three accelerations gives

$$
 X''=-F(X)+\varepsilon^2(F(A_-)-F(A_+))/2,\qquad
 Y''=-3\varepsilon^3(F(A_-)+F(A_+))/4 .
$$

Start $X=Y=(1,0)$ with $X'=(0,v)$ and $Y'=(0,w)$. Choose coprime integers $p>0,n\ne0$, $|n/p|\le1/8$, set $m=p-n$ and $\phi=\pi n/(2m)$. The initial guess consists of two independent circles with $v=1,w=n/p$, $\varepsilon^3=2w^2/3$ and $h=\pi/2+\phi$. At the unknown time h require X perpendicular and Y parallel to $e_\phi$, and both velocities perpendicular to their respective positions. Four scalar constraints determine v, w, ε and h. Check the signs of the two final projections, nonzero distances and the continuous argument increments separately.

Reflection across the initial axis reverses the motion. Reflection across the final axis with exchange of the two inner bodies also reverses it. Their composition advances time by 2h, rotates Y by $2\phi$ and X by $\pi+2\phi$. The full labelled time in s is $4mh$. The outer relative vectors have the winding of Y by straight-line homotopy. Coprimality precludes any repeated shorter labelled period. These tests leave the unlabeled quotient out.

Compute the entire variation of
$$
 U=|X|^{-1}+\varepsilon(|A_-|^{-1}+|A_+|^{-1}),\quad
 B=U(0)-v^2/2-2w^2/(3\varepsilon^2).
$$
For $B>0$ the normalization to energy −1 gives $T=4mhB^{3/2}/\sqrt{2}$ and $k=\max |2B/U-1|$. Symmetries preserve U, so one quarter suffices. Enclose potential derivatives on every time slab. Prove strict monotonicity by U′ on interior slabs and U″ at the two endpoints, using exact stationarity there. Keep failed tests. Start with p = 16,32,64,128,256,512 and n = ±1. Try other coprime n to distinguish a winding-ratio effect from a turn-count effect.

Plato machine. Research direction by Konstantin Maltsev. Mathematics and implementation by AI agents.
