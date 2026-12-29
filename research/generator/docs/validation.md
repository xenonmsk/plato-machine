# From a shooting solution to an interval enclosure

## Claim and equivalence

The catalogue gives 100 separate local existence calculations for planar, collision-free periodic solutions with equal masses and simultaneous rest. The underlying equations use unit gravitational constant and unit masses. Positions and velocities have two real components per body. The centre of mass and total momentum vanish in the shooting frame.

Translations, orthogonal transformations, relabelling, time shifts, time reversal and Kepler rescaling preserve a class. The calculation isolates a solution in a specified section, branch, scale and neighbourhood. It does not address global uniqueness.

## The finite problem

At a collinearity set the local positions to $a,b,-a-b$ on the real axis with $a<-a-b<b$. Write the velocities of the first two bodies as $u+iv$ and $x+iw$ in this frame. Conservation of angular momentum and the fixed energy $E$ give

```math
w=-\frac{(2a+b)v}{a+2b},\qquad
U=\frac{1}{b-a}+\frac{1}{-2a-b}+\frac{1}{a+2b},
```

```math
x=\frac{\sqrt{4(E+U)-3u^2-4(v^2+w^2+vw)}-u}{2}.
```

The third velocity balances their sum. Each node supplies two positive durations. The left flight starts at this state. For the right flight the first two positions become $-b,-a$ and the first two velocities become $x+iw,u+iv$. This combines time reversal, a half-turn and a permutation.

For $e=q_2-q_1$ the shape coordinate is $z=-3(q_1+q_2)/(2e)$. Each endpoint must have zero dilatation $\sum_i q_i\cdot v_i$. The chart velocities vanish at the two outer endpoints. At an interior joint, the complex shapes agree and the shape velocities sum to zero. These are $6m$ real conditions on $6m$ real variables.

Why does shape matching suffice? At zero dilatation and angular momentum the radial and rotational velocity components vanish. Shape and its derivative determine the state up to orientation and scale. For fixed shape and shape velocity, energy at scale $s>0$ has the form $As^2-B/s$ with $A\ge0$ and $B>0$. It increases strictly, so matching the fixed energy fixes the scale. A vanishing chart velocity at such an endpoint implies full rest.
