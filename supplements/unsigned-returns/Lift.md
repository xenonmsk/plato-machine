# A sharp overlap rule for physical returns using reversal-even measurements

Planar Newtonian motion, three unit masses, $G=1,E=-1,J=0$ and zero barycentre and centre velocity. A flight is an exact collision-free solution from one transverse alignment to the next, with no intermediate alignment. The result below does not require the flight to extend to a complete bounded motion.

## Theorem

At an event retain the three labelled distances and their three unsigned rates
$$
 B=\big(r_{ij},|\dot r_{ij}|\big)_{i<j}.
$$
Retain separately the sign of crossing for a proper-rotation conclusion. All six observations in B are invariant under reversal. They can be supplied using only distances and even time derivatives through order two of both $r_{ij}$ and $1/r_{ij}$, since
$$
 2\dot r^2=r^3(1/r)''+r r''.
$$

1. An **ordered pair** of consecutive B records determines the whole physical flight up to an orthogonal transformation and choice of time origin. No flight duration is needed. A single sign of crossing fixes the orientation. The result holds also for equal spacing, vanishing longitudinal velocity, or a zero of a single distance rate.
2. On any layer $0\le c\le q=0.5001902023204765$, consider the graph of exact records with vertices $(B_0,B_1)$ including crossing signs. Put an edge $(B_0,B_1)\to(B_1,B_2)$ when a single physical two-flight segment realizes this triple, with distinct adjacent middle labels and cost at most c on the entire segment. Then **every** bi-infinite path lifts to one complete physical solution at cost at most c, unique modulo rotation and time shift. Every directed cycle gives a labelled relative period, and its rotation angle is determined mod $2\pi$. Inertial repetition along multiples of that period is equivalent to rational rotation in turns.
3. Replacing two-event overlaps by a single event is false even with strictly cheaper real flights than W, padding by three flights on both sides, the extra signed radial rate, and every even derivative of all distances. The [counterexample](Seam.md) costs less than .4995 on the padded interval. This is a sharp overlap statement for these measurement rules.

## Why the ambiguity disappears

Order the bodies along the line in a prescribed frame, with middle i, outer j to the right, outer k to the left. Write $a=r_{ij},b=r_{ik}$ and $s=a+b$. The third longitudinal gap speed is $\dot a+\dot b$. The three squared speeds determine the symmetric matrix
$$
 \begin{pmatrix}
 \dot a^2 & (\dot s^2-\dot a^2-\dot b^2)/2\\
 (\dot s^2-\dot a^2-\dot b^2)/2 & \dot b^2
 \end{pmatrix}.
$$
Thus the longitudinal velocity triple with sum zero is known up to **simultaneous negation**. The transverse velocity triple is perpendicular to both the constant vector and the vector of positions by the two momentum constraints. Its length is known by energy. Transversality makes it nonzero, and one crossing sign fixes it. There are at most two alternatives after choosing this sign. In one of them the longitudinal sign is flipped and the transverse velocity is unchanged. This is exactly time reversal followed by reflection in the alignment line.

Suppose two different flights had identical ordered endpoint observations. After an optional reflection their crossing signs agree at both ends, since the two signs on each flight are opposite. At neither end can the velocities coincide after aligning the positions, by uniqueness also backwards from the terminal event. Thus they differ by precisely the reversal and reflection just described **at both ends**. Follow the first flight and attach the second run backwards, applying the spatial reflection at the join and the rotation matching its positions. This joins velocities too. At the other join there is again exact agreement up to a proper rotation, as the two spatial identifications both reverse orientation. This gives a true collision-free solution periodic up to rotation with only two flights. Its mutual distances have a common period, during which at most two bodies occur as middle. This contradicts [Dubiel I, Theorem 1](https://github.com/Dubrzr/three-body-proofs/blob/07b929bbfec9252e0aea8bb8d87207e82b9ccc6c/results/01-nobody-is-forgotten/paper/paper.tex#L23-L27). Only the periodic statement is needed.

## A constructive sign test with a uniform margin

This second argument makes the choice of lift explicit. Let k be missing on the flight. At one end take middle i, other outer label j and use the orientation above. At the other end use its own middle and other outer label, keeping k fixed. Set $x=a/s$ and
$$
 P_j=(2\dot a+\dot b)/3,\qquad P_k=(\dot a+2\dot b)/3,\qquad
 F_k=\frac{-9x^3P_j+(6-3x+2x^2)P_k}{\sqrt{1-x}} .
$$
Indeed at the alignment the incenter is body i. In the [incenter identity and sign proposition of Dubiel I](https://github.com/Dubrzr/three-body-proofs/blob/07b929bbfec9252e0aea8bb8d87207e82b9ccc6c/results/01-nobody-is-forgotten/paper/paper.tex#L30-L54), $t_iP_i=0$, $t_j=a$, $t_k=b$. The displayed formula is exactly the endpoint limit, with no choice of sign of transverse velocity. The flight obeys
$$
 F_k(0)>F_k(T)
$$
since the derivative is strictly negative in its open interior. This needs $K\le U$, which follows from energy. The two endpoint **magnitudes** are obtained directly from the matrices above. If the starting magnitude is at least the ending magnitude the starting value must be positive. Otherwise the ending value must be negative. Thus the longitudinal sign at one end is fixed. Propagating the exact equations from that end determines everything, including the other sign.

For this quantitative test the [quantitative sign inequality and event separation](../../research/itineraries/Itineraries.tex#L73-L105) give $-\dot F_k\ge6/(s^2 U)$ and $T\ge\pi/13$. For this estimate assume $D=\max r_{ij}<10$ and $U\le 4.002$ throughout the flight. The conditional numerical margin plays no role in the qualitative reconstruction. In this paragraph $s$ in the derivative bound denotes the semiperimeter at every time. At either collinear end it equals the full span. The assumed bounds imply $s\le15$ and
$$
 F_k(0)-F_k(T)>\frac{6\cdot3.14}{225\cdot4.002\cdot13}>0.0016 .
$$
In particular the magnitude chosen by exact comparison exceeds .0008. Even with absolute errors smaller than .0008 **on each magnitude**, choosing the larger measured magnitude still assigns a correct sign to the chosen endpoint. If the ordering was wrong and the assigned sign incorrect or zero, the true magnitudes would have differed by more than .0016. This is a sign decision only. No such error bound is claimed on input distances or subsequent trajectory propagation.

## Lifting paths and testing the two onsets

For any two consecutive edges the overlapping physical flights have equal endpoint observations. By part 1 they are the same flight in a common proper frame. Aligning each new representative on that whole overlap joins true states and preserves the exact event count. There is no hidden jump in velocity. Times cannot accumulate at a finite endpoint. The uniform potential bound gives collision clearance and bounded velocities, so a finite time accumulation would permit analytic continuation with accumulating zeros of the area, contrary to transversality. Conversely each complete motion supplies such a path on the stated range by [the event and no-repeat bounds](../onset/adjacent/).

A cycle returns the whole oriented flight, giving the relative rotation. A rational angle closes after the corresponding number of traversals. An irrational angle cannot give a marked inertial period, since an inertial period would also shift by an integer event count, and a common multiple of the two event counts would force a nontrivial power of this rotation to fix a nonzero labelled position.

Hence an actual path with a turn and an actual cyclic path with a turn test precisely the two physical problems d and b. Adjacent cancellation is absent. A cyclically reduced even word represents another projected class just when it contains a turn, using the usual symmetries and allowing powers of the eight. On the compact section of complete motions the two-record map is also a topological embedding by continuity and injectivity. Closed chains with vanishing errors transfer in both directions there by uniform continuity of the inverse. This last assertion does not license inexact joins on a fixed mesh.

The negative part uses the matched 14-flight arc. At its cut all gap velocities reverse, so the two B records agree. The projected path can be repeated after joining at **one** observation. Each edge has a true witness with three flights of padding. The continued physical solution leaves the layer in both time directions. If that repeated path had a physical lift it would realize the same first consecutive pair as the given segment, forcing the same physical continuation. This is impossible. The distinction between one and two observations is therefore realized on Newtonian data strictly below the incumbent.

For a constructive inverse write $G=ww^\top$ for the matrix of rates above and $F_k=\ell^\top w$. At the selected end use
$$
 |F_k|=\sqrt{\ell^\top G\ell},\qquad w=G\ell/F_k.
$$
This avoids dividing by a particular distance rate. The denominator is nonzero. Near a tie of magnitudes either choice has a locally fixed sign, as the starting value is positive and the final one negative. With the squared unsigned rates as coordinates, the data map thus has a locally analytic inverse on its image. The transverse coefficient is obtained by a nonzero square root, and flow to the neighbouring event where necessary is locally analytic by transversality. On the compact section of complete motions a finite cover and positive separation away from the diagonal give uniform Lipschitz inversion. This claim supplies no numerical Lipschitz constant.

The [component classification](Components.md) gives the forced choice even on the undirected graph with only a single record at a vertex. The graph in part 2 is a continuum. No assertion here excludes all infinite paths outside the open saturation of W. In particular a finite collection of interval boxes meeting these edge constraints does not settle the thresholds.
