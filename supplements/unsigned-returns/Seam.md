# A lower-cost closed path of observations with no physical lift

Use the planar Newtonian problem in the barycentric rest frame with three unit masses, $G=1,E=-1,J=0$. On a finite arc let its cost be the maximum of $|2/U-1|$ on that entire arc. We use $W=21231232321321$ with the starting syzygy counted just once per cycle. The reference relative orbit has $\kappa_*>1/2$. This result addresses the **global validity of projected certificates**, not the existence of a cheaper complete motion.

## Result

At every $U_0\in[1.3666-2^{-69},1.3666+2^{-69}]$ there is an exact physical arc from the seventh preceding to the seventh following syzygy at a central syzygy of potential $U_0$. Its 14 flights read a cyclic shift of W. The entire arc, **extended by three more flights at each end**, has cost less than $999/2000$. The marked configurations at the ends of the 14 flights agree up to a proper rotation, without a permutation. They have the same crossing sign, area derivative, kinetic and potential energy, all even time derivatives of the moment of inertia I and of the three mutual distances, and
$$
 \dot I_-= \dot I_+=0 .
$$
The local signed words extending three steps on either side agree. Yet
$$
 .064<\dot U_+<.066,\qquad \dot U_-=-\dot U_+ .
$$
Thus the third derivatives of I differ by more than .256. The actual continuation in both directions attains cost greater than $3/5$ before absolute time 16. Even a perfectly matched scalar size signal through order two at the seam fails to close this lower-cost arc. The result gives no physical periodic competitor.

## Construction and proof

Take a launch with positions $0,a,d$ on the horizontal line and subtract the barycentre. Put
$$
 \lambda_0=.29043048268690,\quad |\lambda-\lambda_0|\le2^{-45},\quad
 d=\frac{1+1/[\lambda(1-\lambda)]}{U_0},\quad a=\lambda d,\quad b=d-a .
$$
Use vertical velocities $(b,-d,a)\sqrt{2(U_0-1)/(a^2+b^2+d^2)}$. Their sum and angular momentum vanish and the kinetic energy is $U_0-1$. The motion at negative time is the horizontal-line reflection of the motion at positive time. Velocities acquire the additional minus sign. At any pair of symmetric collinear events the two reflected labelled position vectors are related by a common rotation, since the reflection agrees with a suitable rotation on the line. The signed area is odd and its derivative is even.

The [verified integration](seam.cpp) uses relative Cartesian coordinates $(q_1-q_3,q_2-q_3)$ and their velocities. In particular
$$
 \dot I=\tfrac23\sum_{i<j}(q_i-q_j)\cdot(v_i-v_j).
$$
For the **entire** parameter rectangle, through time 15 the positive word including launch is 21231232321. The seventh positive event lies in $(9.99310,9.99311)$. The word from event $-7$ to event 7 inclusive is 232132121231232. Removing the duplicate endpoint gives the shift of W by seven. The syzygy at either cut has neighbourhood 1232321. The entire tube is tested with $4000/2999<U<4000/1001$, giving the stated strict cost. At a later common time the entire parameter rectangle satisfies $U>5$.

For a fixed $U_0$, the seventh time $t_7$ is continuous in $\lambda$ by transversality and the count. The two vertical faces have opposite signs of $\dot I(t_7)$, positive on the left and negative on the right, with magnitudes above $3\cdot10^{-12}$, see [trace](seam.txt). A root therefore exists on every slice. No uniqueness is required. Potential slope is bounded away from zero on the enclosed seventh-event states for the entire parameter rectangle. The remaining endpoint identities follow by parity, with $I'''=2\dot U$ by the virial equation. In particular the velocity jump cannot be removed by any spatial rotation or by changing the frame. The first unmatched derivative here is a physical observation of shape change.

Both sign tests evaluate the area at a nominal time $t_0$ and use the tube of length h starting there. The interval $-\mathrm{area}(t_0)/\mathrm{area}'([t_0,t_0+h])$ lies strictly inside $(0,h)$, proving a unique crossing by the derivative bound and enclosing its displacement. The face time windows lie inside the full count window. A mean-value enclosure using the field on the same tube gives the event state. We validated transverse area zeros, middle labels and potential bounds on the **whole** positive branch through 15 in the rectangle run, independently of these sharper face tests. The generator kernel and reproduction instructions are in [Replay](Replay.md).

## Obstruction for arbitrary functions of the retained data

Consider the directed graph whose edges are *all* true one-flight arcs at cost below $999/2000$ with three genuine adjacent flights of padding on each side under the same bound. Allow independent choices of physical realizations on successive edges. At vertices retain any function of the matching data above, including the signed three-step neighbourhood. At a seam we may also insist that the adjacent incoming and outgoing **symbolic** blocks are consistent. The constructed segment gives a closed directed walk of length 14 in this graph, with possible repeated vertices. All internal joins are the actual same physical phase. Only the closing join uses projection. Repeating the cycle yields arbitrarily many consistent turns at lower cost in the projected graph.

Consequently no vertex rank on these data can be nondecreasing along every such edge and strictly increasing at a turn. Nor can a real function V on them satisfy $V(y)\ge aV(x)$ on every such edge for any constant $a>1$ and $V(x)+V(\mathcal R x)>0$ at every turn, where $\mathcal R$ is time reversal on the underlying phase followed by observation. Iteration on the cycle forces $V\le0$ at its vertices, and the same holds on its reversed cycle. This also applies if the label and crossing sign are recorded in full. There is no degree or regularity restriction on the functions. The argument does **not** apply to a graph built on the full all-time survivor set, to longer mandatory padding or to an observation including $\dot U$. It does not refute an inertia embedding retaining odd shape information.
