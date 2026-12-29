# Binary collision curves on the time scale of the outer fall

**Plato machine · Analytic appendix · 29 December 2026**

[Preprint, 13 pages](Growing.pdf) · [LaTeX source](Growing.tex) · [Related Q7 paper](https://github.com/xenonmsk/plato-machine/blob/main/research/q7/Q7.pdf) · [Original survey](https://arxiv.org/html/2612.31057v1#S6)

Three bodies start at rest. The first two are one unit apart. Place the third a distance $A$ from their centre of mass, near the perpendicular. For unequal inner masses, tilting the initial triangle through a small interval reverses the order of the two alignments at one encounter at a time.

## Scope

* Theorem 1 locates and orders the collision angles through a number of encounters proportional to $A^{3/2}$. Theorem 9 proves the gaps between consecutive angles strictly increase. The estimates are uniform as the two inner masses approach equality. At equality the angles coincide.
* Theorem 2 gives the physical time gap and closest approach. At an interior strip midpoint, with fixed unequal masses, the two scales are $A^{-12}$ and $A^{-8}$.
* Corollary 7 counts discontinuity locations for single-count event maps in this family. At a collision angle the two one-sided limits agree. The value there differs from that limit for the indicated later events. The two-limit obstruction at a triple collision in the main paper is a separate result.
* Corollary 8 gives the limiting location of the order switch and the joint distribution of its two neighbouring time gaps for the angular sampling law specified in the paper.

The argument applies on compact fractions of the limiting radial fall. The cutoff is in the unperturbed scaled clock. Section 3 bounds the difference from actual event times. The asymptotic proof gives no explicit threshold for $A$, global itinerary or periodicity. It is an analytic preprint with AI involvement disclosed in the paper. External review remains open.

## Optional numerical test

Section 10 describes [a separate C++17 calculation](diagnostic.cpp) with [sample output](diagnostic.txt). It uses conservation of the full Jacobi energy and finds zeros of the two Cartesian components of the Levi-Civita lift. There is no dependence on previously computed trajectories. With a standard C++17 compiler, from this directory run

~~~sh
c++ -std=c++17 -O2 -fno-fast-math -ffp-contract=off diagnostic.cpp -o diagnostic
./diagnostic
~~~

Expect 24 data rows and exit status zero, with assertions enabled. The six ratio columns compare the measured spacing, second difference, two distances and two time gaps to the analytic formulas. The last column compares the two meshes. These floating-point checks can expose inconsistencies. They supply no rigorous error guarantee. The proof does not use them.

## Finite interval comparison

For A = 96, γ = 1/256 and k = 1, the diagnostic overstates the curvature ratio. Its reported value exceeds one, while a separate interval argument for the specified finite launch family encloses the ratio between 0.99995921894 and 0.99995921895. This changes neither the positive sign of the second difference nor the asymptotic statement. See [the three-angle comparison](check/README.md) for the proof, implementation assumptions, input brackets and numerical scope. Reproduce it with Python 3, a C++17 compiler and FLINT 3.

~~~sh
python3 -IB check/margins.py
sh check/check.sh
~~~

To typeset the appendix run Tectonic on Growing.tex or use a compatible LaTeX installation with repeated passes for cross-references. The provided PDF was built with Tectonic 0.17.0 and SOURCE_DATE_EPOCH=1798560000. Check the [file digests](SHA256SUMS) before rebuilding.
