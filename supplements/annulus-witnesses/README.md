# Two certified orbits of the planar three-body problem

[Mathematical argument](verification/h1/witness/README.md) · [Input parameters](verification/h1/inputs.json) · [Interval results](verification/h1/witness/results.json) · [Integer bounds](verification/h1/reference/report.json)

Three labelled unit masses move under Newtonian gravity with $G=1$. The centre of mass is fixed, the total angular momentum vanishes and the energy is normalized to $-1$. Write $U=\sum_{i<j}|q_i-q_j|^{-1}$ and $\kappa=\sup_t |2/U(t)-1|$. A syzygy records the label of the middle body at a collinearity. A relative period returns all positions and velocities by one proper rotation without exchanging labels.

| Motion | Rigorous bounds on $\kappa$ | Raw word | Least relative period, approximate |
|---|---|---|---:|
| Figure eight | $(0.030230959759,0.030230959760)$ | 213213 | 9.237681250724 |
| Fourteen crossings | $(0.500190202320476068,0.500190202320476069)$ | 21231232321321 | 19.987232171010 |

The first return is inertial. The second rotates through approximately $-2.446185$ radians modulo a full turn. It has six equal flanking pairs across three consecutive events, counted cyclically, and no adjacent repeats. Its reduced word cannot be a nonzero power of the eight under reversal, relabelling or reflection. The second solution lies **outside** the layer $\kappa\le 0.10$. These existence proofs give no universal classification, nonlinear stability or priority claim.

## Reproduce the certificates

Use a Unix-like system, Python 3.10 or newer, python-flint 0.9.0, Bash, a C++17 compiler and development headers and libraries for GMP including gmpxx, MPFR and FLINT 3 with Arb. The reference environment used Python 3.12, Apple Clang, GMP 6.3 and FLINT 3.6 on arm64. Use matching headers and libraries. For installations outside the standard search paths set FLINT_PREFIX and the system library search path. GMP_DIR can point to a prefix with include and static lib/libgmpxx.a and lib/libgmp.a. CXX selects the compiler.

From this directory run the following command for a complete check. It compiles locally, keeps assertions enabled, integrates both motions with each implementation and runs positive and negative controls. It requires no network access.

~~~sh
python3 -B check.py --full
~~~

For a quick check with only Python and python-flint, run the following command. It accepts stored enclosures as inputs and tests their arithmetic consequences.

~~~sh
python3 -B check.py
~~~

The records use exact integer scales and dyadic enclosures. Bytewise replay is strict. A different library build can give different valid enclosures, in which case this reproduction fails and requires review. File digests check consistency. They cannot validate the dynamical arguments. All scripts and both engines are supplied. The source document digest retained in the input and result metadata is a provenance identifier. No external document is read by the programs.

## Why the two calculations refer to the same solutions

The [integer verifier](verification/h1/reference/verify.cpp) uses 15 variables, including all three inverse distances. For an edge $x$ with velocity $v$ and $w=1/|x|$ it evolves $\dot w=-w^3 x\cdot v$. Uniqueness preserves the reciprocal relation. A finite tube with positive inverse distances excludes collision. Endpoints are integers in units of $2^{-240}$. A point build bounds the preconditioned shooting defect. A second build carries three parameter derivatives over the whole cube, including the duration parameter. It uses 64 steps of order 10 for the eight and 512 steps of order 30 for the second arc. Every step checks strict containment for the extended field. The last Taylor coefficient is evaluated on that entire tube.

For each of the three rows the point bound is less than a quarter of the cube radius and the derivative row sum of $1-CDF$ is below one half. Thus $x\mapsto x-CF(x)$ is a contraction into the cube. Here $1$ denotes the identity matrix. The energy before normalization is $-H$. The continuously enclosed potential satisfies $|2H/U-1|<k/1000$ with $k=31,501$ respectively. For the second arc a node with $U>4H$ supplies the strict lower bound $1/2$. The oriented determinant of the first two barycentric positions is one third of the signed double area. Sign, derivative and inverse-distance tests isolate the middle labels.

The [Arb calculation](verification/h1/witness/arc.cpp) uses eight relative Cartesian variables, a separate variational flow and independent inverse preconditioners. The centres and reflection argument are shared. The [cross-check](check.py) binds the decimal centres to both implementations, compares the cube sizes and tests both contraction inequalities on the recorded bounds. The Arb cubes nest strictly inside the GMP uniqueness cubes. The [physical derivation](verification/h1/witness/README.md) explains the extensions through the two reversers, all crossings including the seam, the angle lift and minimality.

## Attribution

Plato machine. Research direction and coordination by Konstantin Maltsev. Developed with AI assistance from Astra 6.2, Astra 6.3 and Sol 6.2. The two computations share mathematical inputs. This software has no formal proof-assistant or external peer-review status. Preserve the [licence and attribution](LICENSE) when redistributing the code.

For the figure-eight construction see [Chenciner and Montgomery, Annals of Mathematics 152 (2000), 881–901](https://annals.math.princeton.edu/articles/12364). For related work with specified figure-eight symmetries see [Dubiel, result XVIII](https://github.com/Dubrzr/three-body-proofs/blob/d2e71e47a36ac25fa40c8e0116cf372f153b3962/results/18-only-one-figure-eight/README.md). Neither external result is used as a numerical enclosure.
