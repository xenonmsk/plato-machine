# Checking supplied orbits

`trisolaris verify` integrates the three labelled bodies in Cartesian coordinates with SciPy's DOP853 solver. It accepts positions and an estimated period, a sequence of states, or the generator's shooting data. It runs without a C++ compiler and never looks up a result by identifier.

A pass means that the **numerical residuals** met the thresholds below. A failed check can also indicate loss of precision. Neither outcome decides the exact existence, least period, stability or novelty of an orbit.

## A reproducible example

Save this as `brake.json`. The values are rounded from the first free-fall entry of [Hristov et al. (2025)](references.md#origin-of-the-seed).

```json
{"id":"example","x":0.0026853656879186095,"y":0.4205139234134632,"T":1.7803915330283837}
```

```sh
trisolaris verify brake.json
trisolaris to-seed brake.json -o seed.json
trisolaris verify seed.json
trisolaris prepare brake.json -o candidate.jsonl
trisolaris verify candidate.jsonl
```

All three checks should give `passed: true` and `T_star` near 14.57173741355. The first runs from rest to the opposite brake. The second runs from a symmetric collinearity to a brake. The third integrates a pair of flights from the interior section. Their physical time units differ.

The verifier accepts one JSON object or JSON Lines. Each output line has an `input_index` starting at 1 and a numerical report. An unsuccessful check gives a nonzero exit status after the remaining records have been screened. Malformed JSON stops the stream. Both conversion commands accept one object. Use fresh output paths.

## Input conventions

Use Newtonian gravity with three equal unit masses in the plane, gravitational constant one and zero total momentum. The optional `masses` and `G` fields must agree. Give the **full** physical period as `T` or `T_free`, including when supplying only half of a brake trajectory. Numeric fields accept JSON numbers or decimal strings. Computations use binary64. Coordinates and velocities use three rows of two components each, ordered by body label. Choose one representation.

| Input | Interpretation |
|---|---|
| `x`, `y` | Release at rest from (−½, 0), (½, 0), (x, y), as in [the data dictionary](data.md). |
| `q0`, optional `v0` | Positions and velocities in a common inertial frame. Omitting velocities sets all of them to zero. |
| `vx`, `vy` | Euler positions (−1, 0), (1, 0), (0, 0) with velocities v, v, −2v for v = (vx, vy). |
| `samples` | A list of 2 to 40,000 objects with `t`, `q` and `v`. Times must increase from 0 to T. A release at rest may end at T/2 if the final velocities vanish. |
| `arcs`, `energy`, `q0`, `q_stop` | The [multiple-shooting format](generator.md#reading-a-record). Use the two brake triangles in the same frame and the original node order. |

Unknown fields are rejected, including misspellings such as `mass` or `vo`. Every sample must have exactly `t`, `q` and `v`. All representations allow a nonempty string or integer `id`, the physical parameters and period fields listed here. Releases at rest may include an all-zero `velocities_at_both` array. The `x`, `y` form also accepts the metadata columns of [starts.csv](../data/starts.csv).

A shooting record can carry `m`, `ell`, `k`, `sign`, `status`, `syzygy`, `seed`, `diagnostics` and `normalization`. If present, `m` must agree with the number of rows and `status` must be `numerical`. The generator's metadata objects are opaque to the verifier. It recomputes the physical checks from the numerical fields.

An optional `q_stop` for a release at rest specifies positions at T/2 with the **same labels, origin and scale**. A separately normalized opposite brake from the catalogue requires a change of coordinates. The optional `energy`, `Ts` and `T_star` fields are checked against the starting state and period. For arcs the input energy sets the velocity chart. A supplied full `syzygy` must match the reconstructed sequence. Identifiers, provenance and solver logs have no role in the numerical tests.

## An analytic test with nonzero velocities

Three bodies at the vertices of a rotating equilateral triangle with circumradius 1 have acceleration −q/√3 at position q. The following example supplies four flights of unequal duration. A rotation by a third of a turn has the same triangle but permutes the bodies, so the shorter labelled return fails.

```python
import cmath
import math
from trisolaris.diagnostics import verify_orbit

omega = 3 ** (-0.25)
T = 2 * math.pi / omega


def sample(t):
    points = [cmath.exp(1j * (omega * t + 2 * math.pi * i / 3)) for i in range(3)]
    q = [[z.real, z.imag] for z in points]
    v = [[-omega * z.imag, omega * z.real] for z in points]
    return {"t": t, "q": q, "v": v}


states = [sample(T * f) for f in (0, 0.12, 0.4, 0.75, 1)]
report = verify_orbit({"T": T, "samples": states})
assert report["passed"]
short = verify_orbit({"T": T / 3, "q0": states[0]["q"], "v0": states[0]["v"]})
assert not short["passed"]
```

Each supplied state launches an independent integration to the next time. The endpoint must agree with the next supplied state in both position and velocity. The sum of the largest component-vector errors over the joins must also be at most 10⁻⁶. Positions alone cannot define the initial velocity of each segment.

## Closure and error measures

For a general moving start the verifier compares all labelled positions and velocities after T. For release at rest the target is rest at T/2. Time reversal then retraces the path. In the Euler convention, a half-turn and exchange of bodies 1 and 2 relate positive and negative times. Rest at T/4 therefore suffices for closure. If this test fails the verifier tries a full labelled return.

For shooting data each node launches two flights. To preserve relative accuracy during close passes, these flights and the segments of sampled trajectories also evolve the three pair separations and relative velocities. Force and energy evaluations use those separations. At each mesh point the verifier compares them with differences of the independently advanced labelled positions and velocities. A discrepancy above 10⁻⁹ fails the check. The two representations share the forces, so agreement is a consistency check.

The verifier reconstructs velocities from energy and angular momentum, transports the frames using the labelled base edge and checks positions and opposite velocities at the joints. It also tests the endpoint brakes and dilatation at all flight ends. The sequence of middle labels comes from interpolating signed-area changes between accepted steps, inserting the known collinear nodes and reversing the half-period sequence for the return.

With negative energy E, set s = |E|. The internal positions are s(q − q̄), velocities are v/√s, and time is multiplied by s³ᐟ². This gives energy −1 and period `T_star`. Vector errors are maximum Euclidean norms over bodies and comparisons. All thresholds use these internal units.

| Quantity | Limit |
|---|---:|
| `position_error`, `velocity_error` where applicable | 3 × 10⁻⁷ |
| `brake_speed` | 10⁻⁷ |
| `dilation`, absolute value of Σ qᵢ·vᵢ | 2 × 10⁻⁶ |
| `energy_error`, `angular_momentum_error` | 10⁻⁸ |
| `momentum_error`, norm of total momentum | 10⁻⁸ |
| `centre_of_mass_error`, displacement of the centre of mass | 10⁻⁸ |
| `edge_error`, `edge_velocity_error` for shooting data and samples | 10⁻⁹ |
| `virial_error`, absolute difference of mean kinetic energy from 1 | 3 × 10⁻⁷ |
| `scaled_clearance`, minimum sampled pair distance | at least 10⁻⁷ |

The energy, angular momentum, total momentum, centre of mass and pair distances are checked at every accepted integration step and at every submitted state. This includes the final sample, even though no integration starts there. A supplied `q_stop` is checked with zero velocities.

The virial test integrates kinetic energy as an extra state. The derivative of the dilatation equals kinetic energy plus total energy. Thus matching endpoint dilatations require mean kinetic energy 1. This gives a check on the motion between endpoints. The solver uses relative tolerance 2.5 × 10⁻¹⁴ and absolute tolerance 3 × 10⁻¹⁶. Each flight has a budget of 500,000 right-hand-side evaluations. A trial stage with pair separation at most 10⁻⁹ stops the calculation. The numerical screen excludes scaled periods below 10⁻⁴.

`sampled_clearance` is in the original distance units. At two brakes `shapes` gives, for each phase, the two shorter side lengths in increasing order divided by the longest side. On a failed check these endpoints may have nonzero velocity. A `possible_repetition` warning records integer divisors 2 through 16 for which a shorter return or earlier brake appears possible. These probes can miss shorter periods. The sampled distances and area changes can miss encounters and crossings.

## From a start to a shooting record

In Python use `euler_seed(record)` or `prepare_candidate(record)` from `trisolaris.diagnostics`. Both require a passing check without a repetition warning. Both raise `ValueError` if the input cannot be converted. A sampled trajectory starting at rest also has to pass a single continuous integration over its first half-period. A general moving start is supported for numerical verification only.

- `to-seed` tests whether the collinearity near T/4 has a central third body and equal outer velocities. It scales the separation of the outer bodies to 2 and chooses positive velocity components by orientation and reflection. The resulting Euler record must pass the quarter-period brake test. Use `trisolaris analyze seed.json` to check eligibility for continuation.
- `prepare` selects a transverse collinearity near T/4 on the positive velocity branch of the shooting chart. It constructs and rechecks a single node with two flight times. An Euler start must already meet the quarter-period brake test. An existing array of shooting nodes is screened directly. If its submitted triangles differ from the first node frame by a common translation or rotation, the conversion expresses both triangles in that frame.

When preparing existing shooting data, the converter keeps the input identifier and checked physical fields. It recomputes the numerical status, node count and sampled word. It discards incoming solver logs, phase parameters, seed metadata and frame descriptions. Only a newly computed change of frame can add `normalization`. Certificate and verification claims are outside the input schema.

The `normalization` metadata for a newly constructed node records the change of frame. Interpret planar pairs as complex numbers. The candidate starts at the input phase `origin_phase` in cycles, 0 for release and ¼ for Euler data. For each label i in the one-based `body_order`, the new position is

```text
length_factor × rotation × (q[i] − centre).
```

Time is multiplied by the length factor to the power 3/2. This conversion is numerical. Any subsequent [interval verification](../verification/README.md) concerns the **normalized candidate** and a root in its specified neighbourhood. The original coordinates, the change of frame and the supplied period have no exactness guarantee.

## Long or unstable orbits

A direct integration can drift far from an exact periodic solution, even if many digits were supplied. For example, a single binary64 integration of the first start in `data/orbits.csv` can miss the opposite brake. For a direct check of high-precision decimal starts, try the [two-precision Cartesian solver](precision.md). For a long orbit keep separate shooting nodes or short time segments with velocities. For the distributed catalogue use the [enclosure replay](../verification/README.md) to assess certified digits.

---

[AI assistance](references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
