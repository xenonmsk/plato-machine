# Direct integration of decimal initial conditions

Can the printed coordinates alone reproduce a simultaneous stop? The optional Cartesian check reads the input decimals directly. It uses no shooting nodes, catalogue lookup, event correction or precomputed trajectory. A second calculation changes the arithmetic precision, Taylor order and mesh. This is a numerical test. For an existence proof near a candidate, use [interval inclusion](inclusion.md).

## Example

From the source root, install GMP with C++ headers as described in the [build guide](../verification/README.md#3-integrate-the-same-row-from-scratch). A C++17 compiler is sufficient for this check. The full verification build also provides the executable.

```sh
bash verification/build.sh --cartesian-only
python verification/precision_check.py data/orbits.csv --row 1 --require 18
```

In the reference run the two endpoint velocity residuals in unit negative energy coordinates were about 2.5 × 10⁻²⁶ and 6.3 × 10⁻⁵⁰. The maximum disagreement on twelve common sample times was below 5 × 10⁻²⁶. These are computed residuals for the supplied decimals, with no claim of 50 reliable digits. Replacing the input coordinates with binary64 values changes the initial value problem.

The second catalogue row illustrates the limitation. Errors in printed initial values can grow faster than additional arithmetic precision can help. An unsuccessful return does not contradict an interval inclusion obtained by multiple shooting. Keep the [shooting records](data.md) for unstable or long trajectories.

## Input and output

Read one JSON object or select a JSONL line or CSV data row with `--row`, counting from 1. For CSV the fingerprint covers the selected fields as a sorted, compact JSON object. For JSON it covers the stripped input bytes. Preserve all decimal strings. Use the [same physical conventions](diagnostics.md#input-conventions) as in the numerical checker.

| Input | Tested endpoint |
|---|---|
| `x,y,T_free` or `x,y,T` | Rest at T/2 from a normalized brake triangle |
| `q0,T` | Rest at T/2 from general planar brake coordinates |
| `q0,v0,T` with nonzero velocities | Full labelled return at T |
| `vx,vy,T` | Rest at T/4 for the symmetric Euler construction |

The solver centres positions and rescales to E = −1. The output `end_state` lists the three position pairs followed by the three velocity pairs in these units. No rotation or relabelling is applied. The twelve common sample times split the tested interval into equal parts. The reported residuals and disagreement are maximum absolute component errors. The optional `-o` path must be new.

- `--digits 44` selects working decimal precision d from 24 to 300. The second run uses d + 24.
- `--require 10` sets a numerical residual target ε = 10⁻¹⁰. The exponent must be at least 4 and no greater than d − 8.
- `--max-steps 12000` caps accepted steps per integration. The two runs can use one or two workers.

Both returns must have residual at most ε. The change in dilatation divided by flight duration must also have magnitude at most ε. This is the virial check, useful against spurious near-zero flights. Mesh disagreement, energy error, angular momentum drift and total momentum must be at most ε/10. Sampled separation must exceed ε. A failed check or an unresolved integration returns a nonzero exit status. Warnings flag possible shorter returns at divisors 2, 3, 4, 6 and 12. The tests cannot prove a least period, exclude collisions between mesh points, or establish dynamical stability.

## Check a multiple-shooting centre

For a long orbit use the individual flights of a local interval witness. From the source root run

```sh
d=examples/encounters
python verification/cartesian_replay.py "$d/candidates.jsonl" "$d/grid.cert.json" --workers 4
```

The command checks the stored arithmetic and input hash, then launches all three bodies from each integer node in Cartesian coordinates. It uses the recorded durations without finding new events. At a joint a rotation aligns the labelled base edges. The solver checks all positions and the sum of the incoming and outgoing velocities. It also measures the speed at each brake, dilatation at each endpoint and the distance outside the reported brake disks. It also checks the sum of terminal dilatations divided by the half-period and flags a sampled distance below the witness clearance by more than the requested tolerance. It applies no Newton corrections.

The default lower precision is 32 digits with a second calculation at 56. Each of the two endpoint tests must meet the requested component tolerance (default 10⁻¹²). The two calculations also have to agree throughout the shared sample mesh. A failure can indicate insufficient precision or a loose centre. The result tests the centre numerically. It does not check the Jacobian enclosure, prove absence of collisions or replace [interval reintegration](inclusion.md). The two programs share the initial Euler chart and force law.

## Arithmetic

The [Cartesian kernel](../verification/native/cartesian.cpp) evolves all three labelled bodies. It sums equal and opposite contributions for each pair. Its power series uses scaled time and integer coefficients on a grid with ⌈d log₂ 10⌉ + 48 fractional bits. The order is ⌈1.35 d⌉ + 14. Steps depend on pair distances and relative velocities. Factors 0.115 and 0.091 give different meshes. A step is retried at half length if any of the last four increments reaches 2⁴⁰ grid units. This decay test has no rigorous tail estimate. The solver and interval program have separate state evolution code and share the Newtonian equations and inverse-power recurrence.

---

[AI assistance](references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
