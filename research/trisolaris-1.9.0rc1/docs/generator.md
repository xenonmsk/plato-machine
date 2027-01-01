# Generating a numerical candidate

This page documents the built-in seed. See [user-supplied seeds](seeds.md) and [catalogue searches](discovery.md) for other starting points.

The default generator searches one family of planar, equal-mass three-body brake orbits. It uses unit masses and unit gravitational constant. A brake is an instant at which all three bodies are at rest. Each successful run returns a numerical solution of a multiple-shooting problem. Existence, collision avoidance, least period and novelty require separate checks.

## Running the solver

Install the package from the project root in an activated Python environment. The native integrator needs a C++17 compiler on Linux or macOS. On Windows use a Linux environment under WSL. The first calculation builds the bundled C++ source locally. The compiler defaults to `c++`. Set `CXX` to select another one. The resulting library is cached in the user cache directory under `trisolaris`. Set `XDG_CACHE_HOME` to use a different absolute cache path. No catalogue files or network connection are used by the solver.

```sh
python -m pip install .
trisolaris generate 34 19 -o candidate.jsonl
trisolaris generate 9 5
trisolaris search --max-m 80 --limit 3 --workers 2 -o scan.jsonl
```

The second example prints one JSON object to standard output. The other examples create new files and fail if the destination already exists. Each complete line is a separate record. An interrupted search can leave a partial last line. The same commands work with `python -m trisolaris` in place of `trisolaris`.

```python
from trisolaris import generate, search

candidate = generate(34, 19, workers=2)
print(candidate["Ts"], candidate["diagnostics"])

for row in search(80, limit=3):
    print(row["id"], row["Ts"])
```

| m | ell | Approximate scale-invariant period |
|---:|---:|---:|
| 9 | 5 | 131.14724790 |
| 34 | 19 | 495.43940678 |
| 43 | 24 | 626.58590486 |
| 59 | 33 | 859.73265502 |

Use these values to check the branch reached by a local build. The last digits can depend on floating-point arithmetic. The figures in this table are deliberately rounded.

## If an isolated pair fails

The default `generate` command begins with a fresh continuation history. A valid pair can fail in isolation. The command `trisolaris generate 34 19 --ordered` first solves preceding phase pairs in the same order as `search`, keeps their fitted corrections and returns only the requested pair. The Python form is `generate(34, 19, ordered=True)`. Its diagnostics include `earlier_solutions`. This mode reads no stored orbits. It can take much longer for a large denominator. Use a single `search` pass to reproduce many entries.

## Parameters and continuation

The integer `m` counts Euler nodes on the half orbit. The positive integer `ell` sets the phase increment π ell / m. The search uses coprime pairs with

```text
r² = (π ell / m − θ) / β,     0 < r ≤ 0.118.
```

The function `search` scans increasing m and decreasing ell at each m, skipping failed numerical attempts. It returns at most `limit` successes. Call `generate` for a specific pair to see a convergence error. The maximum supported m is 19,999. This is an input-format limit, with no convergence guarantee. Coprimality filters repeated phase templates. It does not establish the least physical period.

The base velocity is the binary64 approximation to row 1 of the Euler table of Hristov, Hristova, Puzynina, Sharipov and Tukhliev, *Numerical search for three-body periodic free-fall orbits with central symmetry*, Communications in Nonlinear Science and Numerical Simulation **151** (2025), 109066, DOI `10.1016/j.cnsns.2025.109066`. See [the source table](references.md#origin-of-the-seed). The two scalar coefficients θ and β and the cubic polynomial in `_predictor.py` are fixed numerical inputs to this generator. They approximate the central rotation angle, its amplitude correction and the local central graph expressed in Euler-section coordinates. For a node with phase φ, the polynomial acts on z = r exp(iφ) and its conjugate. The calculation uses only the positive initial sign.

For larger amplitudes each run can solve nearby pairs (34 + 9j, 19 + 5j), j = 0,…,5, starting with a cubic guess. It fits the observed difference from this guess using a constant and twelve sine/cosine pairs. The fitted correction is scaled by r⁴ and transferred to the target phase grid. With sufficient samples, a local polynomial fit in amplitude replaces the nearest sample. The residual and Jacobian always use the full equations of motion. The assumptions used to construct a predictor are unnecessary for assessing those residuals.

## Shooting equations

At each collinear section the local positions are a, b, −a−b on the real axis in the centre-of-mass frame. The first two velocities are u+iv and x+iw. The third balances their sum. Zero angular momentum and fixed energy E give

```text
w = −(2a+b)v / (a+2b)
U = 1/(b−a) − 1/(2a+b) + 1/(a+2b)
x = (sqrt(4(E+U) − 3u² − 4(v²+w²+vw)) − u)/2.
```

Each node launches two flights. The second starts at −b, −a with velocities x+iw, u+iv. The code locates a downward zero of the dilatation Σ qᵢ·pᵢ near the seed return. The gate uses the seed's time scale and is specific to this family. The integrator uses an order-22 Taylor expansion with a heuristic step size. Four derivative columns include the implicit correction for the event time.

With e = q₂−q₁, the complex chart is −3(q₁+q₂)/(2e). Two outer conditions at each end impose zero chart velocity. At each interior joint the charts agree and their time derivatives have opposite signs. This gives 4m equations in the 4m Euler variables. Sparse LU solves the Newton correction. A candidate must satisfy a maximum absolute chart residual below 10⁻¹⁰ and a maximum correction below 3·10⁻⁹. It must also pass checks on the rotated physical joints, endpoint velocities, other sampled sections and collinearity count. All tests use binary64 arithmetic.

## Reading a record

| Field | Meaning |
|---|---|
| `id`, `m`, `ell`, `k` | Key `m_ell_1`, node count, phase numerator and ell/2. Half-integral k is allowed. |
| `status` | Always `numerical`. |
| `arcs` | Rows [a, b, u, v, left duration, right duration] in local section frames. |
| `q0`, `q_stop` | Estimated initial and opposite brake triangles in a common frame. Each position is a pair of decimal strings. |
| `velocities_at_both` | Prescribed zero boundary values. The measured error is in `diagnostics.max_brake_speed`. |
| `energy`, `T`, `Ts` | Internal energy, twice the sum of all flight durations and T times the absolute energy to the power 3/2, as decimal strings. |
| `syzygy` | Sampled sequence of middle body labels at collinearities over the reconstructed period. |
| `diagnostics` | Newton residuals, physical joint errors, speed checks and minimum sampled distance. |

The internal period `T` uses the seed's scale. Compare `Ts` with the catalogue's `T_star`. A normalized free-fall start can have a different physical period. A matching identifier or a close numerical period alone does not identify an exact root. The sampled distance is an estimate and the sign-change test can miss crossings. For long unstable trajectories retain the individual flight data when checking the solver output.

---

[AI assistance](references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
