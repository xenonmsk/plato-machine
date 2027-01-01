# Generating and checking atlas inputs

The procedure begins with a published symmetric Euler solution. It uses a local rotation model to choose a phase pair and a new set of multiple-shooting nodes. The corrected motion need not have the symmetry of its parent. For searches without a reference orbit, use the [velocity grid](../../benchmark/joint-search.md) or [triangle search](../../docs/rest.md).

## Regenerate one candidate

Use a source checkout, install the package and obtain the four-column Euler file from the [Sofia 2025 project](https://db2.fmi.uni-sofia.bg/3bodysym4860/). The program checks its byte digest to prevent silent row changes. Run from the source root.

```sh
PYTHONPATH=src python atlas/reproduction/reproduce.py euler_100_4860.txt atlas/inputs.csv S0068_7_3_1 > repeated.jsonl
```

The [input index](../inputs.csv) records the parent, coprime phase indices, sign and numerical solver path. The output is a numerical shooting proposal, never an interval witness. Platform, compiler and linear algebra changes can perturb the iteration or produce a different result. The script writes a changed candidate for review and exits unsuccessfully if the digest differs. Verify any changed result separately.

The available methods differ in how they obtain the first Newton corrections. In particular, a staged calculation uses a compensated state and ordinary tangent entries before returning to fully compensated shooting. The warm-start code is pinned to a digest of the original numerical kernel. A change in the approximation cannot bypass interval verification. Sequences of collinearity labels are sampled independently of the interval inclusion.

## Independent numerical check

The [Cartesian checker](cartesian.py) launches both legs of every node and evolves all three labelled bodies with a separate [modified midpoint and extrapolation integrator](midpoint.cpp). It does not use the generator's Taylor series. It reconstructs velocities from the energy, angular momentum constraint and the recorded branch. It checks the reported brakes, rotated joins, sampled word and invariant drift at two step settings. Differences between the two integrations are numerical diagnostics. They are not guaranteed error bounds.

```sh
bash atlas/reproduction/build.sh
python atlas/reproduction/cartesian.py atlas/candidates.jsonl --kernel atlas/reproduction/midpoint.so > fresh.jsonl
python atlas/verify.py --fresh fresh.jsonl
```

The build script checks radial fall, the full return of a rotating equilateral triangle and failure at a collision. The stored [control file](../numerical-checks.jsonl) uses step factors 0.21 and 0.13 with local tolerances 2 × 10⁻²¹ and 2 × 10⁻²³. Acceptance requires compatible sampled labels, position and velocity gaps at most 3 × 10⁻⁷, and a discrepancy of at most 10⁻⁸ between the two endpoint calculations. All thresholds are explicit in [the reader](../verify.py). Intervals for the nearby exact solution are established by the separate [chain verifier](../../verification/arb_chain/README.md).

See [trajectory sampling](paths.md) for the compression and validation of the offline drawings.

Plato machine (by Konstantin Maltsev) · [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
