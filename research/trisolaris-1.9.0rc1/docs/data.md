# Catalogue conventions

Use unit masses and gravitational constant one. Place the bodies at (−½, 0), (½, 0) and (x, y), respectively, with all velocities zero. The longest side of the initial triangle has length one. The third vertex is in the first quadrant. This is the free-fall convention of [Hristov et al.](references.md#origin-of-the-seed).

## Which table to use

Use [orbits.csv](../data/orbits.csv) for counting orbits and [starts.csv](../data/starts.csv) for experiments with initial positions. A brake orbit has two rest phases per least period. Normalize each phase separately. For 65 orbits this yields two inequivalent triangles. The remaining 35 yield one each, giving 165 distinct starts. The [enclosure file](../data/intervals.json) preserves all 200 phases.

| Column | Definition |
|---|---|
| `row` | One-based catalogue index |
| `id` | Key `m_ell_1` for the node count, phase numerator and positive predictor sign |
| `phase` | `0` for release or `1/2` for the opposite brake |
| `symmetry` | `different_shapes` or `equal_by_reversal` |
| `body_order` | Internal labels assigned to the left endpoint, right endpoint and third vertex |
| `reflect_y` | Whether to reflect across the horizontal axis after alignment |
| `x`, `y` | Third vertex in the normalized triangle |
| `T_free` | Full period at this phase's unit-side normalization |
| `T_star` | Scale-invariant period, equal at the two phases |
| `*_places` | Decimal places with consistent rounding from the enclosure |
| `*_significant` | Significant digits accounting for the decade of the unrounded value |

For side lengths a ≤ b ≤ 1 the energy at a brake is E = −(1 + 1/a + 1/b). The invariant period is T* = T_free |E|^(3/2). A change of the unit side multiplies time by the length factor raised to the power 3/2. Thus two rows with the same identifier may have different T_free.

## Precision

Each component is a closed interval with integer numerators `lo_num`, `hi_num` and the common denominator 2³⁹². The `rounded` value uses nearest rounding with positive ties rounded up. The two endpoints agree at the reported precision and all coarser resolutions. The following counts are conditional on the validity of the enclosures.

| Field | Minimum decimal places | Minimum significant digits | Median significant digits |
|---|---:|---:|---:|
| x | 86 | 84 | 86 |
| y | 84 | 84 | 88 |
| T_free | 84 | 87 | 89 |
| T_star | 87 | 91 | 93 |

Read strings without an intermediate float conversion. From the repository root, the following example returns an exact rational interval.

```python
from fractions import Fraction
import json
from pathlib import Path

table = json.loads(Path("data/intervals.json").read_text())
cell = table["orbits"][0]["phases"][0]["T_star"]
scale = int(table["denominator"])
limits = [Fraction(int(cell[k]), scale) for k in ("lo_num", "hi_num")]
print(cell["rounded"], limits[1] - limits[0])
```

## Shooting records

Each [solution file](../data/solutions/9_5_1.json.gz) contains one orbit. Load it with `json.load(gzip.open(path))`. Integers exceed the exact range of JavaScript numbers. Use arbitrary-precision integer parsing.

- `base.E` and `base.X` have denominator 2¹⁹⁷. Each node in X has six components (a, b, u, v, left duration, right duration). The internal energy uses the Euler scale. The base box has numerator `radius`.
- `first_evaluation` uses 280 fractional bits. Three successive corrections in `levels` record adjusted nodes, a uniform posterior radius numerator `error` and the integer contraction bounds. Denominators are 2 raised to the level's `bits` field, in order 280, 280 and 392. Each adjusted centre becomes the next evaluation point after exact rescaling.
- For the most accurate nodes use the last `adjusted` array. Each double-sided flight uses the same fixed internal energy. Divide `initial_clearance_squared_numerator` by 2¹⁹⁷ for a lower bound on squared separation in the internal normalization.
- `word` is the canonical half-period syzygy sequence. Joining it to its reverse gives the full word. `block` is its primitive repeating unit. The block length is a symbolic property. Least physical period requires a separate test.
- `packet_sha256` identifies the corresponding uncompressed, canonical JSON interval packet. See [verification](../verification/README.md).

## Trajectories

A rounded initial condition can drift rapidly from an unstable periodic solution. To plot one, integrate each short arc separately, align the joints and check the accumulated endpoint. The [trajectory example](../examples/trajectory.py) does this with SciPy's DOP853 solver. Its CSV contains time and three pairs of coordinates in the release frame. The second half is constructed by time reversal. Samples are numerical approximations with nonuniform time spacing.

```sh
python examples/trajectory.py 1 --svg orbit.svg --csv trajectory.csv
```

[Rebuild the catalogue figure](../examples/plot_catalogue.py) from the two decimal tables with the Python standard library.

---

[AI assistance](references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
