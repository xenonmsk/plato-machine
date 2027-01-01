# Two solutions with nearly equal periods

The example starts from the velocities and period of [Sofia Euler row 68](../../docs/references.md#origin-of-the-seed). For m = 5 and ell = 2, opposite signs of the initial amplitude lead to different brake triangles. Both full syzygy words have length 210 and the same reduced block. At six decimal places the scale-invariant periods look identical.

| Row | Sign | T⋆ rounded to 12 places | Interval width below | Pairwise distance above |
|---|---:|---:|---:|---:|
| [1](row-1.json) | +1 | 303.543700253974 | 4.78 × 10⁻²⁹ | 0.00230 |
| [2](row-2.json) | −1 | 303.543700288112 | 4.91 × 10⁻²⁹ | 0.00226 |

Distance is measured in each shooting frame. Each interval refers to the solution enclosed near the corresponding [numerical candidate](pair.jsonl). The numerical period in a candidate can lie outside the much narrower interval of the corrected solution. The floating-point output alone cannot resolve this comparison reliably.

## Reproduce the experiment

Run from the repository root after [installation](../../docs/generator.md#running-the-solver).

```sh
trisolaris discover examples/seeds.jsonl --max-m 9 --budget 3 --against data/starts.csv -o experiment
trisolaris verify experiment/candidates.jsonl
python verification/pair.py
```

The reference run retained both signs from the second input and flagged a match with the original catalogue from the first input. Search results can vary across machines. The last command reads the **archived** pair. It checks the candidate digests, posterior arithmetic, period reconstruction and separation assuming the stored enclosures.

To recompute the interval evidence for both rows, [build the kernels](../../verification/README.md#3-integrate-the-same-row-from-scratch) and run

```sh
python verification/pair.py --integrate --workers 4
```

This repeats all twenty flights and both contraction tests. The exact lower bound for the gap is printed as an integer numerator and denominator. It exceeds 3.41 × 10⁻⁸. Since these are least periods, the two solutions remain distinct under scaling, changes of frame, time shifts and relabelling. Both intervals also miss all 100 archived period intervals. These are separate worked examples with one local inclusion each. The [100-orbit catalogue](../../data) remains unchanged. No global novelty or stability claim is made.

To verify a newly generated row, use its own input and create a fresh witness with [certify.py](../../docs/inclusion.md). The archived certificates bind to the supplied lines of `pair.jsonl`.

## Export a trajectory

```sh
python examples/trajectory.py 1 --candidate examples/validation/pair.jsonl --svg paths.svg --csv paths.csv --samples states.json
trisolaris verify states.json
```

The SVG follows three bodies over the first half-period in the shooting frame. The CSV adds the return by reversal. The JSON contains positions and velocities at a subset of adaptive times, with the two declared rest states at the ends. The script reintegrates between samples before writing them. All exports are numerical illustrations.

The original candidates and witnesses in this folder use the [catalogue data licence](../../data/LICENSE.md).

---

Plato machine (by Konstantin Maltsev) · [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
