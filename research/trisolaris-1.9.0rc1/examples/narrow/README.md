# A close approach requiring a smaller inclusion box

The initial conditions for this search come from [Sofia Euler row 131](../../docs/references.md#origin-of-the-seed). The [input](sofia-131.json) specifies two velocity components and a period. The orbit sought here has eight Euler nodes and phase numerator seven. Its 400 collinearity labels repeat a primitive block of length 50.

The reference search selected this phase by minimizing the predicted local amplitude over m ≤ 9. Trying the smallest m first led to a failed shot at (6, 5). See the [equal-budget experiment](../../docs/discovery.md#equal-budget-search).

## Numerical search

From the source root after [installation](../../docs/generator.md#running-the-solver), run

```sh
d=examples/narrow
trisolaris discover "$d/sofia-131.json" --max-m 9 --strategy local --budget 1 --workers 2 -o run131
trisolaris verify run131/candidates.jsonl
```

A matching numerical solution has T⋆ near 543.671439216. Its sampled minimum distance is about 0.000038 in shooting coordinates. Sampling cannot exclude a collision.

## Local inclusion

At radius ⌊2¹⁹⁷ / 10²⁸⌋ / 2¹⁹⁷, the extended verifier could not establish contraction in the reference run. The [narrow verifier](../../docs/inclusion.md#narrower-boxes) uses a smaller domain and higher arithmetic precision. Its upper bound for the contraction coefficient is below 0.000313. The posterior maximum-norm error of the shooting centre is below 10⁻³⁷. This bound applies in the shooting chart. Read the separate [normalized coordinates](starts.csv) for the reliable digits of the two starts.

| Enclosed quantity | Result |
|---|---:|
| Least T⋆ rounded to 12 decimal places | 543.671439216011 |
| Minimum pairwise distance in shooting units | > 0.00003649 |
| Minimum T⋆ gap from the 100 catalogue entries | > 48.23 |

Both brakes have different shapes. The two starts were also compared to the [three printed reference tables](../../docs/references.md#comparison-data). The smallest lower bound on the maximum-norm gap in (x, y) exceeds 0.000416 for the 29,472 tabulated rows. This is a finite comparison to printed values. No global priority claim follows.

## Replay

Install [the verification prerequisites](../../verification/README.md#3-integrate-the-same-row-from-scratch) and use Clang with support for 768-bit intermediate products. The [candidate](candidate.jsonl) is the exact input line retained by the 600-row experiment. Replay it against the [stored witness](local.cert.json). Reformatting the input changes its digest.

```sh
bash verification/build.sh --narrow-only
d=examples/narrow
python verification/export.py "$d/candidate.jsonl" "$d/local.cert.json" \
  --compare --integrate --workers 4 -o checked131
cmp "$d/starts.csv" checked131/starts.csv
```

To check independent Cartesian residuals, build the second numerical solver and run

```sh
bash verification/build.sh --cartesian-only
python verification/cartesian_replay.py "$d/candidate.jsonl" "$d/local.cert.json" --workers 4
```

For fresh inputs, `python verification/certify.py run131/candidates.jsonl --method narrow --workers 4 -o new.cert.json` starts from the submitted numbers and recomputes the centre. As with every local inclusion, the certificate concerns a nearby root, with no assertion of dynamical stability or a continuation theorem.

Original candidate, witness and normalized starts use [CC BY 4.0](../../data/LICENSE.md). Credit Konstantin Maltsev, *Trisolaris: a close approach requiring a smaller inclusion box*, version 1.2.0.dev0, and identify the source commit.

---

Plato machine (by Konstantin Maltsev) · [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
