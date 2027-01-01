# Checking body labels and period units

Two catalogues may describe the same motion using different labels and different dimensionless time units. These checks use the stored data and do not integrate trajectories. A successful check establishes consistency only. To test an existence claim, use the [interval replay](../verification/README.md) or [local inclusion workflow](inclusion.md).

## Check both ends of each orbit

Run the [label checker](../verification/labels.py) from the source root after [installing the dependencies](generator.md#running-the-solver).

```sh
python verification/labels.py check --examples --details
python verification/labels.py check --packets trisolaris-packets.zip --rows 1 2 3 4
python verification/labels.py check --packets trisolaris-packets.zip --examples --details -o labels.json
```

The third command covers 210 brake phases if all checks pass. The original 100 rows supply 200 phases, even though [normalization](data.md) gives only 165 distinct starts. The other ten phases come from [two close periods](../examples/validation/README.md), [two close encounters](../examples/encounters/README.md) and [one narrow inclusion](../examples/narrow/README.md). The count measures tested endpoints. It gives no count of new or distinct orbits.

The original catalogue requires the matching packet ZIP. The checker reads the original crossing labels from each packet, checks its digest and rebuilds the two endpoint geometries from the stored last refinement. Omitting `--rows` also runs the full catalogue consistency check. Supplying `--rows` limits the work to those one-based rows and omits the global digest check.

A local witness can be checked with its own candidate file.

```sh
python verification/labels.py check --local examples/encounters/candidates.jsonl examples/encounters/grid.cert.json --details
```

Repeat `--local` for distinct inputs. The matching candidate line must include its physical full `syzygy` word. The checker applies the [exporter's arithmetic checks](export.md#scope-of-verification) and derives the ordering from three labelled position disks at each brake. A compact witness has no raw integration packet. Its physical word and disks remain inputs. Missing labels, invalid input, duplicate selections, indeterminate geometry and mismatches give a nonzero exit status. An output path must be new.

## Why the labels are predictable

Consider three equal unit masses released from rest in a noncollinear, scalene triangle under Newtonian gravity. At the first collinearity, the middle body is the one opposite the initially longest side. This is the Newtonian case of [Link, Osburg, Scholz and Quaschner, preprint v1, Theorem 1.2 and Remark 4.18](https://arxiv.org/html/2611.41774v1). We use the statement as a diagnostic. None of the interval proofs depends on it. The checker requires strictly separated side intervals, a positive lower bound on height and a resolved ordering. It cannot use the rule on an isosceles triangle or a moving initial state.

A brake is a point of time-reversal symmetry. Reading the half-period from the opposite brake reverses the order of the collinearities. Thus the first and last symbols of the physical half-word must match the labels at the ends of the two `body_order` lists. Each list puts the two endpoints of the longest side first. In the packet, the left flight of each Euler node has to be read backwards, label 3 is inserted for the node itself, and the exchange of labels 1 and 2 alternates between the two sides.

With `--details`, `expected` and `observed` are two-character strings ordered by phase 0 then phase 1/2. For row 1 they should both be `21`. The canonical half-word in the solution file starts with 1. Canonicalization permits relabelling and time reversal. Its first letter cannot be compared directly with an original body label. Agreement of the outer letters alone does not check all interior crossings.

## Convert a dimensionless period

Both conventions have appeared under the symbol T⋆. The source and target units must be named explicitly.

| Option | Quantity for G = 1 and three unit masses |
|---|---|
| `energy` | T × abs(E)³ᐟ², the `T_star` column of this catalogue |
| `crossing` | T/τ, the number of crossing times in one full period |

Here T denotes the full physical period and E the total energy. From [Hristov, Hristova, Montgomery and Trettel, preprint v1, Appendix B](https://arxiv.org/html/2612.31057v1), τ = G M⁵ᐟ² / (2|E|)³ᐟ² with M = 3. Hence the crossing-time period is the energy-normalized period multiplied by √(8/243). Counting collinearities is a separate operation. The physical `T_free` column must first be normalized using the energy of its own brake triangle.

```sh
python verification/labels.py period 80 --from energy --to crossing --places 12
python verification/labels.py period 14.515494772048 --upper 14.515494772049 --from crossing --to energy
```

The first command encloses the converted value between 14.515494772048 and 14.515494772049. The second converts that whole interval back, enclosing 80. Input decimal strings are interpreted exactly. If printed digits are uncertain, supply lower and upper endpoints for the input. Integer square roots round outwards on a decimal grid with 0 to 150 places. Conversion alone supplies no evidence for the accuracy of the source digits.

In a detailed label report `period` converts the stored T⋆ interval directly, without using the rounded CSV field. Each input and output uses its own explicit unit tag.

---

Plato machine (by Konstantin Maltsev) · [AI assistance](references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
