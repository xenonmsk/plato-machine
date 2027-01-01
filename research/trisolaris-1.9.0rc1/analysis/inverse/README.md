# Inverse search over certified physical returns

Find a labelled launch with specified masses, pair windings, syzygies, period, angular momentum and reduced linear type. The program can also **solve for the physical scale** that gives an exact target period or a nonzero angular momentum. All examples below run offline from the repository root with Python 3.10 or newer and the standard library.

The scope is a frozen set of **99 reference orbits and their Newtonian rescalings**. Exclusion means that none of the selected records satisfies the constraints under the allowed transformations. There is no claim that these records exhaust any class of trajectories. For existence on an entire range of mass and winding ratios see [the parameter calculation](../../verification/hierarchy/README.md).

## Examples

Find an elliptic planar brake at fixed masses and zero angular momentum. Export the physical initial conditions and check the answer again.

```sh
python analysis/inverse search --masses 1 0.7886 0.4065 --J zero \
  --syzygies 136 --stability planar-elliptic --save answer.json
python analysis/inverse verify answer.json
```

The match is **s2-q8**, with period approximately 89.11411217 at energy −1. Its spatial classification is unassessed in this collection. To require the same request when verifying, append the original filters after the filename. With no filters, verification checks the question recorded inside the file. Verification rejects changes to the saved classifications, sources or exported bounds. It never executes any command from the report.

Find a moving, zero-momentum solution with prescribed period, allowing a genuine mass interval. Here the solution has masses 1, 1 and approximately 0.140635.

```sh
python analysis/inverse search --family cancel --masses 1 1 0.14:0.15 \
  --J zero --fit-period 100 --energy-window=-2:-0.5
```

The third mass in this example is part of the certified root. Equality to its rounded decimal is not certified. By contrast, the following request gives **excluded_in_catalogue** even after testing all six relabellings and both time directions.

```sh
python analysis/inverse search --masses 1 1 1 --J zero --order any --direction either
```

Other zero-momentum equal-mass solutions may exist, including in other parts of this repository. With this scope, all 38 equal-mass entries have nonzero angular momentum. Each of the ten moving zero-momentum entries uses a third mass strictly below one. The fifteen rest entries have unequal masses.

Select by a topological word and a spectrum or find both senses at a common angular momentum magnitude.

```sh
python analysis/inverse search --family equal --winding 16 1 1 \
  --word '21*15' --stability spatial-elliptic
python analysis/inverse search --masses 3 2 1 --winding 2718 -1 -1 --fit-momentum -1
python analysis/inverse search --masses 3 2 1 --winding 2718 1 1 --fit-momentum 1
python analysis/inverse clocks
```

The [clock comparison](clocks.md) explains why the two periods can exchange order when the normalization changes.

## Search semantics

All numeric filters are closed. Enter integers, decimal strings, scientific notation or exact fractions. Attach a negative fraction, exponent or interval to an option with `=`, for example `--energy=-3/7` or `--J=-2:-1`. Comparisons use rational endpoints. The default table rounds for reading, so use `--json` or `--save FILE` for numerical work. The latter requires a new path.

| Filter | Meaning |
|---|---|
| `--family NAME`, `--id ID` | Restrict the source inventory before applying the physical tests. An empty selection is an error. |
| `--masses A B C` | Each argument is an exact value, a positive interval such as `0.1:0.2` or `any`. Masses are absolute in the G = 1 convention. |
| `--order fixed` or `any` | Use the recorded label order by default. With `any` the output includes the first qualifying permutation and applies it consistently to masses, state, word and pair numbers. |
| `--direction recorded` or `either` | The second option additionally allows reversing time, changing velocities and the signs of all windings and angular momentum together. Each record is counted at most once. |
| `--energy E` | Select a negative physical energy. Default −1. |
| `--fit-period T`, `--fit-momentum J` | Alternative scale choices, mutually exclusive with each other and with `--energy`. Require T positive or J nonzero. |
| `--period LOW HIGH`, `--energy-window=LOW:HIGH` | Filter the least labelled period or energy **after** selecting the scale. |
| `--J VALUE` | Signed planar angular momentum. Accepts `positive`, `negative`, `zero`, an exact number or a closed interval. Use `--J zero` to select the unscalable equality J = 0. |
| `--winding N12 N13 N23` | Signed inertial windings of the indicated pairs over one least physical period. No rotating-frame quotient is taken. |
| `--syzygies N`, `--word BLOCK*COUNT` | Number of collinearities or complete ordered string of middle-body labels. A literal string is accepted. `--cyclic` allows a cyclic shift of the requested word, without moving the exported launch. |
| `--stability planar-elliptic` | The four choices combine `planar` or `spatial` with `elliptic` or `unstable`. Only the named reduced **linear** classification is tested. Ellipticity alone does not imply nonlinear stability. |
| `--normal-frequency LOW HIGH` | Folded vertical frequency in cycles per full period, available for the 38 equal-mass solutions. |
| `--thickness LOW HIGH` | Maximum of the absolute value of 2\|E\|/U − 1. It is invariant under the allowed rescaling. |

For each transformation a numerical interval **matches** when the whole enclosure is inside its filter, is **excluded** when disjoint and is **unresolved** when only partially covered. Unknown observables are unresolved. One failed constraint is enough to exclude a transformation, even if another observable is unknown. One successful transformation suffices for a source match. A record is excluded only after all allowed transformations fail. The status is `matched` if any record matched, `unresolved` if potential matches remain, and `excluded_in_catalogue` otherwise. Counts and the reasons for every nonmatch are included in the JSON. All three statuses indicate a completed query and give exit code zero. Errors exit nonzero.

## Evidence

| Family | Entries | Source and limits |
|---|---:|---|
| `equal` | 38 | [Thirty reference solutions](../../verification/annuli/README.md) plus [eight additional launches and all spatial spectra](../../verification/annulus_spectrum/README.md). Repeated meshes do not add entries. |
| `asym` | 36 | [All three inner pairs of masses 1, 2, 3](../../verification/asymmetric/README.md). No spectral assignment here. |
| `cancel` | 10 | [Mass-eliminated zero-momentum solutions](../../verification/hierarchy/sample/zero.json). The exact cancellation follows by construction. |
| `s2` | 13 | [Ten S2 returns including the parent](../returns/inventory.csv) and [three paired returns](../paired/README.md). A duplicated root found in both search arms is counted once. |
| `distinct` | 2 | [Reference and daughter at masses 8, 12, 15](../other_parent/README.md). The retrospective result retains its separate provenance. |

The [source manifest](sources.json) binds 43 files to the inventory. Loading checks the mass, linear momentum, angular momentum and energy enclosures, the recorded source joins and separation by least period or by sorted masses. This separation applies to the reference data. Copies under the permitted transformations are not additional catalogue entries. Root and tangent enclosures are inputs. Query replay proves a consequence of the archived data, without reintegration. The source links above provide the separate numerical proof procedures.

The export gives position and velocity in body order as planar vectors at time zero in the centre-of-mass frame. Each scalar is an interval of two rational strings. A certified trajectory passes through the returned box. Independent choices of coordinates inside it, including decimal midpoints, need not give a periodic motion. The label list gives the old labels in the new order, starting at 1. The source index is zero-based within a JSON array, a CSV data section or the named collection in a report (`launches` for the asymmetric table and `cases` for the paired study). A null index denotes a whole file. The `replay` field lists human-readable source checks from the repository root. Some require the interval dependencies.

### Geometry and scaling

The hierarchical launches begin collinear. Let X point from body 1 to body 2, and Y from their barycentre to body 3. The source guards establish strictly increasing relative angle and keep the third body outside the close pair. Over the half-open period the relative angle crosses exactly 2(p−n) multiples of π including zero. Body 2 is in the middle first and body 1 next. Hence the word is `21` repeated p−n times. Time reversal preserves this word at the chosen start. At the noncollinear brake starts the physical path retraces itself, so every pair winding is zero and the raw syzygy word is palindromic. These pair windings differ from the sampled S2 mode labels. Neither observable is claimed to determine a general braid class.

At energy −1 write P for the original period. Newtonian similarity with s positive multiplies positions by s², velocities by 1/s, time by s³ and angular momentum by s. The resulting energy is −1/s². Fitting a period T uses the unique positive cube root of T/P. Fitting a signed momentum uses s = J_target/J_source after choosing the time direction. If the source momentum vanishes, rescaling cannot make it nonzero. In the export `scale` denotes s and `length` denotes s². The target is exact by construction, while the unknown state and scale have correlated bounds. Interval arithmetic preserves those bounds, and integer powers verify the directed cube-root rounding. Ratios of frequencies per period and the reduced multipliers remain unchanged by similarity. Time reversal inverts multipliers and preserves the tested elliptic or unstable type for the reciprocal spectra.

## Checks

```sh
python analysis/inverse check
python analysis/inverse/tests.py
python analysis/inverse search --help
```

The tests include changed inputs, altered output, incomplete evidence, close period differences, sign conventions, mass-window overlap, repeated transformations and the physical invariants after rescaling.

Plato machine. Research direction by Konstantin Maltsev. Mathematics and software by AI agents. [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
