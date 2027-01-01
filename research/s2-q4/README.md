# S2 q4 · A 68-syzygy orbit from rest

Three unequal masses start at rest. They line up 34 times before coming to rest together again. They then retrace their paths, giving **68 transverse syzygies in the least labelled period**. A syzygy is a collinear configuration. The middle body identifies each crossing.

![Three trajectories in the centre-of-mass frame, from a common rest to the next](figure/q4.svg)

[Reading the figure](figure/README.md) · [Check the stored data](REPLAY.md) · [Credits and licences](LICENSE.md)

## The orbit

| Quantity | Result |
|---|---|
| Model | Planar Newtonian gravity, G = 1 |
| Masses in body order | 1, 0.7886, 0.4065 |
| Angular momentum | Zero |
| Least labelled period at energy −1 | 44.55705276844697, rounded |
| Minimum pair separation at energy −1 | Greater than 0.0037 |
| Reduced planar linear return | Unstable, with one positive and one negative real reciprocal pair |

In the [launch file](trials/exploratory/trial-7.json), bodies 1 and 2 start at (−½, 0) and (½, 0). Body 3 starts near (0.117758740861313674, 0.209647841505479865). All velocities vanish. The unit-edge period is approximately 14.163128888221964. The file gives a numerical centre for a local proof. Even its full decimals may miss exact closure.

For unit-edge binding energy *e* = |E|, multiply lengths by *e* and times by *e*³ᐟ² to reach energy −1. The primary enclosure of the resulting period, rounded outwards, is

~~~
[44.557052768446973277189234176645, 44.557052768446973277189234176646].
~~~

The physical existence, crossing sequence and period tests allow each mass to vary independently by at most 2⁻²⁰⁰. The initial shape and period can depend on the masses. The primary uniqueness cube has half-width 2⁻¹²⁰ in each of the two coordinates and **half** the unit-edge period. Uniqueness is local to that cube.

The complete word is four copies of `32121212121212123`, with all repetitions retained. The label **q4** counts those blocks. Inferring a primitive period for a separate section map would require another argument. The physical period differs from twice the S2 parent period, approximately 44.55705610426324 in the same units. The reported shift per block is about −8.33954 × 10⁻⁷. The parent comparison is a separate input to the [summary](results.json).

## What was new in the catalogue

The initial eight attempts failed the selection test. A follow-up widened the search on the same two rays. The eighth exploratory attempt, indexed from zero as 7, gave the first inclusion. It was exploratory and earned no success in the original pilot.

This is a **new certified entry relative to Trisolaris 1.9.0rc1**. The [baseline and comparison limits](comparison.md) explain what was screened. Worldwide priority remains undetermined.

## Evidence and scope

| Record | Contents |
|---|---|
| [First interval calculation](trials/exploratory/proof.json) | 2,169 steps, shooting bounds, event and approach logs, half-period derivative and spectral intervals |
| [Second interval calculation](trials/exploratory/flight.txt) | 3,951 steps, another coordinate system and error calculation, half-word and transfer bounds |
| [q4 summary](results.json) | The pilot outcomes and exploratory row, including the second shooting box and period |

Both implementations use FLINT/Arb. They share arithmetic infrastructure. The [offline replay](REPLAY.md) tests implications of the saved bounds with rational arithmetic. It cannot establish that the underlying integrations enclose the true motion or that the event log is complete. This data package contains neither integrator. The illustration is numerical. AI-assisted checks do not constitute independent peer review.

**Plato machine · Konstantin Maltsev** · Research direction and coordination. AI assistance by Astra 6.2, Astra 6.3 and Sol 6.2. The S2 parent is due to Guéorgui Maissouradze. [Attribution and reuse](LICENSE.md).
