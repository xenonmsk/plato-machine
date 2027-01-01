# One close pair or three close bodies?

Measure the **minimum over the entire least labelled period** of the shortest distance, the second-smallest distance and the centre-of-mass moment of inertia. At each instant sort the three pairwise distances with ties retained. Write the sorted lengths as $r_1(t)\le r_2(t)\le r_3(t)$. The second observable is $\min_t r_2(t)$. Taking the second of the three separate pairwise minima can give a different answer.

All comparisons below use $G=1$, energy $E=-1$, zero total momentum and zero angular momentum. The two metrics $r_2$ and $I$ detect simultaneous collapse at the level of limits. **Their finite rankings need not agree**, even for orbits sharing the masses and the same sequence of collinearities.

## A resolved reversal of rankings

Take the two [S2 return examples](../../analysis/returns/examples) at fixed masses $(1,0.7886,0.4065)$. The signs in the table refer to the observed period shifts. The geometry calculation does not use a prediction of those signs.

| Branch | $\min r_1$ | $\min r_2$ | $\min I$ |
|---|---|---|---|
| [Positive](../../analysis/returns/examples/14-positive-0/proof.json) | [0.0081534457, 0.0081534458] | [0.4358802572, 0.4358802574] | [0.2305838675, 0.2305838676] |
| [Negative](../../analysis/returns/examples/14-negative-6/proof.json) | [0.0082004092, 0.0082004093] | [0.4360113172, 0.4360113174] | [0.2305756712, 0.2305756713] |

The positive branch has the smaller minimum distances but the **larger minimum inertia**. Each strict gap alone separates the normalized motions under changes of phase, rigid motions, time reversal and consistent relabelling of bodies and masses. Agreement of these invariants would leave identity open. A repeat on another mesh gives overlapping bounds. The same reversal holds for every mass triple in the independently varied closed cube of radius $2^{-310}$, using the [positive](../../analysis/returns/examples/14-positive-0/mass.json) and [negative](../../analysis/returns/examples/14-negative-6/mass.json) mass receipts.

## Reproduce

From the repository root, these commands require Python 3.10 or later. They inspect the supplied interval enclosures without running a search or integrating trajectories.

```sh
python verification/approach/tests.py
python verification/approach/check.py --all
a=analysis/returns/examples/14-positive-0
b=analysis/returns/examples/14-negative-6
python verification/approach/compare.py \
  --item plus "$a/launch.json" "$a/mass.json" \
  --item minus "$b/launch.json" "$b/mass.json"
python verification/approach/check.py --launch "$a/launch.json" \
  --receipt "$a/proof.json" --inertia 0.23058 --second 0.436
```

Substitute `proof.json` or `repeat.json` in the comparison command for the two fixed-mass calculations. More than two `--item` triples are allowed. Each row gives signed differences, left minus right. Zero in the sign column means unresolved. Inputs must use the same ordered mass centres. For a mix of fixed and varying masses, compare only on the common domain.

The cutoffs `--shortest`, `--second` and `--inertia` test **closed lower bounds**. A lower enclosure at least equal to the cutoff yields `holds`. An upper enclosure strictly below it yields `violated`. Otherwise the result is `unresolved`. A reader can use a positive decimal or a fraction. Values for the two branches above were selected after verification to illustrate separation. The program keeps every case.

### Fresh integrations

Use the [positive-mass dependencies](../arb_mass/README.md#try-a-known-solution) and a C++17 compiler.

```sh
bash verification/approach/build.sh
python verification/approach/check.py --case S2 --integrate -o checked
```

This recomputes the observables from the launch cube in the [S2 root receipt](../arb_mass/examples/proofs/S2.json). Existence and minimality are separate inputs. For another [mass inclusion](../arb_mass/README.md) supply `--launch launch.json --receipt root.json --integrate`, then inspect an existing measurement with `--packet measurement.json`. For a monitored [scaled return](../return_proof/proof.py) the data are already inside the receipt. Build that worker with `bash verification/return_proof/build.sh` for its `--integrate` replay. The scaled replay compares the complete receipt, including the executable hash. Match the original build for that check.

The [measurement files](examples) bind each mass input and root receipt by digest. The arithmetic reader checks coverage counts, terminal-time correction, node intervals, energy scaling, upper witnesses and geometric consistency. As with the original receipts, the archived local ODE and derivative bounds remain assumptions until replayed. The code checks no claim of accumulation from a finite list of periods.

## Why the bounds work

### Scaling and the two geometric tests

At the unit-edge launch write $U>0$ for the weighted Newtonian potential, so the total energy is $-U$. Rescale length by $U$, time by $U^{3/2}$ and velocity by $U^{-1/2}$. Then the energy is $-1$, inertia scales by $U^2$ and the dilation $D=I'/2$ by $\sqrt U$. The program applies this calculation to each launch separately. The full physical period in the normalized units is $2U^{3/2}$ times the input half-duration.

Set $w_{ij}=m_i m_j$, $M=\sum_i m_i$, $S=\sum_{i<j} w_{ij}$ and $W=\max_{i<j} w_{ij}$. At any instant,

$$
 \frac{W r_1^2+(S-W)r_2^2}{M}
 \ \le\ I=\sum_i m_i |q_i-q_{\rm CM}|^2
 =\frac1M\sum_{i<j}w_{ij}|q_i-q_j|^2
 \ \le\ \frac{S+3W}{M}r_2^2 .
$$

For the lower bound replace the longest length by the middle one. The correction to $S r_2^2$ is the negative quantity $w_{\rm shortest}(r_1^2-r_2^2)$ or zero, bounded below by using W. For the upper bound use $r_3\le2r_2$ and give its excess square the largest possible weight.

After dropping the shortest term, both constants multiplying $r_2^2$ are sharp over general triangles. For the lower extreme let the pair of weight W approach coincidence. For the upper extreme put that pair at opposite ends of a collinear configuration of lengths 1,1,2. No accessibility claim about these configurations along a particular orbit is required. In particular $\frac23 r_2^2\le I\le 2r_2^2$ for three unit masses.

Thus at fixed masses $\min I\to 0$ if and only if $\min r_2\to 0$. The same conclusion for $\min r_1$ would require extra hypotheses. For instance, the [S4 bounds](examples/S4.json) give $\min r_1<0.000018801$, yet $\min r_2>2.50443$ and $\min I>13.7233$. These numbers are bounds over the entire period. They do not require an itinerary or prove the order of the alignment events.

### From steps to the least period

The input proves a collision-free periodic solution with an initial and a terminal simultaneous rest and no intervening rest. Forward integration covers the nominal half-time. The additional terminal tube accounts for either sign of its correction. The minimum over the second half equals the minimum over the first by time reversal. For a period P the reverse nodes are read at $P-t$ with identical I and opposite D. If a nominal sample is slightly after the true half-time, it is still on the same physical orbit. The reader checks sample times against the full period.

On each Picard tube the [monitor](extrema.hpp) encloses all three squared distances, I and their first time derivatives. A derivative of strict sign lets one use the corresponding endpoint bound. Componentwise lower bounds for the squared distances give lower bounds for their first two order statistics, even in a step containing a change of ordering. The minimum of the per-step bounds covers the entire flight. For each scalar the minimum of the upper endpoints at physical sample times supplies an upper bound. These times need not be the minimizers.

Only steps that can improve a global bound need additional subdivision. The monitor evaluates the time Taylor polynomial on dyadic subintervals. The remainder coefficient is bounded on the original closed tube, so the time range is enclosed without relying on interpolation between samples. At most 4096 candidate steps and 4096 splits are used. Exhausting either budget preserves the coarser bounds. The [target example](examples/target.json) reaches the split budget and has correspondingly wider intervals.

Each block covers up to 128 consecutive steps with zero-based indices, in the Cartesian chart $(q_1-q_3,q_2-q_3)$. The last block also includes the time correction. The saved nodes enclose the forward physical time and the values I, D. A coarse upper bound for I throughout a block follows from
$$
 \sqrt{I(t)}\le\sqrt{I(t_0)}+(t-t_0)\sqrt{2K_{\max}},
 \qquad K_{\max}\le S/r_{1,\mathrm{lower}}-U
$$
in the original units, by the triangle inequality in the mass metric. The geometric comparison then supplies an upper bound for the second distance on that block. These per-block ceilings serve a different purpose from upper witnesses for the minima.

Plato machine (by Konstantin Maltsev) · [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
