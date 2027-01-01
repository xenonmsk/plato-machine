# A full-return test on a second parent

At masses (8,12,15), the two brakes of the reference orbit are different labelled shapes even after reflection. This separates the role of the return clock from that of the frequency predictor. The [prospective trial](protocol.md) produced **no qualifying second-mode launch in 32 attempts**. The negative result concerns this selection method and its prescribed windows. It does not prove emptiness of either window.

## Parent and normalization

Use [Result XXXVII of Julien Dubiel's project with Claude](https://github.com/Dubrzr/three-body-proofs/tree/879664f1fc103bd498d3247795922cd072b199a4/results/37-a-trio-that-never-separates/coq). The [release and mesh](https://github.com/Dubrzr/three-body-proofs/blob/879664f1fc103bd498d3247795922cd072b199a4/results/37-a-trio-that-never-separates/coq/Dep2.v) specify relative vectors $r=q_1-q_3$ and $s=q_2-q_1=(-l,0)$, with $l>0$. Here $G=1$ and the mass order follows the body labels. The source half-time is the sum of 496 positive steps in units $31/2^{53}$. Thus the full physical period at the source length is $378239953457975/281474976710656$.

Divide by the directed edge, reflect the plane to obtain a positive ordinate, and take the midpoint of bodies 1 and 2 as the origin. The third vertex has coordinates $x=r_x/l-1/2$, $y=-r_y/l$. Divide the full period by $l^{3/2}$. This gives the [unit-edge launch](launch.json). Its abscissa is below −1, as permitted by this labelled chart.

The [independent return calculation](root.json) uses the positive-mass [scaled interval worker](../../verification/return_proof/README.md). The centre came directly from the public integers. No new Newton corrections were used for the parent. The worker took 4,345 steps, established a local collision-free periodic root with least labelled period, and found simple ellipticity and nonresonance through order four in the reduced plane. The comparison with the source assumes the original existence enclosure of radius $2^{-330}$ in its stated coordinates. After rescaling, the whole source box lies strictly inside the new uniqueness box of radius $2^{-156}$ in x, y and half-time. This binds the input to a common root. The present project did not check the original Coq build or re-integrate its cubic derivatives.

## Clock and forecast

There is one interior zero of dilatation between the two parent brakes, with positive derivative. The negative crossings occur at the brakes. At the first one the shape is near (−1.21340,0.19526), at the other near (−1.17161,0.10455). The two disjoint shape tests use negative crossings in the A and B charts. **One mark is A to A.** The sampled itinerary from A to B is verified as 13231231. The opposite direction is 13213231, so the full word is 1323123113213231.

The external signed twist bounds are taken from the [physical example in BrakeAtlas](https://github.com/xenonmsk/plato-machine/blob/7acb5dcb254bfa705c2da4e7ba9f85c8401064fb/research/q2-q5/BrakeAtlas.tex#L710-L724). Their interpretation requires the public flight and jet bounds and the stated change of section. The script checks the signs (−,+) and the increasing order of the two reciprocal indices using the local variational enclosure. It obtains the real modal basis and its inverse in the unit-edge shape chart from the full derivative. In this normalization, lengths change by $1/l$, signed actions by $1/\sqrt l$, and the full twist by $\sqrt l$. The factor matters even though l is very close to one.

With angular frequency f in turns per full return, put $h=2\pi(j/q-f)$, $I_2=h/T_{22}>0$. The initial displacement uses the second real modal column multiplied by $\pm\sqrt{I_2}$. If $-e$ is the unit-edge parent energy, the model for the signed difference of normalized periods is

$$
\frac{P}{q}-P_0\simeq -\frac{\sqrt e}{4}\,h I_2,
\qquad P=T_{\rm physical}|E_{\rm release}|^{3/2}.
$$

This is an asymptotic model evaluated at finite q. The 75% band is a test tolerance. No bound on the omitted terms over these windows follows from the cubic coefficient.

| q | j | Model shift at energy −1 | Method | Converged numerically | Eligible |
|---:|---:|---:|---|---:|---:|
| 4 | 1 | −0.00016916 | Ordinary | 2/8 | 0 |
| 4 | 1 | −0.00016916 | Axis | 8/8 | 0 |
| 8 | 3 | −0.00142582 | Ordinary | 1/8 | 0 |
| 8 | 3 | −0.00142582 | Axis | 4/8 | 0 |

All fifteen converged numerical outputs lie below the minimum second-mode launch amplitude. This necessary condition can be rejected directly from the stored start coordinates. The two sets of converged q = 4 candidates agree numerically with a repetition of the parent. They do not establish new orbits.

Each arm had a 105 CPU-second cap, eight attempts and at most one inclusion. No eligible launch reached the inclusion step. The ordinary arms used 2.47 and 2.92 CPU seconds, the axis arms 4.54 and 8.67 including a 0.15-second setup failure in each. The first startup checks compared the mass-order tuple with a decoded JSON list and stopped before any axis flight. The corrected serializer returns a list. The frozen JSON, seed sequence, targets, thresholds and launch records are unchanged. The actual order was both ordinary arms interleaved with these failed startup checks, then the two axis arms. These short timings do not establish a speed difference.

## A rejected start produced a periodic orbit in a different window

This investigation was **after the trial**. The original second-mode score remains zero. Four converged secondary-axis proposals lay near the same numerical start. We selected just index 1 from that arm, made a new 260-bit numerical correction and tested a fresh local shooting box. No new trial seed was added.

The [post-trial receipt](post/proof.json) encloses a collision-free periodic orbit of least labelled period, linearly unstable on the reduced plane. Its [unit-edge input](post/launch.json) has third vertex near (−1.21361969492, 0.19616673292). In normalized time the parent period is in [9279.07727859780310856687, 9279.07727859780310856688] and this period is in [74232.61822487584603840847, 74232.61822487584603840848]. For this orbit

$$
-4.883223537658193 \times 10^{-7} \le P/8-P_0 \le -4.883223537658192 \times 10^{-7}.
$$

Every negative crossing of dilatation on the rest-to-rest arc is enclosed in the specified A or B square. Consecutive maxima alternate A and B. There are four A-to-A marks up to the opposite brake. No interior brake exists, and the two end shapes in A are strictly separated. A shorter marked period would either return to a brake earlier or identify the two ends. Thus q = 8, with no extra factor. The full word consists of eight copies of 1323123113213231. The [event audit](followup.py) reconstructs 128 ordered, transverse, labelled crossings and provides times in both unit-edge and energy-normalized units.

The two real modal displacements at the brakes are approximately (−0.001786,−0.000418) and (0.001534,−0.000226). The second winding by nearest-parent increments is 2, outside the requested target of 3. The **first** mode has winding 3. The first-mode formula using the signed negative action and the upper-half-plane frequency about 0.38085054 gives a shift between −4.643 and −4.642 times 10⁻⁷ and an error below 4.931% relative to the measured shift. Its two shape windows would contain the brakes. This is a retrospective calculation, conditional on the source twist. It suggests testing both modes in a future trial. A nearby ordinary numerical correction is not counted separately or identified as an exact solution here.

### Why the error transport mattered

The scaled Taylor solver with its ordinary product of transition matrices failed strict inclusion on two settings. Even the refined centre with the deep profile and radius 2⁻¹⁸⁰ had a contraction bound above 1,300. These failures were inconclusive. The successful check used the same refined centre, the exact profile, radius 2⁻¹⁵⁷ and a different transport representation on 34,795 steps. It gave a contraction-plus-defect ratio below 1.20 × 10⁻¹⁴. Because the profile and radius also differ, this is not an isolated performance comparison.

The [frame builder](frame.py) checks the kernel and frame digests and builds a temporary variant in a fresh directory. It combines the scaled position and variational Taylor steps with the [moving frame update](../../verification/return_proof/README.md#two-integration-routes). The affine error column and all eight tangent columns are propagated. The update starts from the full initial enclosure, advances the step count once per accepted step and preserves every monitor. The witness format records the digest of this variant. Rebuild with `frame.py` for fresh dynamics. The ordinary kernel uses a different error transport.

## Replay

In this directory, with Python 3.10 or newer and the repository interval extra installed, run

```sh
python transfer.py -o rebuilt.json
cmp rebuilt.json plan.json
python ledger.py
python followup.py
python tests.py
```

The [numeric inputs](inputs.json) are sufficient for local replay. Optionally add `--sources Dep2.v BrakeAtlas.tex` to the first command to check exact source file hashes and the transcription. These commands inspect stored bounds and [numerical histories](observations.json.gz). No new flight is computed.

To repeat the parent flight and the original proposals from this directory, configure [native dependencies](../../verification/return_proof/README.md#reproduction) and use fresh output paths.

```sh
bash ../../verification/return_proof/build.sh
python ../../verification/return_proof/proof.py launch.json --profile exact --radius-bits 156 -o parent-replay.json
python ../../verification/return_proof/match.py launch.json root.json parent-replay.json
bash ../returns/numerical/build.sh
for trial in primary secondary
do
  for arm in ordinary axis
  do
    python trial.py "$arm" "$trial" "new-$trial-$arm"
    python score.py "new-$trial-$arm"
  done
done
```

To repeat the post-trial calculation after compiling the numerical solver, run

```sh
python refine.py --deep post-new
python frame.py post-new/launch.json -o post-new/proof.json
python followup.py post-new
```

The time and area-rate intervals in the event table have their own integer denominator in `events.scale`. The signed period shift and modal entries use the root-level `scale`. An identical input can be checked for branch identity after a new run with `python ../../verification/return_proof/match.py post/launch.json post/proof.json post-new/proof.json`. If the input bytes differ, this last command rejects the comparison.

The [numerical adapter](trial.py) loads its own solver instance at masses 8, 12 and 15. Corrections and the discrete second-mode winding are separate from verification of physical closure.

Plato machine. Research direction by Konstantin Maltsev. AI agents carried out the mathematics, software and internal checks. [AI disclosure](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
