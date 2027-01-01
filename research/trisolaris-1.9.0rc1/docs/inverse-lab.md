# Inverse problems with explicit domains

Use Python 3.10 or later from a source checkout. Run `python lab.py --help` for commands. The [catalogue](../analysis/inverse/README.md) and the continuous families below have different domains. A negative catalogue result says nothing about orbits outside its selected records. A local theorem on a shooting box says nothing about a second branch outside the box.

## One question, two mass tolerances

Keep the inner masses at one, set total angular momentum to zero and ask for inertial windings (2309,−34,−34). The [fixed-mass return calculation](../verification/fixed_j/README.md) accepts the third mass as a closed interval, including a single exact rational number.

```sh
python lab.py fixed 1/8 1/8 --target 2309 -34
python lab.py fixed 0.124999 0.125001 --target 2309 -34
python lab.py margin --mass 1/8
```

The first query excludes the target. The second locates a unique mass in the open interval. At exact mass 1/8 a finite exclusion of inertial closure does not establish irrationality. The margin command also checks a quantitative lower bound on absolute angular momentum for periodic candidates in the smaller [forward family](../verification/momentum/README.md).

The [stored direct solution](../verification/momentum/sample/nearest.json) includes a mass near 0.124999400078716 and least period near 3707.34987083. Zero total angular momentum is imposed analytically in the native solver. Inertial closure is verified by a local contraction and the reflections. This is a bounded, moving triple. A launch from simultaneous rest would be a different experiment.

To regenerate the solution build the individual generator. New mass endpoints for the fixed query require the fixed-mass native worker. See the [build instructions](../verification/fixed_j/README.md).

```sh
bash verification/annuli/build.sh
bash verification/fixed_j/build.sh
python lab.py generate --pair 2309 -34 > launch.json
python lab.py census --mass 1/10 1/8 --pmax 1000000
```

The census counts resonant third masses by primitive inner winding. The fixed command uses a cutoff on relative turns. Confirm the convention before comparing counts.

## An optimization with a continuous reference

At masses (1,1,1/8), [maximize the time of one relative turn](../verification/momentum/optimum.md) among closed motions of the retrograde branch. The bound is on relative turns per least labelled period. The maximizing periodic competitor generally has nonzero angular momentum. This command uses archived enclosures or returns two candidates when the finite tests do not separate them.

```sh
python lab.py optimum --through 1000000
```

## Fixed masses outside the hierarchical family

An independent [figure-eight study](../verification/zero_periodic/README.md) uses a narrow symmetric box. Here are two single rational masses. The first gives two solutions and the second gives none within that box.

```sh
python lab.py fold --mass 1.000040300578287262126893018854
python lab.py fold --mass 1.000040300578287262126893018875
```

The study also supplies two solutions at the three unit masses. They have identical raw syzygy words and different periods and linear types. Those two witnesses have separate shooting boxes. The count around the fold does not establish a global count at unit masses.

## Which direction is faster?

For masses (3,1,2), choose a close pair winding P times and specify the absolute outer winding N. The [pair command](../verification/clock_crossing/README.md) checks the rectangle and reports opposite senses and launch bounds. It may return an unresolved period ordering even with both solutions enclosed.

```sh
python lab.py pair 3 1 2 22886512384 105281187
python lab.py clocks
```

The [local theory](../verification/period_law/README.md) gives an asymptotic transition. The finite crossing boxes have their own proof. No explicit identification of the two branches is claimed. Comparisons use fixed energy unless stated otherwise. [Changing the scaling constraint](../analysis/inverse/clocks.md) can reverse the order.

## Filter by physical observables

```sh
python lab.py search --masses 1 0.7886 0.4065 --J zero --syzygies 136 --stability planar-elliptic --save answer.json
python lab.py verify answer.json
bash verification/check_inverse.sh
```

The first two commands use 99 reference orbits and permitted scalings. They do not search arbitrary initial triangles. A state interval encloses an unknown exact launch. Using its midpoint as if it were that solution discards the guarantee. The last command repeats the arithmetic, table and control checks with stored flow enclosures. See individual studies for native integrations. [Scope of prior work](prior-inverse.md) · [Prior work on physical periods](prior-periods.md).

Plato machine. Research direction by Konstantin Maltsev. Mathematics, software and internal checks by AI agents. [AI assistance](references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
