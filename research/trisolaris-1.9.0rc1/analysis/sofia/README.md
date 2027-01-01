# Testing the Sofia half-twist catalogue

[Hristov, Hristova and Tanikawa](https://arxiv.org/html/2510.22802v1) give 971 equal-mass planar starts. Their catalogue uses Euler half-twist symmetry and zero angular momentum. It does **not** require a simultaneous stop. We test the published tables and separately enclose periodic motions near six of the starts.

| Scope | Result | Interpretation |
|---|---|---|
| 971 printed starts | 685 groups by printed invariant period | A consistency check on the published count. A matching period alone cannot establish identity |
| 178 starts in 134 groups | A real part of a nontrivial multiplier rounds to exactly 1 in binary64 | A real-part-only comparison at that precision loses the distance to the boundary |
| Six interval inclusions | Five distinct least periods after scaling. Rows 6 and 7 describe the same motion | Local results for the chosen starts, with collision exclusion throughout |
| All six enclosures | Four simple unit-modulus multipliers on the reduced planar space, no resonance of total order ≤ 24 | Linear ellipticity and a finite resonance test. No twist or nonlinear stability assertion |

The sample consists of the first entry from each published region, then both rows of the first equal-period pair. It gives no estimate of a catalogue-wide error rate. The source authors already identified nonresonance through order four numerically. There is earlier work on [rigorous KAM tests for Hamiltonian systems](https://arxiv.org/abs/1105.3235). The purpose of this example is to make the interval return, period comparison and spectral bounds independently reproducible. The trajectories were identified by the original authors.

## Reproduce

From this directory use Python 3.10 or later with python-flint 0.9 and a new output directory for each run. Obtain the eight original text files from the [authors' download page](https://db2.fmi.uni-sofia.bg/3bodystab971/). The catalogue itself is external. The manifest selects exact bytes, including line endings.

```sh
mkdir inputs
while read -r sum name
do
  curl --fail --proto '=https' --proto-redir '=https' -L \
    "https://db2.fmi.uni-sofia.bg/3bodystab971/$name" -o "inputs/$name" || exit 1
done < SHA256SUMS
python catalogue.py inputs -o screen
python tests.py inputs
python prove.py inputs -o checked
```

The last command uses the stored [flight enclosures](sample.json). It reconstructs all six shooting inequalities, recomputes the spectral tests and checks the link from row 6 to row 7. The native flow bounds remain assumptions until reintegration. To reproduce the integrations use a C++17 compiler with FLINT 3, MPFR and GMP. Set `FLINT_PREFIX` if needed and configure the shared-library path. The reference run used FLINT 3.6.0.

```sh
bash build.sh
python prove.py inputs --integrate -o repeated
python prove.py inputs --row 1 --profile 206 55 35 89 .069 -o first
python prove.py inputs --inspect first/row-1.json
```

The last two commands illustrate a single row. Replace 1 with any catalogue number. The five parameters are working bits, state Taylor order, variational order, shooting radius exponent and step factor. `--integrate` runs both workers on the six reference rows sequentially. Expect several minutes. A failure leaves the affected claim open. In particular an unsuccessful contraction never implies nonexistence. Outputs include `bounds.json` with exact rational intervals for downstream checks.

## What the table audit tests

The global files agree, and the four region lists partition the inputs into 346 Figure-8, 147 Intermediate–Moth, 377 Schubart–S and 101 Broucke starts. With unit gravitational constant let

```math
b=5/2-3(v_x^2+v_y^2),\qquad T_\star=T b^{3/2}.
```

The [screen](catalogue.py) requires b > 0, ordered printed periods p and |T² b³ − p²| < 2 p² × 10⁻⁹⁹. Of 685 distinct p values, 399 occur once and 286 twice. Among these pairs 175 words are identical as printed and all 286 match under cyclic shift or reversal. The printed spectra agree as unordered pairs of modes. Eight pairs list the modes in opposite order. These tests read the recorded syzygies. They do not recompute crossing sequences.

For each complex pair (x ± iy) the check requires exact conjugacy, |x² + y² − 1| ≤ 2 × 10⁻⁴⁰ and coordinate differences below 4 × 10⁻⁴⁰ from the point at the published angle. These absolute tolerances test consistency of rounded numbers. They give no error bound relative to the true dynamics.

In `screen.csv`, sort the two printed frequencies in turns as u ≥ v. For N = 4 and 24 the gap column is the minimum distance of ku + lv to an integer over 1 ≤ |k| + |l| ≤ N, using exact rational arithmetic. The corresponding signed coefficients are saved. Both minima across the entire catalogue occur on row 206 at (0,1), about 1.90921 × 10⁻²¹ turns. If both frequency errors were bounded by ε, a gap greater than Nε would exclude all such resonances. The table check supplies no such bound.

At rows 206, 456 and 457 even adding 10⁻⁴⁰ to the printed real part reaches 1. A test using only the real part can be particularly sensitive there. The imaginary part and frequency retain useful information. These are targets for further work, **not** counterexamples to the published classifications. None is in the six-row interval sample.

## Interval results

The following lower bounds are rounded down in the launch normalization. The scale-invariant period intervals are rounded outwards. The three velocities never vanish simultaneously on these solutions. None is a brake orbit.

| Row | Region | Least T⋆ | Pair distance ≥ |
|---:|---|---|---:|
| 1 | Figure-8 | [9.23768125, 9.23768126] | 0.66344306 |
| 2 | Intermediate–Moth | [24.20555041, 24.20555042] | 0.07681671 |
| 3 | Schubart–S | [34.80218143, 34.80218144] | 0.00802968 |
| 6 | Figure-8 | [64.65542233, 64.65542234] | 0.34935037 |
| 7 | Figure-8 | [64.65542233, 64.65542234] | 0.48258804 |
| 9 | Broucke | [73.66227027, 73.66227028] | 0.02857023 |

The [mathematical details](proof.md) explain how the normalized half-return proves the identity of the pair, how to exclude smaller periods and how the rational resonance test uses the two reciprocal indices.

Plato machine (by Konstantin Maltsev) · [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2
