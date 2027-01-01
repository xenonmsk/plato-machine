# Spatial perturbations of planar periodic triples

A return to the starting state does not settle stability against displacements out of the plane. Here we compute the derivative in all twelve translation-free position and velocity coordinates of the Newtonian three-body system. The orbits themselves are planar. The two planar pairs and the normal pair are measured over each **least labelled physical period** after removing time, rotation and conserved quantities.

## Results

* For **38 equal-mass orbits** all six reduced multipliers are simple and on the unit circle. The Krein signs in the [specified convention](reduction.md#krein-convention) are (+,+,−), with the negative sign on the normal pair. The result gives bounded linear dynamics on the reduced section. There is no conclusion here about nonlinear stability, KAM tori or drift of the unreduced variables.
* For each orbit 178,944 integer triples were checked up to total order 64, identifying opposite triples. The lower bound on the distance to an integer is greater than 1.8895 × 10⁻¹⁰ cycles in every case. The most restrictive enclosure is at (65536,−1) on the combination A − B − C. This is a finite test.
* An additional [local rigidity argument](rigidity.md) excludes genuinely nonplanar periodic motions in some neighbourhood of each initial state and mass triple for labelled periods up to 17,080,745,125 times that orbit's period. This uses the **single normal frequency** and [neighbouring rational witnesses](sample/isolation.json). There is no numerical lower bound on the neighbourhood size. This is a local statement about possible periods of nearby closed trajectories, with no guarantee on the survival time of a perturbed orbit.

The [table](sample/spectrum.csv) gives outward endpoints for the relative reciprocal indices, physical reciprocal indices and folded frequencies in cycles per full return. A and B are ordered by relative planar index. C is normal to the plane. The column `power` is the number of relative steps per labelled period. Divide `gap64_lower` by `gap64_scale` for the certified mixed-resonance gap. [The calculation](reduction.md) explains the assumptions and reduction.

## Prospective comparison

The 30 [original cases](../annuli/README.md) were used for development. Eight additional trajectories were computed after freezing [the predictions](predictions.md). They use new numerators as well as new denominators. For positive n let r = n/p and d³ = 2r²/3. Define the two gaps as A₊ + B₊ − C₊ and A₋ − B₋ − C₋. Their signs were positive and negative, respectively, on all four new pairs. The four columns below use the mean A divided by nr, the half-difference of A divided by nr², the mean B divided by nd² and the half-difference of the two gaps divided by nr². Values are rounded for display.

| p | n | Mean A | Split A | Mean B | Split of gaps |
|---:|---:|---:|---:|---:|---:|
| 10007 | 5 | 0.250002912 | 0.781253905 | 0.187501159 | 0.812608048 |
| 49999 | 7 | 0.250000452 | 0.781250461 | 0.187500240 | 0.812551106 |
| 97373 | 9 | 0.250000251 | 0.781250239 | 0.187500141 | 0.812539471 |
| 60293 | 11 | 0.250000660 | 0.781250709 | 0.187500336 | 0.812560084 |
| Target | | 1/4 | 25/32 | 3/16 | 13/16 |

All [four pairs](sample/comparison.json) passed the prescribed windows. In particular the normal frequency is close to a signed combination of the planar frequencies. The coefficients are empirical predictions for these tests. Their possible interpretation as asymptotic limits still needs proof. The Krein signs and local rigidity analysis were additional analyses outside the prospective test.

[New inertial states](sample/initial-states.json) use G = 1, three unit masses and energy −1. Append zeros to the supplied planar position and velocity vectors for the spatial problem. The longest new period exceeds 153,773. The intervals refer to the unique local roots in [the shooting certificates](sample/new-quarters.json). Arbitrary points chosen within the reported coordinate bounds need not return.

## Reproduction

From the repository root use Python 3.10 or newer with python-flint, tested with version 0.9. The default checks take [stored variational flights](sample/tangent.json) as input.

```sh
python verification/annulus_spectrum/study.py
python verification/annulus_spectrum/tests.py
python verification/annulus_spectrum/isolation.py
```

The last command uses the Python standard library alone and assumes the frequency table. For a fresh calculation use C++17 and the FLINT 3, GMP and MPFR setup of the [annulus worker](../annuli/README.md).

```sh
bash analysis/paired/check.sh --family
bash verification/annulus_spectrum/build.sh
python verification/annulus_spectrum/study.py --integrate -o spatial-replay
```

The first command recomputes the original 30 roots and eight second-mesh controls. The last recomputes the eight additional roots, all 46 variational flights, their reduced spectra and the frequency tests. Use a new output directory. The original variational starts refer to the original shooting boxes, with root identity checked separately in the first command. Two arithmetic methods cross-check the indices. The second meshes and both arithmetic methods share the underlying Taylor equations. The reductions and local rigidity argument are written mathematics. No independent formal verification or external review is claimed.

Plato machine. Research direction by Konstantin Maltsev. Mathematics, implementation and internal checks by AI agents. [AI assistance](../../docs/references.md#ai-assistance) · Astra 6.2 / Astra 6.3 / Sol 6.2.
