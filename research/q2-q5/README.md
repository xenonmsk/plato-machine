# Density and local counts near an elliptic brake orbit

[Research note, 13 pages](BrakeAtlas.pdf) · [LaTeX](BrakeAtlas.tex) · [Arithmetic checks](public_jet.py) · [Angle exclusions](check.py) · [Reproduction output](verification.txt)

**Preprint, 29 December 2026.** This is an AI-assisted mathematical manuscript. The analytic theorems give implications for a class of reversible return maps. The physical application uses published interval data and remains conditional on the original continuous enclosures.

## What the note counts

Start three labelled particles at rest in a plane, at one fixed negative energy. A point of the launch plane specifies a triangle up to translation, rotation and scale. One initial triangle can generate a periodic motion. Another arbitrarily close triangle can generate a bounded aperiodic motion. The question is how the two sets fit together.

Theorem 1 gives a power estimate for the area missing from the bounded aperiodic points in the closure of periodic launches. Theorem 2 counts **every periodic launch** in a shrinking window about the parent, including those near a vanishing mode. At modal radius $X^{-1/4}$ the count up to least period $X$ grows quadratically under the hypotheses of the example. This is a count of starts. Different starts can have the same least period.

The critical window in Theorem 5 requires rational independence of both frequencies and one. The note proves no such independence for a physical example. Finite nonresonance alone cannot imply it.

## Scope of the four questions

The numbering follows [Hristov, Hristova, Montgomery and Trettel, §4](https://arxiv.org/html/2612.31057v1#S4). Use the unequal masses **(8, 12, 15)** in base-left, base-right, moving-vertex order. The survey puts the moving vertex first, giving **(15, 8, 12)** for this same configuration. Here Question 5 concerns two-dimensional Hausdorff measure on the plane of labelled starts from rest at fixed energy. The mass triple and the dimension of the measure specify the interpretation used here.

| Question | Deduction at this orbit, subject to the stated inputs |
|---|---|
| 2 · Linear instability | The reduced return has two simple elliptic pairs. We compute a positive definite signed twist and check the labelled least period. Nonlinear stability is a separate question. |
| 3 · Bounded aperiodic motion | The bounded, collision-free aperiodic releases lying in the periodic closure have density one at the parent. |
| 4 · Escape | The set of hyperbolic escapes has density zero at the parent. Thus it cannot have full area on this launch plane. |
| 5 · Periodic closure | In the two-dimensional Hausdorff measure convention, the closure has positive area. Its area deficit in radius $d$ is $O(d^{257/2})$ with no explicit starting radius. |

[Section 3](BrakeAtlas.tex#L218-L401) estimates area on the two-dimensional plane of starts. It uses the parameter dependence of the invariant tori, their intersections with the real modes and a separate closing argument for nearby launches. A positive volume in the four-dimensional return section alone would give no area bound on that plane. With $r=508$, the power $2+(r-2)/4=257/2$ bounds the **absolute** missed area. Dividing by the disc area gives a missing fraction of order at most $d^{253/2}$. The area occupied by the periodic starts themselves is also $O(d^{257/2})$ because the density-one set in Theorem 1 consists of aperiodic starts.

These conclusions use one fixed mass triple. Equal-mass escape and area remain outside their scope. With the common energy used throughout, every sufficiently local noncentral periodic brake cycle has strictly smaller mean time per return than the parent.

## Prior work and data

[Six of the seven questions on brake orbits](https://github.com/Dubrzr/three-body-proofs/blob/f164c54a080da9324e95b47043c8e85a886d0136/results/15-seven-questions/paper/six-questions.tex), published by Julien Dubiel with Claude, already reports the elliptic example and nonescape and discusses periodic approximation in its closing section. [Result XXXIX](https://github.com/Dubrzr/three-body-proofs/blob/2f06fe71cc1b3982dd1fc7d034fda5ecd09e3039/results/39-a-corner-full-of-refrains/coq/Total39.v#L5-L7) concerns the area of the closure. See also [the formal statement](https://github.com/Dubrzr/three-body-proofs/blob/2f06fe71cc1b3982dd1fc7d034fda5ecd09e3039/results/39-a-corner-full-of-refrains/coq/Enonce39.v). The later [Answers to seven questions on brake orbits, Question 5](https://github.com/Dubrzr/three-body-proofs/blob/e260bb039aca3ee1260f045866c0408e90360e97/results/15-seven-questions/paper/seven-questions.tex#L101-L105) explicitly addresses the area of the closure. The estimate here controls how the missed area decreases near one specified launch. We claim no priority for the qualitative conclusions. We use [Shang's KAM theorem for symplectic maps](https://doi.org/10.1023/A:1009068425415) to control the restriction to the real brake plane. The shrinking-window counts use only finite normalization.

The four inputs are taken from [Result XXXVII, pinned revision 879664f](https://github.com/Dubrzr/three-body-proofs/tree/879664f1fc103bd498d3247795922cd072b199a4/results/37-a-trio-that-never-separates/coq). [Section 6](BrakeAtlas.tex#L692-L711) assumes that the continuous trajectory bounds, the intermediate and terminal boxes and the derivative enclosures all refer to one and the same rest-to-rest solution. The program reads the four integer tables. It never executes upstream code. It includes checks on their raw bytes and the extracted numbers. It does not integrate the trajectories, run the original Rocq proof, or automate the analysis of tori.

## Reproduce the arithmetic

Use Python 3.9 or later with the standard library. The following shell commands use a temporary directory for the upstream files. Run from this directory.

```sh
set -eu
data=$(mktemp -d)
base=https://raw.githubusercontent.com/Dubrzr/three-body-proofs/879664f1fc103bd498d3247795922cd072b199a4/results/37-a-trio-that-never-separates/coq
for f in Dep2 Etats4 Dirs4 Fin3
do
    curl -fsSL "$base/$f.v" -o "$data/$f.v"
done
python3 -IB public_jet.py "$data" > "$data/actual.txt"
cmp "$data/actual.txt" verification.txt
```

For offline use, pass the directory containing those four unmodified files as the argument to `public_jet.py`. With a standard TeX installation the paper can be built using `tectonic BrakeAtlas.tex`. Bibliographic references are embedded.

The test compares the full return with the doubled half-flight normalization, checks an independent linear trace formula, rescales the two eigenvectors and verifies the absence of resonance up to order 509. An uncorrected integration time fails the stationarity test. The broader cosine bounds from the public summary alone fail to exclude a resonance at order 25. The accompanying arithmetic is intended to make these dependencies inspectable.
