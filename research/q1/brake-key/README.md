# Recognizing a brake orbit from a triangle

[Four-page note](BrakeKeys.pdf) · [Source](BrakeKeys.tex) · [Index of 208 entries](table.json) · [Arithmetic cross-check](recheck.txt)

For three equal Newtonian point masses, consider two globally collision-free solutions *q* and *p* released from rest. Suppose *q* has least labelled inertial period *T*. The second motion need not be known a priori to be periodic.

For a labelled triangle (*x*, *y*, *z*) form the ordered pair

$$
C(x,y,z)=\left(\frac{\|z-x\|^2}{\|x-y\|^2},\frac{\|z-y\|^2}{\|x-y\|^2}\right).
$$

A single fixed spatial similarity, single permutation of labels, time shift and optional reversal relate the two motions precisely when the ordered key of *p*(0) occurs among the six relabellings of *q*(0) or of *q*(*T*/2). Thus twelve comparisons suffice when one exact half-period is available.

The argument includes reflected triangles. It does not assume distinct edge lengths or remove collinear configurations. A mere match of approximate decimal keys or overlapping interval boxes cannot prove exact equality. For an interval **exclusion**, all twelve comparisons must be separated in at least one coordinate each. Duplicate keys arising from a triangle's own symmetries are harmless.

The initial criterion is geometric. The physical conclusion uses uniqueness for the collision-free Newtonian differential equation, including the time scaling dictated by the similarity. The reverse implication uses the exact lattice of brake instants. It does not assume equality of periods, conservation of energy, or a preselected matching brake at the two initial times. No new orbit or asymptotic spectrum is inferred from this criterion by itself.

## One scalar on a fixed list

Let *m* be the squared length of the middle side divided by the squared length of the longest. The index is the integer part of 262144 *m*. Across 208 recorded motions (100 A01, five worked examples, 100 multi-parent atlas rows and three close-approach records), both endpoint enclosures for each motion have unambiguous index values. The 416 endpoint cells occupy 329 different integers. Each integer belongs to exactly one row. A coarse 17-bit truncation merges indices 138979 and 138978 from different rows.

This distinguishes **all 21,528 row pairs**, assuming the supplied solutions, global collision freedom and the connection of the endpoint boxes to the two brake phases. A rational recheck used no period values or symbolic labels. A separate hand argument in the note treats the 17,787 pairs where the two recorded stops of at least one row have different fingerprints. In those comparisons one needs no least-period input. No claim is made that a new motion outside the list can be identified by this scalar alone.

## Reproduce

Use Lean 4.33.1 and [Mathlib at revision 0df444a360ea](https://github.com/leanprover-community/mathlib4/tree/0df444a360eaa60ab8c11dca51a86af692955474). Put BrakePeriods.lean, ClockSimilarity.lean, BrakeKeyCore.lean, BrakeTriangleKey.lean, BrakeFingerprint.lean and BrakeDirectory.lean in one directory. Set `SUPPLEMENT` to its absolute path. From the root of that built Mathlib checkout, run:

```sh
lake env sh -ec '
  cd "$1"
  export LEAN_PATH="$PWD:$LEAN_PATH"
  for m in BrakePeriods ClockSimilarity BrakeKeyCore BrakeTriangleKey BrakeFingerprint BrakeDirectory
  do
    lean -j1 -t0 -DwarningAsError=true -DElab.async=false -o "$m.olean" "$m.lean"
    leanchecker -v "$m"
  done
' sh "$SUPPLEMENT"
```

The principal theorem is `Trisolaris.BrakeClock.two_triangle_key`. The geometric component is `table_iff` and the dynamical component is `at_either_brake`. All checks are performed on exact-real propositions. No use of the generator or numerical trajectory data is required.

[BrakeFingerprint](BrakeFingerprint.lean) shows that the scalar index at an equivalent release must agree with one of the two endpoint values. [BrakeDirectory](BrakeDirectory.lean) verifies ownership of the finite cells by kernel reduction, a concrete 17-bit collision, and conditional inequivalence of every pair. Existence of the solutions, the physical interpretation of a given record and extraction of the cells from the input boxes are not certified by Lean.

### Confirming the table

Use Python 3.12 and set `GENERATOR` to the path of the accompanying Trisolaris generator distribution with data/, atlas/ and encounters/. The checker pins the digest of the 105 underlying evidence files. Run from the directory of this note.

```sh
shasum -a 256 -c SHA256SUMS
python3 -IB emit.py "$GENERATOR"
python3 -IB recheck.py "$GENERATOR"
```

The [first implementation](keys.py) takes exact fractional enclosures, regenerates the proof lookup and compares it to the supplied files. The [second](recheck.py) reconstructs historical values from normalized Cartesian coordinates instead of the archived side lengths. It converts raw dyadic endpoint boxes in the newer groups to common integer scales and checks all 86,112 cross-row endpoint comparisons. Three adverse controls test an alias, a wide interval and reversed bounds. Neither program reruns trajectories.

### Data credit

Derived table and embedded codes adapted from Konstantin Maltsev, *Trisolaris: 100 equal-mass three-body brake orbits*, version 1.0.0, 2026, and the subsequent Trisolaris orbit atlas, Plato machine, under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Changes consist of extracting endpoint shape intervals, ordering groups, converting to 18-bit bins and checking separation. The original catalogue and external source references retain their respective terms.
