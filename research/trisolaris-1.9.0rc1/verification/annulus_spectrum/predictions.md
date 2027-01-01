# Prospective test of three physical frequencies

The development set is the existing 30 equal-mass annulus trajectories and their eight mesh controls. Its tangent maps have already been examined. Test four new winding pairs (10007,5), (49999,7), (97373,9) and (60293,11), with each outer winding taken in **both** senses. Use 80 steps and shooting radius 2⁻¹¹² as in the original series. No outcome for these eight inputs was used to select the tests.

For positive n let r = n/p and d³ = 2r²/3. Let A, B be the planar frequencies in cycles per least labelled physical period, folded to (0, 1/2), in order of increasing **relative half-step** reciprocal index. Let C be the normal frequency after removing rigid tilts. Use subscripts + and − for the two senses. The following predictions were fitted to patterns on the development set.

1. All three pairs are simple elliptic in the reduced spatial problem, with no integer resonance through total order 64 (all signs).
2. The sign of A + B − C is positive for the positive sense. The sign of A − B − C is negative for the negative sense.
3. Test strict containment in each of these intervals, allowing the entire error enclosure.
   * (A₊ + A₋)/(2nr) within 0.00001 of 1/4.
   * (A₊ − A₋)/(2nr²) within 0.00001 of 25/32.
   * (B₊ + B₋)/(2nd²) within 0.000003 of 3/16.
   * (A₊ + B₊ − C₊ − A₋ + B₋ + C₋)/(2nr²) within 0.0002 of 13/16.

A failed enclosure leaves the corresponding prediction unresolved. An interval disjoint from the prediction refutes the finite test. Keep all cases. These are finite predictions, without a theoretical error term or any claim of nonlinear stability.

Plato machine. Research direction by Konstantin Maltsev. Mathematics and implementation by AI agents.
