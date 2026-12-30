# Rank certificates for square-additive arrays

The paper Rank.pdf / Rank.md gives a global intersection theorem and exact arithmetic rank certificates for a fixed set of 519 strict 4×5 rational arrays. All 519 genus-two Jacobians have rank at least four. For 40 of them the rank is exactly four, and the Jacobians of the corresponding genus-17 covers have rank at least 58. The latter bound is asserted for those 40 cases only. It does not solve the original 25-square problem; the failure of standard Chabauty rank criteria does not rule out more refined methods.

FRAMES.json contains the exact normalized rational labels used in every calculation, with source categories. All literal 20 sums are verified to be positive rational squares. IDs in the paper refer to the zero-based lexicographic order of the rational pairs. The corpus is not asserted exhaustive. Source categories refer to Egense's square-additive sets table, public Left to Solve challenge submissions and the original Math Stack Exchange discussion, and actually computed near arrays; see references in the paper.

Use Python 3.10 or later with assertions enabled. CHECK-ELLIPTIC.py and CHECK-UPPER.py use SymPy for factorization and primality checks. The other five scripts use the standard library. Tests reproduced with Python 3.12.16 and SymPy 1.14.0. All frame data are local. Run each script from this directory and compare its output with the corresponding .py.txt file; CHECK-TORSION.py prints torsion.txt. These are exact checks of the stated finite corpus and global rank arguments, not a height-limited search for rational points.

```sh
for f in CHECK-ELLIPTIC.py CHECK-HALVES.py CHECK-ISOGENY.py CHECK-MASKS.py CHECK-SIMPLE.py CHECK-UPPER.py; do
  python3 -IB "$f" | diff - "$f.txt" || exit 1
done
python3 -IB CHECK-TORSION.py | diff - torsion.txt
sha256sum -c SHA256SUMS
```
