# A mandatory 330-prime spectrum for mixed affine calendars of OEIS A262922

30 December 2026. Computer-assisted preprint independently checked within the project; not externally peer reviewed.

[Manuscript](Spectrum.pdf) ([Markdown](Spectrum.md), [LaTeX](Spectrum.tex)). All 330 specified primes up to 2213 divide the least period of any genuine mixed eventual-affine calendar, of arbitrary size, for every integer R≥4. For 4≤R≤2218 they already occur in the inner determinant stock. This necessary condition does not resolve the unrestricted conjecture.

Reproduce the independent exact arithmetic certificate (GCC or Clang with 32-bit unsigned int, assertions enabled):

```sh
cc -O3 -std=c11 CHECK-RESIDUES.c -o check-residues
./check-residues > reproduced.jsonl
cmp residue-controls.jsonl reproduced.jsonl
```

The full scan covers 730,950 parameter/prime pairs, 5,709,954,704 prime-specific steps reusing 221,500,000 gcd evaluations and zero failures. The analytic passage from the finite certificates to every genuine mixed calendar is in the manuscript.

Editorial revision of 30 December 2026. The stopping indices refer to separate parameter ranges. The bound on integer size uses a division by a factor of at least two. See also the [unified paper](../affine-periods/).
